"""Chunked, multi-process processing of one library."""

import multiprocessing as mp
import sys
import time
from collections import defaultdict, namedtuple

from .barcodes import correct_cell_barcode, count_barcode_priors
from .chemistry import BARCODE_LENGTH, CRISPR_TYPE
from .fastq import normalize_read_name, read_chunks
from .matching import match_read_end
from .umi import BARCODE_SLOT, resolve_umi_conflicts


RawRecord = namedtuple('RawRecord', [
    'cell_barcode', 'umi', 'feature_id', 'feature_name',
    'target_gene_id', 'target_gene_name', 'read', 'capture_sequence',
    'observed_sequence', 'reference_sequence', 'substitutions', 'indels', 'read_name'
])


# Read-level counters, in the order written to summary.csv.
READ_METRICS = [
    'read_pairs',
    'read_pairs_name_mismatch',
    'read_pairs_too_short',
    'cell_barcode_exact',
    'cell_barcode_corrected',
    'cell_barcode_invalid',
    'read_pairs_valid_barcode',
    'r1_capture_found', 'r1_feature_matched', 'r1_no_match', 'r1_ambiguous', 'r1_indel_matches',
    'r2_capture_found', 'r2_feature_matched', 'r2_no_match', 'r2_ambiguous', 'r2_indel_matches',
    'read_pairs_matched_r1_only', 'read_pairs_matched_r2_only',
    'read_pairs_matched_both', 'read_pairs_matched_neither',
    'umis_spacer_priority_applied', 'umis_spacer_priority_changed',
]


def make_empty_stats():
    return {k: 0 for k in READ_METRICS}


def process_chunk(chunk, ref_data):
    """Process a chunk of read pairs and return partial results."""
    captures = ref_data['captures']
    r1_captures = captures.get('R1', {})
    r2_captures = captures.get('R2', {})
    bc_len = BARCODE_LENGTH
    umi_len = ref_data['umi_length']
    source_set = ref_data['source_set']
    translation = ref_data['translation']
    prior_counts = ref_data['bc_prior_counts']
    total_prior = sum(prior_counts.values())
    whitelist_size = len(source_set)
    bc_threshold = ref_data['cell_barcode_min_confidence']
    max_n_bases = ref_data['max_n']
    allow_indel = ref_data['allow_indels']
    max_indel = ref_data['max_indels']
    indel_sub_mm = ref_data['indel_max_substitutions']
    barcode_captures = ref_data['construct_barcode_captures']

    stats = make_empty_stats()
    umi_gene_votes = {}  # (cell, umi) -> {feature_name: [count, best_score, best_record]}
    umi_slots = {} if barcode_captures is not None else None  # (cell, umi) -> {slot: {feature_name}}
    raw_records = []

    for r1_name, r1_seq_raw, r1_qual, r2_name, r2_seq_raw, r2_qual in chunk:
        stats['read_pairs'] += 1

        if len(r1_seq_raw) < bc_len + umi_len or len(r1_qual) < bc_len:
            stats['read_pairs_too_short'] += 1
            continue

        r1_seq = r1_seq_raw.upper()
        r2_seq = r2_seq_raw.upper()
        r2_quals = r2_qual if r2_qual else chr(33 + 30) * len(r2_seq)

        if normalize_read_name(r1_name) != normalize_read_name(r2_name):
            stats['read_pairs_name_mismatch'] += 1
            continue

        obs_bc = r1_seq[:bc_len]
        umi = r1_seq[bc_len:bc_len + umi_len]

        # Cell barcode correction; N in the UMI does not discard the read here.
        corrected = correct_cell_barcode(
            obs_bc, r1_qual, source_set, prior_counts, bc_threshold,
            whitelist_size=whitelist_size, total_prior=total_prior
        )
        if corrected is None:
            stats['cell_barcode_invalid'] += 1
            continue
        if corrected == obs_bc:
            stats['cell_barcode_exact'] += 1
        else:
            stats['cell_barcode_corrected'] += 1
        if translation is not None:
            cell_barcode = translation.get(corrected)
            if cell_barcode is None:
                stats['cell_barcode_invalid'] += 1
                continue
        else:
            cell_barcode = corrected

        stats['read_pairs_valid_barcode'] += 1

        ends = []
        for read, seq, quals, read_captures in (('r1', r1_seq, r1_qual, r1_captures),
                                                ('r2', r2_seq, r2_quals, r2_captures)):
            best, matches, capture_found, reason = match_read_end(
                seq, quals, read_captures, max_n_bases,
                allow_indel, max_indel, indel_sub_mm, return_all=True
            )
            if capture_found:
                stats[read + '_capture_found'] += 1
            if best is not None:
                stats[read + '_feature_matched'] += 1
                if best[2] > 0:
                    stats[read + '_indel_matches'] += 1
            elif reason == 'no_match':
                stats[read + '_no_match'] += 1
            elif reason == 'ambiguous':
                stats[read + '_ambiguous'] += 1
            ends.append(matches)
        r1_all, r2_all = ends

        if r1_all and r2_all:
            stats['read_pairs_matched_both'] += 1
        elif r1_all:
            stats['read_pairs_matched_r1_only'] += 1
        elif r2_all:
            stats['read_pairs_matched_r2_only'] += 1
        else:
            stats['read_pairs_matched_neither'] += 1

        # ---- Build raw records (matched read ends only) ----
        read_name = normalize_read_name(r1_name)
        for read, matches in (('R1', r1_all), ('R2', r2_all)):
            for value, mm, indel, observed_sequence, cap_info in matches:
                gid, gname, seq, target_gid, target_gname = value
                raw_records.append(RawRecord(
                    cell_barcode=cell_barcode, umi=umi,
                    feature_id=gid, feature_name=gname,
                    target_gene_id=target_gid, target_gene_name=target_gname,
                    read=read, capture_sequence=cap_info['capture_seq'],
                    observed_sequence=observed_sequence, reference_sequence=seq,
                    substitutions=mm, indels=indel, read_name=read_name
                ))

        # ---- Update UMI votes ----
        # Reads with N in the UMI are kept in raw_records but excluded from voting.
        if 'N' in umi or not (r1_all or r2_all):
            continue

        if barcode_captures is not None:
            slots = umi_slots.setdefault((cell_barcode, umi), {})
            for value, mm, indel, observed_sequence, cap_info in r1_all + r2_all:
                slot = (BARCODE_SLOT if cap_info['capture_seq'] in barcode_captures
                        else cap_info['capture_seq'])
                slots.setdefault(slot, set()).add(value[1])

        gene_matches = defaultdict(list)
        for is_r1, matches in ((True, r1_all), (False, r2_all)):
            for value, mm, indel, observed_sequence, cap_info in matches:
                gid, gname, seq, target_gid, target_gname = value
                gene_matches[gname].append((gid, mm, indel, is_r1, target_gid, target_gname))

        # Per read pair: one candidate per feature name, counting supporting read ends.
        votes = umi_gene_votes.setdefault((cell_barcode, umi), {})
        for gname, matches in gene_matches.items():
            # Priority: lower mm+indel, lower mm, R1 preferred, smaller id
            best = min(matches, key=lambda x: (x[1] + x[2], x[1], not x[3], x[0]))
            best_gid, best_mm, best_indel, best_is_r1, best_target_gid, best_target_gname = best
            score = (best_mm + best_indel, best_mm, not best_is_r1, best_gid)
            record = (best_gid, best_mm, best_is_r1, best_indel,
                      best_target_gid, best_target_gname)
            if gname not in votes:
                votes[gname] = [0, score, record]
            votes[gname][0] += len(matches)
            if score < votes[gname][1]:
                votes[gname][1] = score
                votes[gname][2] = record

    # UMI conflicts are resolved once, globally, in process_library after all
    # chunks are merged.
    return raw_records, umi_gene_votes, umi_slots, stats


_REF_DATA = None


def init_worker(ref_data):
    """Initialize worker process with shared reference data."""
    global _REF_DATA
    _REF_DATA = ref_data


def worker_process_chunk(chunk):
    """Wrapper called by pool workers."""
    return process_chunk(chunk, _REF_DATA)


def process_library(lib_id, lib_type, read_pairs, ref_data, bc_data, args):
    """Process one library made of one or more R1/R2 FASTQ pairs."""
    # 3' feature barcoding libraries carry CS1 barcodes, corrected against the
    # CS1 list and translated to polyA barcodes so they match gene expression.
    if lib_type == CRISPR_TYPE and bc_data['cs1'] is not None:
        source_set, translation = bc_data['cs1'], bc_data['cs1_to_polya']
    else:
        source_set, translation = bc_data['polya'], None

    print(f"[{lib_id}] Counting cell barcode priors from {len(read_pairs)} R1 file(s) ...",
          file=sys.stderr, flush=True)
    prior_counts = count_barcode_priors(read_pairs, source_set)
    print(f"[{lib_id}] Prior: {sum(prior_counts.values()):,} exact whitelist observations, "
          f"{len(prior_counts):,} unique barcodes", file=sys.stderr, flush=True)

    lib_ref_data = {
        **ref_data,
        'source_set': source_set,
        'translation': translation,
        'bc_prior_counts': prior_counts,
    }

    umi_gene_votes = {}
    umi_slots = {} if ref_data['construct_barcode_captures'] is not None else None
    raw_records = []
    stats = make_empty_stats()
    t0 = time.time()
    progress = {'since_report': 0, 'last_time': t0}

    def merge(result):
        merge_partial_results(raw_records, umi_gene_votes, umi_slots, stats, *result)
        progress['since_report'] += result[3]['read_pairs']
        if progress['since_report'] >= args.report_interval:
            print_progress(lib_id, stats, t0)
            progress['since_report'] = 0

    if args.workers <= 1:
        for chunk in read_chunks(read_pairs, args.chunk_size, lib_id):
            merge(process_chunk(chunk, lib_ref_data))
    else:
        # Results are merged in submission order, so output is deterministic.
        with mp.Pool(args.workers, initializer=init_worker, initargs=(lib_ref_data,)) as pool:
            pending = []
            for chunk in read_chunks(read_pairs, args.chunk_size, lib_id):
                if len(pending) >= 2 * args.workers:
                    merge(pending.pop(0).get())
                pending.append(pool.apply_async(worker_process_chunk, (chunk,)))
            for res in pending:
                merge(res.get())

    elapsed = time.time() - t0

    # Resolve UMI conflicts globally after all chunks are merged: one
    # (cell, umi) -> one feature name (spacer consensus first if
    # --construct-barcode-captures is set, then read-count vote).
    assignments = resolve_umi_conflicts(umi_gene_votes, umi_slots, stats)

    # counts[(cell, feature)] = {'exact': n, 'sub': {k: n}, 'indel': n}
    counts = defaultdict(lambda: {'exact': 0, 'sub': defaultdict(int), 'indel': 0})
    umi_stats = defaultdict(int)
    for (cell, umi, gname), (gid, mm, is_r1, indel, target_gid, target_gname) in assignments.items():
        if indel > 0:
            counts[(cell, gname)]['indel'] += 1
            umi_stats['umis_indel'] += 1
        elif mm == 0:
            counts[(cell, gname)]['exact'] += 1
            umi_stats['umis_exact'] += 1
        else:
            counts[(cell, gname)]['sub'][mm] += 1
            umi_stats[f'umis_sub_{mm}'] += 1
        umi_stats['umis_from_r1' if is_r1 else 'umis_from_r2'] += 1

    stats['umis'] = len(assignments)
    stats.update(umi_stats)
    stats['cells'] = len({k[0] for k in counts})
    stats['features_detected'] = len({k[1] for k in counts})
    stats['runtime_seconds'] = round(elapsed, 1)
    return counts, raw_records, stats


def merge_partial_results(raw_records, umi_gene_votes, umi_slots, stats,
                          partial_raw, partial_votes, partial_slots, partial_stats):
    """Merge a chunk's results into the global results."""
    raw_records.extend(partial_raw)

    if umi_slots is not None:
        for key, slots in partial_slots.items():
            merged = umi_slots.setdefault(key, {})
            for slot, gnames in slots.items():
                merged.setdefault(slot, set()).update(gnames)

    # Accumulate UMI votes across chunks / processes.
    for key, gname_dict in partial_votes.items():
        votes = umi_gene_votes.setdefault(key, {})
        for gname, (count, score, record) in gname_dict.items():
            if gname not in votes:
                votes[gname] = [0, score, record]
            votes[gname][0] += count
            if score < votes[gname][1]:
                votes[gname][1] = score
                votes[gname][2] = record

    for k in stats:
        stats[k] += partial_stats.get(k, 0)


def print_progress(lib_id, stats, t0):
    elapsed = time.time() - t0
    rps = stats['read_pairs'] / elapsed if elapsed > 0 else 0
    print(f"[{lib_id}] {stats['read_pairs']:,} read pairs | "
          f"R1 capture={stats['r1_capture_found']:,} matched={stats['r1_feature_matched']:,} | "
          f"R2 capture={stats['r2_capture_found']:,} matched={stats['r2_feature_matched']:,} | "
          f"{rps:,.0f} read pairs/sec", file=sys.stderr, flush=True)
