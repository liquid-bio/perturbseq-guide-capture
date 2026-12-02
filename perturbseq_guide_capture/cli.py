"""Command line interface."""

import argparse
import os
import sys

from . import __version__
from .barcodes import load_barcode_whitelist
from .chemistry import CHEMISTRIES, CRISPR_TYPE, GEX_TYPE, find_cellranger_file
from .fastq import load_libraries
from .matching import EDLIB_IMPORT_ERROR, EDLIB_LARGE_LIBRARY_WARNING_THRESHOLD, edlib
from .output import write_outputs
from .pipeline import process_library
from .reference import load_reference, set_lookup_max_mm


def parse_args():
    parser = argparse.ArgumentParser(
        prog='perturbseq-guide-capture',
        description='Count CRISPR guide UMIs per cell from 10x Genomics R1/R2 FASTQ files.'
    )
    parser.add_argument('--version', action='version', version=f'%(prog)s {__version__}')
    io = parser.add_argument_group('input / output')
    io.add_argument('--feature-ref', required=True,
                    help='Cell Ranger feature reference CSV')
    io.add_argument('--libraries', required=True,
                    help='TSV with columns library_id, library_type, fastq_r1, fastq_r2; '
                         f'library_type is "{GEX_TYPE}" or "{CRISPR_TYPE}"')
    io.add_argument('--output-dir', required=True, help='Output directory')

    chem = parser.add_argument_group('chemistry and cell barcodes')
    chem.add_argument('--chemistry', choices=sorted(CHEMISTRIES), default='SC3Pv3',
                      help='10x chemistry; sets UMI length and which whitelist files '
                           '--cellranger looks up (default: SC3Pv3)')
    chem.add_argument('--cellranger',
                      help='Cell Ranger installation directory; used to find the '
                           'whitelist and translation table for --chemistry')
    chem.add_argument('--barcode-whitelist',
                      help='Cell barcode whitelist, one barcode per line (plain or .gz); '
                           'overrides --cellranger')
    chem.add_argument('--barcode-translation',
                      help='Two-column polyA <-> CS1 barcode table (plain or .gz) for '
                           "3' feature barcoding; overrides --cellranger")
    chem.add_argument('--umi-length', type=int,
                      help='UMI length after the 16 bp cell barcode on R1 '
                           '(default: set by --chemistry)')
    chem.add_argument('--cell-barcode-min-confidence', type=float, default=0.975,
                      help='Minimum posterior confidence to correct a cell barcode (default: 0.975)')

    match = parser.add_argument_group('guide matching')
    match.add_argument('--capture-mismatches', default='10%',
                       help='Mismatches allowed in the capture sequence: integer or '
                            'percentage of its length, e.g. 2 or 10%% (default: 10%%)')
    match.add_argument('--protospacer-mismatches', default='10%',
                       help='Mismatches allowed in the protospacer, same format (default: 10%%)')
    match.add_argument('--max-n', type=int, default=0,
                       help='Maximum N bases in the capture or protospacer region (default: 0)')
    match.add_argument('--allow-indels', action='store_true',
                       help='Enable the edlib fallback for protospacers with indels')
    match.add_argument('--max-indels', type=int, default=1,
                       help='Maximum insertions plus deletions in the fallback (default: 1)')
    match.add_argument('--indel-max-substitutions', type=int, default=2,
                       help='Maximum substitutions in the fallback (default: 2)')
    match.add_argument('--construct-barcode-captures', default='',
                       help='Comma-separated capture sequences (pattern without "(BC)") '
                            'that read a construct barcode; all other capture sequences '
                            'are spacer slots. When set, a UMI whose spacer slots (>=2) '
                            'all agree on one construct is assigned to it even if the '
                            'construct barcode points elsewhere. (default: off)')

    run = parser.add_argument_group('run')
    run.add_argument('--workers', type=int, default=1,
                     help='Worker processes (default: 1)')
    run.add_argument('--chunk-size', type=int, default=200000,
                     help='Read pairs per chunk (default: 200000)')
    run.add_argument('--report-interval', type=int, default=1000000,
                     help='Report progress every N read pairs (default: 1000000)')

    args = parser.parse_args()
    if args.max_indels < 0:
        parser.error('--max-indels must be a non-negative integer')
    if args.allow_indels and edlib is None:
        parser.error('--allow-indels requires the Python package edlib '
                     f'(pip install edlib). Import error: {EDLIB_IMPORT_ERROR}')
    args.construct_barcode_captures = {
        x.strip().upper() for x in args.construct_barcode_captures.split(',') if x.strip()
    } or None
    return args


def main():
    args = parse_args()
    chem = CHEMISTRIES[args.chemistry]
    umi_length = args.umi_length or chem['umi_length']
    libraries = load_libraries(args.libraries)

    whitelist = args.barcode_whitelist
    translation = args.barcode_translation
    if args.cellranger:
        whitelist = whitelist or find_cellranger_file(args.cellranger, '', chem['whitelist'])
        if chem['translation']:
            translation = translation or find_cellranger_file(
                args.cellranger, 'translation', chem['translation'])
    if whitelist is None:
        sys.exit('ERROR: give --barcode-whitelist, or --cellranger with a Cell Ranger '
                 f'installation that ships {chem["whitelist"][0]}')
    if chem['translation'] is None:
        if translation is not None:
            sys.exit(f'ERROR: {args.chemistry} does not use a barcode translation table')
    elif translation is None and any(t == CRISPR_TYPE for t, _ in libraries.values()):
        sys.exit(f'ERROR: {args.chemistry} CRISPR Guide Capture libraries need the CS1 -> polyA '
                 'table: give --barcode-translation or --cellranger')

    print(f"Loading feature reference: {args.feature_ref}", file=sys.stderr, flush=True)
    ref_data = load_reference(args.feature_ref, args.capture_mismatches,
                              args.protospacer_mismatches)
    set_lookup_max_mm(ref_data, args.capture_mismatches, args.protospacer_mismatches)
    if args.allow_indels and any(
            len(info['lookups']['grna_map']) > EDLIB_LARGE_LIBRARY_WARNING_THRESHOLD
            for captures in ref_data['captures'].values() for info in captures.values()):
        print('WARNING: edlib indel matching scans every reference sequence; large '
              f'libraries (>{EDLIB_LARGE_LIBRARY_WARNING_THRESHOLD:,}) may be slow.',
              file=sys.stderr, flush=True)
    if args.construct_barcode_captures is not None:
        known = {cap_seq for captures in ref_data['captures'].values()
                 for cap_seq, _ in captures}
        unknown = args.construct_barcode_captures - known
        if unknown:
            sys.exit('ERROR: --construct-barcode-captures not found in reference patterns: '
                     + ','.join(sorted(unknown)))
    for read, capture_dict in ref_data['captures'].items():
        for (cap_seq, cap_pos), info in capture_dict.items():
            print(f"{read} capture: {cap_seq} ({cap_pos}, {info['capture_len']} bp, "
                  f"max_mm={info['capture_max_mm']}) -> {len(info['lookups']['exact'])} "
                  f"sequences of {info['lookups']['seq_len']} bp, "
                  f"max_mm={info['lookups']['max_mm']}", file=sys.stderr, flush=True)
    max_sub = max(info['lookups']['max_mm'] for captures in ref_data['captures'].values()
                  for info in captures.values())

    print(f"Loading cell barcode whitelist: {whitelist}", file=sys.stderr, flush=True)
    if translation:
        print(f"Loading CS1 -> polyA translation: {translation}", file=sys.stderr, flush=True)
    bc_data = load_barcode_whitelist(whitelist, translation)

    ref_data.update({
        'umi_length': umi_length,
        'cell_barcode_min_confidence': args.cell_barcode_min_confidence,
        'max_n': args.max_n,
        'allow_indels': args.allow_indels,
        'max_indels': args.max_indels,
        'indel_max_substitutions': args.indel_max_substitutions,
        'construct_barcode_captures': args.construct_barcode_captures,
    })
    features = ref_data.pop('features')

    for lib_id, (lib_type, read_pairs) in libraries.items():
        print(f"\n[{lib_id}] {lib_type}, {len(read_pairs)} FASTQ pair(s)",
              file=sys.stderr, flush=True)
        counts, raw_records, stats = process_library(
            lib_id, lib_type, read_pairs, ref_data, bc_data, args)
        params = {
            'library_id': lib_id, 'library_type': lib_type,
            'chemistry': f"{args.chemistry} ({chem['description']}), UMI {umi_length} bp",
            'barcode_whitelist': whitelist,
            'barcode_translation': translation if lib_type == CRISPR_TYPE else None,
            'capture_mismatches': args.capture_mismatches,
            'protospacer_mismatches': args.protospacer_mismatches,
            'max_n': args.max_n,
            'indels': (f'up to {args.max_indels} with up to {args.indel_max_substitutions} '
                       'substitutions' if args.allow_indels else 'off'),
            'construct_barcode_captures': ','.join(sorted(args.construct_barcode_captures or [])) or 'off',
        }
        write_outputs(os.path.join(args.output_dir, lib_id), counts, raw_records, stats,
                      features, max_sub, params)

    print("\nAll libraries processed.", file=sys.stderr, flush=True)
