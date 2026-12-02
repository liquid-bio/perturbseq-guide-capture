"""Reading FASTQ pairs and the library table."""

import csv
import gzip
import os
import sys

from .chemistry import CRISPR_TYPE, GEX_TYPE


def open_text(path):
    """Open a plain or gzip-compressed text file."""
    if path.endswith('.gz'):
        return gzip.open(path, 'rt', encoding='utf-8', errors='replace')
    return open(path, 'r', encoding='utf-8', errors='replace')


def normalize_read_name(name):
    """Normalize FASTQ read name for R1/R2 pairing."""
    name = name.strip()
    if name.startswith('@'):
        name = name[1:]
    name = name.split()[0]
    if name.endswith('/1') or name.endswith('/2'):
        name = name[:-2]
    return name


def read_chunks(read_pairs, chunk_size, lib_id):
    """Yield lists of (r1_name, r1_seq, r1_qual, r2_name, r2_seq, r2_qual)."""
    chunk = []
    for pair_idx, (r1_path, r2_path) in enumerate(read_pairs, start=1):
        print(f"[{lib_id}] Reading file pair {pair_idx}/{len(read_pairs)}\n"
              f"  R1: {r1_path}\n  R2: {r2_path}", file=sys.stderr, flush=True)
        with open_text(r1_path) as f1, open_text(r2_path) as f2:
            while True:
                r1_lines = [f1.readline() for _ in range(4)]
                r2_lines = [f2.readline() for _ in range(4)]
                if not r1_lines[0].strip() and not r2_lines[0].strip():
                    break
                if not (r1_lines[3] and r2_lines[3]):
                    sys.exit(f'ERROR: {r1_path} and {r2_path} have different numbers of reads, '
                             'or one ends with an incomplete record')
                chunk.append((r1_lines[0].strip(), r1_lines[1].strip(), r1_lines[3].strip(),
                              r2_lines[0].strip(), r2_lines[1].strip(), r2_lines[3].strip()))
                if len(chunk) >= chunk_size:
                    yield chunk
                    chunk = []
    if chunk:
        yield chunk


LIBRARY_COLUMNS = ['library_id', 'library_type', 'fastq_r1', 'fastq_r2']


def load_libraries(path):
    """Load the library TSV; rows with the same library_id are merged.

    Relative FASTQ paths are taken relative to the directory of the TSV.
    """
    base = os.path.dirname(os.path.abspath(path))
    libraries = {}
    with open(path, newline='') as f:
        reader = csv.DictReader(f, delimiter='\t')
        if not set(LIBRARY_COLUMNS) <= set(reader.fieldnames or []):
            sys.exit(f'ERROR: {path} must be tab-separated with the columns '
                     f'{", ".join(LIBRARY_COLUMNS)}; found header: {reader.fieldnames}')
        for row in reader:
            lib_id, lib_type = row['library_id'].strip(), row['library_type'].strip()
            if lib_type not in (GEX_TYPE, CRISPR_TYPE):
                sys.exit(f'ERROR: library {lib_id}: library_type must be "{GEX_TYPE}" '
                         f'or "{CRISPR_TYPE}", got "{lib_type}"')
            if lib_id in libraries and libraries[lib_id][0] != lib_type:
                sys.exit(f'ERROR: library {lib_id} is listed with two library types')
            libraries.setdefault(lib_id, (lib_type, []))[1].append(
                tuple(os.path.join(base, row[c].strip()) for c in ('fastq_r1', 'fastq_r2')))
    missing = [p for _, pairs in libraries.values() for pair in pairs for p in pair
               if not os.path.exists(p)]
    if missing:
        sys.exit('ERROR: FASTQ files not found:\n  ' + '\n  '.join(missing))
    return libraries
