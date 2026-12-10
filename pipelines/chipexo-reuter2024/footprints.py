#!/usr/bin/env python3
"""Serve the Reuter et al. 2024 footprint call sets beside their ChIP-exo signal.

    python3 footprints.py --hub-root /path/to/oridb-data-hub [--raw-dir DIR]

Reuter et al. 2024 (Nat Commun 15:7306) publish, as tables with the paper, the MCM2-7
double-hexamer footprints in G1, the ORC footprints in G2 and the ORC footprints they
annotate as non-origin sites. OriDB v3 transcribed those tables into one BED,
reference/calls/reuter2024_footprints.bed in DNAReplicationLab/oridb-v3, and registers
two of its classes (reuter2024_mcm, reuter2024_orc_nonorigin). This script fetches that
file at a pinned commit, checks its sha256, and serves each class as its own bigBed
with a plain BED beside it, so the calls behind a tier can be seen over the signal
they were read from.

Nothing is recomputed: rows are split by their `dataset` column and written as they
are. The table is indexed on the OriDB origin list, not genome-wide, so the absence of
a footprint is not evidence against a site; each track's description says so.

The call sets are recorded under `calls` in reuter2024/dataset.json; convert.py keeps
that key when it rewrites the record.

Requires bedToBigBed (UCSC) on PATH.
"""
import argparse
import hashlib
import json
import os
import subprocess
import sys
import urllib.request

COMMIT = 'a8494f72a343e93c40770b5a34ee2b10413de981'
SOURCE = ('https://raw.githubusercontent.com/DNAReplicationLab/oridb-v3/'
          f'{COMMIT}/reference/calls/reuter2024_footprints.bed')
SOURCE_SHA256 = '86185ce3ba0f00e4cdd2d187afb3c2ca7c6e62edfee9b66f4c5879651af30527'

# dataset column value -> (served file stem, what it is)
CLASSES = {
    'MCM2-7_DH_G1': ('chipexo.footprints.mcm_dh_g1',
                     'MCM2-7 double-hexamer footprints in G1'),
    'ORC_G2': ('chipexo.footprints.orc_g2',
               'ORC footprints in G2'),
    'ORC_non_origin': ('chipexo.footprints.orc_nonorigin',
                       'ORC footprints the authors annotate as non-origin sites'),
}

FOOTPRINT_AS = """table chipexoFootprint
"Reuter et al. 2024 ChIP-exo footprint, from the paper's tables as transcribed by OriDB"
    (
    string  chrom;           "Reference sequence"
    uint    chromStart;      "Start, 0-based"
    uint    chromEnd;        "End, exclusive"
    string  name;            "Call identifier, as OriDB names it"
    uint    score;           "Not used (0)"
    char[1] strand;          "Not applicable"
    string  dataset;         "Footprint class in the paper"
    string  protein;         "Protein footprinted"
    string  cellCyclePhase;  "Arrest in which it was mapped"
    )
"""


def read_sizes(path):
    return {c: int(n) for c, n in (line.split()[:2] for line in open(path))}


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--hub-root', required=True)
    ap.add_argument('--raw-dir', default='raw')
    a = ap.parse_args()

    os.makedirs(a.raw_dir, exist_ok=True)
    src = os.path.join(a.raw_dir, 'reuter2024_footprints.bed')
    if not os.path.exists(src):
        urllib.request.urlretrieve(SOURCE, src)
    digest = hashlib.sha256(open(src, 'rb').read()).hexdigest()
    if digest != SOURCE_SHA256:
        sys.exit(f'{src}: sha256 {digest}, expected {SOURCE_SHA256}')

    sizes_path = os.path.join(a.hub_root, 'sacCer3.chrom.sizes')
    sizes = read_sizes(sizes_path)
    dest = os.path.join(a.hub_root, 'sacCer3', 'reuter2024')
    lines = open(src).read().splitlines()
    header, body = lines[0], [ln.split('\t') for ln in lines[1:] if ln]
    if header.split('\t')[:9] != ['#chrom', 'start', 'end', 'name', 'score', 'strand',
                                  'dataset', 'protein', 'cell_cycle_phase']:
        sys.exit(f'unexpected header {header!r}')
    unknown = {r[6] for r in body} - set(CLASSES)
    if unknown:
        sys.exit(f'unknown footprint classes {sorted(unknown)}')

    asf = os.path.join(dest, 'chipexoFootprint.as')
    with open(asf, 'w') as fh:
        fh.write(FOOTPRINT_AS)
    files = []
    for cls, (stem, what) in CLASSES.items():
        rows = [r for r in body if r[6] == cls]
        for r in rows:
            if r[0] not in sizes or int(r[2]) > sizes[r[0]]:
                sys.exit(f'{r[3]} is not on sacCer3')
        bed = os.path.join(dest, stem + '.bed')
        with open(bed, 'w') as fh:
            fh.write(header + '\n')
            fh.writelines('\t'.join(r) + '\n' for r in rows)
        srt = os.path.join(a.raw_dir, stem + '.sorted.bed')
        with open(srt, 'w') as fh:
            fh.writelines('\t'.join(r) + '\n'
                          for r in sorted(rows, key=lambda r: (r[0], int(r[1]), r[3])))
        bb = os.path.join(dest, stem + '.bb')
        subprocess.run(['bedToBigBed', f'-as={asf}', '-type=bed6+3', '-tab',
                        '-extraIndex=name', srt, sizes_path, bb], check=True)
        files.append({'file': stem + '.bb', 'plain_bed': stem + '.bed', 'class': cls,
                      'what': what, 'features': len(rows), 'bytes': os.path.getsize(bb)})
        print(f'{cls}: {len(rows)} -> {bb}')

    record_path = os.path.join(dest, 'dataset.json')
    record = json.load(open(record_path))
    record['calls'] = {
        'file': files[0]['file'],
        'definition': ("footprints published with the paper: MCM2-7 double hexamers in G1, "
                       "ORC in G2, and ORC at sites the authors annotate as non-origins"),
        'caveat': ("indexed on the OriDB origin list rather than called genome-wide, so the "
                   "absence of a footprint is not evidence against a site; transcribed from "
                   "the paper's tables, with no conversion code committed"),
        'source': SOURCE,
        'source_sha256': SOURCE_SHA256,
        'pipeline': 'pipelines/chipexo-reuter2024/footprints.py',
        'files': files,
    }
    with open(record_path, 'w') as fh:
        json.dump(record, fh, indent=2)
        fh.write('\n')


if __name__ == '__main__':
    main()
