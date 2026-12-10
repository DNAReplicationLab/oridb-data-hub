#!/usr/bin/env python3
"""Serve the Foss et al. 2024 ranked MCM binding sites for the OriDB hub.

    python3 convert.py --hub-root /path/to/oridb-data-hub [--raw-dir DIR]

Foss et al. 2024 (eLife 12:RP88087, PMID 38315095) mapped MCM2-7 in G1-arrested
S. cerevisiae by ChEC-seq and deposited, as a GEO series supplementary file, the
17,618 MCM binding sites they called, each a single base on sacCer3 with its
abundance and rank (GSE242131_17618_CMBSs_chr_coord_rank_082923_1.txt.gz). OriDB v3
uses this list as one of its licensing datasets (registry `foss2024_mcm`), so the hub
serves it as a call set: the evidence behind a tier can then be seen beside the
origin it supports.

The BED written here is byte-identical to oridb-v3's reference/calls/foss2024_mcm_sites.bed,
which reference/calls/derive/foss2024_mcm.py derives from the same deposit by the same
rule, so a call named on an origin page (Foss2024_MCM_00042) is the feature of that name
here:

  - each site is the single deposited base, as a 0-based half-open interval;
  - the name is Foss2024_MCM_<rank, five digits>;
  - the score is round(1000 x (n - rank + 1) / n), at least 1, so the hub can shade a
    site by its rank (rank 1 darkest);
  - thickStart and thickEnd are the same base; rank and abundance (one decimal) follow.

Every site is served, not only the ones OriDB counts: which ranks count towards a tier
is OriDB's decision (its registry's rank_max) and may change between releases, while
the deposit does not. The deposited file is checked against its sha256 before use.

Requires bedToBigBed (UCSC) on PATH.
"""
import argparse
import gzip
import hashlib
import json
import os
import subprocess
import sys
import time
import urllib.error
import urllib.request

GEO = 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE242nnn/GSE242131/suppl/'
DEPOSIT = 'GSE242131_17618_CMBSs_chr_coord_rank_082923_1.txt.gz'
DEPOSIT_SHA256 = '6416f51a80e17ad4f6d90a8bff9c567b90ddc2c5bcdf307742cded45bb4a62b0'
UA = 'oridb-data-hub/1.0 (+https://github.com/DNAReplicationLab/oridb-data-hub)'

SITES_AS = """table mcmChecSites
"Foss et al. 2024 MCM ChEC-seq binding sites, ranked by abundance (sacCer3)"
    (
    string  chrom;       "Reference sequence"
    uint    chromStart;  "Start, 0-based: the deposited site is one base"
    uint    chromEnd;    "End, exclusive"
    string  name;        "Foss2024_MCM_ and the rank, as OriDB names the call"
    uint    score;       "round(1000 x (n - rank + 1) / n): darker is higher ranked"
    char[1] strand;      "Not applicable"
    uint    thickStart;  "The site"
    uint    thickEnd;    "The site"
    uint    rank;        "Rank by MCM abundance, 1 is the most abundant"
    float   abundance;   "Deposited MCM abundance, one decimal"
    )
"""

# One sentence saying what was done to the deposited files, read by
# bin/make_descriptions.py and by oridb-v3's bin/build_datahub.php.
PROCESSING = ("the authors' deposited list of ranked MCM binding sites, unchanged in content: "
              "each single-base site written as BED with its rank and abundance, and a score "
              "from its rank for shading")


def fetch(raw_dir, attempts=4):
    path = os.path.join(raw_dir, DEPOSIT)
    if not os.path.exists(path):
        os.makedirs(raw_dir, exist_ok=True)
        request = urllib.request.Request(GEO + DEPOSIT, headers={'User-Agent': UA})
        for attempt in range(attempts):
            try:
                with urllib.request.urlopen(request, timeout=300) as r, open(path, 'wb') as out:
                    out.write(r.read())
                break
            except urllib.error.HTTPError as err:
                if err.code not in (403, 429, 500, 503) or attempt == attempts - 1:
                    raise
                time.sleep(5 * (attempt + 1))
    digest = hashlib.sha256(open(path, 'rb').read()).hexdigest()
    if digest != DEPOSIT_SHA256:
        sys.exit(f'{path}: sha256 {digest}, expected {DEPOSIT_SHA256}; refusing a changed deposit')
    return path


def read_sizes(path):
    sizes = {}
    for line in open(path):
        c, n = line.split()[:2]
        sizes[c] = int(n)
    return sizes


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--hub-root', required=True)
    ap.add_argument('--raw-dir', default='raw', help='where the GEO file is cached')
    a = ap.parse_args()

    sizes_path = os.path.join(a.hub_root, 'sacCer3.chrom.sizes')
    sizes = read_sizes(sizes_path)
    dest = os.path.join(a.hub_root, 'sacCer3', 'foss2024')
    os.makedirs(dest, exist_ok=True)

    with gzip.open(fetch(a.raw_dir), 'rt') as fh:
        rows = [ln.rstrip('\n').split('\t') for ln in fh]
    if rows[0] != ['chr', 'coord', 'abundance', 'rank']:
        sys.exit(f'unexpected header {rows[0]}')
    body = rows[1:]
    n = len(body)
    lines = ['#chrom\tstart\tend\tname\tscore\tstrand\tthickStart\tthickEnd\trank\tabundance\n']
    records = []
    for chrom, coord, abundance, rank in body:
        pos, r = int(coord), int(rank)
        if chrom not in sizes or not 1 <= pos <= sizes[chrom]:
            sys.exit(f'site {chrom}:{pos} is not on sacCer3')
        score = max(1, round(1000 * (n - r + 1) / n))
        fields = (chrom, pos - 1, pos, f'Foss2024_MCM_{r:05d}', score, '.', pos - 1, pos, r,
                  f'{float(abundance):.1f}')
        lines.append('\t'.join(str(x) for x in fields) + '\n')
        records.append(fields)
    bed = os.path.join(dest, 'mcmchec.sites.bed')
    with open(bed, 'w') as fh:
        fh.writelines(lines)

    asf = os.path.join(dest, 'mcmChecSites.as')
    with open(asf, 'w') as fh:
        fh.write(SITES_AS)
    sorted_bed = os.path.join(a.raw_dir, 'mcmchec.sites.sorted.bed')
    with open(sorted_bed, 'w') as fh:
        for rec in sorted(records, key=lambda x: (x[0], x[1], x[8])):
            fh.write('\t'.join(str(x) for x in rec) + '\n')
    bb = os.path.join(dest, 'mcmchec.sites.bb')
    subprocess.run(['bedToBigBed', f'-as={asf}', '-type=bed8+2', '-tab', '-extraIndex=name',
                    sorted_bed, sizes_path, bb], check=True)

    dataset = {
        'dataset_id': 'foss2024-saccer3',
        'title': 'MCM2-7 binding sites by ChEC-seq in G1 (Foss et al. 2024), as deposited on sacCer3',
        'organism': 'Saccharomyces cerevisiae',
        'assembly': 'sacCer3',
        'bin_size_bp': None,
        'measurement': 'MCM2-7 binding sites (licensing), ranked by abundance',
        'scale': 'single-base sites; score is rank-based, 1000 for rank 1 falling to 1 for the last',
        'processing': PROCESSING,
        'use_in_oridb': ('OriDB v3 registers this list as the licensing dataset foss2024_mcm: '
                         'a site within its support window counts towards an origin\'s tier '
                         'when its rank is within the registry\'s cut (rank_max, 500 in '
                         'release 3.0.0-trial.2.1). Every deposited site is served here; '
                         'the cut is OriDB\'s choice, not the authors\'.'),
        'source': {
            'doi': '10.7554/eLife.88087',
            'pubmed': '38315095',
            'citation': ('Foss EJ, Lichauco C, Gatbonton-Schwager T, Gonske SJ, Lofts B, Lao U, '
                         'Bedalov A. Identification of 1600 replication origins in '
                         'S. cerevisiae. eLife 12:RP88087 (2024)'),
            'archive_series': ['GSE242131'],
            'files_used': [DEPOSIT],
            'files_sha256': {DEPOSIT: DEPOSIT_SHA256},
        },
        'provenance': {
            'pipeline': 'pipelines/mcmchec-foss2024/convert.py',
            'pipeline_revision': None,
            'transformations': [
                'single-base 1-based sites written as 0-based half-open BED intervals',
                'name Foss2024_MCM_<rank>, score from rank, rank and abundance kept',
            ],
            'identity': ('mcmchec.sites.bed is byte-identical to oridb-v3 '
                         'reference/calls/foss2024_mcm_sites.bed'),
        },
        'calls': {
            'file': 'mcmchec.sites.bb',
            'n': n,
            'definition': 'MCM ChEC-seq binding sites called and ranked by the authors',
            'caveat': ('rank 1 (chrXII:458,950) lies in the rDNA repeat; a repeat inflates '
                       'abundance, so the top of the list is not all origins'),
        },
        'tracks': [{
            'file': 'mcmchec.sites.bb',
            'plain_bed': 'mcmchec.sites.bed',
            'autosql': 'mcmChecSites.as',
            'features': n,
            'bytes': os.path.getsize(bb),
        }],
    }
    with open(os.path.join(dest, 'dataset.json'), 'w') as fh:
        json.dump(dataset, fh, indent=2)
        fh.write('\n')
    print(f'{n} sites -> {bb}')


if __name__ == '__main__':
    main()
