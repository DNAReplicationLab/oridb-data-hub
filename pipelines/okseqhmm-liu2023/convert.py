#!/usr/bin/env python3
"""Add the published OKseqHMM yeast results (Liu et al. 2023) to the OriDB hub, for display.

    python3 convert.py --hub-root /path/to/oridb-data-hub [--raw-dir DIR]

What these files are. OKseqHMM (Liu Y, Wu X, d'Aubenton-Carafa Y, Thermes C, Chen CL.
Nucleic Acids Res 51:e22, 2023; doi 10.1093/nar/gkac1239; PMID 36629249) segments a
replication fork directionality (RFD) profile with a four-state hidden Markov model: Up
(initiation zone, IZ), Down (termination zone, TZ) and two Flat states. Its repository,
CL-CHEN-Lab/OK-Seq, publishes the yeast results in published_results/yeast_S_cerevisiae/.
They are computed from the Ok-seq of Hennion et al. 2020 (Genome Biol 21:125; doi
10.1186/s13059-020-02013-3; ENA PRJEB36782): strain MCM869, EdU-labelled Okazaki
fragments from asynchronous cultures. That is a different strain and protocol from
McGuffee 2013, the hub's other Ok-seq dataset.

Display only. These tracks are in the hub so that a reader can look at them. OriDB v3
does not use them: no registry entry, no tier, no per-origin value. An IZ is a segment of
the RFD profile, not an origin position: its edges are where the HMM changed state, and
its centre is not an estimate of where initiation happens (see the OriDB evaluation of
9 December 2026, which found the IZs to be a segmentation rather than a localisation).

Nothing here re-derives anything from reads. The pipeline's job is to fetch the files at
a pinned commit, verify them, put them on the hub's terms, and record provenance:

  - RFD bigWig (50 bp bins, -1 to 1) and the 10 kb OEM bigWig are copied byte-for-byte.
    All 17 sequence names and lengths already match sacCer3.chrom.sizes; the script
    refuses to run if that ever stops being true. The RFD sign is the hub's own: OKseqHMM
    computes RFD = (C - W)/(C + W), the same as McGuffee's fork directionality, so +1 is
    every fork moving rightward. No flip is applied.
  - Only the 10 kb OEM of the seven published scales is served. 10 kb is the window the
    hub's McGuffee OEM uses, so the two can be compared on one scale; the finer scales are
    dominated by bin noise and the coarser ones blur neighbouring origins.
  - IZ, TZ and the two flat-zone files are published as 1-based, fully closed intervals
    (every start is 1 modulo 50, every end 0 modulo 50). They are converted to BED by
    subtracting 1 from the start only. Intervals that run past the chromosome end are
    clipped to it, and the number of base pairs removed is kept in the record. Each is
    rendered as bigBed with an autoSql that says what the interval is.
  - The flat-zone files carry 16 columns where the OKseqHMM code writes 15, so their
    extra columns cannot be read with confidence; only chrom, start and end are used.

Licence. The repository is GPL-3.0 (its LICENSE file and README), and the Zenodo record
of the release (doi 10.5281/zenodo.7428883) gives its licence as "other-open" and points
back to the repository. GPL-3.0 allows redistribution, modified or not, provided the
licence and attribution are kept and modifications are stated; this hub is itself GPL-3,
and dataset.json records the licence, the attribution and every modification.

Requires pyBigWig (to check the bigWigs) and bedToBigBed (UCSC) on PATH. Writes
<hub-root>/sacCer3/liu2023/ and refuses to run unless sacCer3.chrom.sizes is there.
"""
import argparse
import datetime
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
import urllib.error
import urllib.request

REPO = 'CL-CHEN-Lab/OK-Seq'
COMMIT = '21731ce50734f6749ce95ea50a58ffbc73089e3e'
FOLDER = 'published_results/yeast_S_cerevisiae'
RAW = f'https://raw.githubusercontent.com/{REPO}/{COMMIT}/{FOLDER}/'
UA = 'oridb-data-hub/1.0 (+https://github.com/DNAReplicationLab/oridb-data-hub)'
GENOME = 'sacCer3'
DATASET = 'liu2023'

# sha256 of every file in the published folder at COMMIT, whether served or not, so a
# changed upstream file is refused rather than served under the old description.
SOURCES = {
    'yeast_50bp_HMM_IZ.bed': 'ef62e24374485784009ca78d4a14d6f2cffacac23fd52239cb3738d568f40b23',
    'yeast_50bp_HMM_TZ.bed': '6c04be2e1b3ee99d77a5a7d2f40a1ac924d33c5cacefe51388b7b6f540830084',
    'yeast_50bp_HMM_highFlatZone.bed': '295aef4ba586a9d98b0883dd93bd2ff7c907bede960c30ae2fd53172747f97e6',
    'yeast_50bp_HMM_LowFlatZone.bed': 'a08f40275d4225cb23e653e58dda91094e9b4ab037ce6c8113e4f820e9ac42af',
    'yeast_50bp_hmm_RFD_cutoff1_bs0.05kb_srt.bw': '3ce754f470bdb82dc885cf732c7d40d8a7dac6b7c7edabc3f3cb18abe29b49cb',
    'yeast_50bp_OEM_0.05kb.bw': 'd33b27deed13aa7c035f687d4ca3262d7d037219bcf92d13044162c3e591f6a6',
    'yeast_50bp_OEM_1kb.bw': '5f3777258fe413da63df59027779e375fe426cd37aec4a00a2d1751918c4cf33',
    'yeast_50bp_OEM_5kb.bw': '0d88e7e0d0644caeaf4d4a0dbf182f7353e1f6928bda46baf345e377aef2ea0d',
    'yeast_50bp_OEM_10kb.bw': '2ea5742dab05d87fdbbd29233716735acbab6d6889392448e324a812b8f85797',
    'yeast_50bp_OEM_15kb.bw': 'b59b3a582727f2339f69909061e0c34a5478a1a944e61cc124b723d44d8af550',
    'yeast_50bp_OEM_20kb.bw': '96b30d406edb3f6950a8ea3bedc85ba6a202bb3c2bf232970adfd02a12e49e71',
    'yeast_50bp_OEM_25kb.bw': '3cd55fd958a508bd734fcc15664e43a8b7dfcf70539ecfe9dbbd4981701fdf12',
}

# Served bigWigs: copied as published.
BIGWIGS = {
    'okseqhmm.rfd.bw': 'yeast_50bp_hmm_RFD_cutoff1_bs0.05kb_srt.bw',
    'okseqhmm.oem_10kb.bw': 'yeast_50bp_OEM_10kb.bw',
}

# Served segment sets: (output stem, [(source file, HMM state label)], name prefix).
SEGMENTS = [
    ('okseqhmm.iz', [('yeast_50bp_HMM_IZ.bed', 'Up')], 'OKseqHMM_IZ'),
    ('okseqhmm.tz', [('yeast_50bp_HMM_TZ.bed', 'Down')], 'OKseqHMM_TZ'),
    ('okseqhmm.flat', [('yeast_50bp_HMM_highFlatZone.bed', 'Flat_high'),
                       ('yeast_50bp_HMM_LowFlatZone.bed', 'Flat_low')], 'OKseqHMM_flat'),
]

NOT_SERVED = {
    'yeast_50bp_OEM_0.05kb.bw': 'per-bin OEM, dominated by bin-to-bin noise',
    'yeast_50bp_OEM_1kb.bw': 'finer than the transition at a yeast origin; noisy',
    'yeast_50bp_OEM_5kb.bw': 'one scale is enough for display; 10 kb matches the hub\'s McGuffee OEM',
    'yeast_50bp_OEM_15kb.bw': 'coarser scales blur neighbouring origins',
    'yeast_50bp_OEM_20kb.bw': 'coarser scales blur neighbouring origins',
    'yeast_50bp_OEM_25kb.bw': 'coarser scales blur neighbouring origins',
}

SEGMENT_AS = """table okseqhmmSegment
"OKseqHMM segment of the Hennion 2020 RFD profile (Liu et al. 2023); a segment, not an origin position"
    (
    string  chrom;          "Reference sequence"
    uint    chromStart;     "Segment start, 0-based (published 1-based start minus 1)"
    uint    chromEnd;       "Segment end, exclusive (published 1-based inclusive end, clipped to the chromosome)"
    string  name;           "Identifier given here, numbered in published file order; not an OriDB accession"
    uint    score;          "Not used: the published files carry no score"
    char[1] strand;         "Not applicable"
    string  hmm_state;      "HMM state: Up = initiation zone, Down = termination zone, Flat_high or Flat_low = constant RFD"
    uint    published_start; "Start as published, 1-based"
    uint    published_end;  "End as published, 1-based inclusive"
    uint    clipped_bp;     "Base pairs removed because the published interval ran past the chromosome end"
    )
"""


# One sentence saying what was done to the deposited files, read by
# bin/make_descriptions.py and by oridb-v3's bin/build_datahub.php.
PROCESSING = ("the Chen lab's published OKseqHMM results at a pinned commit: bigWigs copied "
              'byte for byte; HMM segments converted from 1-based closed intervals to BED and'
              ' clipped at chromosome ends')


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def fetch(name, raw_dir):
    """Download one file at the pinned commit, and refuse it unless its sha256 matches."""
    dest = os.path.join(raw_dir, name)
    if not (os.path.exists(dest) and os.path.getsize(dest) > 0):
        for attempt in range(5):
            try:
                req = urllib.request.Request(RAW + name, headers={'User-Agent': UA})
                with urllib.request.urlopen(req, timeout=180) as r, open(dest + '.part', 'wb') as f:
                    shutil.copyfileobj(r, f)
                os.replace(dest + '.part', dest)
                break
            except (urllib.error.HTTPError, urllib.error.URLError, TimeoutError) as e:
                code = getattr(e, 'code', None)
                if code is not None and code not in (403, 429, 500, 502, 503):
                    raise
                time.sleep(5 * 2 ** attempt)
        else:
            sys.exit(f'{name}: still failing after 5 attempts')
    got = sha256(dest)
    if got != SOURCES[name]:
        sys.exit(f'{name}: sha256 {got} is not the pinned {SOURCES[name]}; '
                 f'refusing to serve a file that is not the one described')
    return dest


def read_sizes(path):
    order, sizes = [], {}
    for line in open(path):
        if line.strip():
            c, n = line.split()[:2]
            order.append(c)
            sizes[c] = int(n)
    return order, sizes


def check_bigwig(path, sizes):
    import pyBigWig
    bw = pyBigWig.open(path)
    chroms = bw.chroms()
    bw.close()
    if chroms != sizes:
        sys.exit(f'{os.path.basename(path)} is not on {GENOME}: sequence names or lengths differ')


def read_segments(path, state, sizes):
    """Published 1-based closed intervals -> BED rows, clipped to the chromosome."""
    rows = []
    for line in open(path):
        f = line.rstrip('\r\n').split('\t')
        if len(f) < 3 or not f[1].isdigit():
            continue
        chrom, s1, e1 = f[0], int(f[1]), int(f[2])
        if chrom not in sizes:
            sys.exit(f'{os.path.basename(path)}: sequence {chrom!r} is not in {GENOME}')
        start, end = s1 - 1, e1
        clipped = max(0, end - sizes[chrom])
        end = min(end, sizes[chrom])
        if start >= end:
            sys.exit(f'{os.path.basename(path)}: {chrom}:{s1}-{e1} is empty after clipping')
        rows.append({'chrom': chrom, 'start': start, 'end': end, 'state': state,
                     'pub_start': s1, 'pub_end': e1, 'clipped': clipped})
    return rows


def write_bigbed(rows, prefix, stem, as_path, sizes_path, out_dir, work):
    width = len(str(len(rows)))
    lines = []
    for i, r in enumerate(rows, 1):
        lines.append((r['chrom'], r['start'], r['end'],
                      f"{prefix}_{i:0{width}d}\t0\t.\t{r['state']}\t"
                      f"{r['pub_start']}\t{r['pub_end']}\t{r['clipped']}"))
    # bedToBigBed needs rows grouped by sequence and ascending by start; it does not sort.
    lines.sort(key=lambda t: (t[0], t[1], t[2]))
    bed = os.path.join(out_dir, stem + '.bed')
    with open(bed, 'w') as fh:
        for chrom, start, end, rest in lines:
            fh.write(f'{chrom}\t{start}\t{end}\t{rest}\n')
    bb = os.path.join(out_dir, stem + '.bb')
    r = subprocess.run(['bedToBigBed', '-type=bed6+4', '-tab', f'-as={as_path}',
                        bed, sizes_path, bb], capture_output=True, text=True)
    if r.returncode != 0:
        sys.exit(f'bedToBigBed failed for {stem}: {r.stderr.strip()}')
    return bed, bb


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--hub-root', required=True, help='repository root holding hub.txt')
    ap.add_argument('--raw-dir', default=None,
                    help='cache for the downloaded files (default <hub-root>/../raw/liu2023)')
    args = ap.parse_args()

    sizes_path = os.path.join(args.hub_root, f'{GENOME}.chrom.sizes')
    if not os.path.exists(sizes_path):
        sys.exit(f'{sizes_path} not found: add the {GENOME} assembly to the hub first')
    order, sizes = read_sizes(sizes_path)

    raw_dir = args.raw_dir or os.path.join(args.hub_root, os.pardir, 'raw', DATASET)
    os.makedirs(raw_dir, exist_ok=True)
    out_dir = os.path.join(args.hub_root, GENOME, DATASET)
    os.makedirs(out_dir, exist_ok=True)

    paths = {name: fetch(name, raw_dir) for name in SOURCES}
    for name in SOURCES:
        if name.endswith('.bw'):
            check_bigwig(paths[name], sizes)

    tracks = {}
    for out, src in BIGWIGS.items():
        shutil.copyfile(paths[src], os.path.join(out_dir, out))
        tracks[out] = {'source': src, 'transformation': 'none; copied as published',
                       'bytes': os.path.getsize(os.path.join(out_dir, out))}

    as_path = os.path.join(out_dir, 'okseqhmmSegment.as')
    with open(as_path, 'w') as fh:
        fh.write(SEGMENT_AS)

    with tempfile.TemporaryDirectory() as work:
        for stem, files, prefix in SEGMENTS:
            rows = []
            per_source = {}
            for src, state in files:
                got = read_segments(paths[src], state, sizes)
                per_source[src] = {'intervals': len(got),
                                   'clipped_to_chromosome_end': sum(1 for r in got if r['clipped']),
                                   'max_bp_clipped': max([r['clipped'] for r in got] or [0])}
                rows += got
            bed, bb = write_bigbed(rows, prefix, stem, as_path, sizes_path, out_dir, work)
            widths = sorted(r['end'] - r['start'] for r in rows)
            tracks[os.path.basename(bb)] = {
                'sources': per_source,
                'plain_bed': os.path.basename(bed),
                'autosql': os.path.basename(as_path),
                'intervals': len(rows),
                'width_bp_median': widths[len(widths) // 2],
                'transformation': ('published 1-based closed intervals converted to BED '
                                   '(start - 1, end unchanged), clipped to the chromosome end; '
                                   'only chrom, start and end of the published file are used'),
                'bytes': os.path.getsize(bb),
            }
            print(f'{stem}: {len(rows)} segments -> {os.path.basename(bb)}')

    dataset = {
        'dataset_id': f'{DATASET}-saccer3',
        'title': ('OKseqHMM segmentation and RFD of the Hennion 2020 yeast Ok-seq '
                  '(Liu et al. 2023), as published on sacCer3; display only'),
        'organism': 'Saccharomyces cerevisiae',
        'assembly': GENOME,
        'bin_size_bp': 50,
        'measurement': ('replication fork directionality (RFD) and its HMM segmentation into '
                        'initiation, termination and flat zones; origin efficiency metric (OEM)'),
        'scale': ('RFD -1 (all forks leftward) to +1 (all forks rightward), RFD = (C - W)/(C + W) '
                  'as in the hub\'s McGuffee 2013 fork directionality, so no flip was applied; '
                  'OEM over 10 kb, -1 to 1'),
        'processing': PROCESSING,
        'use_in_oridb': ('display only. OriDB v3 does not use these files: they are not in its '
                         'study registry, do not enter its tier rule and give no per-origin '
                         'values. An initiation zone is a segment of the RFD profile, not an '
                         'origin position.'),
        'licence': {
            'repository': 'GPL-3.0 (LICENSE and README of CL-CHEN-Lab/OK-Seq at the pinned commit)',
            'zenodo': 'doi 10.5281/zenodo.7428883 (release v2, 2022-12-12), licence recorded as '
                      '"other-open"; the record is the GitHub release of the same repository',
            'terms_applied': ('redistributed under GPL-3.0 with attribution; the modifications '
                              'are listed under provenance.transformations'),
        },
        'attribution': ('OKseqHMM results by the Chen team, Institut Curie (Liu Y, Wu X, '
                        'd\'Aubenton-Carafa Y, Thermes C, Chen CL. OKseqHMM: a genome-wide '
                        'replication fork directionality analysis toolkit. Nucleic Acids Res '
                        '51:e22, 2023), from the Ok-seq data of Hennion M, Arbona JM, Lacroix L, '
                        'Cruaud C, Theulot B, Le Tallec B, Proux F, Wu X, Novikova E, Engelen S, '
                        'Lemainque A, Audit B, Hyrien O. FORK-seq: replication landscape of the '
                        'Saccharomyces cerevisiae genome by nanopore sequencing. Genome Biol '
                        '21:125, 2020'),
        'source': {
            'method_doi': '10.1093/nar/gkac1239',
            'method_pubmed': '36629249',
            'data_doi': '10.1186/s13059-020-02013-3',
            'data_pubmed': '32456659',
            'data_archive': 'ENA PRJEB36782',
            'strain': 'MCM869 (W303-derived, thymidine-dependent)',
            'protocol': 'EdU-labelled Okazaki fragments, asynchronous YPD culture, paired-end',
            'repository': f'https://github.com/{REPO}',
            'commit': COMMIT,
            'folder': FOLDER,
            'zenodo_doi': '10.5281/zenodo.7428883',
            'files_sha256': SOURCES,
            'files_not_served': NOT_SERVED,
        },
        'provenance': {
            'pipeline': 'pipelines/okseqhmm-liu2023/convert.py',
            'generated': datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'),
            'validation': (f'every published bigWig carries exactly the {len(order)} sequences of '
                           f'{GENOME}.chrom.sizes at identical lengths; every BED sequence is in '
                           f'{GENOME}'),
            'transformations': [
                'IZ, TZ and flat-zone intervals: 1-based closed -> BED half-open (start - 1)',
                'intervals running past a chromosome end clipped to it; bp removed kept per record',
                'flat-zone files: columns beyond chrom, start and end not used (16 published where '
                'the OKseqHMM code writes 15, so their meaning is uncertain)',
                'high and low flat zones served together in one track, told apart by hmm_state',
                'bigWigs: none; RFD and 10 kb OEM copied byte-for-byte',
            ],
            'caveats': [
                'different strain and protocol from McGuffee 2013 (MCM869, EdU, asynchronous)',
                'HMM transition and emission probabilities were trained on human data; the yeast '
                'smoothing window is not documented in the repository',
                'IZ and TZ boundaries at a chromosome end are set by the chromosome, not the data',
            ],
        },
        'tracks': tracks,
    }
    with open(os.path.join(out_dir, 'dataset.json'), 'w') as f:
        json.dump(dataset, f, indent=2)
        f.write('\n')
    print(f'wrote {out_dir}')


if __name__ == '__main__':
    main()
