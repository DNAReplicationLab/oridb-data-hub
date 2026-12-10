#!/usr/bin/env python3
"""Build the PomBase gene annotation tracks for the OriDB hub (S. pombe, ASM294v2).

    python3 convert.py --hub-root /path/to/oridb-data-hub [--raw-dir DIR]

The S. pombe counterpart of pipelines/genes-sgd. Two tracks on GCF_000002945.1, UCSC's
GenArk copy of ASM294v2, from PomBase's GFF3 of a dated monthly release (pinned below,
with its sha256, so a re-run builds the same tracks):

  - pombase.protein_coding.bb - every protein-coding gene, as a gene model (BED12: the
    exons of its transcripts, CDS thick, UTR thin, introns drawn), coloured in the
    palette the SGD track uses: green where PomBase records a biological role
    (published or inferred), blue for the uncharacterised classes (conserved unknown,
    Schizosaccharomyces-specific, meiotic driver, transposon) and grey for dubious.
  - pombase.rna_genes.bb - the structural RNA genes: tRNA, rRNA, snoRNA, snRNA and
    sncRNA, coloured by class as in the SGD RNA track. The ~7,000 lncRNA genes are left
    out: in a 5 kb window around an origin they would outnumber every other feature,
    and UCSC's own annotation of the assembly carries them for a reader who wants them.
    Pseudogenes are left out too: they are not RNA genes.

Why this is here. UCSC's GenArk assembly already carries gene annotation, so, as with
SGD on sacCer3, these tracks are not in the hub overview, where they would be drawn on
top of UCSC's own. The embedded JBrowse panel on oridb.org has no annotation of its own;
`panelDefault` makes it draw these by default, so a pombe origin is shown with its
neighbouring genes.

Sequences: PomBase names the chromosomes I, II and III, as the hub does, and the
mitochondrion `mitochondrial`, renamed MT. Features on PomBase's two extra contigs
(mating_type_region, chr_II_telomeric_gap) are not part of ASM294v2's chromosomes and
are dropped; their numbers are recorded. Every feature is checked to lie inside its
sequence in GCF_000002945.1.chrom.sizes.

Requires bedToBigBed (UCSC) on PATH.
"""
import argparse
import hashlib
import json
import os
import subprocess
import sys
import urllib.parse
import urllib.request

RELEASE = 'pombase-2026-12-01'
GFF_URL = ('https://www.pombase.org/data/releases/pombase-2026-12-01/gff/'
           'Schizosaccharomyces_pombe_all_chromosomes.gff3')
GFF_SHA256 = 'fbdef9a342102dd00e3c57f45f98ae78fe7f1e113a381bf65a42943985611ef0'
GENOME = 'GCF_000002945.1'
DATASET = 'pombase'
RENAME = {'mitochondrial': 'MT'}
DROPPED_CONTIGS = {'mating_type_region', 'chr_II_telomeric_gap'}

STATUS_CLASS = {
    'biological role published': 'characterised',
    'biological role inferred': 'characterised',
    'conserved unknown': 'uncharacterised',
    'Schizosaccharomyces specific protein, uncharacterized': 'uncharacterised',
    'Schizosaccharomyces pombe specific protein, uncharacterized': 'uncharacterised',
    'meiotic driver': 'uncharacterised',
    'transposon': 'uncharacterised',
    'dubious': 'dubious',
}
# The SGD track's palette: one colour means one thing across the hub.
CLASS_COLOUR = {'characterised': '26,127,75', 'uncharacterised': '47,125,155',
                'dubious': '138,143,152'}
RNA_CLASSES = {
    'tRNA_gene': ('tRNA', '117,112,179'),
    'snoRNA_gene': ('snoRNA', '217,95,2'),
    'sncRNA_gene': ('sncRNA', '27,158,119'),
    'rRNA_gene': ('rRNA', '231,41,138'),
    'snRNA_gene': ('snRNA', '230,171,2'),
}

GENE_AS = """table pombaseGene
"Protein-coding genes from the PomBase GFF3"
    (
    string  chrom;              "Reference sequence"
    uint    chromStart;         "Start of the gene model"
    uint    chromEnd;           "End of the gene model"
    string  name;               "Systematic ID, e.g. SPAC1002.01"
    uint    score;              "Unused, always 0"
    char[1] strand;             "+ or -"
    uint    thickStart;         "Start of coding region"
    uint    thickEnd;           "End of coding region"
    uint    reserved;           "Colour, by characterisation status"
    int     blockCount;         "Number of exons"
    int[blockCount] blockSizes; "Exon sizes"
    int[blockCount] chromStarts; "Exon starts relative to chromStart"
    string  geneName;           "Gene name, e.g. cdc18, or empty"
    string  status;             "PomBase characterisation status"
    string  uniprot;            "UniProt accession, or empty"
    )
"""

RNA_AS = """table pombaseRnaGene
"Structural RNA genes from the PomBase GFF3"
    (
    string  chrom;              "Reference sequence"
    uint    chromStart;         "Start"
    uint    chromEnd;           "End"
    string  name;               "Systematic ID, e.g. SPATRNAALA.01"
    uint    score;              "Unused, always 0"
    char[1] strand;             "+ or -"
    uint    thickStart;         "Equal to chromStart: an RNA gene is not translated"
    uint    thickEnd;           "Equal to chromStart"
    uint    reserved;           "Colour, by RNA class"
    int     blockCount;         "Number of exons"
    int[blockCount] blockSizes; "Exon sizes"
    int[blockCount] chromStarts; "Exon starts relative to chromStart"
    string  geneName;           "Gene name, or empty"
    string  rnaClass;           "tRNA, rRNA, snoRNA, snRNA or sncRNA"
    )
"""

# One sentence saying what was done to the deposited files, read by
# bin/make_descriptions.py and by oridb-v3's bin/build_datahub.php.
PROCESSING = ('PomBase\'s GFF3 of release pombase-2026-12-01 converted to gene models in '
              'bigBed on ASM294v2, with the mitochondrion renamed MT; lncRNA genes, '
              'pseudogenes and the two extra contigs left out')

UA = 'oridb-data-hub/1.0 (+https://github.com/DNAReplicationLab/oridb-data-hub)'


def fetch(raw_dir):
    path = os.path.join(raw_dir, RELEASE + '.gff3')
    if not os.path.exists(path):
        os.makedirs(raw_dir, exist_ok=True)
        req = urllib.request.Request(GFF_URL, headers={'User-Agent': UA})
        with urllib.request.urlopen(req, timeout=300) as r, open(path, 'wb') as out:
            out.write(r.read())
    digest = hashlib.sha256(open(path, 'rb').read()).hexdigest()
    if digest != GFF_SHA256:
        sys.exit(f'{path}: sha256 {digest}, expected {GFF_SHA256}')
    return path


def attrs(field):
    out = {}
    for part in field.split(';'):
        if '=' in part:
            k, v = part.split('=', 1)
            out[k] = urllib.parse.unquote(v)
    return out


def merge(blocks):
    """Union of 0-based half-open intervals, adjacent pieces joined."""
    out = []
    for s, e in sorted(blocks):
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def bed12(chrom, strand, blocks, thick, rgb, name):
    blocks = merge(blocks)
    start, end = blocks[0][0], blocks[-1][1]
    ts, te = thick if thick else (start, start)
    return [chrom, start, end, name, 0, strand, ts, te, rgb, len(blocks),
            ','.join(str(e - s) for s, e in blocks) + ',',
            ','.join(str(s - start) for s, _ in blocks) + ',']


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--hub-root', required=True)
    ap.add_argument('--raw-dir', default='raw')
    a = ap.parse_args()

    sizes_path = os.path.join(a.hub_root, f'{GENOME}.chrom.sizes')
    sizes = {c: int(n) for c, n in (ln.split()[:2] for ln in open(sizes_path))}
    dest = os.path.join(a.hub_root, GENOME, DATASET)
    os.makedirs(dest, exist_ok=True)

    genes, transcripts, parts = {}, {}, {}
    dropped = {c: 0 for c in sorted(DROPPED_CONTIGS)}
    for line in open(fetch(a.raw_dir)):
        if line.startswith('#') or not line.strip():
            continue
        f = line.rstrip('\n').split('\t')
        seq, kind, start, end, strand, at = f[0], f[2], int(f[3]) - 1, int(f[4]), f[6], attrs(f[8])
        if seq in DROPPED_CONTIGS:
            if kind == 'gene':
                dropped[seq] += 1
            continue
        seq = RENAME.get(seq, seq)
        if seq not in sizes:
            sys.exit(f'sequence {seq!r} is not in {sizes_path}')
        if end > sizes[seq]:
            sys.exit(f'{at.get("ID")} ends at {end}, past the end of {seq} ({sizes[seq]})')
        if kind == 'gene':
            genes[at['ID']] = dict(seq=seq, start=start, end=end, strand=strand, **at)
        elif 'Parent' in at and at['Parent'] in genes and kind in (
                'mRNA', 'tRNA', 'rRNA', 'snoRNA', 'snRNA', 'sncRNA'):
            transcripts[at['ID']] = at['Parent']
        elif 'Parent' in at and kind in ('CDS', 'five_prime_UTR', 'three_prime_UTR', 'exon'):
            parts.setdefault(at['Parent'], []).append((kind, start, end))

    by_gene = {}
    for tid, gid in transcripts.items():
        by_gene.setdefault(gid, []).extend(parts.get(tid, []))

    coding, rna = [], []
    counts = {'protein_coding': {}, 'rna_genes': {}}
    for gid, g in genes.items():
        so = g.get('so_term_name', '')
        pieces = by_gene.get(gid, [])
        if so == 'protein_coding_gene':
            cds = [(s, e) for k, s, e in pieces if k == 'CDS']
            exons = [(s, e) for k, s, e in pieces if k != 'exon'] or [(g['start'], g['end'])]
            cls = STATUS_CLASS.get(g.get('characterisation_status', ''), 'uncharacterised')
            thick = (min(s for s, _ in cds), max(e for _, e in cds)) if cds else None
            row = bed12(g['seq'], g['strand'], exons, thick, CLASS_COLOUR[cls], gid)
            row += [g.get('Name', ''), g.get('characterisation_status', ''), g.get('uniprot', '')]
            coding.append(row)
            counts['protein_coding'][cls] = counts['protein_coding'].get(cls, 0) + 1
        elif so in RNA_CLASSES:
            label, rgb = RNA_CLASSES[so]
            exons = [(s, e) for k, s, e in pieces if k == 'exon'] or [(g['start'], g['end'])]
            row = bed12(g['seq'], g['strand'], exons, None, rgb, gid)
            row += [g.get('Name', ''), label]
            rna.append(row)
            counts['rna_genes'][label] = counts['rna_genes'].get(label, 0) + 1

    files = {}
    for stem, rows, autosql, fields in (('pombase.protein_coding', coding, GENE_AS, 3),
                                        ('pombase.rna_genes', rna, RNA_AS, 2)):
        rows.sort(key=lambda r: (r[0], r[1], r[3]))
        asf = os.path.join(dest, stem + '.as')
        with open(asf, 'w') as fh:
            fh.write(autosql)
        bed = os.path.join(dest, stem + '.bed')
        with open(bed, 'w') as fh:
            fh.writelines('\t'.join(str(x) for x in r) + '\n' for r in rows)
        bb = os.path.join(dest, stem + '.bb')
        subprocess.run(['bedToBigBed', f'-as={asf}', f'-type=bed12+{fields}', '-tab',
                        '-extraIndex=name', bed, sizes_path, bb], check=True)
        files[stem] = {'features': len(rows), 'bytes': os.path.getsize(bb)}
        print(f'{stem}: {len(rows)} features -> {bb}')

    dataset = {
        'dataset_id': 'pombase-asm294v2',
        'title': f'Gene annotation from PomBase ({RELEASE})',
        'organism': 'Schizosaccharomyces pombe',
        'assembly': 'ASM294v2',
        'bin_size_bp': None,
        'measurement': 'reference gene annotation, not a measurement',
        'scale': 'features, not a signal',
        'processing': PROCESSING,
        'source': {
            'archive_series': [],
            'url': GFF_URL,
            'release': RELEASE,
            'sha256': GFF_SHA256,
            'citation': ('PomBase, https://www.pombase.org/; Rutherford KM, Lera-Ramirez M, '
                         'Wood V. PomBase: a Global Core Biodata Resource - growth, '
                         'collaboration, and sustainability. Genetics 227:iyae007 (2024)'),
            'pubmed': '38376816',
            'doi': '10.1093/genetics/iyae007',
        },
        'provenance': {
            'pipeline': 'pipelines/genes-pombase/convert.py',
            'pipeline_revision': None,
            'validation': ('every feature lies inside its sequence in '
                           f'{GENOME}.chrom.sizes; the run aborts otherwise'),
            'dropped_genes_on_extra_contigs': dropped,
            'caveat': ('UCSC serves its own gene annotation on this GenArk assembly; these '
                       'tracks exist for the embedded JBrowse panel and are not in the hub '
                       'overview for that reason'),
        },
        'counts': counts,
        'tracks': files,
    }
    with open(os.path.join(dest, 'dataset.json'), 'w') as fh:
        json.dump(dataset, fh, indent=2)
        fh.write('\n')


if __name__ == '__main__':
    main()
