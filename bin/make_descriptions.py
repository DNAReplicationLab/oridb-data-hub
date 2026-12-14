#!/usr/bin/env python3
"""Write the hub's description pages from the hub's own configuration.

    python3 bin/make_descriptions.py --hub-root .            # write
    python3 bin/make_descriptions.py --hub-root . --check    # fail if any page is stale

Two kinds of page, both generated, so that neither can drift from what the hub serves:

  - description.html, the page UCSC shows for the hub as a whole (hub.txt's
    descriptionUrl): what the hub holds on each assembly, what is drawn by default, the
    sections, how to read the tracks, and each dataset with its citation;
  - descriptions/<genome>/<track>.html, one per trackDb stanza, which the stanza names
    in its `html` setting (bin/make_trackhub.py adds the setting to every stanza by
    rule). UCSC shows it below the track's controls: what the track shows, how to read
    it, how the files were made and whom to cite.

Everything is read from the trackDb chain (labels and display settings), the dataset's
dataset.json (what was measured, the scale, the processing, the source, the calls) and
docs/sections.json. The pages carry no timestamp: a regenerated page equals the
committed one unless an input changed, which is what --check (run in CI) relies on.
Run it after bin/make_trackhub.py, and again whenever a dataset.json changes - including
oridb_v3/dataset.json, which oridb-v3's release procedure rewrites.
"""
import argparse
import html
import json
import os
import sys

PAGES_BASE = 'https://dnareplicationlab.github.io/oridb-data-hub/'
REPO = 'https://github.com/DNAReplicationLab/oridb-data-hub'
SITE = 'https://v3.oridb.org/'
SPECIES = {'sacCer3': 'Saccharomyces cerevisiae', 'GCF_000002945.1': 'Schizosaccharomyces pombe'}
ASSEMBLY_NOTE = {
    'sacCer3': 'sacCer3 (S288C, R64-1-1), a UCSC database',
    'GCF_000002945.1': ("ASM294v2 (972h-), shown on UCSC's GenArk copy of the assembly, "
                        'GCF_000002945.1'),
}
FORK_CONVENTION = ('Fork direction is drawn the same way in both species: replication fork '
                   'directionality (RFD), rightward minus leftward forks over all forks, from '
                   '+1 (every fork moving rightward) to -1 (every fork moving leftward). An '
                   'origin is where the profile rises through zero, and a termination zone '
                   'where it falls through zero.')


def e(text):
    return html.escape(str(text), quote=True)


def sentence(text):
    """Capitalise the first letter only: str.capitalize() would lower-case GEO and RFD."""
    text = str(text)
    return text[:1].upper() + text[1:]


def file_measurement(rec, filename):
    """What a dataset.json says about one of its files, where it says anything."""
    tracks = rec.get('tracks')
    items = (tracks.items() if isinstance(tracks, dict)
             else ((None, t) for t in tracks) if isinstance(tracks, list) else ())
    for key, t in items:
        if not isinstance(t, dict):
            continue
        if filename in (key, t.get('track'), t.get('file'), t.get('served_file')):
            return t.get('measurement') or t.get('label') or t.get('description')
    return None


def parse_trackdb(path, origin=None):
    """Stanzas in file order, following includes; each remembers the file it came from."""
    out, cur = [], {}
    for raw in open(path):
        line = raw.strip()
        if line.startswith('include '):
            if cur:
                out.append(cur)
                cur = {}
            out += parse_trackdb(os.path.join(os.path.dirname(path), line.split(None, 1)[1]))
            continue
        if not line or line.startswith('#'):
            if cur:
                out.append(cur)
                cur = {}
            continue
        key, _, value = line.partition(' ')
        if key == 'track' and cur:
            out.append(cur)
            cur = {}
        cur[key] = value.strip()
        cur.setdefault('_file', path)
    if cur:
        out.append(cur)
    return out


def dataset_of(s, genome_dir):
    """The dataset directory a stanza belongs to, or None for a section."""
    if 'bigDataUrl' in s:
        return s['bigDataUrl'].split('/')[0]
    d = os.path.basename(os.path.dirname(s['_file']))
    return None if os.path.dirname(s['_file']) == genome_dir else d


def load_json(path):
    return json.load(open(path)) if os.path.exists(path) else {}


def citation_html(rec):
    """Whom to cite, with links, from whatever a dataset.json records."""
    src = rec.get('source', {})
    parts = []
    cit = src.get('citation') or rec.get('attribution')
    if cit:
        parts.append(e(cit))
    for label, doi, pmid in (('', src.get('doi'), src.get('pubmed')),
                             ('method: ', src.get('method_doi'), src.get('method_pubmed')),
                             ('data: ', src.get('data_doi'), src.get('data_pubmed'))):
        links = []
        if doi:
            links.append(f'<a href="https://doi.org/{e(doi)}">doi:{e(doi)}</a>')
        if pmid:
            links.append(f'<a href="https://pubmed.ncbi.nlm.nih.gov/{e(pmid)}/">PMID {e(pmid)}</a>')
        if links:
            parts.append(e(label) + ', '.join(links))
    arch = list(src.get('archive_series') or [])
    if arch:
        parts.append('GEO ' + ', '.join(
            f'<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={e(a)}">{e(a)}</a>'
            for a in arch))
    if src.get('data_archive'):
        parts.append(e(src['data_archive']))
    if src.get('url'):
        parts.append(f'<a href="{e(src["url"])}">{e(src["url"])}</a>')
    if src.get('repository') and src.get('tables'):
        # OriDB's own records: cite the database, not a release that changes.
        parts.append(f'OriDB, <a href="{SITE}">{SITE}</a>; source '
                     f'<a href="{e(src["repository"])}">{e(src["repository"])}</a>; how to '
                     f'cite: <a href="{SITE}about.php">{SITE}about.php</a>')
    return '<br>\n'.join(parts) if parts else 'Not recorded.'


def title_of(rec, dataset):
    if dataset == 'oridb_v3':
        return f'OriDB\'s own records on {rec.get("assembly", "this assembly")}, rebuilt with every release'
    return rec.get('title', dataset)


def processing_text(rec, dataset):
    if rec.get('processing'):
        return rec['processing']
    prov = rec.get('provenance', {})
    if dataset == 'oridb_v3':
        # No release number here: the tracks are rebuilt with every OriDB release, and
        # a page that named it would go stale at each one. dataset.json names it.
        return (f'the current OriDB release rendered as bigBed by '
                f'{prov.get("pipeline", "its build")}, from the released tables; '
                'dataset.json records the release and the md5 of every table read')
    return f'by {prov.get("pipeline", "an unrecorded pipeline")}'


def pipeline_html(rec):
    prov = rec.get('provenance', {})
    pipe = prov.get('pipeline')
    if not pipe:
        return ''
    if pipe.startswith('pipelines/'):
        link = f'<a href="{REPO}/tree/main/{e(pipe)}"><code>{e(pipe)}</code></a>'
    elif pipe.startswith('oridb-v3/'):
        link = (f'<a href="https://github.com/DNAReplicationLab/oridb-v3/blob/main/'
                f'{e(pipe[len("oridb-v3/"):])}"><code>{e(pipe)}</code></a>')
    else:
        link = f'<code>{e(pipe)}</code>'
    # The revision is in dataset.json; it is not repeated here, because oridb-v3's
    # release procedure stamps it after the tracks are built and the page would go stale.
    return f'<p>Pipeline: {link}.</p>\n'


def reading_html(s, kind, section, parent):
    """How to read one track, from its own display settings."""
    get = lambda k: s.get(k) or (parent or {}).get(k)  # noqa: E731
    out = []
    if kind == 'signal':
        vl, auto = get('viewLimits'), get('autoScale') or 'off'
        if auto in ('on', 'group'):
            out.append('The y-axis scales to the data in view'
                       + (', shared by every overlaid file so they compare like with like'
                          if auto == 'group' else '')
                       + f'; with auto-scaling off it falls back to {e(vl)}.')
        elif vl:
            lo, hi = vl.split(':')
            if get('negateValues') == 'on':
                out.append(f'Drawn on a fixed scale from {e(-float(hi)):s} to {e(-float(lo)):s}, '
                           'with the axis turned over so that early replication (a small '
                           'replication time) plots high.')
            else:
                out.append(f'Drawn on a fixed scale from {e(lo)} to {e(hi)}.')
        if get('yLineMark'):
            out.append(f'A horizontal line marks {e(get("yLineMark"))}.')
        if section == 'oridb_forkdir' and vl == '-1:1':
            out.append(FORK_CONVENTION)
    else:
        if s.get('itemRgb') == 'on':
            out.append('Each feature carries its own colour, as the track label says.')
        if s.get('spectrum') == 'on':
            out.append('Features are shaded by score: the darker, the higher.')
        if s.get('url'):
            out.append('A feature name links to its record: '
                       f'<code>{e(s["url"])}</code>.')
        if s.get('searchIndex'):
            out.append('Features can be found by name from the browser\'s search box.')
    return ' '.join(out)


def track_page(genome, s, by_name, members, records, sections):
    name = s['track']
    parent = by_name.get(s.get('parent', '').split(' ')[0]) if 'parent' in s else None
    section = None
    p = s
    while p is not None and 'parent' in p:
        q = by_name.get(p['parent'].split(' ')[0])
        if q is not None and 'superTrack' in q:
            section = q['track']
            break
        p = q
    out = [f'<h2>{e(s.get("shortLabel", name))}</h2>\n',
           f'<p>{e(s.get("longLabel", ""))}</p>\n']

    if 'superTrack' in s:
        ov = sections['overview']
        sec = next((x for x in sections['sections'] if f'oridb_{x["id"]}' == name), None)
        if name == f'oridb_{ov["id"]}':
            out.append('<p>The tracks drawn when the hub is first loaded: OriDB\'s own '
                       'records and one reference track per kind of measurement. Every '
                       'other section is closed until opened from the track controls.</p>\n')
        elif sec is not None:
            out.append('<p>A section of the hub, closed by default. Open it from the track '
                       'controls below the browser image.</p>\n')
        if members.get(name):
            out.append('<h3>Tracks in this section</h3>\n<ul>\n')
            for m in members[name]:
                out.append(f'<li><b>{e(m.get("shortLabel", m["track"]))}</b>: '
                           f'{e(m.get("longLabel", ""))}</li>\n')
            out.append('</ul>\n')
        out.append(f'<p>All tracks, with their files and provenance: '
                   f'<a href="{SITE}datahub.php">{SITE}datahub.php</a>.</p>\n')
        return ''.join(out)

    # A container has no file of its own: its dataset is where its files live.
    dataset = next((dataset_of(m, '') for m in [s] + members.get(name, [])
                    if 'bigDataUrl' in m), None)
    rec = records.get(dataset, {})
    kind = 'signal' if (s.get('type', '').startswith('bigWig') or
                        (parent or {}).get('type', '').startswith('bigWig')) else 'features'

    out.append('<h3>What it shows</h3>\n')
    if rec:
        out.append(f'<p>From <i>{e(title_of(rec, dataset))}</i>. The dataset measures '
                   f'{e(rec.get("measurement", "(not recorded)"))}'
                   + (f'; its scales: {e(rec["scale"])}' if rec.get('scale') else '') + '.</p>\n')
    for f in ([s] if 'bigDataUrl' in s else members.get(name, [])):
        what = file_measurement(rec, os.path.basename(f.get('bigDataUrl', '')))
        if what:
            out.append(f'<p><code>{e(os.path.basename(f["bigDataUrl"]))}</code>: '
                       f'{e(what)}.</p>\n')
    if rec.get('use_in_oridb'):
        out.append(f'<p><b>Use in OriDB:</b> {e(rec["use_in_oridb"])}</p>\n')
    if s.get('container') == 'multiWig' and members.get(name):
        out.append('<p>The files below are overlaid in one row:</p>\n<ul>\n')
        for m in members[name]:
            out.append(f'<li><span style="color:rgb({e(m.get("color", "0,0,0"))})">&#9632;</span> '
                       f'<b>{e(m.get("shortLabel", ""))}</b>: {e(m.get("longLabel", ""))}</li>\n')
        out.append('</ul>\n')
    if parent is not None and parent.get('container') == 'multiWig':
        out.append(f'<p>Drawn overlaid with the other files of '
                   f'<b>{e(parent.get("shortLabel", ""))}</b>: '
                   f'{e(parent.get("longLabel", ""))}</p>\n')

    reading = reading_html(s, kind, section, parent)
    if reading:
        out.append(f'<h3>How to read it</h3>\n<p>{reading}</p>\n')

    out.append('<h3>How it was made</h3>\n')
    out.append(f'<p>{e(sentence(processing_text(rec, dataset)))}.</p>\n')
    trans = rec.get('provenance', {}).get('transformations')
    if trans:
        out.append('<ul>\n' + ''.join(f'<li>{e(t)}</li>\n' for t in trans) + '</ul>\n')
    calls = rec.get('calls')
    if kind == 'features' and isinstance(calls, dict) and calls.get('definition'):
        out.append(f'<p>Calls: {e(calls["definition"])}.'
                   + (f' Caveat: {e(calls["caveat"])}.' if calls.get('caveat') else '')
                   + '</p>\n')
        # What the drawn extent of a call means, where the dataset says: a call set
        # whose features are wider than its positional precision is otherwise misread.
        if calls.get('width'):
            out.append(f'<p>Drawn width: {e(calls["width"])}.</p>\n')
    out.append(pipeline_html(rec))
    if rec.get('licence'):
        lic = rec['licence']
        out.append(f'<p>Licence: {e(lic.get("terms_applied") or lic)}.</p>\n')

    out.append('<h3>Source and citation</h3>\n')
    out.append(f'<p>{citation_html(rec)}</p>\n')

    files = [m for m in ([s] if 'bigDataUrl' in s else members.get(name, []))
             if 'bigDataUrl' in m]
    if files:
        out.append('<h3>Files</h3>\n<ul>\n')
        for f in files:
            url = f'{PAGES_BASE}{genome}/{f["bigDataUrl"]}'
            out.append(f'<li><a href="{e(url)}">{e(f["bigDataUrl"])}</a>')
            bed = f['bigDataUrl'][:-3] + '.bed'
            if f['bigDataUrl'].endswith('.bb') and os.path.exists(
                    os.path.join(HUB_ROOT, genome, bed)):
                out.append(f' (plain BED: <a href="{e(PAGES_BASE + genome + "/" + bed)}">'
                           f'{e(os.path.basename(bed))}</a>)')
            out.append('</li>\n')
        out.append('</ul>\n')
    out.append(f'<p>The record behind this page: <a href="{e(PAGES_BASE + genome + "/" + str(dataset))}'
               f'/dataset.json"><code>{e(dataset)}/dataset.json</code></a>. '
               f'Every track in the hub is described at '
               f'<a href="{SITE}datahub.php">{SITE}datahub.php</a>.</p>\n')
    return ''.join(out)


def hub_page(genomes, sections):
    ov = sections['overview']
    out = ['<h2>OriDB data hub</h2>\n',
           '<p>Genome-wide DNA replication data for <i>Saccharomyces cerevisiae</i> and '
           '<i>Schizosaccharomyces pombe</i>, shown beside the origins curated by '
           f'<a href="{SITE}">OriDB</a>. The tracks are not all of one kind: they include '
           'replication timing, initiation and fork direction from several methods, ORC and '
           'MCM2-7 occupancy, published call sets, gene annotation and OriDB\'s own origin '
           'records. Units differ from track to track and are given in each track\'s own '
           'description, below its controls.</p>\n',
           '<h3>Assemblies</h3>\n<ul>\n']
    for g in genomes:
        out.append(f'<li><i>{e(SPECIES.get(g["genome"], g["genome"]))}</i>: '
                   f'{e(ASSEMBLY_NOTE.get(g["genome"], g["genome"]))}</li>\n')
    out.append('</ul>\n')
    out.append('<h3>Drawn by default</h3>\n<p>Only the overview section, '
               f'<b>{e(ov["shortLabel"])}</b>, is open when the hub loads:</p>\n<ul>\n')
    for g in genomes:
        labels = [f'{e(t.get("shortLabel"))}' for t in g['overview']]
        out.append(f'<li><i>{e(SPECIES.get(g["genome"], g["genome"]))}</i>: '
                   + '; '.join(labels) + '.</li>\n')
    out.append('</ul>\n<p>OriDB origins are coloured by evidence tier, in the colours the '
               'OriDB website uses; the tiers and the rule behind them are explained at '
               f'<a href="{SITE}methods.php">{SITE}methods.php</a>.</p>\n')
    out.append('<h3>Sections</h3>\n<p>Every other track sits in a section, closed until '
               'opened from the track controls:</p>\n<ul>\n')
    used = set()
    for g in genomes:
        used |= g['sections_used']
    for sec in sorted(sections['sections'], key=lambda x: x.get('priority', 99)):
        if f'oridb_{sec["id"]}' in used:
            out.append(f'<li><b>{e(sec["shortLabel"])}</b>: {e(sec["longLabel"])}</li>\n')
    out.append('</ul>\n')
    out.append('<h3>How to read the tracks</h3>\n<ul>\n'
               f'<li>{FORK_CONVENTION}</li>\n'
               '<li>Replication time is drawn with the axis turned over, so that early '
               'replication plots high, as an origin does in a copy-number profile. The '
               '<i>S. pombe</i> timing track is modelled from fork directions, not a measured '
               'time course.</li>\n'
               '<li>Call sets (origins, initiation zones, footprints, binding sites) are '
               'feature tracks; where they are shaded, darker means a higher score.</li>\n'
               '</ul>\n')
    out.append('<h3>Datasets</h3>\n<p>Each track names its source study in its label; '
               'please cite that study when you use the data.</p>\n<ul>\n')
    for g in genomes:
        for ds, rec in sorted(g['records'].items()):
            if not rec:
                continue
            out.append(f'<li><i>{e(title_of(rec, ds))}</i> '
                       f'({e(SPECIES.get(g["genome"], g["genome"]))})<br>\n'
                       f'{citation_html(rec)}</li>\n')
    out.append('</ul>\n')
    out.append(f'<p>Full description, with every file and its provenance: '
               f'<a href="{SITE}datahub.php">{SITE}datahub.php</a>. '
               f'Source and issues: <a href="{REPO}">{REPO}</a>.</p>\n')
    return ''.join(out)


HUB_ROOT = '.'


def main():
    global HUB_ROOT
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--hub-root', required=True)
    ap.add_argument('--check', action='store_true')
    a = ap.parse_args()
    HUB_ROOT = a.hub_root
    sections = json.load(open(os.path.join(a.hub_root, 'docs', 'sections.json')))
    genomes = [ln.split()[1] for ln in open(os.path.join(a.hub_root, 'genomes.txt'))
               if ln.startswith('genome ')]

    pages, summary = {}, []
    for genome in genomes:
        gdir = os.path.join(a.hub_root, genome)
        stanzas = parse_trackdb(os.path.join(gdir, 'trackDb.txt'))
        by_name = {s['track']: s for s in stanzas if 'track' in s}
        members = {}
        for s in stanzas:
            if 'parent' in s:
                members.setdefault(s['parent'].split(' ')[0], []).append(s)
        records = {}
        for d in sorted(os.listdir(gdir)):
            if os.path.isfile(os.path.join(gdir, d, 'trackDb.txt')):
                records[d] = load_json(os.path.join(gdir, d, 'dataset.json'))
        for s in stanzas:
            if 'track' not in s:
                continue
            h = s.get('html')
            if not h:
                sys.exit(f'{genome}: {s["track"]} has no html setting; regenerate the '
                         'trackDb with bin/make_trackhub.py')
            pages[os.path.normpath(os.path.join(gdir, h))] = track_page(genome, s, by_name, members, records,
                                                       sections)
        ov = by_name.get(f'oridb_{sections["overview"]["id"]}')
        summary.append({'genome': genome, 'records': records,
                        'overview': members.get(ov['track'], []) if ov else [],
                        'sections_used': {s['track'] for s in stanzas if 'superTrack' in s}})
    pages[os.path.join(a.hub_root, 'description.html')] = hub_page(summary, sections)

    stale = []
    for genome in genomes:
        ddir = os.path.join(a.hub_root, 'descriptions', genome)
        if os.path.isdir(ddir):
            for f in sorted(os.listdir(ddir)):
                if os.path.normpath(os.path.join(ddir, f)) not in pages:
                    stale.append(os.path.join(ddir, f))
    changed = [p for p, text in pages.items()
               if not os.path.exists(p) or open(p, encoding='utf-8').read() != text]
    if a.check:
        for p in changed:
            print(f'stale: {os.path.relpath(p, a.hub_root)}')
        for p in stale:
            print(f'no stanza names it: {os.path.relpath(p, a.hub_root)}')
        if changed or stale:
            sys.exit('description pages are out of date; run bin/make_descriptions.py and commit')
        print(f'OK: {len(pages)} description pages current')
        return
    for p in changed:
        os.makedirs(os.path.dirname(p), exist_ok=True)
        with open(p, 'w', encoding='utf-8') as fh:
            fh.write(pages[p])
    for p in stale:
        os.remove(p)
    print(f'{len(pages)} pages, {len(changed)} written, {len(stale)} removed')


if __name__ == '__main__':
    main()
