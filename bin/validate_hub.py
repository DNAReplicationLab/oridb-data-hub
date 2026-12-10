#!/usr/bin/env python3
"""Check a track hub is internally consistent before it is served.

A broken hub fails in the browser with a message that names a line number in a file the
reader has never seen, so it is worth catching these here: a bigDataUrl pointing at a file
that is not there, a track whose sequence names do not match the assembly, a subtrack whose
parent does not exist, or a bigWig whose values fall outside the declared viewLimits.

It also enforces the one thing that keeps a growing hub usable: how many tracks the browser
draws on FIRST LOAD. Sections (supertracks) are closed unless their stanza says
`superTrack on show`, so a dataset can be added without adding anything to the default
view - but only if someone checks, which is what --max-default-tracks is for.
"""
import argparse, os, re, sys

BIGWIG_MAGIC = 0x888FFC26
TOTAL_SUMMARY_OFFSET_POS = 44        # bbiFile header: where totalSummaryOffset lives


def bigwig_summary(path):
    """Read a bigWig's total-summary block directly.

    pyBigWig 0.3.30's header() returns minVal and maxVal cast to int, so a profile
    spanning 0.933 to 2.276 is reported as 0 to 2. The file itself is correct - only
    that accessor is lossy - so anything that checks a track's value range has to read
    the summary block rather than trust header().
    """
    import struct
    with open(path, "rb") as fh:
        head = fh.read(64)
        if struct.unpack("<I", head[:4])[0] == BIGWIG_MAGIC:
            endian = "<"
        elif struct.unpack(">I", head[:4])[0] == BIGWIG_MAGIC:
            endian = ">"
        else:
            raise ValueError(f"{path} is not a bigWig file")
        offset = struct.unpack(endian + "Q",
                               head[TOTAL_SUMMARY_OFFSET_POS:TOTAL_SUMMARY_OFFSET_POS + 8])[0]
        if offset == 0:
            raise ValueError(f"{path} has no total-summary block")
        fh.seek(offset)
        valid, vmin, vmax, total, total_sq = struct.unpack(endian + "Qdddd", fh.read(40))
    return {"validCount": valid, "minVal": vmin, "maxVal": vmax,
            "sumData": total, "sumSquared": total_sq,
            "mean": total / valid if valid else float("nan")}


def parse_trackdb(path, root):
    """Return stanzas as dicts, following `include` lines."""
    stanzas, cur = [], {}
    for raw in open(path):
        line = raw.strip()
        if line.startswith("include "):
            inc = os.path.join(os.path.dirname(path), line.split(None, 1)[1])
            stanzas += parse_trackdb(inc, root)
            continue
        if not line or line.startswith("#"):
            if cur:
                stanzas.append(cur); cur = {}
            continue
        key, _, value = line.partition(" ")
        if key == "track" and cur:
            stanzas.append(cur); cur = {}
        cur[key] = value.strip()
        cur.setdefault("_dir", os.path.dirname(path))
    if cur:
        stanzas.append(cur)
    return stanzas


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--hub-root", required=True)
    ap.add_argument("--chrom-sizes", help="assembly chrom.sizes to check track sequences against")
    ap.add_argument("--max-default-tracks", type=int, default=10,
                    help="fail if the hub draws more than this many tracks on first load")
    a = ap.parse_args()
    errors, warnings = [], []

    for required in ("hub.txt", "genomes.txt"):
        if not os.path.exists(os.path.join(a.hub_root, required)):
            errors.append(f"missing {required}")
    if errors:
        print("\n".join(f"ERROR  {e}" for e in errors)); sys.exit(1)

    # genomes.txt is read as stanzas, not as a list of names: a genome this hub supplies
    # the sequence for has obligations a UCSC-hosted one does not, and the browser
    # reports none of them - an assembly hub missing `groups` simply draws no track
    # controls, which is indistinguishable from a hub with no tracks.
    genomes = []
    stanza = {}
    genome_meta = {}
    for line in list(open(os.path.join(a.hub_root, "genomes.txt"))) + ["\n"]:
        line = line.strip()
        if line.startswith("#"):
            continue
        if not line:
            if "genome" in stanza:
                genome_meta[stanza["genome"]] = stanza
            stanza = {}
            continue
        key, _, value = line.partition(" ")
        stanza[key] = value.strip()
        if key == "genome":
            genomes.append(value.strip())
    if "genome" in stanza:
        genome_meta[stanza["genome"]] = stanza

    for genome, meta in genome_meta.items():
        if "twoBitPath" not in meta:
            continue   # a UCSC database: UCSC supplies groups and the description page
        for setting in ("groups", "htmlPath", "organism", "defaultPos"):
            if setting not in meta:
                errors.append(f"{genome}: served as an assembly hub but genomes.txt has "
                              f"no {setting}; UCSC needs it for an assembly it does not host")
        for setting in ("twoBitPath", "groups", "htmlPath"):
            path = meta.get(setting)
            if path and not os.path.exists(os.path.join(a.hub_root, path)):
                errors.append(f"{genome}: {setting} points at {path}, which is not in the hub")

    def read_sizes(path):
        out = {}
        for line in open(path):
            c, n = line.split()[:2]
            out[c] = int(n)
        return out

    # The hub serves more than one assembly, and a track's sequence names can only be
    # checked against its own. `<genome>.chrom.sizes` beside hub.txt is used where it
    # exists; --chrom-sizes covers an assembly that has no such file. Without either,
    # the sequence check is skipped for that genome rather than run against the wrong
    # assembly, which is how a pombe track came to be reported as having bad sequences.
    given = read_sizes(a.chrom_sizes) if a.chrom_sizes else {}

    total = 0
    for genome in genomes:
        per_genome = os.path.join(a.hub_root, f"{genome}.chrom.sizes")
        sizes = read_sizes(per_genome) if os.path.exists(per_genome) else given
        tdb = os.path.join(a.hub_root, genome, "trackDb.txt")
        if not os.path.exists(tdb):
            errors.append(f"{genome}: no trackDb.txt"); continue
        stanzas = parse_trackdb(tdb, a.hub_root)
        names = {s["track"] for s in stanzas if "track" in s}
        by_name = {s["track"]: s for s in stanzas if "track" in s}

        # A row is drawn on first load when it is not hidden and every container above it
        # is open. A supertrack is open only when its stanza says `superTrack on show`;
        # a multiWig container draws as ONE row however many subtracks it overlays, so
        # subtracks of a container are not counted separately.
        def is_super(s):
            return "superTrack" in s

        # On an assembly hub every supertrack must claim a group, and that group must be
        # declared in the hub's own groups.txt: an ungrouped supertrack is not drawn.
        if genome in genome_meta and "twoBitPath" in genome_meta[genome]:
            groups_rel = genome_meta[genome].get("groups")
            groups_file = os.path.join(a.hub_root, groups_rel) if groups_rel else None
            declared = ({l.split()[1] for l in open(groups_file) if l.startswith("name ")}
                        if groups_file and os.path.isfile(groups_file) else None)
            for s_ in stanzas:
                if "superTrack" not in s_:
                    continue
                claimed = s_.get("group")
                if claimed is None:
                    errors.append(f"{s_['track']}: on an assembly hub a supertrack needs "
                                  f"a group, or its tracks are not drawn")
                elif declared is not None and claimed not in declared:
                    # A missing or unreadable groups file is already reported above;
                    # this only fires when the file is there and the name is not in it.
                    errors.append(f"{s_['track']}: group {claimed!r} is not declared in "
                                  f"{groups_rel}")
        def parent_of(s):
            return by_name.get(s["parent"].split()[0]) if "parent" in s else None
        def drawn_on_load(s):
            if is_super(s) or s.get("visibility", "hide") == "hide":
                return False
            p = parent_of(s)
            if p is None:
                return True
            if is_super(p):
                return "show" in p.get("superTrack", "")
            return False        # a subtrack: its container is the row that gets counted
        default_rows = [s for s in stanzas if "track" in s and drawn_on_load(s)]
        if len(default_rows) > a.max_default_tracks:
            errors.append(
                f"{genome}: {len(default_rows)} tracks would be drawn on first load, over the "
                f"limit of {a.max_default_tracks} - close a section (`superTrack on` without "
                f"`show`) or set a track's visibility to hide. Drawn: "
                f"{', '.join(s['track'] for s in default_rows)}")

        per_section = {}
        for s in stanzas:
            if "track" not in s or is_super(s):
                continue
            p = parent_of(s)
            if p is not None and is_super(p):
                per_section.setdefault(p["track"], []).append(s["track"])
        for sec, members in sorted(per_section.items()):
            opened = "open" if "show" in by_name[sec].get("superTrack", "") else "closed"
            print(f"INFO   {genome}/{sec}: {len(members)} track(s), {opened} by default")

        for s in stanzas:
            name = s.get("track", "<unnamed>")
            # UCSC truncates a shortLabel beyond 17 characters in the browser's label
            # column, and what is cut is the "(Author year)" at the end - the part
            # that says whose data it is. The full citation lives in the longLabel.
            label = s.get("shortLabel", "")
            if len(label) > 17:
                errors.append(f"{name}: shortLabel {label!r} is {len(label)} characters; "
                              f"UCSC's limit is 17")
            # Every stanza names a description page, written by bin/make_descriptions.py;
            # without one, clicking the track in UCSC shows controls and nothing else.
            if "track" in s:
                page = s.get("html")
                if not page:
                    errors.append(f"{name}: no html setting; regenerate with "
                                  f"bin/make_trackhub.py")
                elif not os.path.exists(os.path.join(os.path.dirname(tdb), page)):
                    errors.append(f"{name}: html {page} does not exist; run "
                                  f"bin/make_descriptions.py")
            if "parent" in s:
                parent = s["parent"].split()[0]
                if parent not in names:
                    errors.append(f"{name}: parent {parent!r} is not defined")
            if "bigDataUrl" in s:
                total += 1
                # Resolve the way UCSC does: relative to the trackDb declared in
                # genomes.txt, not relative to the file an `include` pulled the stanza
                # from. Getting this wrong makes a hub validate locally and then fail in
                # the browser with "couldn't open <genome>/<file>".
                p = os.path.join(os.path.dirname(tdb), s["bigDataUrl"])
                if not os.path.exists(p):
                    errors.append(f"{name}: bigDataUrl {s['bigDataUrl']} resolves to "
                                  f"{os.path.relpath(p, a.hub_root)}, which does not exist "
                                  f"(paths are relative to {genome}/trackDb.txt)")
                    continue
                try:
                    import pyBigWig
                except Exception as exc:
                    # Catching ImportError alone is not enough. pyBigWig declares no
                    # dependencies at all, yet its published wheel is built with numpy
                    # support, so in an environment with pyBigWig but no numpy the import
                    # fails - as ImportError on one attempt and as "SystemError:
                    # initialization of pyBigWig failed without raising an exception" on
                    # the next, because the half-initialised extension is left behind.
                    # An absent optional dependency must degrade to this warning, never
                    # to a traceback that reports a healthy hub as a broken one.
                    warnings.append(f"bigWig contents not checked - pyBigWig unusable "
                                    f"({type(exc).__name__}: {exc}); "
                                    f"install both pyBigWig and numpy")
                    continue
                bw = pyBigWig.open(p)
                chroms = bw.chroms()
                is_bigbed = bool(bw.isBigBed())
                bw.close()
                if is_bigbed:
                    # A feature track has no value distribution, so the summary block and
                    # the viewLimits checks below do not apply; the sequence check does.
                    if sizes:
                        bad = {c: n for c, n in chroms.items()
                               if c not in sizes or sizes[c] != n}
                        if bad:
                            errors.append(f"{name}: sequences absent from the assembly or of "
                                          f"the wrong length: {sorted(bad)[:4]}")
                    continue
                hdr = bigwig_summary(p)   # not bw.header(): see bigwig_summary
                if sizes:
                    bad = {c: n for c, n in chroms.items()
                           if c not in sizes or sizes[c] != n}
                    if bad:
                        errors.append(f"{name}: sequences absent from the assembly or of the "
                                      f"wrong length: {sorted(bad)[:4]}")
                vl = s.get("viewLimits") or _inherited(stanzas, s, "viewLimits")
                # A track that auto-scales does not use its viewLimits: the browser fits
                # the axis to whatever is in the window, so nothing is ever clipped and
                # the fixed limits are only the fallback if a reader turns auto-scaling
                # off. Checking them here would report clipping no reader ever sees.
                auto = s.get("autoScale") or _inherited(stanzas, s, "autoScale") or "off"
                if auto in ("on", "group"):
                    vl = None
                negate = (s.get("negateValues") or
                          _inherited(stanzas, s, "negateValues")) == "on"
                if negate:
                    # The axis is the negated data, so compare against negated values -
                    # and negating swaps which end is the minimum.
                    hdr = dict(hdr, minVal=-hdr["maxVal"], maxVal=-hdr["minVal"],
                               mean=-hdr["mean"])
                if vl and ":" in vl:
                    lo, hi = (float(x) for x in vl.split(":"))
                    # Some clipping is intentional: a smoothed copy-number profile
                    # overshoots the 1-2 scale slightly, and 1-2 is the scale that means
                    # something biologically. What is not intentional is limits that cut
                    # off a real part of the distribution, which shows up as the track's
                    # MEAN sitting outside them, or as a large fraction of the range lost.
                    span = hi - lo
                    over = max(0.0, hdr["maxVal"] - hi) + max(0.0, lo - hdr["minVal"])
                    if not (lo <= hdr["mean"] <= hi):
                        errors.append(f"{name}: mean {hdr['mean']:.2f} lies outside "
                                      f"viewLimits {vl} - the limits are wrong for this track")
                    elif over > 0.25 * span:
                        warnings.append(f"{name}: viewLimits {vl} clip {over:.2f} of a "
                                        f"{hdr['minVal']:.2f}-{hdr['maxVal']:.2f} range; "
                                        f"widen them unless the clipping is deliberate")

    for w in warnings:
        print(f"WARN   {w}")
    for e in errors:
        print(f"ERROR  {e}")
    if errors:
        sys.exit(1)
    print(f"OK: {total} tracks across {len(genomes)} assembly(ies), no inconsistencies")


def _inherited(stanzas, child, key):
    parent = child.get("parent", "").split()[0] if "parent" in child else None
    for s in stanzas:
        if s.get("track") == parent:
            return s.get(key)
    return None


if __name__ == "__main__":
    main()
