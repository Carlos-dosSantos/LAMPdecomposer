#!/usr/bin/env python3
"""
LampLibrarySizes - reads explained by libraries of different sizes, per read size.

Uses the LAMPdecomposer output folder (one sub-folder per primer set, one
sub-folder per sample in it); nothing is decomposed again.

1. Positive samples
   A primer-set folder holds every sample run with those primers. A sample is
   positive for that primer set when at least --threshold % (default 90) of
   the primer set's own predicted sequences (its library.tsv) have one or more
   reads in it. Only positive samples are counted.

2. Libraries (--library, can be given several times; default: 30 and 48)
     --library 30          the first 30 patterns of the base library
     --library 48          the first 48 (the whole built-in base library)
     --library FILE        every pattern of a base library file, e.g. a trained
                           library ('pattern' or 'ID pattern' per line, as
                           LAMPdecomposer --base). If the file has a
                           '# trained on:' line (LampTrainLibrary writes one),
                           the library is not tested on those primer sets, so
                           it is not scored on its own training data.
                           --same-sets leaves those sets out for every library.
   Numbers take the first N patterns of --base (default: LAMPdecomposer's
   built-in base library). Each library is adapted to each primer set's target
   exactly as LAMPdecomposer adapts its library: spacers inserted, mid removed
   where it was added to F1, patterns needing a missing loop primer dropped,
   duplicates merged. The target layout is read from the primer set's
   library_report.txt. Base patterns with fewer than --min-library-monomers
   monomers (default 3) are left out first.

3. Counting (raw read counts: every read, no size filter)
   Read size = number of monomers (StringDecomposer hits) in the read, mid and
   spacers included. Reads with 50 or more monomers go into the "50+" bin
   (--max-bin to change). Reads with no monomer hit at all are in bin 0 (raw
   reads in the file minus decomposed reads, from raw_reads.txt).
   A read is explained by a library when its pattern is exactly one of the
   library's patterns (as in LAMPdecomposer).

Files read: per primer set library.tsv, library_report.txt, monomers.fa; per
sample annotated_patterns.tsv (every read pattern with its reads and monomers)
and raw_reads.txt. LAMPdecomposer.py must be next to this script (or --lampdecomposer).

Output: library_sizes.xlsx next to the primer-set folders (or --out)
  Summary            per read size: reads of all positive samples, and for each
                     library the reads it was tested on, the reads it explains
                     and the % explained
  Reads              per read size: reads of all positives, of each primer
                     set and of each positive sample
  <library> tabs     the same layout, reads explained by that library
  Samples            every sample: positive or not, and its read counts
  Libraries          patterns in each library for each primer set
  Every tab: header in row 1, totals and explanations below the table.

Usage
  python LampLibrarySizes.py results
  python LampLibrarySizes.py results --library 30 --library 48 --library base_library_600.txt
  python LampLibrarySizes.py results --threshold 95 --max-bin 40
  python LampLibrarySizes.py results --values        # numbers instead of formulas
"""

import argparse
import importlib.util
import math
import re
import sys
from collections import Counter
from pathlib import Path

try:
    from openpyxl import Workbook
    from openpyxl.styles import Alignment, Border, Font, Side
    from openpyxl.utils import get_column_letter
except ImportError:
    sys.exit("ERROR: openpyxl is needed: pip install openpyxl")

__version__ = "1.1.0"
HERE = Path(__file__).resolve().parent
BAD_TAB = re.compile(r"[\[\]:*?/\\']")
SITE_LINE = re.compile(r"^(\S+)\s+(\S+)\s+\d+-\d+\s+\d+\s*$")
GAP_LINE = re.compile(r"^\s*(\S+) \| (\S+)\s+(-?\d+) nt\s+(.*)$")


def die(msg):
    sys.exit(f"ERROR: {msg}")


def natural_key(text):
    return [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", str(text))]


def read_tsv(path):
    lines = path.read_text().splitlines()
    if not lines:
        return []
    head = lines[0].split("\t")
    return [dict(zip(head, l.split("\t"))) for l in lines[1:] if l.strip()]


def load_lampdecomposer(given):
    """Load the LAMPdecomposer module."""
    path = Path(given) if given else HERE / "LAMPdecomposer.py"
    if not path.is_file():
        die(f"LAMPdecomposer.py not found ({path}); put it next to this script or give "
            "--lampdecomposer PATH")
    spec = importlib.util.spec_from_file_location("LAMPdecomposer", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# ============================================================================
# Primer sets, samples and libraries
# ============================================================================
def find_primer_sets(paths):
    sets = []
    for p in map(Path, paths):
        if not p.is_dir():
            die(f"{p} is not a folder")
        if (p / "library.tsv").is_file():
            sets.append(p)
        else:
            found = sorted((d for d in p.iterdir() if (d / "library.tsv").is_file()),
                           key=lambda d: natural_key(d.name))
            if not found:
                die(f"no primer-set folder (with library.tsv) in {p}")
            sets += found
    return list(dict.fromkeys(s.resolve() for s in sets))


def read_layout(pdir):
    """Primer sites and named stretches from library_report.txt -> (sites, gaps, base used)."""
    path = pdir / "library_report.txt"
    if not path.is_file():
        die(f"{path} not found; run LAMPdecomposer (--library-only is enough) for this primer set")
    sites, gaps, base = {}, [], None
    for line in path.read_text().splitlines():
        if line.startswith("Library:"):
            base = line.split(":", 1)[1].strip()
        elif (m := SITE_LINE.match(line)) and m[1] != "region":
            sites[m[1]] = {"primer": m[2]}
        elif m := GAP_LINE.match(line):
            what = m[4].split()
            name = what[0] if what and (what[0] == "mid" or what[0].startswith("spacer")) else None
            gaps.append({"a": m[1], "b": m[2], "name": name})
    if not sites:
        die(f"could not read the primer sites from {path}")
    return sites, gaps, base


def read_library_tsv(path):
    return [tuple(l.split("\t")[:2]) for l in path.read_text().splitlines() if l.strip()]


def trained_on(path):
    """Primer sets named on a '# trained on:' line of a library file (LampTrainLibrary)."""
    for line in Path(path).read_text().splitlines():
        if line.lower().startswith("# trained on:"):
            return set(line.split(":", 1)[1].split())
    return set()


def library_specs(args, ld):
    """--library values -> [(label, base patterns [(id, pattern)], primer sets trained on)]."""
    base = ld.read_base(args.base) if args.base else [(str(i), p) for i, p in ld.BASE_LIBRARY]
    specs = []
    for item in args.library or ["30", "48"]:
        if item.isdigit():
            n = int(item)
            if not 0 < n <= len(base):
                die(f"--library {n}: the base library has {len(base)} patterns")
            specs.append((f"First {n}", base[:n], set()))
        elif Path(item).is_file():
            specs.append((Path(item).stem, ld.read_base(item), trained_on(item)))
        else:
            die(f"--library {item!r}: give a number of base patterns (30) or a library file")
    labels = [l for l, _, _ in specs]
    if len(set(labels)) != len(labels):
        die("two --library values have the same name")
    return specs


def adapt(ld, base, sites, gaps, min_monomers):
    """Base library -> set of this target's patterns (LAMPdecomposer's rules)."""
    base = [(i, p) for i, p in base if len(p.split("-")) >= min_monomers]
    library, _, _ = ld.build_library(base, sites, gaps)
    return {p for _, p in library}


def load_set(pdir, ld, specs, args):
    own = read_library_tsv(pdir / "library.tsv")
    need = math.ceil(args.threshold * len(own) / 100 - 1e-9)
    sites, gaps, base_used = read_layout(pdir)
    libs = {label: adapt(ld, base, sites, gaps, args.min_library_monomers) for label, base, _ in specs}
    # check: rebuilding the run's own library must give library.tsv back
    check = None
    if base_used == "built-in base library" or (base_used and Path(base_used).is_file()):
        b = ([(str(i), p) for i, p in ld.BASE_LIBRARY] if base_used == "built-in base library"
             else ld.read_base(base_used))
        check = adapt(ld, b, sites, gaps, 0) == {p for _, p in own}
    monomers = (pdir / "monomers.fa").read_text() if (pdir / "monomers.fa").is_file() else None

    samples = []
    for sdir in sorted((d for d in pdir.iterdir() if d.is_dir()), key=lambda d: natural_key(d.name)):
        if not (sdir / "annotated_patterns.tsv").is_file():
            continue
        s = {"name": sdir.name, "positive": False}
        used = sdir / "monomers.fa"
        if monomers is not None and used.is_file() and used.read_text() != monomers:
            s["why"] = "made with other primers / target; re-run LAMPdecomposer on it"
            samples.append(s)
            continue
        rows = read_tsv(sdir / "annotated_patterns.tsv")
        s["patterns"] = [(r["pattern"], int(r["monomers"]), int(r["reads"])) for r in rows]
        s["decomposed"] = sum(n for _, _, n in s["patterns"])
        found = {r["library_id"] for r in rows if r["library_id"] and int(r["reads"]) > 0}
        s["found"] = len(found)
        try:
            s["raw"] = int((sdir / "raw_reads.txt").read_text())
        except (OSError, ValueError):
            s["raw"] = None
        if s["found"] < need:
            s["why"] = (f"{100 * s['found'] / len(own):.1f}% of the predicted sequences found, "
                        f"below the threshold ({args.threshold:g}%)")
        else:
            s["positive"], s["why"] = True, ""
        samples.append(s)
    return {"dir": pdir, "name": pdir.name, "own": own, "need": need, "libs": libs,
            "check": check, "samples": samples, "pos": [s for s in samples if s["positive"]]}


def tested(sets, specs, args):
    """Library label -> primer sets it is tested on: all but the ones it was trained on
    (with --same-sets: all but the ones any library was trained on)."""
    skip_all = set().union(*(skip for _, _, skip in specs))
    out = {}
    for label, _, skip in specs:
        skip = skip_all if args.same_sets else skip
        out[label] = [s for s in sets if s["name"] not in skip and short(s["name"]) not in skip]
    return out


def bins(max_bin):
    return [0] + list(range(1, max_bin)) + [f"{max_bin}+"]


def bin_of(m, max_bin):
    return f"{max_bin}+" if m >= max_bin else m


def counts(sample, max_bin, library=None):
    """Reads per size bin (all reads, or those whose pattern is in library). Bin 0 =
    raw reads with no monomer hit (None if raw_reads.txt is missing)."""
    c = Counter()
    for pattern, m, n in sample["patterns"]:
        if library is None or pattern in library:
            c[bin_of(m, max_bin)] += n
    if library is None:
        c[0] = sample["raw"] - sample["decomposed"] if sample["raw"] is not None else None
    else:
        c[0] = 0
    return c


# ============================================================================
# Workbook
# ============================================================================
FONT = Font(name="Arial", size=10)
BOLD = Font(name="Arial", size=10, bold=True)
NOTE = Font(name="Arial", size=9, italic=True, color="595959")
TOP = Border(top=Side(style="thin"))
BOTTOM = Border(bottom=Side(style="thin"))
PCT = "0.00%"
INT = "#,##0"
L = get_column_letter


def put(ws, row, col, value, fmt=None, font=FONT, border=None, align=None):
    c = ws.cell(row=row, column=col, value=value)
    c.font = font
    if fmt:
        c.number_format = fmt
    if border:
        c.border = border
    if align:
        c.alignment = Alignment(horizontal=align)
    return c


def notes(ws, row, title, lines):
    put(ws, row, 1, title, font=BOLD)
    for k, text in enumerate(lines, 1):
        put(ws, row + k, 1, text, font=NOTE)


def short(name):
    return re.sub(r"(?i)[_\- ]?primers?$", "", name) or name


def tab_name(label, taken):
    base = BAD_TAB.sub("_", label)[:31]
    name, k = base, 2
    while name.lower() in taken:
        name = f"{base[:28]}_{k}"
        k += 1
    taken.add(name.lower())
    return name


def count_sheet(ws, sets, size_bins, args, per_sample, what, about, reads_ref=None):
    """Size bins x (all positives, [reads of those samples], each primer set, each positive
    sample). per_sample[(set, sample)] = Counter of reads per bin. reads_ref = (Reads tab,
    its set columns, its data rows, reads per bin) adds a column with the reads of the samples
    tested. Returns the data rows."""
    pos = [(s, x) for s in sets for x in s["pos"]]
    with_pos = [s for s in sets if s["pos"]]
    c_set = 3 + (reads_ref is not None)
    c_smp = c_set + len(with_pos)
    heads = ["Size (monomers)", f"{what}, all positive samples tested" if reads_ref else
             f"{what}, all positive samples"]
    if reads_ref:
        heads.append("Reads, all positive samples tested")
    heads += [f"{short(s['name'])} {what.lower()}" for s in with_pos]
    heads += [f"{short(s['name'])} {x['name']}" for s, x in pos]
    for j, h in enumerate(heads, 1):
        put(ws, 1, j, h, font=BOLD, border=BOTTOM, align="center")
    first, last = 2, 1 + len(size_bins)
    smp_col = {}
    for j, (s, x) in enumerate(pos):
        smp_col.setdefault(s["name"], []).append(L(c_smp + j))
    for k, b in enumerate(size_bins):
        r = first + k
        put(ws, r, 1, b, align="center")
        for j, (s, x) in enumerate(pos):
            put(ws, r, c_smp + j, per_sample[(s["name"], x["name"])][b], INT)
        for j, s in enumerate(with_pos):
            cs = smp_col[s["name"]]
            v = (sum(per_sample[(s["name"], x["name"])][b] or 0 for x in s["pos"]) if args.values
                 else f"=SUM({cs[0]}{r}:{cs[-1]}{r})")
            put(ws, r, c_set + j, v, INT)
        v = (sum(per_sample[(s["name"], x["name"])][b] or 0 for s, x in pos) if args.values
             else f"=SUM({L(c_set)}{r}:{L(c_smp - 1)}{r})" if with_pos else 0)
        put(ws, r, 2, v, INT, BOLD)
        if reads_ref:
            tab, cols, (f0, l0), per_bin = reads_ref
            if args.values or not with_pos:
                v = per_bin[b]
            else:
                v = "=" + "+".join(f"IFERROR(INDEX('{tab}'!${cols[s['name']]}${f0}:${cols[s['name']]}${l0},"
                                   f"MATCH($A{r},'{tab}'!$A${f0}:$A${l0},0)),0)" for s in with_pos)
            put(ws, r, 3, v, INT, BOLD)
    t = last + 2                                       # totals, after a blank row
    put(ws, t, 1, "All sizes", font=BOLD, border=TOP)
    for c in range(2, c_smp + len(pos)):
        if args.values:
            v = sum(ws.cell(row=r, column=c).value or 0 for r in range(first, last + 1))
        else:
            v = f"=SUM({L(c)}${first}:{L(c)}${last})"
        put(ws, t, c, v, INT, BOLD, TOP)
    notes(ws, t + 2, about[0], about[1:])
    ws.column_dimensions["A"].width = 16
    ws.column_dimensions["B"].width = 22
    for c in range(3, c_smp + len(pos)):
        ws.column_dimensions[L(c)].width = max(12, len(heads[c - 1]) + 2)
    return first, last, {s["name"]: L(c_set + j) for j, s in enumerate(with_pos)}


def summary_sheet(wb, specs, tabs, size_bins, data_rows, args, totals, tested_on):
    ws = wb.create_sheet("Summary", 0)
    heads = ["Size (monomers)", "Reads, all positive samples"]
    for label, _, _ in specs:
        heads += [f"{label}: reads tested", f"{label}: reads explained", f"{label}: % explained"]
    for j, h in enumerate(heads, 1):
        put(ws, 1, j, h, font=BOLD, border=BOTTOM, align="center")
    first, last = data_rows
    look = lambda tab, col, r: (f"=IFERROR(INDEX('{tab}'!${col}${first}:${col}${last},"
                                f"MATCH($A{r},'{tab}'!$A${first}:$A${last},0)),0)")
    for k, b in enumerate(size_bins):
        r = first + k
        put(ws, r, 1, b, align="center")
        put(ws, r, 2, totals["Reads"][b] if args.values else look(tabs["Reads"], "B", r), INT, BOLD)
        for j, (label, _, _) in enumerate(specs):
            c = 3 + 3 * j
            rt, ex = totals[f"{label} reads"][b], totals[label][b]
            put(ws, r, c, rt if args.values else look(tabs[label], "C", r), INT)
            put(ws, r, c + 1, ex if args.values else look(tabs[label], "B", r), INT)
            put(ws, r, c + 2, (ex / rt if rt else 0) if args.values
                else f"=IFERROR({L(c + 1)}{r}/{L(c)}{r},0)", PCT)
    t = last + 2
    put(ws, t, 1, "All sizes", font=BOLD, border=TOP)
    for c in range(2, len(heads) + 1):
        if c == 2 or (c - 3) % 3 != 2:
            v = (sum(ws.cell(row=r, column=c).value or 0 for r in range(first, last + 1))
                 if args.values else f"=SUM({L(c)}${first}:{L(c)}${last})")
            put(ws, t, c, v, INT, BOLD, TOP)
        else:
            rt, ex = ws.cell(row=t, column=c - 2).value, ws.cell(row=t, column=c - 1).value
            put(ws, t, c, (ex / rt if rt else 0) if args.values
                else f"=IFERROR({L(c - 1)}{t}/{L(c - 2)}{t},0)", PCT, BOLD, TOP)
    notes(ws, t + 2, "Reads explained by each library, per read size (all positive samples)", [
        "Raw read counts: every read of every positive sample, no size filter.",
        "Size = number of monomers (StringDecomposer hits) in the read, mid and spacers "
        f"included; {args.max_bin}+ = {args.max_bin} or more; 0 = reads with no monomer hit.",
        "Explained = the read's pattern is exactly one of the library's patterns (as adapted "
        "to the read's primer set).",
        "Libraries: " + "; ".join(f"{label} ({desc})" for label, desc in args.lib_desc) + ".",
        "Reads tested = reads of the positive samples of the primer sets the library is tested "
        "on; % explained is out of these. A trained library is not tested on the primer sets it "
        "was trained on: " + ("; ".join(f"{label}: all but {', '.join(short(n) for n in sorted(skip))}"
                                       for label, skip in tested_on if skip) or "none here") + ".",
        f"Positive samples: at least {args.threshold:g}% of their primer set's predicted "
        "sequences found (see the Samples tab). Per primer set and per sample: the other tabs."])
    ws.column_dimensions["A"].width = 16
    for c in range(2, len(heads) + 1):
        ws.column_dimensions[L(c)].width = max(13, min(28, len(heads[c - 1]) + 2))


def samples_sheet(wb, sets, args):
    ws = wb.create_sheet("Samples")
    heads = ["Primer set", "Sample", "Positive", "% of predicted sequences found",
             "Predicted sequences found", "Predicted sequences in library",
             "Reads in the raw file", "Reads decomposed", "Why not positive"]
    for j, h in enumerate(heads, 1):
        put(ws, 1, j, h, font=BOLD, border=BOTTOM)
    r = 2
    for s in sets:
        for x in s["samples"]:
            put(ws, r, 1, short(s["name"]))
            put(ws, r, 2, x["name"])
            put(ws, r, 3, "yes" if x["positive"] else "no", align="center")
            if "found" in x:
                put(ws, r, 4, x["found"] / len(s["own"]) if args.values else f"=IFERROR(E{r}/F{r},0)", PCT)
                put(ws, r, 5, x["found"], INT)
                put(ws, r, 6, len(s["own"]), INT)
                put(ws, r, 7, x["raw"], INT)
                put(ws, r, 8, x["decomposed"], INT)
            put(ws, r, 9, x["why"])
            r += 1
    notes(ws, r + 1, "Samples in each primer-set folder", [
        f"Positive: at least {args.threshold:g}% of the primer set's own predicted sequences "
        "(library.tsv) have one or more reads.",
        "Reads in the raw file: from raw_reads.txt (blank if LAMPdecomposer was older than "
        "1.0 with raw counts; give the file in --input again to fill it in)."])
    for c, w in zip(range(1, 10), (12, 18, 9, 13, 12, 12, 13, 13, 70)):
        ws.column_dimensions[L(c)].width = w


def libraries_sheet(wb, sets, specs, tested):
    ws = wb.create_sheet("Libraries")
    heads = ["Primer set", "Patterns in its own library.tsv"] + [f"{label}: patterns" for label, _, _ in specs]
    heads.append("Own library rebuilt correctly")
    for j, h in enumerate(heads, 1):
        put(ws, 1, j, h, font=BOLD, border=BOTTOM)
    for r, s in enumerate(sets, 2):
        put(ws, r, 1, short(s["name"]))
        put(ws, r, 2, len(s["own"]), INT)
        for j, (label, _, _) in enumerate(specs):
            put(ws, r, 3 + j, len(s["libs"][label]) if s in tested[label] else
                f"{len(s['libs'][label])} (training set; not tested)",
                INT if s in tested[label] else None)
        put(ws, r, 3 + len(specs), {True: "yes", False: "NO", None: "not checked"}[s["check"]])
    notes(ws, len(sets) + 3, "Libraries adapted to each primer set", [
        "Each library is adapted to the primer set's target as LAMPdecomposer does it: "
        "patterns needing a missing loop primer dropped, spacers inserted, duplicates merged.",
        "Own library rebuilt correctly: rebuilding the primer set's own base library from "
        "library_report.txt gives its library.tsv back (a check of the adaptation)."])
    for c in range(1, len(heads) + 1):
        ws.column_dimensions[L(c)].width = max(12, len(heads[c - 1]) + 2)


def write_workbook(path, sets, specs, args):
    size_bins = bins(args.max_bin)
    wb = Workbook()
    wb.remove(wb.active)
    taken = {"summary", "samples", "libraries"}
    tabs, totals = {"Reads": tab_name("Reads", taken)}, {}
    for label, _, _ in specs:
        tabs[label] = tab_name(label, taken)
    test = tested(sets, specs, args)
    reads_ref = None
    for key in ["Reads"] + [l for l, _, _ in specs]:
        use = sets if key == "Reads" else test[key]
        pos = [(s, x) for s in use for x in s["pos"]]
        per = {(s["name"], x["name"]): counts(x, args.max_bin, None if key == "Reads" else s["libs"][key])
               for s, x in pos}
        totals[key] = {b: sum(per[k][b] or 0 for k in per) for b in size_bins}
        if key != "Reads":
            names = {s["name"] for s in use}
            totals[f"{key} reads"] = {b: sum(v[b] or 0 for (sn, _), v in reads_per.items()
                                             if sn in names) for b in size_bins}
        what = "Reads" if key == "Reads" else "Explained"
        about = ([f"Reads per size, every read of the positive samples (raw counts, no size filter)",
                  "Bin 0 = reads in the raw file with no monomer hit (blank where raw_reads.txt "
                  "is missing)."] if key == "Reads" else
                 [f"Reads explained by the library '{key}', per size",
                  "A read is explained when its pattern is exactly one of the library's patterns, "
                  "as adapted to the read's primer set (see the Libraries tab)."])
        about.append(f"Size = monomers in the read (mid and spacers included); {args.max_bin}+ = "
                     f"{args.max_bin} or more. Columns: all positive samples, each primer set "
                     "(sum of its samples), each positive sample.")
        if key != "Reads":
            skipped = [short(s["name"]) for s in sets if s not in use]
            about.append("Primer sets tested: " + ", ".join(short(s["name"]) for s in use)
                         + (f" (not {', '.join(skipped)}: "
                            + ("the library was trained on them" if not args.same_sets else
                               "training sets of a trained library, left out with --same-sets")
                            + ")" if skipped else "") + ".")
        ws = wb.create_sheet(tabs[key])
        first, last, set_cols = count_sheet(
            ws, use, size_bins, args, per, what, about,
            None if key == "Reads" else (tabs["Reads"], reads_cols, rows, totals[f"{key} reads"]))
        if key == "Reads":
            rows, reads_cols, reads_per = (first, last), set_cols, per
    summary_sheet(wb, specs, tabs, size_bins, rows, args, totals,
                  [(label, {s["name"] for s in sets} - {s["name"] for s in test[label]})
                   for label, _, _ in specs])
    samples_sheet(wb, sets, args)
    libraries_sheet(wb, sets, specs, test)
    wb.calculation.fullCalcOnLoad = True
    wb.save(path)
    return totals


# ============================================================================
def main():
    ap = argparse.ArgumentParser(prog="LampLibrarySizes", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("results", nargs="+", metavar="FOLDER",
                    help="LAMPdecomposer output folder, or primer-set folder(s) in it")
    ap.add_argument("--library", action="append", metavar="N|FILE",
                    help="a library to test: the first N base patterns, or a base library "
                         "file (repeat for several; default: 30 and 48)")
    ap.add_argument("--base", metavar="TXT",
                    help="base library the numbers are taken from (default: LAMPdecomposer's "
                         "built-in base library)")
    ap.add_argument("--threshold", default="90", metavar="PCT",
                    help="%% of its primer set's predicted sequences a sample must have to be "
                         "positive (default: 90)")
    ap.add_argument("--max-bin", type=int, default=50, metavar="N",
                    help="reads with N or more monomers go into one N+ bin (default: 50)")
    ap.add_argument("--same-sets", action="store_true",
                    help="test every library on the same primer sets: leave out, for all of "
                         "them, the sets any trained library was trained on")
    ap.add_argument("--min-library-monomers", type=int, default=3, metavar="N",
                    help="leave out base patterns with fewer monomers (default: 3)")
    ap.add_argument("--out", metavar="XLSX",
                    help="workbook to write (default: <results folder>/library_sizes.xlsx)")
    ap.add_argument("--values", action="store_true",
                    help="write numbers instead of Excel formulas (for reading with pandas / R)")
    ap.add_argument("--lampdecomposer", metavar="PATH",
                    help="LAMPdecomposer.py (default: next to this script)")
    ap.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    args = ap.parse_args()
    try:
        args.threshold = float(args.threshold.strip().rstrip("%"))
        assert 0 <= args.threshold <= 100
    except (ValueError, AssertionError):
        die("--threshold: give a percentage from 0 to 100 (for example 90)")
    if args.max_bin < 2:
        die("--max-bin must be 2 or more")

    ld = load_lampdecomposer(args.lampdecomposer)
    specs = library_specs(args, ld)
    args.lib_desc = [(label, f"{len(base)} base patterns" + (f" from {args.base}" if args.base and
                                                            label.startswith("First ") else ""))
                     for label, base, _ in specs]
    sets = [load_set(p, ld, specs, args) for p in find_primer_sets(args.results)]
    if not any(s["samples"] for s in sets):
        die("no sample folders (with annotated_patterns.tsv) found; run LAMPdecomposer first")

    print(f"Positive: at least {args.threshold:g}% of a primer set's predicted sequences\n")
    for s in sets:
        sizes = ", ".join(f"{label} {len(s['libs'][label])}" for label, _, _ in specs)
        print(f"{s['name']}: {len(s['pos'])} positive of {len(s['samples'])} samples; "
              f"library patterns: {sizes}")
        if s["check"] is False:
            print("  WARNING: rebuilding this set's own library from library_report.txt does not "
                  "give library.tsv back; the adapted libraries may be off")
        for x in s["samples"]:
            if "found" in x:
                print(f"  {x['name']:<20} {x['found']:>3}/{len(s['own'])} "
                      f"({100 * x['found'] / len(s['own']):5.1f}%)  "
                      + ("positive" if x["positive"] else "not positive"))
            else:
                print(f"  {x['name']:<20} skipped: {x['why']}")
        if any(x["raw"] is None for x in s["pos"]):
            print("  NOTE: raw_reads.txt missing for some positives; their bin 0 is blank")

    first = Path(args.results[0])
    base = first.parent if (first / "library.tsv").is_file() else first
    out = Path(args.out) if args.out else base / "library_sizes.xlsx"
    totals = write_workbook(out, sets, specs, args)
    test = tested(sets, specs, args)
    print("\nAll positive samples:", f"{sum(totals['Reads'].values()):,} reads")
    for label, _, _ in specs:
        n, reads = sum(totals[label].values()), sum(totals[f"{label} reads"].values())
        skipped = [short(s["name"]) for s in sets if s not in test[label]]
        print(f"  {label:<20} {n:>10,} of {reads:>10,} reads explained "
              f"({100 * n / reads if reads else 0:.2f}%)"
              + (f"  [not tested on {', '.join(skipped)}: "
                 + ("trained on them]" if any(s["name"] in skip or short(s["name"]) in skip
                                              for s in sets if s not in test[label]
                                              for l2, _, skip in specs if l2 == label)
                    else "--same-sets]") if skipped else ""))
    print(f"\nWorkbook: {out}")


if __name__ == "__main__":
    main()
