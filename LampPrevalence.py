#!/usr/bin/env python3
"""
LampPrevalence - average library prevalence: how common each predicted sequence
(library.tsv pattern) is among a sample's size-filtered reads, averaged per
primer set, written to an Excel workbook.

Prevalence of a predicted sequence in a sample
  = reads of that sequence / size-filtered reads of the sample
  Size-filtered reads are all the sample's reads, explained and unexplained,
  whose number of monomers lies between the shortest and longest library
  pattern (as "Total reads (size filtered)" in LAMPdecomposer's summary.tsv).
  These are 100%; the predicted sequences together make up the % of reads
  explained by the library. A sequence not seen in a sample counts as 0% there.

Which samples are averaged (--threshold, a percentage)
  A primer-set folder holds every sample run with those primers, including
  negatives and other targets, where only a few predicted sequences turn up.
  A sample is averaged only if at least --threshold % of its primer set's
  predicted sequences were found in it (at least one read each). Default 90%:
  44 of 48.

Input: the LAMPdecomposer output folder (one sub-folder per primer set, with
library.tsv and one sub-folder per sample). Per sample it reads
explained_patterns.tsv (reads of each predicted sequence) and
annotated_patterns.tsv (size-filtered reads). Samples made with other primers /
target than the current library.tsv are skipped and listed.

Output: prevalence.xlsx, next to the primer-set folders (or --out)
    Average        each predicted sequence across primer sets: Set mean % (mean
                   of the primer-set means: each set weighs the same) and Sample
                   mean % (mean over every sample averaged: each sample weighs
                   the same), with ranks, SDs, and the columns behind them
    Unexplained    the --top (default 48) most prevalent unexplained patterns
                   (size-filtered reads not in the library), matched across
                   primer sets by generic pattern (mid / spacer names removed),
                   ranked the same way
    <primer set>   one tab per set: every predicted sequence, its prevalence in
                   each sample averaged, mean, rank, SD, samples it was seen in,
                   and the reads behind each %
    Samples        every sample, % of predicted sequences found, used or not

Usage
  python LampPrevalence.py results
  python LampPrevalence.py results --threshold 95
  python LampPrevalence.py results/ELE_primers results/CAT_primers --out ele_cat.xlsx
  python LampPrevalence.py results --values               # numbers instead of formulas
"""

import argparse
import math
import re
import statistics
import sys
from collections import Counter
from pathlib import Path

try:
    from openpyxl import Workbook
    from openpyxl.styles import Alignment, Border, Font, Side
    from openpyxl.utils import get_column_letter
except ImportError:
    sys.exit("ERROR: openpyxl is needed: pip install openpyxl")

__version__ = "2.3.0"

FORM = re.compile(r"(\S+) \((\d+)\)")
BAD_TAB = re.compile(r"[\[\]:*?/\\']")


def die(msg):
    sys.exit(f"ERROR: {msg}")


def natural_key(text):
    return [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", str(text))]


def as_id(text):
    """Library IDs as numbers where they are numbers, so Excel sorts and matches them."""
    return int(text) if text.isdigit() else text


def is_stretch(token):
    return token in ("mid", "midc") or token.startswith("spacer")


def generic(pattern):
    """Pattern without mid / spacer names (the structure, comparable across primer sets)."""
    return "-".join(t for t in pattern.split("-") if not is_stretch(t))


def read_tsv(path):
    """TSV with a header line -> list of {column: value}."""
    lines = path.read_text().splitlines()
    if not lines:
        return []
    head = lines[0].split("\t")
    return [dict(zip(head, l.split("\t"))) for l in lines[1:] if l.strip()]


def ranks(values):
    """Rank 1 = highest; ties share a rank (as Excel's RANK)."""
    return [1 + sum(w > v for w in values) for v in values]


# ============================================================================
# Reading the LAMPdecomposer results
# ============================================================================
def find_primer_sets(paths):
    """Primer-set folders (holding library.tsv) given directly or one level down."""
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


def read_library(pdir):
    lib = []
    for line in (pdir / "library.tsv").read_text().splitlines():
        if line.strip():
            pid, pattern = line.split("\t")[:2]
            lib.append((pid.strip(), pattern.strip()))
    if not lib:
        die(f"{pdir / 'library.tsv'} is empty")
    return lib


def explained_reads(sdir, pid_of):
    """Reads of each predicted sequence -> {library id: reads}, from explained_patterns.tsv.
    A row holding several library IDs is split with its observed forms, or, if those
    are cut short, with annotated_patterns.tsv."""
    reads = Counter()
    for row in read_tsv(sdir / "explained_patterns.tsv"):
        ids = [i for i in row["library_ids"].split(",") if i]
        n = int(row["reads"])
        if len(ids) == 1:
            reads[ids[0]] += n
            continue
        forms = [(p, int(c)) for p, c in FORM.findall(row["observed_forms"])]
        if sum(c for _, c in forms) == n and all(p in pid_of for p, _ in forms):
            for p, c in forms:
                reads[pid_of[p]] += c
        else:                                          # more forms than listed: use every pattern
            for r in read_tsv(sdir / "annotated_patterns.tsv"):
                if r["library_id"] in ids:
                    reads[r["library_id"]] += int(r["reads"])
    return reads


def filtered_reads(sdir, lo, hi):
    """From annotated_patterns.tsv: (size-filtered reads, unexplained size-filtered reads per
    generic pattern, their observed forms). (None, {}, {}) if the file is missing."""
    path = sdir / "annotated_patterns.tsv"
    if not path.is_file():
        return None, Counter(), {}
    total, unexpl, forms = 0, Counter(), {}
    for r in read_tsv(path):
        if not lo <= int(r["monomers"]) <= hi:
            continue
        n = int(r["reads"])
        total += n
        if not r["library_id"]:
            g = generic(r["pattern"])
            unexpl[g] += n
            forms.setdefault(g, Counter())[r["pattern"]] += n
    return total, unexpl, forms


def parse_threshold(text):
    """'90' or '90%' -> 90.0"""
    try:
        v = float(text.strip().rstrip("%").strip())
        if 0 <= v <= 100:
            return v
    except ValueError:
        pass
    die(f"--threshold {text!r}: give the % of the library's predicted sequences a sample "
        "must have, from 0 to 100 (for example 90)")


def load_set(pdir, threshold):
    """One primer set -> dict with its library, samples and the ones averaged."""
    lib = read_library(pdir)
    pid_of = {p: i for i, p in lib}
    sizes = [len(p.split("-")) for _, p in lib]
    lo, hi = min(sizes), max(sizes)
    need = math.ceil(threshold * len(lib) / 100 - 1e-9)    # predicted sequences needed
    monomers = (pdir / "monomers.fa").read_text() if (pdir / "monomers.fa").is_file() else None

    samples = []
    for sdir in sorted((d for d in pdir.iterdir() if d.is_dir()), key=lambda d: natural_key(d.name)):
        if not (sdir / "explained_patterns.tsv").is_file():
            continue
        s = {"name": sdir.name, "included": False}
        used = sdir / "monomers.fa"
        if monomers is not None and used.is_file() and used.read_text() != monomers:
            s["why"] = "made with other primers / target; re-run LAMPdecomposer on it"
            samples.append(s)
            continue
        s["reads"] = explained_reads(sdir, pid_of)
        s["explained"] = sum(s["reads"].values())
        s["found"] = sum(1 for i, _ in lib if s["reads"].get(i, 0) > 0)
        s["filtered"], s["unexpl"], s["forms"] = filtered_reads(sdir, lo, hi)
        if s["found"] < need:
            s["why"] = (f"{100 * s['found'] / len(lib):.1f}% of the predicted sequences found, "
                        f"below the threshold ({threshold:g}%)")
        elif not s["filtered"]:
            s["why"] = "no size-filtered reads (annotated_patterns.tsv missing or empty)"
        else:
            s["included"], s["why"] = True, ""
        samples.append(s)
    used = [s for s in samples if s["included"]]
    prev = {i: [s["reads"].get(i, 0) / s["filtered"] for s in used] for i, _ in lib}
    mean = {i: statistics.fmean(v) for i, v in prev.items()} if used else {}
    sd = {i: statistics.stdev(v) if len(v) > 1 else 0.0 for i, v in prev.items()}
    return {"dir": pdir, "name": pdir.name, "lib": lib, "need": need, "samples": samples,
            "used": used, "prev": prev, "mean": mean, "sd": sd}


def across_sets(sets):
    """Every library ID across primer sets: the mean of the primer-set means ('set')
    and the mean over every sample averaged ('sample'), each with SD and count."""
    in_avg = [s for s in sets if s["used"]]
    ids = sorted({i for s in in_avg for i, _ in s["lib"]}, key=natural_key)
    structure = {i: Counter(generic(p) for s in in_avg for j, p in s["lib"] if j == i).most_common(1)[0][0]
                 for i in ids}
    out = {"sets": in_avg, "ids": ids, "structure": structure}
    for kind, vals in (("set", {i: [s["mean"][i] for s in in_avg if i in s["mean"]] for i in ids}),
                       ("sample", {i: [v for s in in_avg if i in s["prev"] for v in s["prev"][i]]
                                   for i in ids})):
        out[kind] = {"mean": {i: statistics.fmean(v) for i, v in vals.items()},
                     "sd": {i: statistics.stdev(v) if len(v) > 1 else "" for i, v in vals.items()},
                     "n": {i: len(v) for i, v in vals.items()}}
        out[kind]["rank"] = dict(zip(ids, ranks([out[kind]["mean"][i] for i in ids])))
    return out


# ============================================================================
# Workbook
# ============================================================================
FONT = Font(name="Arial", size=10)
BOLD = Font(name="Arial", size=10, bold=True)
TITLE = Font(name="Arial", size=12, bold=True)
NOTE = Font(name="Arial", size=9, italic=True, color="595959")
TOP = Border(top=Side(style="thin"))
BOTTOM = Border(bottom=Side(style="thin"))
PCT = "0.00%"
INT = "#,##0"


def tab_names(sets):
    """Short, unique sheet names: ELE_primers -> ELE."""
    names, taken = {}, {"average", "unexplained", "samples"}
    for s in sets:
        base = re.sub(r"(?i)[_\- ]?primers?$", "", s["name"]) or s["name"]
        base = BAD_TAB.sub("_", base)[:31]
        name, k = base, 2
        while name.lower() in taken:
            name = f"{base[:28]}_{k}"
            k += 1
        taken.add(name.lower())
        names[s["name"]] = name
    return names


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
    """Title and explanations under the table."""
    put(ws, row, 1, title, font=BOLD)
    for k, text in enumerate(lines, 1):
        put(ws, row + k, 1, text, font=NOTE)


def set_sheet(wb, s, tab, args):
    """One primer set: header in row 1, one row per predicted sequence, totals and
    explanations below (after a blank row, so sorting the table leaves them alone)."""
    ws = wb.create_sheet(tab)
    lib, used, values = s["lib"], s["used"], args.values
    about = [f"Samples averaged: {len(used)} of {len(s['samples'])} (at least {args.threshold:g}% "
             f"of the {len(lib)} predicted sequences found, i.e. {s['need']}; see the Samples tab).",
             "Prevalence (%) = reads of the sequence / size-filtered reads of the sample "
             "(explained and unexplained reads = 100%).",
             "Mean % = mean over the samples averaged (0% where not seen); Rank 1 = most "
             "prevalent; SD = sample standard deviation.",
             f"Source: {s['dir']}/<sample>/explained_patterns.tsv and annotated_patterns.tsv."]
    if not used:
        put(ws, 1, 1, "No sample passed the threshold; this primer set is left out of the "
                      "Average tab.", font=BOLD)
        notes(ws, 3, f"{s['name']}: average library prevalence", about)
        ws.column_dimensions["A"].width = 14
        return None

    n = len(used)
    c_pct, c_reads = 7, 7 + n                          # first % column, first reads column
    first = 2                                          # header in row 1
    last = first + len(lib) - 1
    f_expl, f_filt, f_found = last + 2, last + 3, last + 4     # totals, after a blank row
    heads = ["Library ID", "Pattern", "Mean %", "Rank", "SD", "Samples with the sequence"]
    heads += [f"% {x['name']}" for x in used] + [f"Reads {x['name']}" for x in used]
    for j, h in enumerate(heads, 1):
        put(ws, 1, j, h, font=BOLD, border=BOTTOM, align="center" if j != 2 else None)

    P = lambda j: get_column_letter(c_pct + j)         # % column of sample j
    R = lambda j: get_column_letter(c_reads + j)       # reads column of sample j
    pct_rng = lambda r: f"{P(0)}{r}:{P(n - 1)}{r}"
    rank = dict(zip(s["mean"], ranks(list(s["mean"].values()))))
    for k, (pid, pattern) in enumerate(lib):
        r = first + k
        vals = s["prev"][pid]
        put(ws, r, 1, as_id(pid), align="center")
        put(ws, r, 2, pattern)
        put(ws, r, 3, s["mean"][pid] if values else f"=AVERAGE({pct_rng(r)})", PCT)
        put(ws, r, 4, rank[pid] if values else f"=RANK(C{r},$C${first}:$C${last})", INT, align="center")
        put(ws, r, 5, (statistics.stdev(vals) if n > 1 else "") if values
            else f'=IF(COUNT({pct_rng(r)})>1,STDEV({pct_rng(r)}),"")', PCT)
        put(ws, r, 6, sum(v > 0 for v in vals) if values
            else f'=COUNTIF({R(0)}{r}:{R(n - 1)}{r},">0")', INT, align="center")
        for j, x in enumerate(used):
            nr = x["reads"].get(pid, 0)
            put(ws, r, c_pct + j, nr / x["filtered"] if values
                else f"=IFERROR({R(j)}{r}/{R(j)}${f_filt},0)", PCT)
            put(ws, r, c_reads + j, nr, INT)

    # totals under the table
    put(ws, f_expl, 2, "All predicted sequences (reads explained by the library)", font=BOLD, border=TOP)
    put(ws, f_filt, 2, "Size-filtered reads (100%)", font=BOLD)
    put(ws, f_found, 2, f"Predicted sequences found (% of the {len(lib)})", font=BOLD)
    for c in (1, 4, 5, 6):
        ws.cell(row=f_expl, column=c).border = TOP
    col = lambda c: f"{c}${first}:{c}${last}"
    for j, x in enumerate(used):
        put(ws, f_expl, c_reads + j, x["explained"] if values else f"=SUM({col(R(j))})", INT, BOLD, TOP)
        put(ws, f_expl, c_pct + j, x["explained"] / x["filtered"] if values
            else f"=SUM({col(P(j))})", PCT, BOLD, TOP)
        put(ws, f_filt, c_reads + j, x["filtered"], INT, BOLD)
        put(ws, f_filt, c_pct + j, 1 if values else f"={R(j)}{f_filt}/{R(j)}{f_filt}", PCT, BOLD)
        put(ws, f_found, c_reads + j, x["found"] if values else f'=COUNTIF({col(R(j))},">0")', INT, BOLD)
        put(ws, f_found, c_pct + j, x["found"] / len(lib) if values
            else f"={R(j)}{f_found}/{len(lib)}", PCT, BOLD)
    put(ws, f_expl, 3, sum(s["mean"].values()) if values else f"=SUM({col('C')})", PCT, BOLD, TOP)
    put(ws, f_found, 3, statistics.fmean(x["found"] / len(lib) for x in used) if values
        else f"=AVERAGE({pct_rng(f_found)})", PCT, BOLD)
    notes(ws, f_found + 2, f"{s['name']}: average library prevalence", about)

    ws.column_dimensions["A"].width = 10
    ws.column_dimensions["B"].width = max(40, min(110, max(len(p) for _, p in lib) + 2))
    for c, w in ((3, 10), (4, 7), (5, 10), (6, 12)):
        ws.column_dimensions[get_column_letter(c)].width = w
    for j in range(2 * n):
        ws.column_dimensions[get_column_letter(c_pct + j)].width = max(11, len(heads[6 + j]) + 2)
    return {"first": first, "last": last, "pct_col": {x["name"]: P(j) for j, x in enumerate(used)}}


def average_sheet(wb, sets, tabs, rows, args):
    """Each predicted sequence across primer sets: mean of the primer-set means (Set mean %)
    and mean over every sample averaged (Sample mean %), then the columns behind them.
    Header in row 1, totals and explanations below the table."""
    ws = wb.create_sheet("Average", 0)
    about = ["Prevalence = % of the sample's size-filtered reads.",
             "Set mean % = mean of the primer-set means (each primer set weighs the same); "
             "SD and Primer sets over the '... mean %' columns.",
             "Sample mean % = mean over every sample averaged, whatever its primer set (each "
             "sample weighs the same); SD and Samples over the per-sample '%' columns.",
             "Rank 1 = most prevalent. A predicted sequence that is not in a primer set's "
             "library (loop primer missing) is left out of both means for that set.",
             "Primer sets without a sample above the threshold are left out: "
             + (", ".join(s["name"] for s in sets if not s["used"]) or "none") + "."]
    a = across_sets(sets)
    in_avg, ids, values = a["sets"], a["ids"], args.values
    if not in_avg:
        put(ws, 1, 1, "No sample passed the threshold in any primer set.", font=BOLD)
        notes(ws, 3, "Average library prevalence across primer sets", about)
        return
    cols = [(s, None) for s in in_avg] + [(s, x["name"]) for s in in_avg for x in s["used"]]
    m = len(in_avg)
    c_set, c_smp = 11, 11 + m                          # first set-mean column, first sample column
    first = 2
    last = first + len(ids) - 1
    heads = ["Library ID", "Structure", "Set mean %", "Set rank", "Set SD", "Primer sets",
             "Sample mean %", "Sample rank", "Sample SD", "Samples"]
    heads += [f"{tabs[s['name']]} mean %" if x is None else f"% {tabs[s['name']]} {x}" for s, x in cols]
    for j, h in enumerate(heads, 1):
        put(ws, 1, j, h, font=BOLD, border=BOTTOM, align="center" if j != 2 else None)
    L = get_column_letter
    set_rng = lambda r: f"{L(c_set)}{r}:{L(c_smp - 1)}{r}"
    smp_rng = lambda r: f"{L(c_smp)}{r}:{L(c_set + len(cols) - 1)}{r}"
    for k, i in enumerate(ids):
        r = first + k
        put(ws, r, 1, as_id(i), align="center")
        put(ws, r, 2, a["structure"][i])
        for c0, kind, rng in ((3, "set", set_rng), (7, "sample", smp_rng)):
            st = a[kind]
            put(ws, r, c0, st["mean"][i] if values else f'=IFERROR(AVERAGE({rng(r)}),"")', PCT)
            put(ws, r, c0 + 1, st["rank"][i] if values
                else f'=IFERROR(RANK({L(c0)}{r},${L(c0)}${first}:${L(c0)}${last}),"")', INT, align="center")
            put(ws, r, c0 + 2, st["sd"][i] if values
                else f'=IF(COUNT({rng(r)})>1,STDEV({rng(r)}),"")', PCT)
            put(ws, r, c0 + 3, st["n"][i] if values else f"=COUNT({rng(r)})", INT, align="center")
        for j, (s, x) in enumerate(cols):
            rr, t = rows[s["name"]], "'" + tabs[s["name"]] + "'"
            col = "C" if x is None else rr["pct_col"][x]
            if values:
                if i not in s["mean"]:
                    v = ""
                elif x is None:
                    v = s["mean"][i]
                else:
                    v = s["prev"][i][[y["name"] for y in s["used"]].index(x)]
            else:
                v = (f'=IFERROR(INDEX({t}!${col}${rr["first"]}:${col}${rr["last"]},'
                     f'MATCH($A{r},{t}!$A${rr["first"]}:$A${rr["last"]},0)),"")')
            put(ws, r, c_set + j, v, PCT)
    t = last + 2                                       # totals, after a blank row
    put(ws, t, 2, "All predicted sequences (reads explained by the library)", font=BOLD, border=TOP)
    for c in range(1, c_set + len(cols)):
        if c == 3 or c == 7 or c >= c_set:
            if values:
                if c == 3:
                    v = sum(a["set"]["mean"].values())
                elif c == 7:
                    v = sum(a["sample"]["mean"].values())
                else:
                    v = sum(ws.cell(row=r, column=c).value or 0 for r in range(first, last + 1))
            else:
                v = f"=SUM({L(c)}${first}:{L(c)}${last})"
            put(ws, t, c, v, PCT, BOLD, TOP)
        elif c != 2:
            ws.cell(row=t, column=c).border = TOP
    notes(ws, t + 2, "Average library prevalence across primer sets", about)
    ws.column_dimensions["A"].width = 10
    ws.column_dimensions["B"].width = max(40, min(110, max(len(x) for x in a["structure"].values()) + 2))
    for c, w in ((3, 11), (4, 8), (5, 9), (6, 11), (7, 13), (8, 11), (9, 11), (10, 9)):
        ws.column_dimensions[L(c)].width = w
    for j in range(len(cols)):
        ws.column_dimensions[L(c_set + j)].width = max(11, len(heads[10 + j]) + 2)


def unexplained_sheet(wb, sets, tabs, args):
    """The --top unexplained patterns (by generic pattern), ranked like the Average tab:
    Set mean % and Sample mean %, then each primer set's mean and each sample's prevalence."""
    ws = wb.create_sheet("Unexplained", 1)
    in_avg = [s for s in sets if s["used"]]
    about = ["Unexplained = size-filtered reads whose pattern is not in their primer set's library. "
             "Prevalence = reads of the pattern / size-filtered reads of the sample (0% where not seen).",
             "Patterns are matched across primer sets by their generic form: mid and spacer names "
             "removed (spacer names differ between targets).",
             f"The {args.top} most prevalent by Set mean % are listed. Set mean % = mean of the "
             "primer-set means (each primer set weighs the same); Sample mean % = mean over every "
             "sample averaged (each sample weighs the same). Rank 1 = most prevalent.",
             "Library structure, mid/spacer differs = the same structure as a library pattern, but "
             "the read has a stretch missing or extra. Observed as: the most common forms "
             "(primer set: pattern, reads).",
             "Primer sets without a sample above the threshold are left out: "
             + (", ".join(s["name"] for s in sets if not s["used"]) or "none") + "."]
    if not in_avg:
        put(ws, 1, 1, "No sample passed the threshold in any primer set.", font=BOLD)
        notes(ws, 3, "Most prevalent unexplained patterns", about)
        return
    cols = [(s, None) for s in in_avg] + [(s, x) for s in in_avg for x in s["used"]]
    smp = [x for s in in_avg for x in s["used"]]
    pct = lambda x, g: x["unexpl"].get(g, 0) / x["filtered"]
    gens = {g for x in smp for g in x["unexpl"]}
    set_mean = {g: statistics.fmean(statistics.fmean(pct(x, g) for x in s["used"]) for s in in_avg)
                for g in gens}
    smp_mean = {g: statistics.fmean(pct(x, g) for x in smp) for g in gens}
    top = sorted(gens, key=lambda g: (-set_mean[g], -smp_mean[g], g))[:args.top]
    lib_generic = {generic(p) for s in in_avg for _, p in s["lib"]}
    forms = {g: Counter() for g in top}
    for s in in_avg:
        for x in s["used"]:
            for g in top:
                for f, n in x["forms"].get(g, {}).items():
                    forms[g][f"{tabs[s['name']]}: {f}"] += n

    m, n = len(in_avg), len(cols)
    c_set, c_smp = 13, 13 + m
    first, last = 2, 1 + len(top)
    heads = ["Generic pattern", "Set mean %", "Set rank", "Set SD", "Primer sets with it",
             "Sample mean %", "Sample rank", "Sample SD", "Samples with it", "Reads, all samples",
             "Note", "Observed as"]
    heads += [f"{tabs[s['name']]} mean %" if x is None else f"% {tabs[s['name']]} {x['name']}"
              for s, x in cols]
    for j, h in enumerate(heads, 1):
        put(ws, 1, j, h, font=BOLD, border=BOTTOM, align="center" if j not in (1, 11, 12) else None)
    Lc = get_column_letter
    set_rng = lambda r: f"{Lc(c_set)}{r}:{Lc(c_smp - 1)}{r}"
    smp_rng = lambda r: f"{Lc(c_smp)}{r}:{Lc(c_set + n - 1)}{r}"
    rank_of = lambda vals: dict(zip(top, ranks([vals[g] for g in top])))
    srank, prank = rank_of(set_mean), rank_of(smp_mean)
    smp_col = {}
    for j, (s, x) in enumerate(cols):
        if x is not None:
            smp_col.setdefault(s["name"], []).append(Lc(c_set + j))
    for k, g in enumerate(top):
        r = first + k
        per_set = [statistics.fmean(pct(x, g) for x in s["used"]) for s in in_avg]
        per_smp = [pct(x, g) for x in smp]
        put(ws, r, 1, g)
        for c0, vals, mean, rk, rng in ((2, per_set, set_mean[g], srank[g], set_rng),
                                        (6, per_smp, smp_mean[g], prank[g], smp_rng)):
            put(ws, r, c0, mean if args.values else f"=AVERAGE({rng(r)})", PCT)
            put(ws, r, c0 + 1, rk if args.values
                else f"=RANK({Lc(c0)}{r},${Lc(c0)}${first}:${Lc(c0)}${last})", INT, align="center")
            put(ws, r, c0 + 2, (statistics.stdev(vals) if len(vals) > 1 else "") if args.values
                else f'=IF(COUNT({rng(r)})>1,STDEV({rng(r)}),"")', PCT)
            put(ws, r, c0 + 3, sum(v > 0 for v in vals) if args.values
                else f'=COUNTIF({rng(r)},">0")', INT, align="center")
        put(ws, r, 10, sum(x["unexpl"].get(g, 0) for x in smp), INT)
        put(ws, r, 11, "library structure, mid/spacer differs" if g in lib_generic else "")
        put(ws, r, 12, "; ".join(f"{f} ({c})" for f, c in forms[g].most_common(3)))
        for j, (s, x) in enumerate(cols):
            if x is None:
                cs = smp_col[s["name"]]
                v = (statistics.fmean(pct(y, g) for y in s["used"]) if args.values
                     else f"=AVERAGE({cs[0]}{r}:{cs[-1]}{r})")
            else:
                v = pct(x, g)
            put(ws, r, c_set + j, v, PCT)
    t = last + 2                                       # totals, after a blank row
    put(ws, t, 1, f"Top {len(top)} together", font=BOLD, border=TOP)
    for c in range(2, c_set + n):
        if c in (2, 6, 10) or c >= c_set:
            fmt = INT if c == 10 else PCT
            v = (sum(ws.cell(row=r, column=c).value or 0 for r in range(first, last + 1))
                 if args.values else f"=SUM({Lc(c)}${first}:{Lc(c)}${last})")
            put(ws, t, c, v, fmt, BOLD, TOP)
        else:
            ws.cell(row=t, column=c).border = TOP
    notes(ws, t + 2, f"The {len(top)} most prevalent unexplained patterns", about)
    ws.column_dimensions["A"].width = max(40, min(110, max((len(g) for g in top), default=40) + 2))
    for c, w in ((2, 11), (3, 8), (4, 9), (5, 11), (6, 13), (7, 11), (8, 11), (9, 10), (10, 12),
                 (11, 34), (12, 70)):
        ws.column_dimensions[Lc(c)].width = w
    for j in range(n):
        ws.column_dimensions[Lc(c_set + j)].width = max(11, len(heads[c_set - 1 + j]) + 2)


def samples_sheet(wb, sets, tabs, args):
    ws = wb.create_sheet("Samples")
    heads = ["Primer set", "Sample", "Averaged", "% of predicted sequences found",
             "Predicted sequences found", "Predicted sequences in library",
             "Size-filtered reads", "Reads explained by the library", "% of size-filtered reads explained",
             "Why left out"]
    for j, h in enumerate(heads, 1):
        put(ws, 1, j, h, font=BOLD, border=BOTTOM)
    r = 2
    for s in sets:
        for x in s["samples"]:
            put(ws, r, 1, tabs[s["name"]])
            put(ws, r, 2, x["name"])
            put(ws, r, 3, "yes" if x["included"] else "no", align="center")
            if "found" in x:
                put(ws, r, 4, x["found"] / len(s["lib"]) if args.values else f"=IFERROR(E{r}/F{r},0)", PCT)
                put(ws, r, 5, x["found"], INT)
                put(ws, r, 6, len(s["lib"]), INT)
                if x["filtered"] is not None:
                    put(ws, r, 7, x["filtered"], INT)
                put(ws, r, 8, x["explained"], INT)
                if x["filtered"]:
                    put(ws, r, 9, x["explained"] / x["filtered"] if args.values
                        else f"=IFERROR(H{r}/G{r},0)", PCT)
            put(ws, r, 10, x["why"])
            r += 1
    notes(ws, r + 1, "Samples found in each primer-set folder",
          [f"Threshold {args.threshold:g}%: a sample is averaged only if at least that share of "
           "its primer set's predicted sequences have one or more reads."])
    for c, w in zip(range(1, 11), (12, 18, 9, 13, 12, 12, 12, 13, 13, 70)):
        ws.column_dimensions[get_column_letter(c)].width = w


def write_workbook(path, sets, tabs, args):
    wb = Workbook()
    wb.remove(wb.active)
    rows = {s["name"]: set_sheet(wb, s, tabs[s["name"]], args) for s in sets}
    average_sheet(wb, sets, tabs, rows, args)
    unexplained_sheet(wb, sets, tabs, args)
    samples_sheet(wb, sets, tabs, args)
    wb.calculation.fullCalcOnLoad = True               # Excel computes the formulas on opening
    wb.save(path)


# ============================================================================
def main():
    ap = argparse.ArgumentParser(prog="LampPrevalence", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("results", nargs="+", metavar="FOLDER",
                    help="LAMPdecomposer output folder, or primer-set folder(s) in it")
    ap.add_argument("--threshold", default="90", metavar="PCT",
                    help="%% of its primer set's predicted sequences a sample must have to be "
                         "averaged (default: 90)")
    ap.add_argument("--top", type=int, default=48, metavar="N",
                    help="unexplained patterns listed in the Unexplained tab (default: 48)")
    ap.add_argument("--out", metavar="XLSX",
                    help="workbook to write (default: <results folder>/prevalence.xlsx)")
    ap.add_argument("--values", action="store_true",
                    help="write numbers instead of Excel formulas (for reading with pandas / R)")
    ap.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    args = ap.parse_args()
    args.threshold = parse_threshold(args.threshold)

    sets = [load_set(p, args.threshold) for p in find_primer_sets(args.results)]
    if not any(s["samples"] for s in sets):
        die("no sample folders (with explained_patterns.tsv) found; run LAMPdecomposer first")

    print(f"Threshold: {args.threshold:g}% of each primer set's predicted sequences\n")
    for s in sets:
        print(f"{s['name']}: {len(s['used'])} of {len(s['samples'])} samples averaged "
              f"(need {s['need']} of {len(s['lib'])} predicted sequences)")
        for x in s["samples"]:
            mark = "averaged" if x["included"] else "left out"
            found = (f"{x['found']:>3}/{len(s['lib'])} ({100 * x['found'] / len(s['lib']):5.1f}%)"
                     if "found" in x else "")
            print(f"  {x['name']:<20} {found:<17} {mark}" + (f": {x['why']}" if x["why"] else ""))
        if s["used"]:
            top = sorted(s["mean"].items(), key=lambda kv: -kv[1])[:3]
            print(f"  library total {sum(s['mean'].values()):.2%} of size-filtered reads; "
                  "most prevalent: " + ", ".join(f"ID {i} ({v:.2%})" for i, v in top))

    first = Path(args.results[0])                      # results folder, or a primer set in it
    base = first.parent if (first / "library.tsv").is_file() else first
    out = Path(args.out) if args.out else base / "prevalence.xlsx"
    tabs = tab_names(sets)
    write_workbook(out, sets, tabs, args)
    print(f"\nWorkbook: {out}  (tabs: Average, Unexplained, {', '.join(tabs.values())}, Samples)")


if __name__ == "__main__":
    main()
