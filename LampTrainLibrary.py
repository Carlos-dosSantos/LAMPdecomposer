#!/usr/bin/env python3
"""
LampTrainLibrary - build a trained base library (default 600 patterns) from the
reads of training primer sets (default ELE and MAM).

Uses the LAMPdecomposer output folder (one sub-folder per primer set, one
sub-folder per sample); nothing is decomposed again.

1. Pool the positive samples of each training primer set
     --set ELE:1-6:7     ELE, positives barcode01-06, negative control barcode07
     --set MAM:8-11:12   MAM, positives barcode08-11, negative control barcode12
   (these two are the default). Every read pattern of the positives, explained
   or not, is pooled into one table per primer set:
       prevalence = reads of the pattern / all decomposed reads of the pooled positives

2. Base form
   Each observed pattern is written the way the base library is written, so it
   can be adapted to any target: spacer names removed (they are target-specific)
   and mid / midc at every F1-B1c / B1-F1c junction (inserted where the target
   added that stretch to F1). A pattern is kept only if LAMPdecomposer, adapting
   the base form back to its own primer set, gives exactly the observed pattern
   (round trip). Patterns that cannot be written this way (e.g. a read that
   starts or ends inside a spacer) are listed as not convertible.
   Patterns with fewer than --min-monomers monomers (default 3; the base form
   counts) are left out, as LampLibrarySizes leaves them out of libraries.

3. Negative controls (primer dimers)
   A pattern seen in the negative control of a training primer set (at least
   --neg-min-reads reads, default 1) is likely to come from primer dimers or
   other non-specific products, and is removed from the trained library; its
   base form is removed for every training set. Patterns of the base library
   (default: LAMPdecomposer's 48) are never removed: they are expected products,
   so finding one in a negative is carry-over, not a primer dimer.

4. The library
   IDs 1-48: the base library, unchanged. Then the learned patterns (every base
   form not already in the base library), most prevalent first, until the
   library holds --size patterns (default 600). A pattern's prevalence across
   training sets = mean of its prevalence in each set (0 where not seen), so
   every primer set weighs the same.

Output (next to the primer-set folders, or --outdir)
  base_library_600.txt   the library ('ID<TAB>pattern', LAMPdecomposer --base
                         format). Its '# trained on:' line names the training
                         primer sets; LampLibrarySizes skips those sets when
                         testing this library.
  training_600.xlsx      Library: the 600 patterns, with their prevalence
                         Patterns: every pattern seen, with its status (in the
                         library, below the cut-off, primer dimer, not
                         convertible, too short)
                         Samples: the samples used
  Header in row 1 of every tab, explanations below the table.

Usage
  python LampTrainLibrary.py results
  python LampTrainLibrary.py results --set ELE:1-6:7 --set MAM:8-11:12 --size 600
  python LampTrainLibrary.py results --neg-min-reads 2
"""

import argparse
import importlib.util
import re
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

try:
    from openpyxl import Workbook
    from openpyxl.styles import Alignment, Border, Font, Side
    from openpyxl.utils import get_column_letter
except ImportError:
    sys.exit("ERROR: openpyxl is needed: pip install openpyxl")

__version__ = "1.0.0"
HERE = Path(__file__).resolve().parent
BARCODE = re.compile(r"(?i)barcode0*(\d+)")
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


def short(name):
    return re.sub(r"(?i)[_\- ]?primers?$", "", name) or name


def load_lampdecomposer(given):
    path = Path(given) if given else HERE / "LAMPdecomposer.py"
    if not path.is_file():
        die(f"LAMPdecomposer.py not found ({path}); put it next to this script or give "
            "--lampdecomposer PATH")
    spec = importlib.util.spec_from_file_location("LAMPdecomposer", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def parse_set(text):
    """'ELE:1-6:7' -> ('ELE', [1..6], [7])"""
    def nums(part):
        out = []
        for p in part.split(","):
            lo, sep, hi = p.partition("-")
            out += list(range(int(lo), int(hi) + 1)) if sep else [int(lo)]
        return out
    try:
        name, pos, neg = text.split(":")
        return name, nums(pos), nums(neg) if neg else []
    except ValueError:
        die(f"--set {text!r}: expected NAME:POSITIVES:NEGATIVES, e.g. ELE:1-6:7")


# ============================================================================
# Reading a training primer set
# ============================================================================
def find_set(results, name):
    cands = [d for d in Path(results).iterdir() if (d / "library.tsv").is_file()
             and (d.name == name or short(d.name) == name)]
    if len(cands) != 1:
        die(f"primer set {name}: {'no' if not cands else 'more than one'} primer-set folder "
            f"named {name} or {name}_primers in {results}")
    return cands[0]


def read_layout(pdir):
    """Primer sites and named stretches from library_report.txt -> (sites, gaps)."""
    path = pdir / "library_report.txt"
    if not path.is_file():
        die(f"{path} not found")
    sites, gaps = {}, []
    for line in path.read_text().splitlines():
        if (m := SITE_LINE.match(line)) and m[1] != "region":
            sites[m[1]] = {"primer": m[2]}
        elif m := GAP_LINE.match(line):
            what = m[4].split()
            name = what[0] if what and (what[0] == "mid" or what[0].startswith("spacer")) else None
            gaps.append({"a": m[1], "b": m[2], "name": name})
    if not sites:
        die(f"could not read the primer sites from {path}")
    return sites, gaps


def sample_dirs(pdir, barcodes, role):
    """Barcode numbers -> sample folders of this primer set."""
    by_bc = defaultdict(list)
    for d in pdir.iterdir():
        if d.is_dir() and (d / "annotated_patterns.tsv").is_file() and (m := BARCODE.search(d.name)):
            by_bc[int(m[1])].append(d)
    out = []
    for bc in barcodes:
        if not by_bc.get(bc):
            die(f"{pdir.name}: no sample folder for {role} barcode{bc:02d} "
                "(with annotated_patterns.tsv)")
        if len(by_bc[bc]) > 1:
            die(f"{pdir.name}: barcode{bc:02d} has several folders: "
                + ", ".join(d.name for d in by_bc[bc]))
        out.append(by_bc[bc][0])
    return out


def pooled(dirs):
    """Observed pattern -> reads, pooled over the samples; and reads per sample."""
    reads, per = Counter(), {}
    for d in dirs:
        n = 0
        for r in read_tsv(d / "annotated_patterns.tsv"):
            reads[r["pattern"]] += int(r["reads"])
            n += int(r["reads"])
        per[d.name] = n
    return reads, per


class Converter:
    """Observed pattern of one primer set <-> base form."""

    def __init__(self, ld, sites, gaps):
        self.ld, self.sites, self.gaps = ld, sites, gaps
        self.has_mid = any(g["name"] == "mid" for g in gaps)
        self.memo = {}

    def base_form(self, pattern):
        """-> (base form, None) or (None, why not)."""
        if pattern in self.memo:
            return self.memo[pattern]
        toks = [t for t in pattern.split("-") if not t.startswith("spacer")]
        if not self.has_mid:                           # put back the stretch added to F1
            out = []
            for t in toks:
                if out and (out[-1], t) == ("F1", "B1c"):
                    out.append("mid")
                elif out and (out[-1], t) == ("B1", "F1c"):
                    out.append("midc")
                out.append(t)
            toks = out
        if not toks:
            res = (None, "spacer only")
        else:
            base = "-".join(toks)
            lib, _, _ = self.ld.build_library([("x", base)], self.sites, self.gaps)
            if lib and lib[0][1] == pattern:
                res = (base, None)
            else:
                ends = pattern.split("-")
                why = ("starts or ends inside a spacer" if ends[0].startswith("spacer")
                       or ends[-1].startswith("spacer")
                       else "stretch in an unexpected place")
                res = (None, why)
        self.memo[pattern] = res
        return res


# ============================================================================
# Workbook
# ============================================================================
FONT = Font(name="Arial", size=10)
BOLD = Font(name="Arial", size=10, bold=True)
NOTE = Font(name="Arial", size=9, italic=True, color="595959")
BOTTOM = Border(bottom=Side(style="thin"))
PCT = "0.0000%"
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


def table(ws, heads, rows, fmts, widths):
    for j, h in enumerate(heads, 1):
        put(ws, 1, j, h, font=BOLD, border=BOTTOM, align="center" if j > 1 else None)
    for r, row in enumerate(rows, 2):
        for j, v in enumerate(row, 1):
            put(ws, r, j, v, fmts[j - 1])
    for j, w in enumerate(widths, 1):
        ws.column_dimensions[L(j)].width = w
    return len(rows) + 1


def mean_formula(r, first_col, n):
    return f"=AVERAGE({L(first_col)}{r}:{L(first_col + n - 1)}{r})"


# ============================================================================
def main():
    ap = argparse.ArgumentParser(prog="LampTrainLibrary", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("results", metavar="FOLDER", help="LAMPdecomposer output folder")
    ap.add_argument("--set", action="append", metavar="NAME:POS:NEG",
                    help="a training primer set and its positive / negative barcodes "
                         "(repeat; default: ELE:1-6:7 and MAM:8-11:12)")
    ap.add_argument("--size", type=int, default=600, metavar="N",
                    help="patterns in the trained library, base library included (default: 600)")
    ap.add_argument("--base", metavar="TXT",
                    help="base library kept as IDs 1.. and never removed (default: "
                         "LAMPdecomposer's built-in 48)")
    ap.add_argument("--neg-min-reads", type=int, default=1, metavar="N",
                    help="reads a pattern needs in a negative control to count as a primer "
                         "dimer (default: 1)")
    ap.add_argument("--min-monomers", type=int, default=3, metavar="N",
                    help="leave out patterns with fewer monomers (default: 3)")
    ap.add_argument("--outdir", metavar="DIR", help="output folder (default: the results folder)")
    ap.add_argument("--lampdecomposer", metavar="PATH",
                    help="LAMPdecomposer.py (default: next to this script)")
    ap.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    args = ap.parse_args()

    ld = load_lampdecomposer(args.lampdecomposer)
    base = ld.read_base(args.base) if args.base else [(str(i), p) for i, p in ld.BASE_LIBRARY]
    base_set = {p for _, p in base}
    if args.size <= len(base):
        die(f"--size {args.size} is not larger than the base library ({len(base)} patterns)")
    specs = [parse_set(s) for s in (args.set or ["ELE:1-6:7", "MAM:8-11:12"])]

    # ---- per training set: pooled positives, negatives, base forms ----------
    sets, sample_rows = [], []
    for name, pos_bc, neg_bc in specs:
        pdir = find_set(args.results, name)
        conv = Converter(ld, *read_layout(pdir))
        pos_dirs = sample_dirs(pdir, pos_bc, "positive")
        neg_dirs = sample_dirs(pdir, neg_bc, "negative")
        reads, per = pooled(pos_dirs)
        neg, per_neg = pooled(neg_dirs)
        total = sum(reads.values())
        if not total:
            die(f"{pdir.name}: the positive samples have no reads")
        sets.append({"name": pdir.name, "short": short(pdir.name), "conv": conv, "reads": reads,
                     "total": total, "neg": neg, "neg_total": sum(neg.values())})
        sample_rows += [(pdir.name, n, "positive", per[n]) for n in sorted(per, key=natural_key)]
        sample_rows += [(pdir.name, n, "negative", per_neg[n]) for n in sorted(per_neg, key=natural_key)]
        print(f"{pdir.name}: {len(pos_dirs)} positives ({total:,} reads, {len(reads):,} patterns), "
              f"{len(neg_dirs)} negative(s) ({sum(neg.values()):,} reads, {len(neg):,} patterns)")
    S = len(sets)

    # ---- units: base forms (shared across sets) and patterns that do not convert
    units = defaultdict(lambda: {"reads": [0] * S, "pct": [0.0] * S, "neg": [0] * S,
                                 "seen": [[] for _ in range(S)]})
    other = []                                         # not convertible / too short
    for k, s in enumerate(sets):
        for p, n in s["reads"].items():
            bf, why = s["conv"].base_form(p)
            if bf is None:
                other.append((k, p, n, f"not convertible: {why}"))
                continue
            if len(bf.split("-")) < args.min_monomers:
                other.append((k, p, n, f"too short (< {args.min_monomers} monomers)"))
                continue
            u = units[bf]
            u["reads"][k] += n
            u["pct"][k] += n / s["total"]
            u["seen"][k].append(p)
        for p, n in s["neg"].items():
            if n < args.neg_min_reads:
                continue
            bf, _ = s["conv"].base_form(p)
            if bf is not None and bf in units:
                units[bf]["neg"][k] += n
            elif bf is not None:
                units[bf]["neg"][k] += n               # in a negative only: never a candidate
    for u in units.values():
        u["mean"] = statistics.fmean(u["pct"])

    # ---- status of every unit, and the library ------------------------------
    library = list(base)
    learned = sorted((bf for bf, u in units.items() if bf not in base_set and sum(u["reads"])),
                     key=lambda bf: (-units[bf]["mean"], bf))
    removed = []
    for bf in learned:
        u = units[bf]
        if any(u["neg"]):
            u["status"] = "primer dimer: in " + ", ".join(sets[k]["short"] + " negative"
                                                         for k in range(S) if u["neg"][k])
            removed.append(bf)
        elif len(library) < args.size:
            library.append((str(len(library) + 1), bf))
            u["status"] = "learned"
        else:
            u["status"] = "below the cut-off"
    lib_id = {p: i for i, p in library}
    for bf, u in units.items():
        if bf in base_set:
            u["status"] = "base library" + (" (also in " + ", ".join(
                sets[k]["short"] + " negative" for k in range(S) if u["neg"][k]) + "; kept)"
                if any(u["neg"]) else "")
    cutoff = units[library[-1][1]]["mean"] if len(library) > len(base) else None
    ties = sum(1 for bf in learned if units[bf].get("status") == "below the cut-off"
               and units[bf]["mean"] == cutoff)

    # ---- write ----------------------------------------------------------------
    outdir = Path(args.outdir) if args.outdir else Path(args.results)
    outdir.mkdir(parents=True, exist_ok=True)
    stem = f"base_library_{args.size}"
    lib_path = outdir / f"{stem}.txt"
    trained = " ".join(s["name"] for s in sets)
    with open(lib_path, "w") as fh:
        fh.write(f"# {stem}: {len(base)} base patterns + {len(library) - len(base)} learned "
                 f"from {', '.join(s['short'] for s in sets)} (LampTrainLibrary {__version__})\n")
        fh.write(f"# trained on: {trained}\n")
        fh.writelines(f"{i}\t{p}\n" for i, p in library)

    wb = Workbook()
    ws = wb.active
    ws.title = "Library"
    heads = ["ID", "Pattern (base form)", "Source", "Mean prevalence"]
    heads += [f"{s['short']} prevalence" for s in sets] + [f"{s['short']} reads" for s in sets]
    heads += [f"{s['short']} negative reads" for s in sets]
    rows = []
    for r, (i, p) in enumerate(library, 2):
        u = units.get(p)
        rows.append([int(i) if i.isdigit() else i, p, "base library" if p in base_set else "learned",
                     mean_formula(r, 5, S)]
                    + ([x for x in u["pct"]] + u["reads"] + u["neg"] if u else [0.0] * S + [0] * 2 * S))
    last = table(ws, heads, rows, [INT, None, None, PCT] + [PCT] * S + [INT] * 2 * S,
                 [7, 70, 13, 14] + [14] * 3 * S)
    notes(ws, last + 2, f"{stem}: the trained base library", [
        f"IDs 1-{len(base)}: the base library ({'built-in' if not args.base else args.base}); "
        f"IDs {len(base) + 1}-{len(library)}: learned patterns, most prevalent first.",
        "Prevalence in a primer set = reads of the pattern / all decomposed reads of its pooled "
        "positive samples; Mean prevalence = mean over the training primer sets (0 where not seen).",
        "Base form: spacer names removed, mid / midc written at every F1-B1c / B1-F1c junction; "
        "LAMPdecomposer adapts it to each target.",
        f"Training primer sets: {', '.join(s['name'] for s in sets)}; patterns seen in their "
        f"negative controls (>= {args.neg_min_reads} read) were removed, except base-library ones.",
        f"Written to {lib_path}."])

    ws = wb.create_sheet("Patterns")
    heads = ["Pattern (base form)", "Status", "ID in library", "Mean prevalence"]
    heads += [f"{s['short']} prevalence" for s in sets] + [f"{s['short']} reads" for s in sets]
    heads += [f"{s['short']} negative reads" for s in sets] + [f"{s['short']} observed as" for s in sets]
    rows = []
    allu = sorted(((bf, u) for bf, u in units.items() if sum(u["reads"])),
                  key=lambda kv: (-kv[1]["mean"], kv[0]))
    for r, (bf, u) in enumerate(allu, 2):
        rid = lib_id.get(bf, "")
        rows.append([bf, u["status"], int(rid) if str(rid).isdigit() else rid, mean_formula(r, 5, S)]
                    + u["pct"] + u["reads"] + u["neg"] + ["; ".join(x[:3]) for x in u["seen"]])
    for k, p, n, why in sorted(other, key=lambda x: -x[2] / sets[x[0]]["total"]):
        pct = [0.0] * S
        pct[k] = n / sets[k]["total"]
        rd = [0] * S
        rd[k] = n
        seen = [""] * S
        seen[k] = p
        rows.append(["", why, "", mean_formula(len(rows) + 2, 5, S)] + pct + rd + [""] * S + seen)
    last = table(ws, heads, rows, [None, None, INT, PCT] + [PCT] * S + [INT] * 2 * S + [None] * S,
                 [60, 34, 10, 14] + [14] * 3 * S + [60] * S)
    notes(ws, last + 2, "Every pattern seen in the pooled positive samples", [
        "Status: base library = IDs 1-48 (never removed); learned = in the trained library; "
        "below the cut-off = not among the most prevalent; primer dimer = seen in a training "
        "set's negative control, removed; not convertible = cannot be written in base form so "
        "that LAMPdecomposer gives it back (e.g. starts or ends inside a spacer); too short = "
        f"fewer than {args.min_monomers} monomers.",
        "Observed as: the pattern as read in that primer set (up to 3 forms). Patterns that are "
        "not convertible or too short have no base form; they are listed under the primer set "
        "they were seen in."])

    ws = wb.create_sheet("Samples")
    last = table(ws, ["Primer set", "Sample", "Role", "Decomposed reads"],
                 [list(r) for r in sample_rows], [None, None, None, INT], [14, 18, 10, 16])
    notes(ws, last + 2, "Samples used for training", [
        "Positive samples are pooled per primer set; negative controls are used only to find "
        "primer dimers."])
    xlsx = outdir / f"training_{args.size}.xlsx"
    wb.calculation.fullCalcOnLoad = True
    wb.save(xlsx)

    # ---- console summary --------------------------------------------------------
    st = Counter(u["status"].split(":")[0].split(" (")[0] for u in units.values() if sum(u["reads"]))
    print(f"\nBase forms seen in the positives: {sum(st.values()):,}")
    for k, v in st.most_common():
        print(f"  {k:<20} {v:>7,}")
    print(f"Patterns not convertible or too short: {len(other):,}")
    for s in sets:
        kept = [bf for bf, u in units.items() if bf in base_set and u["neg"][sets.index(s)]]
        if kept:
            print(f"{s['short']} negative: {len(kept)} base-library pattern(s) found, kept "
                  f"(IDs {', '.join(str(lib_id[b]) for b in sorted(kept, key=lambda b: int(lib_id[b])))})")
    print(f"Primer dimers removed: {len(removed):,}")
    if len(library) < args.size:
        print(f"WARNING: only {len(library)} patterns available; the library is smaller than {args.size}")
    elif ties:
        print(f"NOTE: {ties} pattern(s) below the cut-off have the same prevalence as the last "
              "one included (ties broken alphabetically)")
    print(f"\nLibrary : {lib_path}  ({len(library)} patterns: {len(base)} base + "
          f"{len(library) - len(base)} learned)")
    print(f"Report  : {xlsx}")


if __name__ == "__main__":
    main()
