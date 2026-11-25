#!/usr/bin/env python3
"""
LAMPdecomposer - decompose LAMP nanopore reads into primer-region monomers.

From a LAMP target and its primers, LAMPdecomposer builds the monomer set
(monomers.fa) and the library of expected amplicon patterns (library.tsv),
then runs StringDecomposer on every sequencing file with those monomers.

Steps
  1. Primers: F3, F2, F1c, B1c, B2, B3 (required) and LF, LB (optional), in the
     orientation they are ordered. FIP / BIP may replace F1c + F2 / B1c + B2;
     they are split where the 3' part stops matching the target.
     IUPAC degenerate bases are allowed (each version becomes a monomer).
  2. Every primer site is located on the target (F3 ... B3c):
         F3 - F2 - LFc - F1 - B1c - LB - B2c - B3c
     A stretch between two neighbouring sites of up to --max-absorb nt is added
     to one primer (never to F2, B1c, B2 or the FIP/BIP junctions); a longer
     one becomes its own monomer: "mid" between F1 and B1c, otherwise
     "spacer", "spacer2", ...
  3. monomers.fa and library.tsv are written to the primer set's folder. library.tsv
     holds the base library adapted to this target ('ID<TAB>pattern'); IDs are
     the base library numbers, so they mean the same structure for every target.
  4. Each input file (FASTA or FASTQ, optionally .gz) is decomposed with
     StringDecomposer into <output>/<primer set>/<file name>/final_decomposition.tsv.
     In an --input folder, files whose name contains "primer", "target" or
     "monomer" are skipped (name such files explicitly to include them).
     FASTQ is converted to a temporary FASTA first. The large side files
     (*_alt.tsv, *_raw.tsv) are deleted.
  5. Each read becomes a pattern: its monomer hits in order, primer versions
     merged (F1c.v2 -> F1c) and reverse complements written with c (F3' -> F3c).
     A read is "explained" when its pattern is exactly a library.tsv pattern.
     With --filter-length, reads with fewer monomers than the shortest library
     pattern or more than the longest are left out (they can never match), and
     percentages are out of the remaining reads.

Output
  Each primer set gets its own folder, named after the primers file
  (--primers ELE_primers.fasta -> <output>/ELE_primers/), so several primer sets
  can share one output folder:
  <output>/<primer set>/
    monomers.fa  library.tsv  library_report.txt
    summary.tsv                  one row per sample in the folder (this run's and earlier
                                 runs'): total reads (raw file), total reads (size
                                 filtered), reads explained by the library,
                                 % filtered reads explained, % of predicted sequences found
    <sample>/                    one per input file (barcode01.fastq -> barcode01/)
      final_decomposition.tsv    StringDecomposer result
      raw_reads.txt              number of reads in the raw file
      summary.txt                report: explained and unexplained patterns,
                                 library patterns found, % explained
      explained_patterns.tsv     explained patterns, grouped by generic pattern
      unexplained_patterns.tsv   unexplained patterns, grouped by generic pattern
      annotated_patterns.tsv     every observed pattern, one row each
      stringdecomposer.log  monomers.fa (copy used)
  Generic pattern = mid / spacer names removed (F1c-F2-LFc-F1-mid-B1c ->
  F1c-F2-LFc-F1-B1c); a '+' marks a read that starts or ends inside a stretch.
  Size filtered (summary.tsv, always applied there) = reads whose number of
  monomers lies between the shortest and longest library pattern; reads with no
  monomer hit count as too short. A predicted sequence is "found" when at least
  one read matches that library pattern exactly.

Samples that already have final_decomposition.tsv made with the same monomers
are not decomposed again (unless --force is given), so an interrupted run can
simply be started again; changing the primers or target redoes every sample.
The analysis (step 5) is always redone, so --filter-length can be switched on
or off without re-running StringDecomposer.

Base library file (--base)
  One pattern per line, optionally preceded by an ID ('12  B1c-B2-LBc'),
  separated by a tab or spaces. Lines starting with # are ignored. Region names:
  F3 F2 LFc F1 B1c LB B2c B3c, their complements (F3c F2c LF F1c B1 LBc B2 B3)
  and mid / midc.

Examples
  python LAMPdecomposer.py --primers primers.fasta --target target.fasta --input reads/
  python LAMPdecomposer.py --primers primers.fasta --target target.fasta \\
      --input barcode01.fastq barcode02.fastq --output run1 --threads 16
  python LAMPdecomposer.py --primers primers.fasta --target target.fasta \\
      --input reads/ --base base_library.txt --filter-length
"""

import argparse
import gzip
import itertools
import re
import shutil
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

__version__ = "1.0.0"

# ============================================================================
# Base library: amplicon structures in leading-strand region names (ID, pattern).
# mid / midc sit between F1 and B1c; they are removed when that stretch is short
# enough to be added to F1. Spacers are inserted per target.
# ============================================================================
BASE_LIBRARY = [
    ( 1, "F1c-F2-LFc-F1-mid-B1c-LB-B2c-B1"),
    ( 2, "B1c-B2-LBc-B1-midc-F1c-LF-F2c-F1"),
    ( 3, "F1c-F2-LFc-F1-mid-B1c-LB-B2c-B1-midc-F1c-LF-F2c-F1"),
    ( 4, "B1c-B2-LBc-B1-midc-F1c-LF-F2c-F1-mid-B1c-LB-B2c-B1"),
    ( 5, "LF-F2c-F1"),
    ( 6, "LB-B2c-B1"),
    ( 7, "F1c-F2-LFc-F1-mid-B1c-LB-B2c-B1-midc-F1c-F2-LFc-F1-mid-B1c-LB-B2c-B1"),
    ( 8, "B1c-B2-LBc-B1-midc-F1c-LF-F2c-F1-mid-B1c-B2-LBc-B1-midc-F1c-LF-F2c-F1"),
    ( 9, "F1c-F2-LFc-F1-mid-B1c-LB-B2c-B1-midc-F1c-LF-F2c-F1-mid-B1c-B2-LBc-B1-midc-F1c-LF-F2c-F1"),
    (10, "B1c-B2-LBc-B1-midc-F1c-LF-F2c-F1-mid-B1c-LB-B2c-B1-midc-F1c-F2-LFc-F1-mid-B1c-LB-B2c-B1"),
    (11, "F1c-F2-LFc-F1-mid-B1c-B2-LBc-B1-midc-F1c-LF-F2c-F1"),
    (12, "B1c-B2-LBc-B1-midc-F1c-F2-LFc-F1-mid-B1c-LB-B2c-B1"),
    (13, "F1c-F2-LFc"),
    (14, "B1c-B2-LBc"),
    (15, "F1c-F2-LFc-F1-mid-B1c-LB-B2c-B1-midc-F1c-F2-LFc-F1-mid-B1c-B2-LBc-B1-midc-F1c-LF-F2c-F1"),
    (16, "B1c-B2-LBc-B1-midc-F1c-LF-F2c-F1-mid-B1c-B2-LBc-B1-midc-F1c-F2-LFc-F1-mid-B1c-LB-B2c-B1"),
    (17, "LB-B2c-B1-midc-F1c-F2-LFc-F1-mid-B1c-B2-LBc-B1-midc-F1c-LF-F2c-F1"),
    (18, "LF-F2c-F1-mid-B1c-B2-LBc-B1-midc-F1c-F2-LFc-F1-mid-B1c-LB-B2c-B1"),
    (19, "F1c-F2-LFc-F1-mid-B1c-B2-LBc-B1-midc-F1c-LF-F2c-F1-mid-B1c-LB-B2c-B1-midc-F1c-LF-F2c-F1"),
    (20, "B1c-B2-LBc-B1-midc-F1c-F2-LFc-F1-mid-B1c-LB-B2c-B1-midc-F1c-LF-F2c-F1-mid-B1c-LB-B2c-B1"),
    (21, "LB-B2c-B1-midc-F1c-LF-F2c-F1"),
    (22, "LF-F2c-F1-mid-B1c-LB-B2c-B1"),
    (23, "LF-F2c-F1-mid-B1c-B2-LBc-B1-midc-F1c-LF-F2c-F1"),
    (24, "LB-B2c-B1-midc-F1c-F2-LFc-F1-mid-B1c-LB-B2c-B1"),
    (25, "F1c-F2-LFc-F1-mid-B1c-LB-B2c-B1-midc-F1c-LF-F2c-F1-mid-B1c-B2-LBc"),
    (26, "B1c-B2-LBc-B1-midc-F1c-LF-F2c-F1-mid-B1c-LB-B2c-B1-midc-F1c-F2-LFc"),
    (27, "F1c-F2-LFc-F1-mid-B1c-B2-LBc-B1-midc-F1c-F2-LFc-F1-mid-B1c-LB-B2c-B1-midc-F1c-LF-F2c-F1"),
    (28, "B1c-B2-LBc-B1-midc-F1c-F2-LFc-F1-mid-B1c-B2-LBc-B1-midc-F1c-LF-F2c-F1-mid-B1c-LB-B2c-B1"),
    (29, "B1c-B2-LBc-B1-midc-F1c-F2-LFc-F1-mid-B1c-LB-B2c-B1-midc-F1c-LF-F2c-F1"),
    (30, "F1c-F2-LFc-F1-mid-B1c-B2-LBc-B1-midc-F1c-LF-F2c-F1-mid-B1c-LB-B2c-B1"),
    (31, "F1c-F2-LFc-F1-mid-B1c-B2-LBc"),
    (32, "B1c-B2-LBc-B1-midc-F1c-F2-LFc"),
    (33, "LB-B2c-B1-midc-F1c-LF-F2c-F1-mid-B1c-B2-LBc"),
    (34, "LF-F2c-F1-mid-B1c-LB-B2c-B1-midc-F1c-F2-LFc"),
    (35, "F1c-F2-LFc-F1-mid-B1c-LB-B2c-B1-midc-F1c-F2-LFc"),
    (36, "B1c-B2-LBc-B1-midc-F1c-LF-F2c-F1-mid-B1c-B2-LBc"),
    (37, "LF-F2c-F1-mid-B1c-LB-B2c-B1-midc-F1c-LF-F2c-F1"),
    (38, "LB-B2c-B1-midc-F1c-LF-F2c-F1-mid-B1c-LB-B2c-B1"),
    (39, "B1c-B2-LBc-B1-midc-F1c-LF-F2c-F1-mid-B1c-LB-B2c-B1-midc-F1c-LF-F2c-F1"),
    (40, "F1c-F2-LFc-F1-mid-B1c-LB-B2c-B1-midc-F1c-LF-F2c-F1-mid-B1c-LB-B2c-B1"),
    (41, "LB-B2c-B1-midc-F1c-F2-LFc-F1-mid-B1c-B2-LBc"),
    (42, "LF-F2c-F1-mid-B1c-B2-LBc-B1-midc-F1c-F2-LFc"),
    (43, "F1c-F2-LFc-F1-mid-B1c-B2-LBc-B1-midc-F1c-F2-LFc"),
    (44, "B1c-B2-LBc-B1-midc-F1c-F2-LFc-F1-mid-B1c-B2-LBc"),
    (45, "F1c-F2-LFc-F1-mid-B1c-B2-LBc-B1-midc-F1c-F2-LFc-F1-mid-B1c-LB-B2c-B1"),
    (46, "B1c-B2-LBc-B1-midc-F1c-F2-LFc-F1-mid-B1c-B2-LBc-B1-midc-F1c-LF-F2c-F1"),
    (47, "LF-F2c-F1-mid-B1c-B2-LBc"),
    (48, "LB-B2c-B1-midc-F1c-F2-LFc"),
]

# primer -> (leading-strand region it marks, primer is that region's reverse complement?, required?)
PRIMERS = {
    "F3":  ("F3",  False, True),
    "F2":  ("F2",  False, True),
    "LF":  ("LFc", True,  False),
    "F1c": ("F1",  True,  True),
    "B1c": ("B1c", False, True),
    "LB":  ("LB",  False, False),
    "B2":  ("B2c", True,  True),
    "B3":  ("B3c", True,  True),
}
# full inner primer -> (5' part, 3' part, does the 3' part copy the reverse strand?)
COMPOUND = {"FIP": ("F1c", "F2", False), "BIP": ("B1c", "B2", True)}

# Which region takes a short stretch between two neighbouring sites.
ABSORB_INTO = {
    ("F3", "F2"):   "F3",     # F3 3' end
    ("F2", "LFc"):  "LFc",    # LF 3' end
    ("LFc", "F1"):  "LFc",    # LF 5' end
    ("F1", "B1c"):  "F1",     # F1c 5' end
    ("B1c", "LB"):  "LB",     # LB 5' end
    ("LB", "B2c"):  "LB",     # LB 3' end
    ("B2c", "B3c"): "B3c",    # B3 3' end
    ("F2", "F1"):   "F2",     # no LF: F2 3' end (F1 would put it at the FIP junction)
    ("B1c", "B2c"): None,     # no LB: both ends form the BIP junction -> named spacer
}

LEADING_ORDER = ["F3", "F2", "LFc", "F1", "B1c", "LB", "B2c", "B3c"]
MONOMER_ORDER = ["F3", "B3", "F1c", "F2", "B1c", "B2", "LF", "LB"]
MIN_ANCHOR = 10            # shortest 3' stretch accepted as F2 / B2 when splitting FIP / BIP
MAX_VARIANTS = 4096        # most versions one degenerate primer may expand to

IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "AG", "Y": "CT", "S": "CG",
         "W": "AT", "K": "GT", "M": "AC", "B": "CGT", "D": "AGT", "H": "ACT",
         "V": "ACG", "N": "ACGT"}
COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")

# StringDecomposer
DECOMP = "final_decomposition.tsv"
RAW_COUNT = "raw_reads.txt"        # reads in the sample's raw file (kept for later runs)
DELETE_AFTER = ["final_decomposition_alt.tsv", "final_decomposition_raw.tsv",
                "analyze_decomposition_alt.tsv", "analyze_decomposition_raw.tsv"]
FASTA_EXT = (".fasta", ".fa", ".fna", ".fas")
FASTQ_EXT = (".fastq", ".fq")
READ_EXT = tuple(e + z for e in FASTA_EXT + FASTQ_EXT for z in ("", ".gz"))
NOT_READS = re.compile(r"(?i)primer|target|monomer")   # file names skipped inside --input folders


def die(msg):
    sys.exit(f"ERROR: {msg}")


# ============================================================================
# Sequences and input files
# ============================================================================
def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def comp_name(name):
    """F1 <-> F1c, spacer <-> spacerc, mid <-> midc."""
    return name[:-1] if name.endswith("c") else name + "c"


def clean(seq, what):
    seq = "".join(seq.split()).upper().replace("U", "T")
    if not seq:
        die(f"{what} is empty")
    bad = set(seq) - set(IUPAC)
    if bad:
        die(f"{what} contains non-nucleotide characters: {''.join(sorted(bad))}")
    return seq


def compatible(a, b):
    return bool(set(IUPAC[a]) & set(IUPAC[b]))


def read_target(path):
    """Single-record FASTA (or plain sequence) running F3 -> B3c."""
    lines = Path(path).read_text().splitlines()
    if sum(l.startswith(">") for l in lines) > 1:
        die(f"{path} has more than one sequence; give only the target (F3 -> B3c)")
    return clean("".join(l for l in lines if not l.startswith(">")), f"target {path}")


def read_primers(path):
    """FASTA (>name / sequence) or one 'name sequence' pair per line."""
    primers, name = {}, None
    for line in Path(path).read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        if line.startswith(">"):
            name = line[1:].split()[0]
            primers[name] = ""
        elif name is not None:
            primers[name] += line
        else:
            parts = line.split()
            if len(parts) != 2:
                die(f"cannot read primer line in {path}: {line!r}")
            primers[parts[0]] = parts[1]
    unknown = set(primers) - set(PRIMERS) - set(COMPOUND)
    if unknown:
        die(f"unknown primer names in {path}: {', '.join(sorted(unknown))} "
            f"(expected {', '.join([*PRIMERS, *COMPOUND])})")
    for name, (p5, p3, _) in COMPOUND.items():
        if name in primers and (p5 in primers or p3 in primers):
            die(f"{path}: give either {name} or {p5} + {p3}, not both")
    return primers


def read_base(path):
    """Base library file: 'pattern' or 'ID pattern' per line (tab or spaces)."""
    base, ids = [], set()
    lines = [l.strip() for l in Path(path).read_text().splitlines()
             if l.strip() and not l.lstrip().startswith("#")]
    for n, line in enumerate(lines, 1):
        parts = line.split()
        if len(parts) == 1:
            pid, pattern = str(n), parts[0]
        elif len(parts) == 2:
            pid, pattern = parts
        else:
            die(f"base library {path}, line {line!r}: expected 'pattern' or 'ID pattern'")
        if pid in ids:
            die(f"base library {path}: ID {pid} is used twice")
        ids.add(pid)
        base.append((pid, pattern))
    if not base:
        die(f"base library {path} has no patterns")
    return base


# ============================================================================
# Primer sites, stretches, monomers and library
# ============================================================================
def locate(seq, site):
    """Best position of an IUPAC site in seq -> (start, mismatches, number of equally good hits)."""
    sets = [set(IUPAC[b]) for b in site]
    best, hits = None, []
    for i in range(len(seq) - len(site) + 1):
        mm = sum(not (set(IUPAC[seq[i + j]]) & s) for j, s in enumerate(sets))
        if best is None or mm < best:
            best, hits = mm, [i]
        elif mm == best:
            hits.append(i)
    if best is None:
        return None, None, 0
    return hits[0], best, len(hits)


def split_compound(name, primer, target, notes):
    """Split FIP / BIP: the longest stretch matching the target from the 3' end
    is F2 / B2, the rest (from the first mismatch) is F1c / B1c."""
    p5, p3, rev3 = COMPOUND[name]
    primer = clean(primer, name)
    s3 = revcomp(target) if rev3 else target           # strand the 3' part copies
    s5 = target if rev3 else revcomp(target)           # strand the 5' part copies

    best, n_best = 0, 0
    for end in range(1, len(s3) + 1):
        run = 0
        while run < len(primer) and run < end and compatible(primer[-1 - run], s3[end - 1 - run]):
            run += 1
        if run > best:
            best, n_best = run, 1
        elif run == best and run:
            n_best += 1
    if best < MIN_ANCHOR:
        die(f"the 3' end of {name} does not match the target (longest match {best} nt, "
            f"need {MIN_ANCHOR}); check it, or give {p5} and {p3} separately")
    if best == len(primer):
        die(f"the whole {name} matches the target as one stretch; give {p5} and {p3} separately")

    part5, part3 = primer[:-best], primer[-best:]
    notes.append(f"{name} split: {p5} = {part5} ({len(part5)} nt) | {p3} = {part3} ({len(part3)} nt)")
    if n_best > 1:
        notes.append(f"  WARNING: the {p3} part matches {n_best} places equally well")
    q, mm, _ = locate(s5, part5)
    if mm:
        notes.append(f"  WARNING: {p5} matches the target only with {mm} mismatch(es); if the "
                     f"target differs inside {p3} the split is wrong - give {p5} and {p3} separately")
    else:
        j = 0
        while j < len(part3) - 1 and q + len(part5) + j < len(s5) \
                and compatible(part3[j], s5[q + len(part5) + j]):
            j += 1
        if j:
            notes.append(f"  NOTE: the first {j} nt of {p3} also match next to {p5}; "
                         f"kept the first-mismatch split")
    return part5, part3


def find_sites(target, primers, max_mm, notes):
    """Leading-strand region -> {start, end, primer, mm}."""
    sites = {}
    for pname, (region, is_rc, required) in PRIMERS.items():
        if not primers.get(pname):
            if required:
                die(f"primer {pname} is missing (or give FIP / BIP)")
            continue
        site = revcomp(primers[pname]) if is_rc else primers[pname]
        start, mm, n = locate(target, site)
        if start is None or mm > max_mm:
            die(f"{pname} not found in the target"
                + (f" (best match has {mm} mismatches)" if mm is not None else "")
                + "; check the primer, and that the target runs F3 -> B3c")
        if n > 1:
            notes.append(f"WARNING: {pname} matches {n} places equally well; using the first")
        sites[region] = {"start": start, "end": start + len(site), "primer": pname, "mm": mm}
    return sites


def name_stretches(target, sites, max_absorb, notes):
    """Stretch between each pair of neighbouring sites: added to a primer
    ('into') when short enough, otherwise named mid / spacer / spacer2 ..."""
    order = sorted(sites, key=lambda r: sites[r]["start"])
    expected = [r for r in LEADING_ORDER if r in sites]
    if order != expected:
        notes.append(f"WARNING: primer sites are not in the usual order ({'-'.join(expected)}); "
                     f"found {'-'.join(order)}")
    gaps, n_spacer = [], 0
    for a, b in zip(order, order[1:]):
        s, e = sites[a]["end"], sites[b]["start"]
        seq = target[s:e] if e > s else ""
        name = into = None
        if seq:
            into = ABSORB_INTO.get((a, b))
            if into is not None and len(seq) > max_absorb:
                into = None
            if into is None:
                if (a, b) == ("F1", "B1c"):
                    name = "mid"
                else:
                    n_spacer += 1
                    name = "spacer" if n_spacer == 1 else f"spacer{n_spacer}"
        gaps.append({"a": a, "b": b, "len": e - s, "seq": seq, "name": name, "into": into})
    return order, gaps


def extensions(gaps):
    """Leading-strand region -> (bases added 5' of it, bases added 3' of it)."""
    ext = {}
    for g in gaps:
        if g["into"]:
            pre, post = ext.get(g["into"], ("", ""))
            if g["into"] == g["a"]:                    # stretch lies 3' of the region
                post += g["seq"]
            else:                                      # stretch lies 5' of the region
                pre = g["seq"] + pre
            ext[g["into"]] = (pre, post)
    return ext


def extend_primer(pname, seq, ext):
    """Primer plus its absorbed stretches, in the primer's own orientation."""
    region, is_rc, _ = PRIMERS[pname]
    pre, post = ext.get(region, ("", ""))
    return revcomp(post) + seq + revcomp(pre) if is_rc else pre + seq + post


def expand(seq):
    """All concrete versions of a degenerate sequence, in a stable order."""
    choices = [sorted(IUPAC[b]) for b in seq]
    n = 1
    for c in choices:
        n *= len(c)
    if n > MAX_VARIANTS:
        die(f"{seq} expands to {n} versions (limit {MAX_VARIANTS})")
    return ["".join(v) for v in itertools.product(*choices)]


def build_monomers(primers, gaps):
    """FASTA text: extended primers (NAME.v1, .v2 ... for degenerate ones), then named stretches."""
    ext, out = extensions(gaps), []
    for pname in MONOMER_ORDER:
        if not primers.get(pname):
            continue
        versions = expand(extend_primer(pname, primers[pname], ext))
        for i, v in enumerate(versions, 1):
            out.append(f">{pname}{f'.v{i}' if len(versions) > 1 else ''}\n{v}\n")
    for g in sorted((g for g in gaps if g["name"]), key=lambda g: g["name"] != "mid"):
        out.append(f">{g['name']}\n{g['seq']}\n")
    return "".join(out)


def build_library(base, sites, gaps):
    """Adapt the base library to this target -> ([(id, pattern)], dropped ids, merged ids)."""
    known = set(LEADING_ORDER) | {comp_name(r) for r in LEADING_ORDER} | {"mid", "midc"}
    for pid, pattern in base:
        bad = [t for t in pattern.split("-") if t not in known]
        if bad:
            die(f"base library pattern {pid} has unknown region(s) {', '.join(bad)}: {pattern}")

    missing = set()                                    # regions of absent loop primers
    for region, _, required in PRIMERS.values():
        if not required and region not in sites:
            missing |= {region, comp_name(region)}
    has_mid = any(g["name"] == "mid" for g in gaps)
    insert = {}                                        # neighbouring regions -> spacer between them
    for g in gaps:
        if g["name"] and g["name"] != "mid":
            insert[(g["a"], g["b"])] = g["name"]
            insert[(comp_name(g["b"]), comp_name(g["a"]))] = comp_name(g["name"])

    library, dropped, merged, seen = [], [], [], {}
    for pid, pattern in base:
        toks = pattern.split("-")
        if toks[0] in missing or toks[-1] in missing:
            dropped.append(pid)
            continue
        toks = [t for t in toks if t not in missing and (has_mid or t not in ("mid", "midc"))]
        out = [toks[0]]
        for a, b in zip(toks, toks[1:]):
            if (a, b) in insert:
                out.append(insert[(a, b)])
            out.append(b)
        pattern = "-".join(out)
        if pattern in seen:
            merged.append((pid, seen[pattern]))
            continue
        seen[pattern] = pid
        library.append((pid, pattern))
    return library, dropped, merged


def prepare(args, out_dir):
    """Steps 1-3: write monomers.fa, library.tsv and library_report.txt.
    Returns (monomers.fa path, library [(id, pattern)])."""
    notes = []
    target = read_target(args.target)
    primers = read_primers(args.primers)
    for name in COMPOUND:
        if name in primers:
            p5, p3 = COMPOUND[name][:2]
            primers[p5], primers[p3] = split_compound(name, primers.pop(name), target, notes)
    primers = {k: clean(v, f"primer {k}") for k, v in primers.items()}
    base = read_base(args.base) if args.base else [(str(i), p) for i, p in BASE_LIBRARY]

    sites = find_sites(target, primers, args.max_mismatches, notes)
    order, gaps = name_stretches(target, sites, args.max_absorb, notes)
    library, dropped, merged = build_library(base, sites, gaps)
    monomers = build_monomers(primers, gaps)

    mono_path = out_dir / "monomers.fa"
    mono_path.write_text(monomers)
    (out_dir / "library.tsv").write_text("".join(f"{i}\t{p}\n" for i, p in library))

    # report
    rep = [f"LAMPdecomposer {__version__}",
           f"Target : {args.target} ({len(target)} nt)",
           f"Primers: {args.primers}",
           f"Library: {args.base or 'built-in base library'}"]
    rep += ["", *notes] if notes else []
    rep += ["", f"{'region':<8}{'primer':<8}{'position':>12}{'mismatches':>12}"]
    for r in order:
        s = sites[r]
        rep.append(f"{r:<8}{s['primer']:<8}{s['start'] + 1:>6}-{s['end']:<5}{s['mm']:>12}")
    before, after = sites[order[0]]["start"], len(target) - sites[order[-1]]["end"]
    if before or after:
        rep.append(f"(target outside {order[0]}...{order[-1]} is ignored: {before} nt before, "
                   f"{after} nt after)")
    rep += ["", f"Stretches between sites (<= {args.max_absorb} nt added to a primer, longer ones named):"]
    for g in gaps:
        what = (f"{g['name']} ({g['seq']})" if g["name"] else
                f"added to {g['into']} ({g['seq']})" if g["into"] else
                "overlap" if g["len"] < 0 else "-")
        rep.append(f"  {g['a']:>4} | {g['b']:<4} {g['len']:>4} nt  {what}")
    n_mono = monomers.count(">")
    rep += ["", f"monomers.fa : {n_mono} sequences",
            f"library.tsv : {len(library)} patterns"]
    if dropped:
        rep.append(f"  dropped (need a missing loop primer): {', '.join(dropped)}")
    if merged:
        rep.append("  merged into a lower ID once the missing loop primer is removed: "
                   + ", ".join(f"{p}->{k}" for p, k in merged))
    text = "\n".join(rep) + "\n"
    (out_dir / "library_report.txt").write_text(text)
    print(text)
    return mono_path, library


# ============================================================================
# Reads and StringDecomposer
# ============================================================================
def natural_key(path):
    return [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", path.name)]


def sample_name(path):
    name = path.name
    for e in sorted(READ_EXT, key=len, reverse=True):
        if name.lower().endswith(e):
            return name[: -len(e)]
    return path.stem


def collect_reads(inputs, exclude):
    """Sequencing files from the --input files / folders (folders: not recursive).
    In a folder, files named like primer / target / monomer files are skipped."""
    files = []
    for item in inputs:
        p = Path(item)
        if p.is_dir():
            found = sorted((f for f in p.iterdir()
                            if f.is_file() and f.name.lower().endswith(READ_EXT)), key=natural_key)
            skip = [f for f in found if NOT_READS.search(f.name)]
            if skip:
                print(f"Skipped in {p} (not sequencing files?): {', '.join(f.name for f in skip)}")
            found = [f for f in found if f not in skip]
            if not found:
                print(f"WARNING: no FASTA / FASTQ files in {p}")
            files += found
        elif p.is_file():
            files.append(p)
        else:
            die(f"input {p} does not exist")
    files = [f for f in dict.fromkeys(f.resolve() for f in files) if f not in exclude]
    names = {}
    for f in files:
        n = sample_name(f)
        if n in names:
            die(f"{names[n]} and {f} would both write to the folder '{n}'")
        names[n] = f
    return names


def as_fasta(src, tmp):
    """StringDecomposer reads plain FASTA. Return src if it already is one;
    otherwise write tmp (from FASTQ and/or .gz) and return it."""
    low = src.name.lower()
    gz = low.endswith(".gz")
    is_fastq = low.removesuffix(".gz").endswith(FASTQ_EXT)
    if not gz and not is_fastq:
        return src
    opener = gzip.open if gz else open
    part = tmp.with_name(tmp.name + ".part")
    with opener(src, "rt") as fin, open(part, "w") as fout:
        if not is_fastq:
            shutil.copyfileobj(fin, fout)
        else:
            n = 0
            while True:
                head = fin.readline()
                if not head:
                    break
                seq, _, _ = fin.readline(), fin.readline(), fin.readline()
                n += 1
                if not head.startswith("@"):
                    die(f"{src} does not look like FASTQ (record {n}: {head[:40]!r})")
                fout.write(">" + head[1:] + seq)
    part.replace(tmp)
    return tmp


def count_reads(src):
    """Number of records in a FASTA / FASTQ file (optionally .gz)."""
    low = src.name.lower()
    is_fastq = low.removesuffix(".gz").endswith(FASTQ_EXT)
    opener = gzip.open if low.endswith(".gz") else open
    lines = headers = 0
    prev, last = b"\n", b"\n"
    with opener(src, "rb") as fh:
        while chunk := fh.read(1 << 20):
            lines += chunk.count(b"\n")
            headers += (prev + chunk).count(b"\n>")       # FASTA header = '>' at a line start
            prev = last = chunk[-1:]
    if is_fastq:
        return (lines + (last != b"\n")) // 4
    return headers


def raw_reads(sdir, reads=None):
    """Reads in the sample's raw file, saved in <sample>/raw_reads.txt so the
    number is known on later runs that do not name the file. None if unknown."""
    saved = sdir / RAW_COUNT
    if reads is not None and not saved.is_file():
        saved.write_text(f"{count_reads(reads)}\n")
    try:
        return int(saved.read_text())
    except (OSError, ValueError):
        return None


def find_stringdecomposer(given):
    exe = shutil.which(given or "stringdecomposer")
    if not exe:
        die(f"StringDecomposer not found ({given or 'stringdecomposer'}); install it "
            "(see requirements.txt) or give its path with --sd")
    return exe


def is_done(sdir, monomers):
    """Result present and made with the current monomers?"""
    used = sdir / "monomers.fa"
    return (sdir / DECOMP).is_file() and used.is_file() and used.read_text() == monomers.read_text()


def decompose(name, reads, monomers, out_dir, sd, threads):
    """Step 4 for one file. Returns None on success, otherwise the reason it failed."""
    sdir = out_dir / name
    sdir.mkdir(parents=True, exist_ok=True)
    (sdir / DECOMP).unlink(missing_ok=True)
    (sdir / RAW_COUNT).unlink(missing_ok=True)         # recounted from the file used now
    shutil.copyfile(monomers, sdir / "monomers.fa")    # the monomers this result was made with
    tmp = sdir / "reads.tmp.fa"
    try:
        fasta = as_fasta(reads, tmp)
        proc = subprocess.run([sd, str(fasta), str(monomers), "-o", str(sdir), "-t", str(threads)],
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    finally:
        tmp.unlink(missing_ok=True)
        tmp.with_name(tmp.name + ".part").unlink(missing_ok=True)
        for f in DELETE_AFTER:
            (sdir / f).unlink(missing_ok=True)
    decomp = sdir / DECOMP
    if proc.returncode != 0 or not decomp.is_file():
        (sdir / "stringdecomposer_console.log").write_text(proc.stdout)
        decomp.unlink(missing_ok=True)                 # never leave a partial result behind
        return f"StringDecomposer failed (exit {proc.returncode}, see {sdir / 'stringdecomposer_console.log'})"
    return None


# ============================================================================
# Analysis: reads against library.tsv (as compare_patterns.py / batch_compare.py)
# ============================================================================
_MONOMER = re.compile(r"^(?P<base>.*?)(?:\.v\d+)?(?P<rc>')?$")


def c_name(monomer):
    """StringDecomposer monomer name -> region name: primer versions merged and
    reverse complements written with c (F1c.v2 -> F1c, F3' -> F3c, F1c' -> F1)."""
    m = _MONOMER.match(monomer)
    return comp_name(m["base"]) if m["rc"] else m["base"]


def n_monomers(pattern):
    return len(pattern.split("-"))


def is_stretch(token):
    return token in ("mid", "midc") or token.startswith("spacer")


def generic(pattern):
    """Drop mid / spacer names; '+' marks a read that starts / ends in a stretch."""
    t = pattern.split("-")
    core = [x for x in t if not is_stretch(x)]
    if not core:
        return "(stretch only)"
    return ("+" if is_stretch(t[0]) else "") + "-".join(core) + ("+" if is_stretch(t[-1]) else "")


def read_patterns(decomp):
    """final_decomposition.tsv -> ([(pattern, reads)] most common first, number of reads)."""
    hits = defaultdict(list)                           # read -> [(start, region)]
    with open(decomp) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 4 and f[2].strip().isdigit():
                hits[f[0]].append((int(f[2]), c_name(f[1].strip())))
    counts = Counter("-".join(r for _, r in sorted(h, key=lambda x: x[0])) for h in hits.values())
    return counts.most_common(), len(hits)


def write_tsv(path, header, rows):
    with open(path, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")


def analyse(name, sdir, library, filter_length, show, raw=None):
    """Step 5 for one sample: write summary.txt and the three pattern tables.
    raw = reads in the raw file (None if unknown). Returns the summary.tsv row."""
    rows, total = read_patterns(sdir / DECOMP)
    pid_of = {p: i for i, p in library}
    lib_generic = {generic(p) for _, p in library}
    sizes = [n_monomers(p) for _, p in library]
    lo, hi = min(sizes), max(sizes)
    rank = {p: i for i, (p, _) in enumerate(rows, 1)}

    def outside(p):
        m = n_monomers(p)
        return "too long" if m > hi else "too short" if m < lo else ""

    removed = [(p, n, outside(p)) for p, n in rows if filter_length and outside(p)]
    kept = [(p, n) for p, n in rows if not (filter_length and outside(p))]
    base = total - sum(n for _, n, _ in removed)       # reads every % is out of
    pct = lambda n: 100 * n / base if base else 0.0
    pct_all = lambda n: 100 * n / total if total else 0.0
    matched = [(p, n) for p, n in kept if p in pid_of]
    unmatched = [(p, n) for p, n in kept if p not in pid_of]
    explained = sum(n for _, n in matched)
    counts = dict(kept)

    def note(p):
        g = generic(p)
        if p in pid_of:
            return ""
        if g in lib_generic:
            return "library structure, but mid/spacer differs"
        if g == "(stretch only)" or "-" not in g.strip("+"):
            return "single region"
        return ""

    # ---- annotated_patterns.tsv: every observed pattern ----------------------
    status = lambda p: ("removed: " + outside(p) if filter_length and outside(p)
                        else "explained" if p in pid_of else "unexplained")
    write_tsv(sdir / "annotated_patterns.tsv",
              ["rank", "pattern", "generic_pattern", "monomers", "reads", "percent",
               "percent_all_reads", "status", "library_id", "note"],
              [(rank[p], p, generic(p), n_monomers(p), n,
                "" if status(p).startswith("removed") else f"{pct(n):.4f}", f"{pct_all(n):.4f}",
                status(p), pid_of.get(p, ""), note(p)) for p, n in rows])

    # ---- explained / unexplained_patterns.tsv: grouped by generic pattern ----
    for kind, group in (("explained", matched), ("unexplained", unmatched)):
        by_g = defaultdict(Counter)
        for p, n in group:
            by_g[generic(p)][p] += n
        ranked = sorted(by_g.items(), key=lambda kv: -sum(kv[1].values()))
        out = []
        for i, (g, forms) in enumerate(ranked, 1):
            n = sum(forms.values())
            if kind == "explained":
                info = ",".join(sorted({pid_of[p] for p in forms}, key=lambda x: (len(x), x)))
            else:
                info = note(forms.most_common(1)[0][0])
            out.append((i, g, n, f"{pct(n):.4f}", info,
                        "; ".join(f"{p} ({c})" for p, c in forms.most_common(5))))
        write_tsv(sdir / f"{kind}_patterns.tsv",
                  ["rank", "generic_pattern", "reads", "percent",
                   "library_ids" if kind == "explained" else "note", "observed_forms"], out)

    # ---- summary.txt: compare_patterns report --------------------------------
    rep = [f"Sample           : {name}",
           f"Reads in file    : {'unknown' if raw is None else raw}",
           f"Reads decomposed : {total}  (reads with at least one monomer hit)",
           f"Distinct patterns: {len(rows)}",
           f"Library          : {len(library)} patterns (shortest {lo}, longest {hi} monomers)"]
    n_long = sum(n for p, n in rows if outside(p) == "too long")
    n_short = sum(n for p, n in rows if outside(p) == "too short")
    if filter_length:
        rep += [f"Length filter    : reads with fewer than {lo} or more than {hi} monomers left out",
                f"  removed        : {n_long + n_short} reads ({pct_all(n_long + n_short):.2f}% of all), "
                f"{len(removed)} patterns  [too long {n_long}, too short {n_short}]",
                f"  kept           : {base} reads; all % below are out of these"]
    else:
        rep.append(f"Outside library  : {n_long} reads ({pct_all(n_long):.2f}%) longer than {hi} "
                   f"monomers, {n_short} reads ({pct_all(n_short):.2f}%) shorter than {lo} "
                   "(use --filter-length to leave them out)")

    rep += ["", f"=== Observed patterns explained by the library: {len(matched)} / {len(kept)} ===",
            f"{'rank':>5} {'reads':>6} {'%':>7}  {'lib ID':<6}  pattern"]
    rep += [f"{rank[p]:>5} {n:>6} {pct(n):>6.2f}%  {pid_of[p]:<6}  {p}" for p, n in matched]

    def listing(title, header, items, line, rest_pct):
        """Section with at most --show rows, plus a line for the rest."""
        shown = items if show == 0 else items[:show]
        more = f" (top {len(shown)} shown)" if len(shown) < len(items) else ""
        rep.extend(["", f"=== {title}{more} ===", header])
        rep.extend(line(*x) for x in shown)
        if rest := items[len(shown):]:
            r = sum(x[1] for x in rest)
            rep.append(f"  ... {len(rest)} more patterns, {r} reads ({rest_pct(r)})")

    listing(f"Observed patterns NOT explained: {len(unmatched)} / {len(kept)}",
            f"{'rank':>5} {'reads':>6} {'%':>7}  pattern", unmatched,
            lambda p, n: f"{rank[p]:>5} {n:>6} {pct(n):>6.2f}%  {p}",
            lambda r: f"{pct(r):.2f}%")
    if filter_length:
        listing(f"Removed by the length filter: {len(removed)} patterns, {n_long + n_short} reads",
                f"{'rank':>5} {'reads':>6} {'% all':>7} {'mono':>5}  {'why':<9}  pattern", removed,
                lambda p, n, why: f"{rank[p]:>5} {n:>6} {pct_all(n):>6.2f}% "
                                  f"{n_monomers(p):>5}  {why:<9}  {p}",
                lambda r: f"{pct_all(r):.2f}% of all")

    found = [i for i, p in library if counts.get(p)]
    rep += ["", f"=== Library patterns found: {len(found)} / {len(library)} ===",
            f"{'lib ID':>6} {'reads':>6} {'%':>7}  pattern"]
    rep += [f"{i:>6} {counts.get(p, 0):>6} {pct(counts.get(p, 0)):>6.2f}%  {p}" for i, p in library]
    rep.append("Not found: " + (", ".join(i for i, p in library if not counts.get(p)) or "none"))

    top = kept[:50]
    top_n = sum(n for _, n in top)
    top_m = sum(n for p, n in top if p in pid_of)
    lines = []
    if filter_length:
        lines += [("Reads explained, all reads", f"{pct_all(explained):.2f}%   ({explained} / {total} reads)"),
                  (f"Reads too long (> {hi} monomers)", f"{pct_all(n_long):.2f}%   ({n_long} reads)"),
                  (f"Reads too short (< {lo} monomers)", f"{pct_all(n_short):.2f}%   ({n_short} reads)"),
                  ("Reads explained, filtered", f"{pct(explained):.2f}%   ({explained} / {base} reads)")]
    else:
        lines.append(("Reads explained by the library", f"{pct(explained):.2f}%   ({explained} / {total} reads)"))
    lines += [(f"Top-{len(top)} patterns cover", f"{pct(top_n):.2f}%   ({top_n} reads)"),
              (f"Share of top-{len(top)} explained", f"{100 * top_m / top_n if top_n else 0:.2f}%"),
              ("Library patterns found", f"{len(found)} / {len(library)}")]
    width = max(len(k) for k, _ in lines)
    rep += ["", "=== Summary ==="] + [f"{k:<{width}} : {v}" for k, v in lines]
    (sdir / "summary.txt").write_text("\n".join(rep) + "\n")

    # summary.tsv always uses the size filter, whether or not --filter-length is on.
    # Reads missing from the decomposition have no monomers, so they count as too short.
    filtered = total - n_long - n_short
    return {"sample": name, "reads_raw": "" if raw is None else raw, "reads_filtered": filtered,
            "reads_explained": explained,
            "pct_filtered_explained": f"{100 * explained / filtered if filtered else 0:.2f}",
            "pct_found": f"{100 * len(found) / len(library):.2f}", "status": "ok",
            # for the console line
            "percent_explained": f"{pct(explained):.2f}",
            "library_found": len(found), "library_size": len(library)}


# ============================================================================
def parse_args():
    ap = argparse.ArgumentParser(prog="LAMPdecomposer", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    req = ap.add_argument_group("required")
    req.add_argument("--primers", required=True, metavar="FASTA",
                     help="primers F3, F2, F1c, B1c, B2, B3 (+ LF, LB), or FIP / BIP instead "
                          "of F1c+F2 / B1c+B2; FASTA, or 'name sequence' per line")
    req.add_argument("--target", required=True, metavar="FASTA",
                     help="target sequence from F3 to B3c (single-sequence FASTA)")
    req.add_argument("--input", required=True, nargs="+", metavar="PATH",
                     help="sequencing file(s) and/or folder(s) of them: FASTA or FASTQ, "
                          "optionally .gz (one result folder per file)")
    opt = ap.add_argument_group("options")
    opt.add_argument("--output", default="results", metavar="DIR",
                     help="output folder (default: results); results go to "
                          "DIR/<primers file name>/")
    opt.add_argument("--base", metavar="TXT",
                     help="base library file that replaces the built-in one "
                          "('pattern' or 'ID pattern' per line)")
    opt.add_argument("--filter-length", action="store_true",
                     help="leave out reads with fewer monomers than the shortest or more than "
                          "the longest library pattern; % are then out of the remaining reads")
    opt.add_argument("--show", type=int, default=50, metavar="N",
                     help="unexplained patterns listed in each summary.txt (default: 50, 0 = all)")
    opt.add_argument("-t", "--threads", type=int, default=4,
                     help="threads for StringDecomposer (default: 4)")
    opt.add_argument("--max-absorb", type=int, default=10, metavar="NT",
                     help="stretches between primer sites up to this length are added to a "
                          "primer, longer ones become mid / spacer monomers (default: 10)")
    opt.add_argument("--max-mismatches", type=int, default=2, metavar="N",
                     help="mismatches allowed when locating a primer in the target (default: 2)")
    opt.add_argument("--sd", metavar="PATH",
                     help="StringDecomposer executable (default: 'stringdecomposer' on PATH)")
    opt.add_argument("--library-only", action="store_true",
                     help="only write monomers.fa and library.tsv; do not run StringDecomposer")
    opt.add_argument("--force", action="store_true",
                     help="re-run samples that already have results")
    opt.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    return ap.parse_args()


def main():
    args = parse_args()
    if not Path(args.primers).is_file():
        die(f"primers file {args.primers} does not exist")
    out_dir = Path(args.output).resolve() / Path(args.primers).stem     # one folder per primer set
    out_dir.mkdir(parents=True, exist_ok=True)

    monomers, library = prepare(args, out_dir)
    if args.library_only:
        return

    sd = find_stringdecomposer(args.sd)
    exclude = {Path(p).resolve() for p in (args.primers, args.target, args.base) if p}
    exclude.add(monomers)
    samples = collect_reads(args.input, exclude)
    if not samples:
        die("no FASTA / FASTQ files found in --input")

    print(f"{len(samples)} file(s) -> {out_dir}"
          + ("   (length filter on)" if args.filter_length else ""))
    summary = {}
    for k, (name, reads) in enumerate(samples.items(), 1):
        print(f"  [{k}/{len(samples)}] {name:<24} ", end="", flush=True)
        sdir = out_dir / name
        reused = not args.force and is_done(sdir, monomers)
        error = None if reused else decompose(name, reads, monomers, out_dir, sd, args.threads)
        if error:
            print(f"FAILED: {error}")
            summary[name] = {"sample": name, "status": error}
            continue
        s = analyse(name, sdir, library, args.filter_length, args.show, raw_reads(sdir, reads))
        summary[name] = s
        print(f"{s['reads_raw']:>7} reads, {s['reads_filtered']:>7} size filtered, "
              f"{s['pct_filtered_explained']:>6}% of these explained, "
              f"{s['library_found']}/{s['library_size']} library patterns found"
              + ("  (decomposition reused)" if reused else ""))
    failed = sum(s["status"] != "ok" for s in summary.values())

    # summary.tsv lists every sample in the primer set's folder, including ones
    # decomposed in earlier runs with other --input files.
    earlier = sorted((d for d in out_dir.iterdir()
                      if d.is_dir() and d.name not in summary and (d / DECOMP).is_file()),
                     key=natural_key)
    for sdir in earlier:
        if is_done(sdir, monomers):
            summary[sdir.name] = analyse(sdir.name, sdir, library, args.filter_length,
                                         args.show, raw_reads(sdir))
        else:
            summary[sdir.name] = {"sample": sdir.name, "status": "made with other primers / "
                                  "target; give this file in --input again to update it"}
    if earlier:
        print(f"  + {len(earlier)} sample(s) from earlier runs added to the summary")

    cols = [("sample", "Sample"),
            ("reads_raw", "Total reads (raw file)"),
            ("reads_filtered", "Total reads (size filtered)"),
            ("reads_explained", "Reads explained by the library"),
            ("pct_filtered_explained", "% filtered reads explained"),
            ("pct_found", "% of predicted sequences found"),
            ("status", "Status")]
    rows = [summary[n] for n in sorted(summary, key=lambda n: natural_key(Path(n)))]
    write_tsv(out_dir / "summary.tsv", [h for _, h in cols],
              [[s.get(c, "") for c, _ in cols] for s in rows])
    print(f"\nSummary ({len(rows)} samples): {out_dir / 'summary.tsv'}")
    if any(s["status"] == "ok" and s["reads_raw"] == "" for s in rows):
        print("NOTE: raw read counts are missing for samples decomposed before this version; "
              "give those files in --input again to fill them in (the decomposition is reused).")
    if failed:
        sys.exit(f"{failed} file(s) failed.")
    print("Finished.")


if __name__ == "__main__":
    main()
