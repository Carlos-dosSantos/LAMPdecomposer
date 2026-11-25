#!/usr/bin/env python3
"""
SNPdetector - which version of a degenerate sequence is in your reads.

A degenerate primer (R = A or G, Y = C or T, ...) stands for several concrete
versions, and each can belong to a different species or allele. SNPdetector
counts, for every version, how many reads contain it (on either strand), and
names the versions that match the targets you give. It knows nothing in
advance: the primer, the targets and their names all come from you. It runs
alongside LAMPdecomposer: it reads the same primers file and reads folders,
and writes next to LAMPdecomposer's results.

What it asks (or takes from the command line)
  1. The primer: a name, then its sequence with its degenerate bases. With a
     LAMPdecomposer primers file (--primers), a name from that file brings its
     sequence. Any other degenerate sequence works the same way.
  2. One or more targets: a name (for example the species), then the target
     sequence where the primer binds. The sequence may be just the binding site
     or longer (the whole amplicon, even a genome); the binding site is found on
     either strand. Every primer version that fits that site gets its name.
     If the site differs from the primer at a non-degenerate position, the
     site itself is counted too, as an extra sequence with that name.
  3. The reads: FASTA or FASTQ files, gzipped or not, or folders of them.
     As in LAMPdecomposer, files in a folder with "primer", "target" or
     "monomer" in their name are skipped (name such files to include them).

Counting
  A read counts for a version when it contains that exact sequence, or its
  reverse complement, at least once. A read with two different versions counts
  for both. Percentages are out of the reads that contain any of the counted
  sequences. Matching is exact: reads with a sequencing error inside the
  primer site are not counted.

The call (which species is likely in each sample)
  The primer version that matches the sample's template is copied into the
  amplicons much more often than the others, so in a positive sample one
  version should lead by several times. For each sample:
    - each primer version has two values: its forward reads (reads containing
      the version as written) and its reverse reads (reads containing its
      reverse complement). Its mean, (forward + reverse) / 2, ranks the
      versions: the highest is the leading version.
    - every pair of versions is compared by a classic two-sample Student's
      t-test (equal variances), each version giving its 2 values:
          t = (mean1 - mean2) / (sp * sqrt(1/2 + 1/2)),  df = 2 + 2 - 2 = 2
      sp = pooled standard deviation of the two versions' forward / reverse
      values; p is one-sided (is the version with the higher mean above the
      other?). The p values are not adjusted.
  The call is the target(s) named on the leading version when it is
  significantly above EVERY other version (each of its p values below
  --alpha, 0.05); otherwise the sample is "inconclusive", with the versions it
  does not beat. No correction is needed for that: a wrong call needs the
  comparison with the truly best version to pass by chance, which happens at
  most 5% of the time. How many times the leader's mean is the runner-up's
  (fold) is reported, but not used for the call. A primer without degenerate
  bases has a single version and cannot be tested. Target sites that are not
  a primer version are counted and listed, but are not part of the test. Each
  named target also gets its best version's comparisons with all the others.

Output (folder <output>/<primers file name>/SNP_<primer name>/ with --primers,
as LAMPdecomposer's results; otherwise <output>/SNP_<primer name>/)
  snp_counts.tsv    one row per version: sequence, bases at the degenerate
                    positions, name, then for each sample: reads (either
                    strand), %, forward, reverse and their mean
  snp_samples.tsv   one row per sample: the call and why a sample is inconclusive,
                    the leader, how many versions it is significantly above,
                    its weakest comparison (t, df, p), reads in file, reads
                    with any version, reads with more than one version, then
                    per name: reads, %, above all others (yes / no), weakest p
  snp_pairs.tsv     every pair of versions in every sample (higher mean first):
                    means, fold, t, df, p, significant (yes / no); for primers
                    with more than 64 versions only the leader's comparisons
  snp_report.txt    where each target's site was found, and the per-sample tables

Examples
  python SNPdetector.py                                   # asks for everything
  python SNPdetector.py --primer <SEQUENCE> --name <PRIMER NAME> \\
      --target "<species 1>=<SEQUENCE>" --target "<species 2>=<SEQUENCE>" --input reads/
  python SNPdetector.py --primer <SEQUENCE> --targets targets.fasta \\
      --input sample1.fastq sample2.fastq.gz
  python SNPdetector.py --primers <primers.fasta> --primer <PRIMER NAME> \\
      --targets targets.fasta --input reads/
"""

import argparse
import gzip
import itertools
import math
import re
import statistics
import sys
from collections import Counter
from pathlib import Path

__version__ = "1.0.0"

IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "AG", "Y": "CT", "S": "CG",
         "W": "AT", "K": "GT", "M": "AC", "B": "CGT", "D": "AGT", "H": "ACT",
         "V": "ACG", "N": "ACGT"}
COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")
MAX_VERSIONS = 4096
FASTA_EXT = (".fasta", ".fa", ".fna", ".fas")
FASTQ_EXT = (".fastq", ".fq")
READ_EXT = tuple(e + z for e in FASTA_EXT + FASTQ_EXT for z in ("", ".gz"))
NOT_READS = re.compile(r"(?i)primer|target|monomer")   # skipped in folders, as in LAMPdecomposer


def die(msg):
    sys.exit(f"ERROR: {msg}")


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def check_seq(seq):
    """Clean a typed / pasted sequence -> (sequence, error message or None).
    Spaces, line breaks and numbers (GenBank style) are removed; U becomes T."""
    seq = re.sub(r"[\s\d]", "", seq).upper().replace("U", "T")
    if not seq:
        return seq, "the sequence is empty"
    bad = set(seq) - set(IUPAC)
    if bad:
        return seq, f"not nucleotide letters: {''.join(sorted(bad))}"
    return seq, None


def clean(seq, what):
    seq, err = check_seq(seq)
    if err:
        die(f"{what}: {err}")
    return seq


def expand(seq, what):
    """Every concrete version of a degenerate sequence, in alphabetical order per position."""
    choices = [sorted(IUPAC[b]) for b in seq]
    n = 1
    for c in choices:
        n *= len(c)
    if n > MAX_VERSIONS:
        die(f"{what} expands to {n} versions (limit {MAX_VERSIONS})")
    return ["".join(v) for v in itertools.product(*choices)]


def fits(a, b):
    """Two IUPAC bases can be the same base."""
    return bool(set(IUPAC[a]) & set(IUPAC[b]))


def read_fasta(path):
    """[(header, sequence)] from a FASTA file (or a plain sequence without header)."""
    records, name, seq = [], None, []
    for line in Path(path).read_text().splitlines():
        line = line.strip()
        if line.startswith(">"):
            if name is not None or seq:
                records.append((name or Path(path).stem, "".join(seq)))
            name, seq = line[1:].strip(), []
        elif line and not line.startswith("#"):
            seq.append(line)
    if name is not None or seq:
        records.append((name or Path(path).stem, "".join(seq)))
    return records


def read_primers(path):
    """LAMPdecomposer primers file: FASTA, or 'name sequence' per line -> {name: sequence}."""
    if not Path(path).is_file():
        die(f"primers file {path} does not exist")
    text = Path(path).read_text()
    if ">" in text:
        primers = {h.split()[0]: s for h, s in read_fasta(path) if h.split()}
    else:
        primers = {}
        for line in text.splitlines():
            parts = line.split()
            if len(parts) == 2 and not line.lstrip().startswith("#"):
                primers[parts[0]] = parts[1]
    if not primers:
        die(f"no primers found in {path}")
    return primers


# ============================================================================
# Primer versions and target sites
# ============================================================================
def find_site(primer, seq):
    """Best place for the primer in seq, on either strand.
    -> (site in primer orientation, mismatches, strand '+'/'-', 1-based start) or None."""
    L, best = len(primer), None
    sets = [set(IUPAC[b]) for b in primer]
    for strand, s in (("+", seq), ("-", revcomp(seq))):
        for i in range(len(s) - L + 1):
            mm = 0
            for j in range(L):
                if not (set(IUPAC[s[i + j]]) & sets[j]):
                    mm += 1
                    if best is not None and mm >= best[1]:
                        break
            if best is None or mm < best[1]:
                pos = i + 1 if strand == "+" else len(seq) - i - L + 1
                best = (s[i:i + L], mm, strand, pos)
                if mm == 0:
                    return best
    return best


def label_bases(seq, positions):
    """Bases at the primer's degenerate positions, e.g. '3C 9T 16C'."""
    return " ".join(f"{p + 1}{seq[p]}" for p in positions)


def build_table(primer, pname, targets, max_mm):
    """-> (rows, report lines). rows: [{id, seq, bases, names, primer_version}] with
    every primer version, plus target sites that are not a primer version."""
    versions = expand(primer, f"primer {pname}")
    degenerate = [i for i, b in enumerate(primer) if len(IUPAC[b]) > 1]
    rows = [{"id": f"{pname}.v{i}" if len(versions) > 1 else pname, "seq": v,
             "bases": label_bases(v, degenerate), "names": [], "primer_version": True}
            for i, v in enumerate(versions, 1)]
    by_seq = {r["seq"]: r for r in rows}

    rep = [f"Primer {pname}: {primer} ({len(primer)} nt, {len(versions)} version(s)"
           + (f", degenerate positions {', '.join(str(p + 1) for p in degenerate)})" if degenerate else ")")]
    if targets:
        rep += ["", "Targets:"]
    for name, seq in targets:
        if len(seq) < len(primer):
            rep.append(f"  {name}: WARNING - sequence ({len(seq)} nt) is shorter than the primer; skipped")
            continue
        site, mm, strand, pos = find_site(primer, seq)
        where = f"{'binding site' if len(seq) == len(primer) else f'position {pos}, strand {strand}'}"
        if mm > max_mm:
            rep.append(f"  {name}: WARNING - best site has {mm} mismatches with the primer "
                       f"(limit {max_mm}, {where}: {site}); skipped")
            continue
        hits = [r for r in rows if r["primer_version"] and all(fits(a, b) for a, b in zip(r["seq"], site))]
        if hits:
            for r in hits:
                r["names"].append(name)
            rep.append(f"  {name}: site {site} ({where}) -> {', '.join(r['id'] for r in hits)}")
            continue
        # differs from the primer at a fixed position: count the site itself
        extra = expand(site, f"target site of {name}")
        diffs = [f"{j + 1}{site[j]}" for j in range(len(primer)) if not fits(primer[j], site[j])]
        ids = []
        for k, s in enumerate(extra, 1):
            if s in by_seq:
                by_seq[s]["names"].append(name)
                ids.append(by_seq[s]["id"])
                continue
            r = {"id": f"{name}.site" + (f"{k}" if len(extra) > 1 else ""), "seq": s,
                 "bases": label_bases(s, degenerate), "names": [name], "primer_version": False}
            rows.append(r)
            by_seq[s] = r
            ids.append(r["id"])
        rep.append(f"  {name}: site {site} ({where}) is NOT a primer version: {mm} mismatch(es) "
                   f"at a fixed position ({' '.join(diffs)}); counted as {', '.join(ids)}")
    shared = [r for r in rows if len(r["names"]) > 1]
    for r in shared:
        rep.append(f"  NOTE: {r['id']} fits {' and '.join(r['names'])}; this primer cannot tell them apart")
    return rows, rep


def matcher(primer, rows):
    """One regex finding every primer version and every extra site, overlaps included."""
    cls = "".join(b if len(IUPAC[b]) == 1 else f"[{IUPAC[b]}]" for b in primer)
    extra = [r["seq"] for r in rows if not r["primer_version"]]
    return re.compile("(?=(" + "|".join([cls] + extra) + "))")


# ============================================================================
# Reads
# ============================================================================
def natural_key(path):
    return [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", Path(path).name)]


def sample_name(path):
    for e in sorted(READ_EXT, key=len, reverse=True):
        if path.name.lower().endswith(e):
            return path.name[: -len(e)]
    return path.stem


def collect_reads(inputs, exclude):
    files = []
    for item in inputs:
        p = Path(item).expanduser()
        if p.is_dir():
            found = sorted((f for f in p.iterdir() if f.is_file() and f.name.lower().endswith(READ_EXT)),
                           key=natural_key)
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
            die(f"{names[n]} and {f} have the same sample name '{n}'")
        names[n] = f
    return names


def sequences(path):
    """Yield every read sequence of a FASTA / FASTQ file (optionally .gz)."""
    opener = gzip.open if path.name.lower().endswith(".gz") else open
    with opener(path, "rt") as fh:
        first = fh.readline()
        if first.startswith("@"):                      # FASTQ, 4 lines per read
            head = first
            while head:
                seq = fh.readline()
                fh.readline(), fh.readline()
                yield seq.strip()
                head = fh.readline()
        elif first.startswith(">"):
            seq = []
            for line in fh:
                if line.startswith(">"):
                    yield "".join(seq)
                    seq = []
                else:
                    seq.append(line.strip())
            yield "".join(seq)
        elif first.strip():
            die(f"{path} is neither FASTA nor FASTQ")


def count(path, pattern, rows):
    """Count reads per listed sequence (either strand) and per name."""
    by_seq = {r["seq"]: r for r in rows}
    fwd, rc, any_strand, names = Counter(), Counter(), Counter(), Counter()
    total = with_any = multi = 0
    for seq in sequences(path):
        total += 1
        seq = seq.upper()
        f = {m.group(1) for m in pattern.finditer(seq)}
        r = {m.group(1) for m in pattern.finditer(revcomp(seq))}
        found = f | r
        if not found:
            continue
        with_any += 1
        multi += len(found) > 1
        fwd.update(f)
        rc.update(r)
        any_strand.update(found)
        names.update({n for s in found for n in by_seq[s]["names"]} or {""})
    return {"total": total, "with_any": with_any, "multi": multi,
            "reads": any_strand, "fwd": fwd, "rc": rc, "names": names}


# ============================================================================
# Statistics: Student's t without extra packages
# ============================================================================
def _betacf(a, b, x):
    """Continued fraction of the incomplete beta function (Numerical Recipes)."""
    tiny = 1e-300
    qab, qap, qam = a + b, a + 1, a - 1
    c, d = 1.0, 1 - qab * x / qap
    d = 1 / (d if abs(d) > tiny else tiny)
    h = d
    for m in range(1, 1000):
        m2 = 2 * m
        for aa in (m * (b - m) * x / ((qam + m2) * (a + m2)),
                   -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))):
            d = 1 + aa * d
            d = 1 / (d if abs(d) > tiny else tiny)
            c = 1 + aa / c
            c = c if abs(c) > tiny else tiny
            h *= d * c
        if abs(d * c - 1) < 1e-15:
            break
    return h


def betainc(a, b, x):
    """Regularized incomplete beta function I_x(a, b)."""
    if x <= 0:
        return 0.0
    if x >= 1:
        return 1.0
    front = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
                     + a * math.log(x) + b * math.log(1 - x))
    if x < (a + 1) / (a + b + 2):
        return front * _betacf(a, b, x) / a
    return 1 - front * _betacf(b, a, 1 - x) / b


def t_upper(t, df):
    """One-sided p value P(T >= t) of Student's t with df degrees of freedom."""
    if math.isinf(t):
        return 0.0 if t > 0 else 1.0
    tail = 0.5 * betainc(df / 2, 0.5, df / (df + t * t))
    return tail if t > 0 else 1 - tail


def two_sample_t(a, b):
    """Is the mean of a above the mean of b? Two-sample Student's t-test with
    equal variances (pooled sd). -> (t, df, one-sided p)."""
    n1, n2 = len(a), len(b)
    df = n1 + n2 - 2
    diff = statistics.mean(a) - statistics.mean(b)
    pooled = ((n1 - 1) * statistics.variance(a) + (n2 - 1) * statistics.variance(b)) / df
    se = math.sqrt(pooled * (1 / n1 + 1 / n2))
    if se == 0:
        t = math.inf if diff > 0 else -math.inf if diff < 0 else 0.0
    else:
        t = diff / se
    return t, df, t_upper(t, df)


ALL_PAIRS_MAX = 64          # above this many versions, snp_pairs.tsv lists only the leader's pairs


def pair_test(i, j, fwd, rc):
    """Is version i above version j? Two-sample Student's t-test of i's (fwd, rc)
    against j's (fwd, rc). -> (t, df, one-sided p)."""
    return two_sample_t([fwd[i], rc[i]], [fwd[j], rc[j]])


def against_all(i, fwd, rc, means, alpha):
    """Version i against every other version, the others by decreasing mean.
    -> ([(j, t, df, p)], number of versions i is significantly above)."""
    others = sorted((j for j in range(len(fwd)) if j != i), key=lambda j: -means[j])
    tests = [(j,) + pair_test(i, j, fwd, rc) for j in others]
    return tests, sum(t[3] < alpha for t in tests)


def all_pairs(fwd, rc, means):
    """Every pair of versions once, the one with the higher mean first -> [(hi, lo, t, df, p)]."""
    out = []
    for i, j in itertools.combinations(range(len(fwd)), 2):
        hi, lo = (i, j) if means[i] >= means[j] else (j, i)
        out.append((hi, lo) + pair_test(hi, lo, fwd, rc))
    return out


def call_sample(res, rows, names, args):
    """Likely target of a sample -> dict (see 'The call' in the help)."""
    pv = [r for r in rows if r["primer_version"]]
    fwd = [res["fwd"][r["seq"]] for r in pv]
    rc = [res["rc"][r["seq"]] for r in pv]
    means = [(f + r) / 2 for f, r in zip(fwd, rc)]
    order = sorted(range(len(pv)), key=lambda i: -means[i])
    top = order[0]
    out = {"call": "inconclusive", "why": "", "pv": pv, "fwd": fwd, "rc": rc, "means": means,
           "lead": pv[top]["id"], "lead_mean": means[top], "lead_fwd": fwd[top], "lead_rc": rc[top],
           "runner_up": "", "fold": "", "tests": [], "beaten": 0, "weakest": None,
           "pairs": [], "per_name": {}}
    if len(pv) < 2:
        out["why"] = "the primer has a single version, so there is nothing to compare it with"
        return out

    tests, beaten = against_all(top, fwd, rc, means, args.alpha)
    nxt = order[1]
    out.update(runner_up=pv[nxt]["id"],
               fold=means[top] / means[nxt] if means[nxt] else math.inf if means[top] else 0.0,
               tests=tests, beaten=beaten, weakest=max(tests, key=lambda t: t[3]))
    pairs = all_pairs(fwd, rc, means) if len(pv) <= ALL_PAIRS_MAX else \
        [(top, j, t, df, p) for j, t, df, p in tests]
    out["pairs"] = sorted(pairs, key=lambda x: (x[0] != top, -means[x[0]], -means[x[1]]))

    for n in names:                                    # each named target on its own
        mine = [i for i, r in enumerate(pv) if n in r["names"]]
        if mine:
            i = max(mine, key=lambda k: means[k])
            t_n, b_n = against_all(i, fwd, rc, means, args.alpha)
            out["per_name"][n] = (pv[i]["id"], b_n, len(t_n), max(t_n, key=lambda t: t[3]))

    failed = [t for t in tests if not t[3] < args.alpha]
    if failed:
        listed = ", ".join(f"{pv[j]['id']} (p = {fmt_p(p)})" for j, _, _, p in failed[:5])
        more = f" and {len(failed) - 5} more" if len(failed) > 5 else ""
        out["why"] = (f"leading version {pv[top]['id']} not significantly above {len(failed)} of "
                      f"{n_versions(len(tests))}: {listed}{more}; need p < {args.alpha} "
                      "against every other version")
    elif not pv[top]["names"]:
        out["why"] = (f"the leading version {pv[top]['id']} is significantly above all others but "
                      "matches none of the targets (another species or allele?)")
    else:
        out["call"] = " / ".join(pv[top]["names"])
    return out


def n_versions(n):
    return f"{n} other version" + ("" if n == 1 else "s")


def fmt_p(p):
    return "" if p == "" else "< 1e-300" if p == 0 else f"{p:.3g}"


def fmt_t(t):
    return "" if t == "" else "inf" if math.isinf(t) and t > 0 else f"{t:.2f}"


def fmt_fold(f):
    return "" if f == "" else "inf" if math.isinf(f) else f"{f:.2f}"


def pct(n, d):
    return f"{100 * n / d:.2f}" if d else "0.00"


def write_tsv(path, header, rows):
    with open(path, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")


# ============================================================================
# Questions
# ============================================================================
def ask(prompt, check=lambda x: (x, None), default=None):
    """Ask until check(answer) -> (value, None). Empty answer -> default (if not None)."""
    if not sys.stdin.isatty():
        die(f"missing input ({prompt.strip()}); give it on the command line (see --help)")
    while True:
        try:
            ans = input(prompt).strip()
        except EOFError:
            die("no answer")
        if not ans and default is not None:
            return default
        value, err = check(ans)
        if err is None:
            return value
        print(f"  {err}, try again")


def target_from_answer(ans):
    """A typed target: a sequence, or the path of a FASTA file holding it."""
    p = Path(ans).expanduser()
    if p.is_file():
        recs = read_fasta(p)
        if not recs:
            return None, f"{p} holds no sequence"
        if len(recs) > 1:
            print(f"  {p} holds {len(recs)} sequences; using the first ({recs[0][0]})")
        return check_seq(recs[0][1])
    return check_seq(ans)


def safe_name(name):
    """Primer name usable as a folder name."""
    return re.sub(r"[^\w.-]", "_", name.strip()) or "primer"


def get_primer(args, primers):
    """-> (name, sequence). primers: {name: sequence} from --primers, or empty."""
    if args.primer:
        if args.primer in primers:
            return safe_name(args.name or args.primer), clean(primers[args.primer], f"primer {args.primer}")
        seq, err = check_seq(args.primer)
        if err:
            die(f"--primer {args.primer}: " + (f"not a name in {args.primers} ({', '.join(primers)}) "
                                               "and not a sequence" if primers else err))
        return safe_name(args.name or "primer"), seq

    # same order as the targets: name first, then sequence
    print("Primer: a name (used for the output folder), then its sequence 5'->3' as ordered,\n"
          "degenerate bases (R, Y, N ...) included.")
    hint = f"; a name from {args.primers} ({', '.join(primers)}) takes its sequence from there" \
        if primers else ""
    name = args.name or ask(f"  Primer name [primer{hint}]: ", default="primer")
    if name in primers:
        seq = clean(primers[name], f"primer {name}")
        print(f"  Primer sequence: {seq}  (from {args.primers})")
    else:
        seq = ask("  Primer sequence: ", check_seq)
    return safe_name(name), seq


def get_targets(args):
    targets = []
    for t in args.target or []:
        if "=" not in t:
            die(f"--target {t!r}: write it as NAME=SEQUENCE")
        name, seq = t.split("=", 1)
        targets.append((name.strip(), clean(seq, f"target {name}")))
    for path in args.targets or []:
        if not Path(path).is_file():
            die(f"targets file {path} does not exist")
        targets += [(h, clean(s, f"target {h} in {path}")) for h, s in read_fasta(path)]
    if targets or args.no_targets:
        return targets

    print("\nTargets: for each one, a name (for example the species) and the target sequence\n"
          "where the primer binds (just the site, or longer; paste it on one line, or give a\n"
          "FASTA file). Press Enter at the name to finish.")
    while True:
        k = len(targets) + 1
        name = ask(f"  Target {k} name{' (Enter to finish)' if targets else ''}: ", default="")
        if not name:
            if targets:
                return targets
            print("  give at least one target")
            continue
        if name in (n for n, _ in targets):
            print(f"  {name} is already given")
            continue
        targets.append((name, ask(f"  Target {k} sequence: ", target_from_answer)))


def get_inputs(args):
    if args.input:
        return args.input

    def check(ans):
        items = ans.split()
        missing = [i for i in items if not Path(i).expanduser().exists()]
        return items, (f"not found: {', '.join(missing)}" if missing else
                       None if items else "give at least one file or folder")

    return ask("\nReads (FASTA / FASTQ files or folders, separated by spaces): ", check)


# ============================================================================
def parse_args():
    ap = argparse.ArgumentParser(prog="SNPdetector", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--primer", metavar="SEQ|NAME",
                    help="degenerate primer sequence, 5'->3', or its name in --primers (asked if missing)")
    ap.add_argument("--primers", metavar="FASTA",
                    help="LAMPdecomposer primers file, to give --primer by name; results then go "
                         "next to LAMPdecomposer's, in DIR/<primers file name>/")
    ap.add_argument("--name", metavar="NAME",
                    help="primer name, used for the output folder (default: primer)")
    ap.add_argument("--target", action="append", metavar="NAME=SEQ",
                    help="a target: name and the sequence where the primer binds (repeatable)")
    ap.add_argument("--targets", action="append", metavar="FASTA",
                    help="FASTA of targets; each header is the name (repeatable)")
    ap.add_argument("--no-targets", action="store_true",
                    help="do not ask for targets; count the versions without names")
    ap.add_argument("--input", nargs="+", metavar="PATH",
                    help="reads: FASTA / FASTQ files (optionally .gz) and/or folders (asked if missing)")
    ap.add_argument("--output", default="results", metavar="DIR",
                    help="output folder, as LAMPdecomposer's --output (default: results)")
    ap.add_argument("--max-mismatches", type=int, default=3, metavar="N",
                    help="most mismatches between primer and a target's site (default: 3)")
    ap.add_argument("--alpha", type=float, default=0.05, metavar="P",
                    help="p value below which the leading version counts as significantly "
                         "above another version; a call needs it against every other "
                         "version (default: 0.05)")
    ap.add_argument("--show", type=int, default=30, metavar="N",
                    help="versions listed per sample on screen (default: 30, 0 = all); "
                         "the files always have all")
    ap.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    return ap.parse_args()


def main():
    args = parse_args()
    primers = read_primers(args.primers) if args.primers else {}
    pname, primer = get_primer(args, primers)
    targets = get_targets(args)
    inputs = get_inputs(args)

    rows, rep = build_table(primer, pname, targets, args.max_mismatches)
    print("\n" + "\n".join(rep))
    exclude = {Path(p).resolve() for p in [args.primers, *(args.targets or [])] if p}
    samples = collect_reads(inputs, exclude)
    if not samples:
        die("no FASTA / FASTQ files found")

    out = Path(args.output)
    if args.primers:
        out = out / Path(args.primers).stem           # LAMPdecomposer's folder for this primer set
    out = out / f"SNP_{pname}"
    out.mkdir(parents=True, exist_ok=True)

    pattern = matcher(primer, rows)
    names = list(dict.fromkeys(n for n, _ in targets if any(n in r["names"] for r in rows)))
    results, calls = {}, {}
    for k, (sample, path) in enumerate(samples.items(), 1):
        print(f"  [{k}/{len(samples)}] {sample} ...", end="", flush=True)
        results[sample] = count(path, pattern, rows)
        calls[sample] = call_sample(results[sample], rows, names, args)
        print(" done")

    # ---- report -------------------------------------------------------------
    rep += ["", "reads = reads containing the sequence on either strand (% of the reads with any of "
                "these sequences);", "fwd / rc = reads containing it as written / as its reverse "
                "complement; mean = (fwd + rc) / 2, which ranks the versions."]
    for sample, res in results.items():
        d = res["with_any"]
        rep += ["", f"=== {sample}: {res['total']} reads, {d} ({pct(d, res['total'])}%) with a listed "
                    f"sequence, {res['multi']} with more than one ==="]
        mean = lambda r: (res["fwd"][r["seq"]] + res["rc"][r["seq"]]) / 2
        listed = sorted((r for r in rows if res["reads"][r["seq"]] or r["names"]),
                        key=lambda r: (-mean(r), -res["reads"][r["seq"]]))
        shown = listed if args.show == 0 else listed[:args.show]
        w = max([len(r["id"]) for r in rows] + [7])
        b = max([len(r["bases"]) for r in rows] + [5])
        rep.append(f"  {'version':<{w}}  {'bases':<{b}}  {'reads':>7}  {'%':>7}  {'fwd':>6}  {'rc':>6}  "
                   f"{'mean':>7}  name")
        for r in shown:
            n = res["reads"][r["seq"]]
            rep.append(f"  {r['id']:<{w}}  {r['bases']:<{b}}  {n:>7}  {pct(n, d):>6}%  "
                       f"{res['fwd'][r['seq']]:>6}  {res['rc'][r['seq']]:>6}  {mean(r):>7g}  "
                       + " / ".join(r["names"]) + ("" if r["primer_version"] else "  (not a primer version)"))
        if len(shown) < len(listed):
            rep.append(f"  ... {len(listed) - len(shown)} more (see snp_counts.tsv)")
        if names:
            rep.append("  By name: " + ", ".join(
                f"{n} {res['names'][n]} ({pct(res['names'][n], d)}%)" for n in names)
                + (f", unnamed versions only {res['names']['']} ({pct(res['names'][''], d)}%)"
                   if res["names"][""] else ""))
        c = calls[sample]
        pvs = c["pv"]
        lead = f"{c['lead']}: mean {c['lead_mean']:g} ({c['lead_fwd']} fwd, {c['lead_rc']} rc)"
        if c["tests"]:
            vs_next = (f"the runner-up {c['runner_up']} has no reads" if math.isinf(c["fold"])
                       else f"{fmt_fold(c['fold'])}x the runner-up {c['runner_up']}")
            stats = (f"{lead}, {vs_next}; significantly above {c['beaten']} of "
                     f"{n_versions(len(c['tests']))} (two-sample t-tests, df = 2)")
        else:
            stats = lead
        if c["call"] == "inconclusive":
            rep += [f"  CALL: inconclusive - {c['why']}", f"        ({stats})"]
        else:
            rep += [f"  CALL: {c['call']}  ({stats})"]
        for j, t, df, p in c["tests"]:
            rep.append((f"    {c['lead']} vs {pvs[j]['id']:<{w}}  t = {fmt_t(t):>6}  p = {fmt_p(p):<9}"
                        + ("" if p < args.alpha else "  not significant")).rstrip())
        for n, (vid, b_n, n_all, (j, t, df, p)) in c["per_name"].items():
            rep.append(f"    {n}: {vid} significantly above {b_n} of {n_versions(n_all)}"
                       f" (weakest: vs {pvs[j]['id']}, t = {fmt_t(t)}, p = {fmt_p(p)})")
    rep += ["", "=== Calls ==="]
    width = max(len(s) for s in results)
    def above_all(c):
        n = len(c["tests"])
        return "the other version" if n == 1 else f"all {n} other versions"

    rep += [f"  {s:<{width}}  {c['call']}"
            + (f"  (above {above_all(c)}, weakest p = {fmt_p(c['weakest'][3])})"
               if c["call"] != "inconclusive" else "")
            for s, c in calls.items()]
    text = "\n".join(rep) + "\n"
    (out / "snp_report.txt").write_text(text)
    print(text[text.index("\nreads = reads containing"):])

    # ---- tables -------------------------------------------------------------
    write_tsv(out / "snp_counts.tsv",
              ["version", "sequence", "degenerate_bases", "name", "primer_version"]
              + [f"{s} {c}" for s in results for c in ("reads", "%", "fwd", "rc", "mean")],
              [[r["id"], r["seq"], r["bases"], " / ".join(r["names"]), "yes" if r["primer_version"] else "no"]
               + [x for res in results.values()
                  for x in (res["reads"][r["seq"]], pct(res["reads"][r["seq"]], res["with_any"]),
                            res["fwd"][r["seq"]], res["rc"][r["seq"]],
                            f"{(res['fwd'][r['seq']] + res['rc'][r['seq']]) / 2:g}")]
               for r in rows])

    def per_name(c, n):
        if n not in c["per_name"]:
            return ["", ""]
        _, b_n, n_all, weakest = c["per_name"][n]
        return ["yes" if b_n == n_all else "no", fmt_p(weakest[3])]

    by_sample = sorted(results, key=natural_key)
    write_tsv(out / "snp_samples.tsv",
              ["sample", "call", "why inconclusive", "leading version",
               "leading version mean (fwd+rc)/2", "leading version fwd", "leading version rc",
               "runner-up", "fold vs runner-up", "versions significantly below the leader",
               "weakest comparison", "t", "df", "p",
               "reads in file", "reads with a listed sequence", "reads with more than one"]
              + [f"{n} {c}" for n in names for c in ("reads", "%", "above all others", "weakest p")]
              + ["unnamed versions only reads", "unnamed versions only %"],
              [[s, c["call"], c["why"], c["lead"], f"{c['lead_mean']:g}", c["lead_fwd"], c["lead_rc"],
                c["runner_up"], fmt_fold(c["fold"]),
                f"{c['beaten']} of {len(c['tests'])}" if c["tests"] else ""]
               + ([c["pv"][c["weakest"][0]]["id"], fmt_t(c["weakest"][1]), c["weakest"][2],
                   fmt_p(c["weakest"][3])] if c["weakest"] else ["", "", "", ""])
               + [res["total"], res["with_any"], res["multi"]]
               + [x for n in names for x in [res["names"][n], pct(res["names"][n], res["with_any"])]
                  + per_name(c, n)]
               + [res["names"][""], pct(res["names"][""], res["with_any"])]
               for s, res, c in ((s, results[s], calls[s]) for s in by_sample)])

    write_tsv(out / "snp_pairs.tsv",
              ["sample", "version", "other version", "version mean", "other mean", "fold",
               "t", "df", "p (version above other)", "significant", "leader comparison"],
              [[s, c["pv"][hi]["id"], c["pv"][lo]["id"], f"{c['means'][hi]:g}", f"{c['means'][lo]:g}",
                fmt_fold(c["means"][hi] / c["means"][lo] if c["means"][lo] else
                         math.inf if c["means"][hi] else 0.0),
                fmt_t(t), df, fmt_p(p), "yes" if p < args.alpha else "no",
                "yes" if c["pv"][hi]["id"] == c["lead"] else ""]
               for s in by_sample for c in [calls[s]] for hi, lo, t, df, p in c["pairs"]])
    print(f"Results: {out}/ (snp_counts.tsv, snp_samples.tsv, snp_pairs.tsv, snp_report.txt)")


if __name__ == "__main__":
    main()
