# LAMPdecomposer (version 1.0.0)

LAMPdecomposer works out which amplicon structures are in your LAMP nanopore reads.
From your primers and target it builds a set of monomers and a library of expected
structures, decomposes every read with [StringDecomposer](https://github.com/ablab/stringdecomposer),
and reports how many reads match a predicted structure.

## What's in this repository

| Script | What it does | Run it |
| --- | --- | --- |
| `LAMPdecomposer.py` | The main tool: builds the monomers and library, decomposes the reads, reports explained / unexplained patterns | first, on your reads |
| `SNPdetector.py` | Which version of a degenerate primer is in your reads, and which species / allele it points to | on your reads, any time |
| `LampPrevalence.py` | How common each predicted sequence is, averaged per primer set (Excel workbook) | after LAMPdecomposer |
| `LampTrainLibrary.py` | Builds a larger, trained library from the reads of training primer sets | after LAMPdecomposer |
| `LampLibrarySizes.py` | How many reads libraries of different sizes explain, per read size (Excel workbook) | after LAMPdecomposer |

`example/` holds an elephant (ELE) primer set and its target, and a script that downloads
two read files from the [LAMPSEQ](https://github.com/oliviayugovich/LAMPSEQ) test data to
try the tools on (see [Quick start](#2-quick-start-with-the-example-data)).

Keep all five scripts in the same folder: `LampTrainLibrary.py` and `LampLibrarySizes.py`
import `LAMPdecomposer.py` from there.

## 1. Install

You need Python 3.9 or newer, plus git, make and a C++ compiler with OpenMP
(StringDecomposer is built from source).

```bash
git clone https://github.com/Carlos-dosSantos/LAMPdecomposer.git
cd LAMPdecomposer
python3 -m venv lampdecomposer-env
source lampdecomposer-env/bin/activate
pip install -r requirements.txt
stringdecomposer --help                     # check it installed
```

`requirements.txt` installs StringDecomposer v1.1.2 and what it needs, and `openpyxl`, which
the three Excel-writing scripts use. `LAMPdecomposer.py` and `SNPdetector.py` themselves
use only the Python standard library.

Compiler notes:

- **Linux:** `g++` (for example `sudo apt install build-essential`). Bioconda is an alternative
  for StringDecomposer: `conda create -n lampdecomposer -c conda-forge -c bioconda stringdecomposer=1.1.2 openpyxl`
- **macOS:** Apple's compiler has no OpenMP. Install GCC (`brew install gcc`) and run
  `CXX=g++-14 pip install -r requirements.txt` (use the version number Homebrew installed).
- **Windows:** StringDecomposer does not build natively; use
  [WSL](https://learn.microsoft.com/windows/wsl/install) (Ubuntu) and follow the Linux steps.

Each time you open a new terminal, activate the environment again with
`source lampdecomposer-env/bin/activate`.

## 2. Quick start with the example data

```bash
bash example/get_example_data.sh          # downloads 2 read files (11 MB) from LAMPSEQ
python LAMPdecomposer.py --primers example/ELE_primers.fasta --target example/ELE_target.fasta --input example/reads/
```

This takes about a minute and writes `results/ELE_primers/` with two samples. Open
`results/ELE_primers/summary.tsv`: about 62% of the size-filtered reads of `barcode01`
(elephant DNA) match a predicted structure, and all 48 structures are found. Only 0.2% of
the reads of `barcode07` (the negative control) do. Where the data come from, and the full
expected results, are in [`example/README.md`](example/README.md).

You can then try the other tools on the same results, for example:

```bash
python SNPdetector.py --primers example/ELE_primers.fasta --primer LB --targets example/ELE_target.fasta --input example/reads/
python LampPrevalence.py results
```

## 3. Prepare your files

**Primers** (for example `ELE_primers.fasta`): one FASTA record per primer, written as ordered
(5'→3'). Use these names: `F3`, `B3`, `FIP`, `BIP`, `LF`, `LB`. Instead of `FIP` and `BIP` you
can give the parts: `F1c`, `F2`, `B1c`, `B2`. The loop primers `LF` and `LB` are optional.
Degenerate bases (R, Y, N …) are fine.

```
>F3
TTCATAGGATATGTCCTTCCRT
>B3
TTCGTGAAGAAAGGTTAGGT
>FIP
GYTTGTGCCGATRTARGGRATTGAGGACAAATATCATTCTGAGG
>BIP
GCTTTTCRGTAGATAAAGCAACCTTACTCCTGCTAGTGCAAYT
>LF
GAGAARAGGTTAGTRATTACGGTTG
>LB
AAYCGATTYTTCGCCYTCC
```

A plain list with one `name sequence` pair per line works too; lines starting with `#` are
ignored. The name of this file becomes the name of the results folder, so give each primer
set its own file name.

**Target** (for example `ELE_target.fasta`): one FASTA record containing the region from F3 to
B3c. A longer sequence, even a whole genome, works too; the extra sequence is ignored. (The
example target is the whole *Elephas maximus* mitochondrial genome, NC_005129.2.)

Files with "primer", "target" or "monomer" in their name are skipped when they sit in an
`--input` folder, so they can be kept next to the reads.

**Reads:** your sequencing files, FASTA or FASTQ, gzipped or not (`.fasta`, `.fa`, `.fastq`,
`.fq`, `.gz`). Each file is analysed separately, so one file per barcode works well. Name the
files after their barcode (`barcode01.fastq`, `barcode02.fastq` …) if you want to use
`LampTrainLibrary.py`, which finds samples by barcode number.

## 4. Run LAMPdecomposer

```bash
python LAMPdecomposer.py --primers ELE_primers.fasta --target ELE_target.fasta --input reads/
```

`--input` takes a folder, one or more files, or both. Folders are not searched recursively.

Check `results/ELE_primers/library_report.txt` first. It shows where each primer was found
and how many mismatches it had. If a primer is not found, or the report shows warnings, check
the primer sequences and that the target runs from F3 to B3c.

### Options

| Option | What it does |
| --- | --- |
| `--output DIR` | Put results in `DIR/` instead of `results/` |
| `--filter-length` | In each `summary.txt`, leave out reads with fewer monomers than the shortest library pattern or more than the longest; % are then out of the remaining reads |
| `-t N`, `--threads N` | Threads for StringDecomposer (default 4) |
| `--base FILE` | Use your own base library: one pattern per line, optionally `ID pattern` (for example a trained library from `LampTrainLibrary.py`) |
| `--show N` | Unexplained patterns listed in each `summary.txt` (default 50, 0 = all) |
| `--max-absorb NT` | Stretches between primer sites up to this length are added to a primer; longer ones become `mid` / `spacer` monomers (default 10) |
| `--max-mismatches N` | Mismatches allowed when locating a primer in the target (default 2) |
| `--sd PATH` | Path to the StringDecomposer program, if it is not on your PATH |
| `--library-only` | Only build `monomers.fa` and `library.tsv`, without running StringDecomposer |
| `--force` | Run StringDecomposer again even if results exist |

Run `python LAMPdecomposer.py --help` for the full description.

## 5. Read the results

```
results/
  ELE_primers/
    summary.tsv            one row per sample tested with these primers (see below)
    library_report.txt     where the primers sit, and the monomers built from them
    library.tsv            the expected structures (ID, pattern)
    monomers.fa            the monomers given to StringDecomposer
    barcode01/
      summary.txt          start here: explained and unexplained patterns, % explained
      explained_patterns.tsv     explained patterns, grouped by generic pattern
      unexplained_patterns.tsv   unexplained patterns, grouped by generic pattern
      annotated_patterns.tsv     every observed pattern, one row each
      final_decomposition.tsv    StringDecomposer's result
      raw_reads.txt        number of reads in the raw file
      monomers.fa          copy of the monomers this result was made with
      stringdecomposer.log
```

**summary.tsv** has one row for every sample in the primer set's folder, including samples
analysed in earlier runs with other `--input` files:

| Column | Meaning |
| --- | --- |
| Total reads (raw file) | Reads in the sequencing file |
| Total reads (size filtered) | Reads whose number of monomers lies between the shortest and longest library pattern (reads with no monomer hit count as too short) |
| Reads explained by the library | Reads whose pattern is exactly a library pattern |
| % filtered reads explained | Reads explained / size-filtered reads |
| % of predicted sequences found | Library patterns seen in at least one read / patterns in the library |
| Status | `ok`, or why the sample failed |

The size filter is always applied in `summary.tsv`; `--filter-length` only changes the
percentages in each sample's `summary.txt`.

- **Pattern:** a read's monomer hits in order, for example `B1c-B2-spacerc-LBc-B1-midc-F1c-LF-F2c-F1`.
  A name ending in `c` is a reverse complement. `mid` is the stretch between F1 and B1c, and `spacer`
  is any other long stretch between primer sites.
- **Explained:** the read's pattern is exactly one of the structures in `library.tsv`. With the
  built-in library, the library ID (1–48) means the same structure for every primer set.
- **Generic pattern:** the same pattern with `mid` and spacer names removed, so different primer sets
  can be compared. A `+` at either end marks a read that starts or ends inside such a stretch.

## 6. Which primer version is in the reads (SNPdetector.py)

A degenerate primer (R = A or G, Y = C or T …) stands for several concrete versions, and each
can belong to a different species or allele. `SNPdetector.py` counts, for every version, how many
reads contain it (on either strand), names the versions that match the targets you give, and
calls the most likely target per sample.

```bash
# asks for the primer, the targets and the reads
python SNPdetector.py

# everything on the command line; the primer is taken by name from the primers file
python SNPdetector.py --primers ELE_primers.fasta --primer LB \
    --target "Elephas maximus=AACCGATTCTTCGCCTTCC" \
    --target "Loxodonta africana=<SEQUENCE>" --input reads/

# targets from a FASTA file (each header is the name), primer given as a sequence
python SNPdetector.py --primer AAYCGATTYTTCGCCYTCC --name LB --targets targets.fasta --input reads/
```

Choose a loop or inner primer (LF, LB, FIP, BIP). The outer primers F3 and B3 are rarely
copied into the amplicons, so few reads contain them: in the example data, F3 is in 0.2% of
the reads of barcode01 and LB in 68%.

- **Targets:** a name (for example the species) and the sequence where the primer binds. Just the
  binding site is enough, but a longer sequence or a whole genome works; the site is found on
  either strand. `--no-targets` counts the versions without names.
- **Counting:** a read counts for a version when it contains that exact sequence, or its reverse
  complement. Reads with a sequencing error inside the primer site are not counted.
- **The call:** each version gets a forward and a reverse read count; the version with the highest
  mean leads. The sample is called for the target(s) on the leading version only if that version
  is significantly above every other version (one-sided two-sample t-tests, p < `--alpha`,
  default 0.05). Otherwise the sample is `inconclusive`, with the reason.
- **Output:** with `--primers`, in `results/<primers file name>/SNP_<primer name>/`, next to
  LAMPdecomposer's results (otherwise `results/SNP_<primer name>/`):
  `snp_report.txt` (start here), `snp_samples.tsv` (the call per sample), `snp_counts.tsv`
  (reads per version and sample) and `snp_pairs.tsv` (every comparison).

Other options: `--output DIR`, `--max-mismatches N` (between primer and target site, default 3),
`--show N`. Run `python SNPdetector.py --help` for details.

## 7. Average library prevalence (LampPrevalence.py)

Once LAMPdecomposer has run, `LampPrevalence.py` works out how common each predicted sequence is
in every primer set, and writes it to one Excel workbook:

```bash
python LampPrevalence.py results                     # -> results/prevalence.xlsx
python LampPrevalence.py results --threshold 95
python LampPrevalence.py results/ELE_primers results/MAM_primers --out ele_mam.xlsx
```

**Prevalence** of a predicted sequence in a sample is its reads divided by the sample's
size-filtered reads. Those are all reads, explained and unexplained, with a number of monomers
inside the library's range, the same as "Total reads (size filtered)" in `summary.tsv`. The
predicted sequences of a sample together make up its "% filtered reads explained".

**Threshold:** each primer-set folder holds every sample, including negatives and other targets.
A sample goes into the averages only if at least `--threshold` % of its primer set's predicted
sequences were found in it (default 90, which is 44 of 48).

- `prevalence.xlsx`:
  - **Average:** two means for each predicted sequence, each with a rank, SD and count:
    - **Set mean %:** the mean of the primer-set means, so each primer set weighs the same.
    - **Sample mean %:** the mean over every sample averaged, so each sample weighs the same.

    The tab also shows each primer set's mean and each sample's prevalence, which are the
    columns behind both means.
  - **Unexplained:** the 48 most prevalent unexplained patterns (`--top` to change), ranked the
    same way. These are size-filtered reads that aren't in the library, matched across primer
    sets by generic pattern (mid and spacer names removed).
  - **One tab per primer set:** the prevalence of each sequence in every sample averaged, plus
    the mean, rank, SD and the reads behind each %.
  - **Samples:** which samples were averaged and why the others were left out.

`--values` writes numbers instead of Excel formulas, for reading with pandas or R.

## 8. A trained library (LampTrainLibrary.py)

`LampTrainLibrary.py` builds a larger base library (600 patterns by default) from the reads of
training primer sets. It uses the same results folder:

```bash
python LampTrainLibrary.py results --set ELE:1-6:7 --set MAM:8-11:12
python LampTrainLibrary.py results --set ELE:1-6:7 --size 300
python LampTrainLibrary.py results --set ELE:1:7 --size 300     # on the example data
```

**`--set NAME:POSITIVES:NEGATIVES`** names one training primer set and its samples by barcode
number. `ELE:1-6:7` means: the primer-set folder `ELE` or `ELE_primers`, positive samples
barcode01 to barcode06, negative control barcode07. Numbers can be ranges (`1-6`) or lists
(`1,3,5`); leave the negatives empty (`ELE:1-6:`) if there are none. Give `--set` once per
training set. Without `--set`, the defaults `ELE:1-6:7` and `MAM:8-11:12` are used. They
follow the barcode layout of the LAMPSEQ data, so for your own runs give your own. Sample folders must have the barcode number in their
name (`barcode01`, `barcode1` …).

1. **Pooling:** for each training set, all read patterns of its positive samples, explained or
   not, are pooled. Each pattern's prevalence is its reads divided by all reads of the pooled
   positives.
2. **Base form:** each pattern is written in base-library form: spacer names removed, and mid
   written at every F1–B1c junction. It is kept only if LAMPdecomposer, adapting it back to its
   own primer set, gives exactly the observed pattern.
   - Patterns that can't be written this way, such as reads starting or ending inside a
     spacer, are left out.
   - Patterns with fewer than 3 monomers are left out (`--min-monomers`).
3. **Negative controls:** a pattern seen in a training set's negative control is treated as a
   primer dimer and removed (`--neg-min-reads`, default 1 read). Patterns of the 48-pattern base
   library are never removed.
4. **The library:** IDs 1–48 are the base library. They are followed by the learned patterns,
   ranked by mean prevalence across the training sets, up to `--size` in total.

It writes, in the results folder (or `--outdir`):

- `base_library_600.txt` (the number is `--size`): the library, ready for
  `LAMPdecomposer.py --base`. Its `# trained on:` line names the training sets.
- `training_600.xlsx`: every pattern seen and why it was or wasn't included.

## 9. Reads explained by libraries of different sizes (LampLibrarySizes.py)

`LampLibrarySizes.py` counts, per read size, how many reads of the positive samples each
library explains. It uses the same results folder:

```bash
python LampLibrarySizes.py results                                   # first 30 and first 48
python LampLibrarySizes.py results --library 30 --library 48 --library results/base_library_600.txt
```

- **Positive samples:** a sample is positive for a primer set when at least `--threshold` %
  (default 90) of that set's own predicted sequences are found in it. If no sample is positive,
  every count is 0.
- **Libraries:**
  - `--library N` takes the first N patterns of the base library.
  - `--library FILE` takes every pattern of a base library file, for example a trained one.

  Each library is adapted to every primer set's target exactly as LAMPdecomposer does it. The
  target layout comes from `library_report.txt`.

  A library file with a `# trained on:` line, such as `base_library_600.txt`, is not tested on
  those primer sets, so it isn't scored on its own training data. The Summary gives each
  library's reads tested, reads explained and % explained. `--same-sets` tests every library on
  the same primer sets only.
- **Counts:** raw read counts, with every read and no size filter. Read size is the number of
  monomers in the read: reads with 50 or more go into the `50+` bin (`--max-bin` to change), and
  reads with no monomer hit go into bin 0.
- **`library_sizes.xlsx`** (or `--out FILE`):
  - **Summary:** reads and reads explained by each library, per size.
  - **Reads** and one tab per library: the same per primer set and per positive sample.
  - **Samples:** which samples are positive.
  - **Libraries:** the number of patterns per library and primer set.

`--values` writes numbers instead of Excel formulas.

## Good to know

- **Re-running is cheap.** StringDecomposer only runs again when the monomers have changed
  (new primers, target or settings) or with `--force`. So you can restart an interrupted run,
  or switch `--filter-length` on and off, without waiting for the decomposition again.
- **Several primer sets** can share one output folder: each goes into its own sub-folder,
  named after its primers file. The Excel scripts read all of them.
- **If a file fails,** the others still run. The reason is in `summary.tsv`, and
  StringDecomposer's messages are saved in `stringdecomposer_console.log` in that file's folder.

## Troubleshooting

| Message | What to do |
| --- | --- |
| `StringDecomposer not found` | Activate the environment (`source lampdecomposer-env/bin/activate`), or give the program's path with `--sd` |
| `openpyxl is needed` | `pip install openpyxl` (it is in `requirements.txt`) |
| `<primer> not found in the target` | Check the primer sequence and that the target covers F3 to B3c; `--max-mismatches` allows more mismatches |
| `LAMPdecomposer.py not found` | Keep all scripts in one folder, or give `--lampdecomposer PATH` |
| `no sample folder for positive barcode01` | `LampTrainLibrary.py`: check the `--set` barcode numbers match your sample folder names |

## Citation and licence

If you use LAMPdecomposer, please cite this repository and StringDecomposer:
Dvorkina T., Bzikadze A. V., Pevzner P. A. (2020) The string decomposition problem and its
applications to centromere analysis and assembly. *Bioinformatics* 36 (Suppl. 1), i93–i101.
https://doi.org/10.1093/bioinformatics/btaa454

The example primers and reads come from LAMPSEQ; if you use them, please cite
Yugovich O., Sturrock S., Cave V., Harbison S. A. (2025) LAMPSEQ: Colorimetric LAMP and
nanopore sequencing for rapid species identification in the illegal wildlife trade.
*Forensic Science International: Genetics*, 103412.

LAMPdecomposer is free software: you can use, copy, modify and share it under the terms of
the GNU General Public License, version 3 or (at your option) any later version, the same
licence as LAMPSEQ. It comes with **no warranty**. The full text is in [`LICENSE`](LICENSE).

StringDecomposer is a separate program, installed by `requirements.txt`, with its own licence
(GNU GPL version 2).
