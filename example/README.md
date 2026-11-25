# Example data

| File | What it is | Source |
| --- | --- | --- |
| `ELE_primers.fasta` | LAMP primers for elephant (ELE) | Yugovich et al. 2025 (see below) |
| `ELE_target.fasta` | *Elephas maximus* mitochondrial genome | NCBI RefSeq [NC_005129.2](https://www.ncbi.nlm.nih.gov/nuccore/NC_005129.2) |
| `reads/barcode01.fastq` | ELE primers, elephant DNA (1 ng): positive | LAMPSEQ test data, downloaded by `get_example_data.sh` |
| `reads/barcode07.fastq` | ELE primers, no DNA: negative control | LAMPSEQ test data, downloaded by `get_example_data.sh` |

## Getting the reads

The reads are not stored in this repository. They come from the test data of
[LAMPSEQ](https://github.com/oliviayugovich/LAMPSEQ), `test_data/00_raw_data/`, at commit
[`2823315`](https://github.com/oliviayugovich/LAMPSEQ/tree/28233156c13c9bd2c162e2c249716407bf057507/test_data/00_raw_data).
Download them with:

```bash
bash example/get_example_data.sh
```

The script downloads both files from that commit into `example/reads/` and checks them
against these SHA-256 checksums, so you get exactly the files the results below were made
from:

| File | Reads | SHA-256 |
| --- | --- | --- |
| `barcode01.fastq` | 10,043 | `55e3a18c485d69fb64916167f6567fa48c7c1bb2d14f33896e9d55ea6ddce6dd` |
| `barcode07.fastq` | 1,213 | `3a03ff51ae5fe76ce8a5a2ca0d0bfa22bafa31a9cc366d89d8a4f69bb718dab6` |

Sample roles are taken from LAMPSEQ's `test_data/test_data_analysis_sheet.csv`
(barcode07 is listed as `ANEG`). The `barcode=` field in the read headers was written by
the original sequencing run, so it does not always match the file name.

## Expected results

| Sample | Reads | Size filtered | % of these explained | Predicted sequences found |
| --- | --- | --- | --- | --- |
| barcode01 | 10,043 | 8,378 | 62.35% | 48 / 48 |
| barcode07 | 1,213 | 953 | 0.21% | 2 / 48 |

`SNPdetector.py --primer LB` calls barcode01 as *Elephas maximus*, which matches
LAMPSEQ's own species call for this sample.

## Credit and licence

The reads are a subset of the data from:

> Yugovich, O., Sturrock, S., Cave, V., & Harbison, S. A. (2025). LAMPSEQ: Colorimetric LAMP
> and nanopore sequencing for rapid species identification in the illegal wildlife trade.
> *Forensic Science International: Genetics*, 103412.

Please cite that paper if you use the example data. LAMPSEQ is distributed under the
GNU GPL v3.0; see its repository for the terms.
