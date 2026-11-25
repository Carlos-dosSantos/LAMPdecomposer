#!/usr/bin/env bash
# Download the example reads from the LAMPSEQ test data
# (https://github.com/oliviayugovich/LAMPSEQ, Yugovich et al. 2025, GPL-3.0).
# The files are taken from one fixed commit and checked against their SHA-256,
# so everyone gets exactly the same data.
set -euo pipefail

COMMIT=28233156c13c9bd2c162e2c249716407bf057507
BASE="https://raw.githubusercontent.com/oliviayugovich/LAMPSEQ/${COMMIT}/test_data/00_raw_data"
DIR="$(cd "$(dirname "$0")" && pwd)/reads"

# file  sha256  (barcode01 = ELE positive, barcode07 = ELE negative control)
FILES="
barcode01.fastq 55e3a18c485d69fb64916167f6567fa48c7c1bb2d14f33896e9d55ea6ddce6dd
barcode07.fastq 3a03ff51ae5fe76ce8a5a2ca0d0bfa22bafa31a9cc366d89d8a4f69bb718dab6
"

sha256() {
    if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1
    else shasum -a 256 "$1" | cut -d' ' -f1; fi
}
fetch() {
    if command -v curl >/dev/null; then curl -fsSL -o "$2" "$1"
    else wget -q -O "$2" "$1"; fi
}

mkdir -p "$DIR"
trap 'rm -f "$DIR"/*.part' EXIT        # never leave a half-downloaded file behind
echo "$FILES" | while read -r name sum; do
    [ -z "$name" ] && continue
    out="$DIR/$name"
    if [ -f "$out" ] && [ "$(sha256 "$out")" = "$sum" ]; then
        echo "already here: $name"
        continue
    fi
    echo "downloading:  $name"
    fetch "$BASE/$name" "$out.part"
    if [ "$(sha256 "$out.part")" != "$sum" ]; then
        rm -f "$out.part"
        echo "ERROR: $name does not match its checksum; not saved" >&2
        exit 1
    fi
    mv "$out.part" "$out"
done
echo "Example reads are in $DIR"
