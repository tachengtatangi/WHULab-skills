#!/usr/bin/env bash
set -euo pipefail

IDENTIFY_DIR="${1:-Identify}"
OUT_DIR="${2:-Seqs}"
REPORT_DIR="$OUT_DIR/report"
WORK_DIR="$OUT_DIR/.receptor_work"

command -v seqkit >/dev/null
[ -d "$IDENTIFY_DIR" ] || { echo "Missing input directory: $IDENTIFY_DIR" >&2; exit 1; }

existing=()
for file in "$OUT_DIR/total.cds.fasta" "$OUT_DIR/total.pep.fasta" "$REPORT_DIR/functional_mapping.tsv"; do
    [ -e "$file" ] && existing+=("$file")
done
if [ "${#existing[@]}" -gt 0 ] && [ "${OVERWRITE:-0}" != "1" ]; then
    printf 'Existing outputs found:\n' >&2
    printf '  %s\n' "${existing[@]}" >&2
    echo "Review them, then rerun with OVERWRITE=1." >&2
    exit 1
fi

mkdir -p "$OUT_DIR" "$REPORT_DIR" "$WORK_DIR"
rm -f "$OUT_DIR/total.cds.fasta" "$OUT_DIR/total.pep.fasta"
rm -f "$WORK_DIR/raw.functional.cds.fasta" "$WORK_DIR/raw.functional.pep.fasta"
rm -f "$WORK_DIR/short.cds.fasta" "$WORK_DIR/short.pep.fasta"
rm -f "$WORK_DIR"/*.functional.ids

printf "new_id\told_id\tspecies\n" > "$REPORT_DIR/functional_mapping.tsv"

for species_dir in "$IDENTIFY_DIR"/*; do
    [ -d "$species_dir" ] || continue

    species=$(basename "$species_dir")
    receptor_fasta="$species_dir/${species}.sen.fa"
    ids_file="$WORK_DIR/${species}.functional.ids"

    [ -s "$receptor_fasta" ] || { echo "Missing receptor FASTA: $receptor_fasta" >&2; exit 1; }

    grep '^>' "$receptor_fasta" \
        | grep -Ei '_(TAS2R|T2R)' \
        | grep '_functional_' \
        | sed 's/^>//' > "$ids_file" || true

    [ -s "$ids_file" ] || continue

    seqkit grep -f "$ids_file" "$receptor_fasta" \
        | seqkit replace -p '^(.+)$' -r "${species}_{nr}" \
        >> "$WORK_DIR/raw.functional.cds.fasta"

    awk -v species="$species" \
        '{print species "_" NR "\t" $0 "\t" species}' \
        "$ids_file" >> "$REPORT_DIR/functional_mapping.tsv"
done

[ -s "$WORK_DIR/raw.functional.cds.fasta" ] || { echo "No functional TAS2R records found." >&2; exit 1; }

seqkit translate --trim -w 0 "$WORK_DIR/raw.functional.cds.fasta" \
    > "$WORK_DIR/raw.functional.pep.fasta"

seqkit seq -m 270 -w 0 "$WORK_DIR/raw.functional.pep.fasta" > "$OUT_DIR/total.pep.fasta"
seqkit seq -M 269 -w 0 "$WORK_DIR/raw.functional.pep.fasta" > "$WORK_DIR/short.pep.fasta"

seqkit seq -n "$OUT_DIR/total.pep.fasta" > "$WORK_DIR/keep_length.ids"
seqkit seq -n "$WORK_DIR/short.pep.fasta" > "$WORK_DIR/short.ids"

seqkit grep -f "$WORK_DIR/keep_length.ids" "$WORK_DIR/raw.functional.cds.fasta" \
    | seqkit seq -w 0 > "$OUT_DIR/total.cds.fasta"
if [ -s "$WORK_DIR/short.ids" ]; then
    seqkit grep -f "$WORK_DIR/short.ids" "$WORK_DIR/raw.functional.cds.fasta" \
        | seqkit seq -w 0 > "$WORK_DIR/short.cds.fasta"
else
    : > "$WORK_DIR/short.cds.fasta"
fi

printf "id\tspecies\tprotein_length\tstatus\n" > "$REPORT_DIR/length_filter.tsv"
seqkit fx2tab -n -l "$WORK_DIR/raw.functional.pep.fasta" \
    | awk -F '\t' 'BEGIN{OFS="\t"} {
        species=$1; sub(/_.*/, "", species)
        status=($2 >= 270 ? "kept" : "pseudo_short")
        print $1, species, $2, status
    }' >> "$REPORT_DIR/length_filter.tsv"

seqkit seq -n "$OUT_DIR/total.cds.fasta" > "$WORK_DIR/validate.cds.ids"
seqkit seq -n "$OUT_DIR/total.pep.fasta" > "$WORK_DIR/validate.pep.ids"
diff -u "$WORK_DIR/validate.cds.ids" "$WORK_DIR/validate.pep.ids"

echo "Length filtering complete."
seqkit stats "$OUT_DIR/total.cds.fasta" "$OUT_DIR/total.pep.fasta"
