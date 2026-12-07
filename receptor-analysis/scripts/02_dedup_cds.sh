#!/usr/bin/env bash
set -euo pipefail

OUT_DIR="${1:-Seqs}"
REPORT_DIR="$OUT_DIR/report"
WORK_DIR="$OUT_DIR/.receptor_work"

command -v seqkit >/dev/null
[ -s "$OUT_DIR/total.cds.fasta" ] || { echo "Missing $OUT_DIR/total.cds.fasta" >&2; exit 1; }
[ -s "$OUT_DIR/total.pep.fasta" ] || { echo "Missing $OUT_DIR/total.pep.fasta" >&2; exit 1; }

mkdir -p "$REPORT_DIR" "$WORK_DIR"

seqkit fx2tab -i -Q "$OUT_DIR/total.cds.fasta" > "$WORK_DIR/current.cds.tsv"
seqkit fx2tab -i -Q "$OUT_DIR/total.pep.fasta" > "$WORK_DIR/current.pep.tsv"

printf "species\trepresentative_id\tduplicate_id\taction\n" > "$REPORT_DIR/duplicate_cds.tsv"
awk -F '\t' -v report="$REPORT_DIR/duplicate_cds.tsv" '
    BEGIN{OFS="\t"}
    {
        species=$1; sub(/_.*/, "", species)
        key=species SUBSEP $2
        if (key in first) {
            print species, first[key], $1, "removed_exact_cds" >> report
        } else {
            first[key]=$1
            print $1
        }
    }
' "$WORK_DIR/current.cds.tsv" > "$WORK_DIR/dedup.keep.ids"

printf "species\trepresentative_id\tmember_id\tcds_equal\taction\n" \
    > "$REPORT_DIR/duplicate_peptide.tsv"
awk -F '\t' '
    BEGIN{OFS="\t"}
    NR==FNR {cds[$1]=$2; next}
    {
        species=$1; sub(/_.*/, "", species)
        key=species SUBSEP $2
        if (key in first) {
            equal=(cds[first[key]] == cds[$1] ? "yes" : "no")
            action=(equal == "yes" ? "removed_exact_cds" : "kept_distinct_cds")
            print species, first[key], $1, equal, action
        } else {
            first[key]=$1
        }
    }
' "$WORK_DIR/current.cds.tsv" "$WORK_DIR/current.pep.tsv" \
    >> "$REPORT_DIR/duplicate_peptide.tsv"

seqkit grep -f "$WORK_DIR/dedup.keep.ids" "$OUT_DIR/total.cds.fasta" \
    | seqkit seq -w 0 > "$WORK_DIR/total.dedup.cds.fasta"
seqkit grep -f "$WORK_DIR/dedup.keep.ids" "$OUT_DIR/total.pep.fasta" \
    | seqkit seq -w 0 > "$WORK_DIR/total.dedup.pep.fasta"

mv "$WORK_DIR/total.dedup.cds.fasta" "$OUT_DIR/total.cds.fasta"
mv "$WORK_DIR/total.dedup.pep.fasta" "$OUT_DIR/total.pep.fasta"

seqkit seq -n "$OUT_DIR/total.cds.fasta" > "$WORK_DIR/validate.cds.ids"
seqkit seq -n "$OUT_DIR/total.pep.fasta" > "$WORK_DIR/validate.pep.ids"
diff -u "$WORK_DIR/validate.cds.ids" "$WORK_DIR/validate.pep.ids"

if seqkit fx2tab -i -Q "$OUT_DIR/total.cds.fasta" \
    | awk -F '\t' '{species=$1; sub(/_.*/, "", species); key=species SUBSEP $2; if(seen[key]++) exit 1}'; then
    :
else
    echo "Within-species duplicate CDS remain after filtering." >&2
    exit 1
fi

echo "Within-species CDS deduplication complete."
seqkit stats "$OUT_DIR/total.cds.fasta" "$OUT_DIR/total.pep.fasta"
