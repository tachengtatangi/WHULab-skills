#!/usr/bin/env bash
set -euo pipefail

IDENTIFY_DIR="${1:-Identify}"
OUT_DIR="${2:-Seqs}"
EXISTING_GFF="${3:-}"
REPORT_DIR="$OUT_DIR/report"
WORK_DIR="$OUT_DIR/.receptor_work"
TM_DIR="$OUT_DIR/DeepTMHMM"
PREDICT_PY="${DEEPTMHMM_PREDICT:-/data/jhh/biosoft/DeepTmhmm/predict.py}"

command -v seqkit >/dev/null
[ -s "$OUT_DIR/total.cds.fasta" ] || { echo "Missing $OUT_DIR/total.cds.fasta" >&2; exit 1; }
[ -s "$OUT_DIR/total.pep.fasta" ] || { echo "Missing $OUT_DIR/total.pep.fasta" >&2; exit 1; }
[ -d "$IDENTIFY_DIR" ] || { echo "Missing input directory: $IDENTIFY_DIR" >&2; exit 1; }

mkdir -p "$REPORT_DIR" "$WORK_DIR"

if [ -n "$EXISTING_GFF" ]; then
    [ -s "$EXISTING_GFF" ] || { echo "Missing DeepTMHMM GFF3: $EXISTING_GFF" >&2; exit 1; }
    TMR_GFF="$EXISTING_GFF"
else
    [ ! -e "$TM_DIR" ] || {
        echo "DeepTMHMM output already exists: $TM_DIR" >&2
        echo "Review it before removing or rerunning." >&2
        exit 1
    }
    [ -f "$PREDICT_PY" ] || { echo "Missing DeepTMHMM predictor: $PREDICT_PY" >&2; exit 1; }

    source /data/jhh/miniconda2/etc/profile.d/conda.sh
    conda activate tmhmm
    python "$PREDICT_PY" --fasta "$OUT_DIR/total.pep.fasta" --output-dir "$TM_DIR"
    TMR_GFF="$TM_DIR/TMRs.gff3"
fi

[ -s "$TMR_GFF" ] || { echo "DeepTMHMM did not produce TMRs.gff3" >&2; exit 1; }

awk '/^# / && /Number of predicted TMRs:/ {print $2 "\t" $NF}' "$TMR_GFF" \
    > "$WORK_DIR/deeptmhmm.tsv"

seqkit seq -n "$OUT_DIR/total.pep.fasta" > "$WORK_DIR/deeptmhmm.input.ids"
cut -f1 "$WORK_DIR/deeptmhmm.tsv" > "$WORK_DIR/deeptmhmm.result.ids"

awk 'NR==FNR{seen[$1]++; next} !($1 in seen){print $1}' \
    "$WORK_DIR/deeptmhmm.result.ids" "$WORK_DIR/deeptmhmm.input.ids" \
    > "$WORK_DIR/deeptmhmm.missing.ids"
awk 'NR==FNR{input[$1]=1; next} !($1 in input){print $1}' \
    "$WORK_DIR/deeptmhmm.input.ids" "$WORK_DIR/deeptmhmm.result.ids" \
    > "$WORK_DIR/deeptmhmm.extra.ids"

if [ -s "$WORK_DIR/deeptmhmm.missing.ids" ] || [ -s "$WORK_DIR/deeptmhmm.extra.ids" ]; then
    echo "DeepTMHMM IDs do not match the input FASTA." >&2
    [ -s "$WORK_DIR/deeptmhmm.missing.ids" ] && {
        echo "Missing IDs:" >&2
        cat "$WORK_DIR/deeptmhmm.missing.ids" >&2
    }
    [ -s "$WORK_DIR/deeptmhmm.extra.ids" ] && {
        echo "Unexpected IDs:" >&2
        cat "$WORK_DIR/deeptmhmm.extra.ids" >&2
    }
    exit 1
fi

printf "id\tpredicted_tmrs\tstatus\n" > "$REPORT_DIR/deeptmhmm.tsv"
awk -F '\t' 'BEGIN{OFS="\t"} {
    status=($2 == 7 ? "kept_7tm" : "pseudo_non7tm")
    print $1, $2, status
}' "$WORK_DIR/deeptmhmm.tsv" >> "$REPORT_DIR/deeptmhmm.tsv"

awk -F '\t' '$2 == 7 {print $1}' "$WORK_DIR/deeptmhmm.tsv" > "$WORK_DIR/keep_7tm.ids"
awk -F '\t' '$2 != 7 {print $1}' "$WORK_DIR/deeptmhmm.tsv" > "$WORK_DIR/non7tm.ids"

if [ -s "$WORK_DIR/non7tm.ids" ]; then
    seqkit grep -f "$WORK_DIR/non7tm.ids" "$OUT_DIR/total.cds.fasta" \
        > "$WORK_DIR/non7tm.cds.fasta"
else
    : > "$WORK_DIR/non7tm.cds.fasta"
fi

seqkit grep -f "$WORK_DIR/keep_7tm.ids" "$OUT_DIR/total.cds.fasta" \
    | seqkit seq -w 0 > "$WORK_DIR/total.7tm.cds.fasta"
seqkit grep -f "$WORK_DIR/keep_7tm.ids" "$OUT_DIR/total.pep.fasta" \
    | seqkit seq -w 0 > "$WORK_DIR/total.7tm.pep.fasta"

rm -f "$OUT_DIR/total.pseudo.cds.fasta" "$OUT_DIR/total.pseudo.pep.fasta"
rm -f "$WORK_DIR"/*.native.ids "$WORK_DIR"/*.pseudo.source.tsv
printf "new_id\told_id\tspecies\tsource\n" > "$REPORT_DIR/pseudo_mapping.tsv"

for species_dir in "$IDENTIFY_DIR"/*; do
    [ -d "$species_dir" ] || continue

    species=$(basename "$species_dir")
    receptor_fasta="$species_dir/${species}.sen.fa"
    native_ids="$WORK_DIR/${species}.native.ids"
    species_cds="$WORK_DIR/${species}.pseudo.cds.fasta"
    source_tsv="$WORK_DIR/${species}.pseudo.source.tsv"

    : > "$species_cds"
    : > "$source_tsv"

    grep '^>' "$receptor_fasta" \
        | grep -Ei '_(TAS2R|T2R)' \
        | grep '_pseudogene_' \
        | sed 's/^>//' > "$native_ids" || true

    if [ -s "$native_ids" ]; then
        seqkit grep -f "$native_ids" "$receptor_fasta" \
            | seqkit replace -p '^(.+)$' -r "${species}_native_{nr}" \
            >> "$species_cds"
        awk -v species="$species" \
            '{print species "_native_" NR "\t" $0 "\tsensommatic_pseudogene"}' \
            "$native_ids" >> "$source_tsv"
    fi

    if [ -s "$WORK_DIR/short.cds.fasta" ]; then
        seqkit seq -n "$WORK_DIR/short.cds.fasta" \
            | awk -v prefix="${species}_" 'index($0, prefix) == 1' \
            > "$WORK_DIR/${species}.short.ids"
        if [ -s "$WORK_DIR/${species}.short.ids" ]; then
            seqkit grep -f "$WORK_DIR/${species}.short.ids" "$WORK_DIR/short.cds.fasta" \
                >> "$species_cds"
            awk -F '\t' -v source="functional_lt270" '
                BEGIN{OFS="\t"}
                NR==FNR {if (FNR>1) old[$1]=$2; next}
                {print $1, old[$1], source}
            ' "$REPORT_DIR/functional_mapping.tsv" \
                "$WORK_DIR/${species}.short.ids" >> "$source_tsv"
        fi
    fi

    if [ -s "$WORK_DIR/non7tm.cds.fasta" ]; then
        seqkit seq -n "$WORK_DIR/non7tm.cds.fasta" \
            | awk -v prefix="${species}_" 'index($0, prefix) == 1' \
            > "$WORK_DIR/${species}.non7tm.ids"
        if [ -s "$WORK_DIR/${species}.non7tm.ids" ]; then
            seqkit grep -f "$WORK_DIR/${species}.non7tm.ids" "$WORK_DIR/non7tm.cds.fasta" \
                >> "$species_cds"
            awk -F '\t' -v source="functional_non7tm" '
                BEGIN{OFS="\t"}
                NR==FNR {if (FNR>1) old[$1]=$2; next}
                {print $1, old[$1], source}
            ' "$REPORT_DIR/functional_mapping.tsv" \
                "$WORK_DIR/${species}.non7tm.ids" >> "$source_tsv"
        fi
    fi

    if [ -s "$species_cds" ]; then
        seqkit replace -p '^(.+)$' -r "${species}_pseudo_{nr}" "$species_cds" \
            >> "$OUT_DIR/total.pseudo.cds.fasta"
        awk -F '\t' -v species="$species" 'BEGIN{OFS="\t"} {
            print species "_pseudo_" NR, $2, species, $3
        }' "$source_tsv" >> "$REPORT_DIR/pseudo_mapping.tsv"
    fi
done

mv "$WORK_DIR/total.7tm.cds.fasta" "$OUT_DIR/total.cds.fasta"
mv "$WORK_DIR/total.7tm.pep.fasta" "$OUT_DIR/total.pep.fasta"

[ -s "$OUT_DIR/total.pseudo.cds.fasta" ] || {
    echo "No pseudogene candidates were collected." >&2
    exit 1
}
seqkit seq -w 0 "$OUT_DIR/total.pseudo.cds.fasta" \
    > "$WORK_DIR/total.pseudo.cds.fasta"
mv "$WORK_DIR/total.pseudo.cds.fasta" "$OUT_DIR/total.pseudo.cds.fasta"

seqkit translate -w 0 "$OUT_DIR/total.pseudo.cds.fasta" \
    > "$OUT_DIR/total.pseudo.pep.fasta"

seqkit seq -n "$OUT_DIR/total.cds.fasta" > "$WORK_DIR/validate.cds.ids"
seqkit seq -n "$OUT_DIR/total.pep.fasta" > "$WORK_DIR/validate.pep.ids"
diff -u "$WORK_DIR/validate.cds.ids" "$WORK_DIR/validate.pep.ids"

seqkit seq -n "$OUT_DIR/total.pseudo.cds.fasta" > "$WORK_DIR/validate.pseudo.cds.ids"
seqkit seq -n "$OUT_DIR/total.pseudo.pep.fasta" > "$WORK_DIR/validate.pseudo.pep.ids"
diff -u "$WORK_DIR/validate.pseudo.cds.ids" "$WORK_DIR/validate.pseudo.pep.ids"

if seqkit fx2tab -n -l "$OUT_DIR/total.pep.fasta" | awk -F '\t' '$2 < 270 {exit 1}'; then
    :
else
    echo "Final functional proteins contain sequences shorter than 270 aa." >&2
    exit 1
fi

initial=$(awk 'NR>1{n++} END{print n+0}' "$REPORT_DIR/functional_mapping.tsv")
short=$(awk -F '\t' 'NR>1 && $4=="pseudo_short"{n++} END{print n+0}' "$REPORT_DIR/length_filter.tsv")
duplicates=$(awk 'NR>1{n++} END{print n+0}' "$REPORT_DIR/duplicate_cds.tsv")
non7=$(awk -F '\t' 'NR>1 && $3=="pseudo_non7tm"{n++} END{print n+0}' "$REPORT_DIR/deeptmhmm.tsv")
final=$(grep -c '^>' "$OUT_DIR/total.cds.fasta")
native=$(awk -F '\t' 'NR>1 && $4=="sensommatic_pseudogene"{n++} END{print n+0}' "$REPORT_DIR/pseudo_mapping.tsv")
pseudo=$(grep -c '^>' "$OUT_DIR/total.pseudo.cds.fasta")

printf "category\tcount\n" > "$REPORT_DIR/summary.tsv"
printf "initial_functional\t%s\n" "$initial" >> "$REPORT_DIR/summary.tsv"
printf "functional_lt270\t%s\n" "$short" >> "$REPORT_DIR/summary.tsv"
printf "removed_exact_cds\t%s\n" "$duplicates" >> "$REPORT_DIR/summary.tsv"
printf "functional_non7tm\t%s\n" "$non7" >> "$REPORT_DIR/summary.tsv"
printf "final_functional\t%s\n" "$final" >> "$REPORT_DIR/summary.tsv"
printf "native_pseudogene\t%s\n" "$native" >> "$REPORT_DIR/summary.tsv"
printf "final_pseudo\t%s\n" "$pseudo" >> "$REPORT_DIR/summary.tsv"

[ "$initial" -eq $((short + duplicates + non7 + final)) ] || {
    echo "Functional count conservation failed." >&2
    exit 1
}
[ "$pseudo" -eq $((native + short + non7)) ] || {
    echo "Pseudogene count conservation failed." >&2
    exit 1
}

echo "DeepTMHMM filtering and pseudogene collection complete."
seqkit stats "$OUT_DIR"/total*.fasta
