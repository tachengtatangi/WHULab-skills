#!/usr/bin/env bash
set -euo pipefail

SKILL_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
TEST_ROOT=$(mktemp -d)
trap 'rm -rf "$TEST_ROOT"' EXIT

cd "$TEST_ROOT"
mkdir -p Identify/Homsap Identify/Musmus

make_cds() {
    local amino_acids=$1
    printf 'ATG'
    awk -v n="$((amino_acids - 1))" 'BEGIN{for(i=1;i<=n;i++)printf "GCT"}'
    printf 'TAA\n'
}

{
    echo ">chr1_TAS2R1_functional_fwd_1_813|augustus"
    make_cds 270
    echo ">chr1_TAS2R2_functional_fwd_1000_1815|augustus"
    make_cds 271
    echo ">chr1_TAS2R2_functional_fwd_2000_2815|augustus"
    make_cds 271
    echo ">chr1_TAS2R3_functional_fwd_3000_3812|augustus"
    printf 'ATG'
    awk 'BEGIN{for(i=1;i<=119;i++)printf "GCT"; printf "GCC"; for(i=1;i<=150;i++)printf "GCT"; printf "TAA\n"}'
    echo ">chr1_TAS2R4_functional_fwd_4000_4809|augustus"
    make_cds 269
    echo ">chr1_TAS2R5_pseudogene_nonsense_fwd_5000_5030|sensommatic"
    printf 'ATGGCTTAAGCTTAA\n'
} > Identify/Homsap/Homsap.sen.fa

{
    echo ">chr2_TAS2R1_functional_fwd_1_816|augustus"
    make_cds 271
    echo ">chr2_TAS2R2_pseudogene_short_fwd_1000_1015|augustus"
    printf 'ATGGCTGCTTAA\n'
} > Identify/Musmus/Musmus.sen.fa

OVERWRITE=1 bash "$SKILL_DIR/scripts/01_extract_filter_length.sh" Identify Seqs

[ "$(grep -c '^>' Seqs/total.cds.fasta)" -eq 5 ]
[ "$(grep -c '^>' Seqs/.receptor_work/short.cds.fasta)" -eq 1 ]
grep -q $'Homsap_1\tHomsap\t270\tkept' Seqs/report/length_filter.tsv
grep -q $'Homsap_5\tHomsap\t269\tpseudo_short' Seqs/report/length_filter.tsv
if bash "$SKILL_DIR/scripts/01_extract_filter_length.sh" Identify Seqs 2>/dev/null; then
    echo "Expected overwrite protection test to fail." >&2
    exit 1
fi

bash "$SKILL_DIR/scripts/02_dedup_cds.sh" Seqs

[ "$(grep -c '^>' Seqs/total.cds.fasta)" -eq 4 ]
grep -q $'Homsap\tHomsap_2\tHomsap_3\tremoved_exact_cds' Seqs/report/duplicate_cds.tsv
grep -q $'Homsap\tHomsap_2\tHomsap_4\tno\tkept_distinct_cds' Seqs/report/duplicate_peptide.tsv
grep -q '^>Musmus_1$' Seqs/total.cds.fasta

cat > test_TMRs.gff3 <<'EOF'
##gff-version 3
# Homsap_1 Number of predicted TMRs: 7
//
# Homsap_2 Number of predicted TMRs: 6
//
# Homsap_4 Number of predicted TMRs: 7
//
# Musmus_1 Number of predicted TMRs: 7
//
EOF

bash "$SKILL_DIR/scripts/03_deeptmhmm_and_pseudo.sh" Identify Seqs test_TMRs.gff3

[ "$(grep -c '^>' Seqs/total.cds.fasta)" -eq 3 ]
[ "$(grep -c '^>' Seqs/total.pseudo.cds.fasta)" -eq 4 ]
grep -q '^>Homsap_pseudo_1$' Seqs/total.pseudo.cds.fasta
grep -q '^>Homsap_pseudo_2$' Seqs/total.pseudo.cds.fasta
grep -q '^>Homsap_pseudo_3$' Seqs/total.pseudo.cds.fasta
[ "$(seqkit grep -n -p Homsap_pseudo_1 Seqs/total.pseudo.pep.fasta | seqkit seq -s -w 0)" = "MA*A*" ]
! grep -q 'Homsap_3' Seqs/report/pseudo_mapping.tsv
grep -q $'functional_lt270$' Seqs/report/pseudo_mapping.tsv
grep -q $'functional_non7tm$' Seqs/report/pseudo_mapping.tsv
grep -q 'chr1_TAS2R4_functional' Seqs/report/pseudo_mapping.tsv
grep -q 'chr1_TAS2R2_functional' Seqs/report/pseudo_mapping.tsv
grep -q $'initial_functional\t6' Seqs/report/summary.tsv
grep -q $'functional_lt270\t1' Seqs/report/summary.tsv
grep -q $'removed_exact_cds\t1' Seqs/report/summary.tsv
grep -q $'functional_non7tm\t1' Seqs/report/summary.tsv
grep -q $'final_functional\t3' Seqs/report/summary.tsv
grep -q $'native_pseudogene\t2' Seqs/report/summary.tsv
grep -q $'final_pseudo\t4' Seqs/report/summary.tsv

for fasta in \
    Seqs/total.cds.fasta \
    Seqs/total.pep.fasta \
    Seqs/total.pseudo.cds.fasta \
    Seqs/total.pseudo.pep.fasta
do
    awk '
        /^>/ {
            if (seen_header && sequence_lines != 1) exit 1
            seen_header=1
            sequence_lines=0
            next
        }
        {sequence_lines++}
        END {
            if (!seen_header || sequence_lines != 1) exit 1
        }
    ' "$fasta"
done

cp -a Identify Identify_missing
sed -i '/Musmus_1 Number/d' test_TMRs.gff3
if bash "$SKILL_DIR/scripts/03_deeptmhmm_and_pseudo.sh" Identify_missing Seqs test_TMRs.gff3 2>/dev/null; then
    echo "Expected missing DeepTMHMM ID test to fail." >&2
    exit 1
fi

echo "Receptor workflow tests passed."
