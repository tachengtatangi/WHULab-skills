#!/usr/bin/env bash
set -euo pipefail

SKILL_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
TEST_ROOT=$(mktemp -d)
trap 'rm -rf "$TEST_ROOT"' EXIT

mkdir -p "$TEST_ROOT/genomes"
printf '>chr1\nATGC\n' > "$TEST_ROOT/genomes/Homo_sapiens.fna"
printf '>chr1\nATGC\n' > "$TEST_ROOT/genomes/GCF_test_genomic.fna"
gzip "$TEST_ROOT/genomes/GCF_test_genomic.fna"
printf '>query\nATGATG\n' > "$TEST_ROOT/query.fasta"

cat > "$TEST_ROOT/mapping.tsv" <<'EOF'
genome_file	species_name
GCF_test_genomic.fna.gz	Mus_musculus
EOF

cd "$TEST_ROOT"
bash "$SKILL_DIR/scripts/prepare_identify.sh" genomes Identify mapping.tsv
[ -s Identify.prepare.tsv ]
[ ! -d Identify ]
if APPLY=1 bash "$SKILL_DIR/scripts/prepare_identify.sh" genomes Identify mapping.tsv 2>/dev/null; then
    echo "Expected preparation without a confirmed query to fail." >&2
    exit 1
fi
[ ! -d Identify ]
[ -f genomes/GCF_test_genomic.fna.gz ]

APPLY=1 bash "$SKILL_DIR/scripts/prepare_identify.sh" genomes Identify mapping.tsv query.fasta
[ -s Identify/Homsap/Homsap.fna ]
[ -s Identify/Musmus/Musmus.fna ]
[ ! -e genomes/GCF_test_genomic.fna.gz ]
cmp query.fasta Identify/Homsap/MammalReceptors.fa
cmp query.fasta Identify/Musmus/MammalReceptors.fa
grep -q '^cd Homsap && perl sensommatic.pl Homsap.fna >> Homsap.sen.fa$' Identify/commands.txt
grep -q '^cd Musmus && perl sensommatic.pl Musmus.fna >> Musmus.sen.fa$' Identify/commands.txt
if APPLY=1 bash "$SKILL_DIR/scripts/prepare_identify.sh" genomes Identify mapping.tsv query.fasta 2>/dev/null; then
    echo "Expected existing target protection test to fail." >&2
    exit 1
fi

mkdir collision
printf '>a\nATGC\n' > collision/Homo_sapiens.fna
printf '>b\nATGC\n' > collision/Hom_sapiens.fna
if bash "$SKILL_DIR/scripts/prepare_identify.sh" collision Collision 2>/dev/null; then
    echo "Expected abbreviation collision test to fail." >&2
    exit 1
fi

mkdir unmapped
printf '>a\nATGC\n' > unmapped/GCF_unknown_genomic.fna
if bash "$SKILL_DIR/scripts/prepare_identify.sh" unmapped Unmapped 2>/dev/null; then
    echo "Expected missing mapping test to fail." >&2
    exit 1
fi

mkdir empty
: > empty/Homo_sapiens.fna
if bash "$SKILL_DIR/scripts/prepare_identify.sh" empty Empty 2>/dev/null; then
    echo "Expected empty FASTA test to fail." >&2
    exit 1
fi

cat > duplicate_mapping.tsv <<'EOF'
genome_file	species_name
one.fna	Homo_sapiens
one.fna	Mus_musculus
EOF
if bash "$SKILL_DIR/scripts/prepare_identify.sh" unmapped Duplicate duplicate_mapping.tsv 2>/dev/null; then
    echo "Expected duplicate mapping test to fail." >&2
    exit 1
fi

echo "Identify preparation tests passed."
