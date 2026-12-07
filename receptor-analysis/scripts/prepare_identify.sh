#!/usr/bin/env bash
set -euo pipefail

GENOME_DIR="${1:?Usage: prepare_identify.sh GENOME_DIR [IDENTIFY_DIR] [mapping.tsv] [query.fasta]}"
IDENTIFY_DIR="${2:-Identify}"
MAPPING_FILE="${3:-}"
QUERY_FILE="${4:-}"
SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
ASSET_DIR="$SCRIPT_DIR/../assets/sensommatic"
PLAN_FILE="${IDENTIFY_DIR}.prepare.tsv"

command -v seqkit >/dev/null
[ -d "$GENOME_DIR" ] || { echo "Missing genome directory: $GENOME_DIR" >&2; exit 1; }
[ -z "$MAPPING_FILE" ] || [ -s "$MAPPING_FILE" ] || { echo "Missing mapping file: $MAPPING_FILE" >&2; exit 1; }
[ -z "$QUERY_FILE" ] || [ -s "$QUERY_FILE" ] || { echo "Missing query FASTA: $QUERY_FILE" >&2; exit 1; }
if [ "${APPLY:-0}" = "1" ] && [ -z "$QUERY_FILE" ]; then
    echo "APPLY=1 requires the confirmed query FASTA as argument 4." >&2
    exit 1
fi

for asset in sensommatic.pl blat2hints.pl ProfileHmms.hmm; do
    [ -s "$ASSET_DIR/$asset" ] || { echo "Missing bundled asset: $ASSET_DIR/$asset" >&2; exit 1; }
done

if [ -n "$MAPPING_FILE" ]; then
    awk -F '\t' 'NR==1 && $1=="genome_file"{next}
        NF!=2 || seen[$1]++ {bad=1}
        END{exit bad}' "$MAPPING_FILE" || {
        echo "mapping.tsv must contain unique genome_file/species_name pairs." >&2
        exit 1
    }
fi

printf "source_file\tspecies_name\tabbreviation\ttarget_file\n" > "$PLAN_FILE"

while IFS= read -r genome; do
    filename=$(basename "$genome")
    stem="$filename"
    stem="${stem%.gz}"
    stem="${stem%.fna}"
    stem="${stem%.fa}"
    stem="${stem%.fasta}"

    if [[ "$stem" =~ ^([A-Z][A-Za-z-]+)_([a-z][A-Za-z-]+)$ ]]; then
        species_name="$stem"
    elif [ -n "$MAPPING_FILE" ]; then
        species_name=$(awk -F '\t' -v file="$filename" \
            'NR==1 && $1=="genome_file"{next} $1==file{print $2}' "$MAPPING_FILE")
    else
        species_name=""
    fi

    [ -n "$species_name" ] || {
        echo "No species name for genome: $filename" >&2
        echo "Add it to mapping.tsv." >&2
        exit 1
    }
    [[ "$species_name" =~ ^([A-Z][A-Za-z-]+)_([a-z][A-Za-z-]+)$ ]] || {
        echo "Invalid binomial species name: $species_name" >&2
        exit 1
    }

    genus="${BASH_REMATCH[1]}"
    species="${BASH_REMATCH[2]}"
    abbreviation="${genus:0:3}${species:0:3}"
    abbreviation="$(tr '[:upper:]' '[:lower:]' <<< "$abbreviation")"
    abbreviation="${abbreviation^}"

    if [[ "$filename" == *.gz ]]; then
        gzip -t "$genome"
        sequence_count=$(gzip -dc "$genome" \
            | seqkit stats -T \
            | awk 'NR==2 {print $4}')
    else
        sequence_count=$(seqkit stats -T "$genome" \
            | awk 'NR==2 {print $4}')
    fi
    [ "${sequence_count:-0}" -gt 0 ] || {
        echo "Genome FASTA contains no sequences: $genome" >&2
        exit 1
    }

    printf "%s\t%s\t%s\t%s/%s/%s.fna\n" \
        "$genome" "$species_name" "$abbreviation" \
        "$IDENTIFY_DIR" "$abbreviation" "$abbreviation" >> "$PLAN_FILE"
done < <(find "$GENOME_DIR" -maxdepth 1 -type f \
    \( -iname '*.fna' -o -iname '*.fa' -o -iname '*.fasta' \
       -o -iname '*.fna.gz' -o -iname '*.fa.gz' -o -iname '*.fasta.gz' \) \
    | sort)

[ "$(wc -l < "$PLAN_FILE")" -gt 1 ] || { echo "No genome FASTA files found." >&2; exit 1; }

awk -F '\t' 'NR>1 && seen[$3]++ {print $3}' "$PLAN_FILE" > "$PLAN_FILE.collisions"
if [ -s "$PLAN_FILE.collisions" ]; then
    echo "Abbreviation collisions found:" >&2
    sort -u "$PLAN_FILE.collisions" >&2
    exit 1
fi
rm -f "$PLAN_FILE.collisions"

while IFS=$'\t' read -r source species_name abbreviation target; do
    [ "$source" = "source_file" ] && continue
    [ ! -e "$IDENTIFY_DIR/$abbreviation" ] || {
        echo "Target already exists: $IDENTIFY_DIR/$abbreviation" >&2
        exit 1
    }
done < "$PLAN_FILE"

echo "Preflight passed. Review: $PLAN_FILE"
[ "${APPLY:-0}" = "1" ] || {
    echo "Rerun with APPLY=1 to create the Identify directory."
    exit 0
}

mkdir -p "$IDENTIFY_DIR"
: > "$IDENTIFY_DIR/commands.txt"

while IFS=$'\t' read -r source species_name abbreviation target; do
    [ "$source" = "source_file" ] && continue

    mkdir "$IDENTIFY_DIR/$abbreviation"
    if [[ "$source" == *.gz ]]; then
        gzip -d "$source"
        source="${source%.gz}"
    fi

    cp "$source" "$target"
    cp "$ASSET_DIR/sensommatic.pl" "$IDENTIFY_DIR/$abbreviation/"
    cp "$ASSET_DIR/blat2hints.pl" "$IDENTIFY_DIR/$abbreviation/"
    cp "$ASSET_DIR/ProfileHmms.hmm" "$IDENTIFY_DIR/$abbreviation/"
    cp "$QUERY_FILE" "$IDENTIFY_DIR/$abbreviation/MammalReceptors.fa"

    printf "cd %s && perl sensommatic.pl %s.fna >> %s.sen.fa\n" \
        "$abbreviation" "$abbreviation" "$abbreviation" \
        >> "$IDENTIFY_DIR/commands.txt"
done < "$PLAN_FILE"

echo "Identify structure created: $IDENTIFY_DIR"
echo "Commands written to: $IDENTIFY_DIR/commands.txt"
