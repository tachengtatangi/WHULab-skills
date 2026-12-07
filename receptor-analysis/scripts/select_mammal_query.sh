#!/usr/bin/env bash
set -euo pipefail

FAMILY="${1:?Usage: select_mammal_query.sh FAMILY OUTPUT.fasta}"
OUTPUT="${2:?Usage: select_mammal_query.sh FAMILY OUTPUT.fasta}"
SKILL_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
REFERENCE="$SKILL_DIR/assets/sensommatic/MammalReceptors.fa"
SEQKIT=/data/jhh/miniconda2/envs/hgt/bin/seqkit

# Match gene labels at underscore boundaries, including upstream aliases.
case "${FAMILY^^}" in
    OR) PATTERN='_(OR([0-9]|PROTEIN|CLASS|GPCR|OLFR)|OLFR|OLR)' ;;
    TAS1R|T1R) PATTERN='_(TAS1R|T1R)' ;;
    TAS2R|T2R) PATTERN='_(TAS2R|T2R)' ;;
    TAAR) PATTERN='_TAAR' ;;
    V1R|VN1R) PATTERN='_(VN1R?|VMN1R?|VOM1|V1R)' ;;
    V2R|VN2R) PATTERN='_(VN2R?|VMN2R?|VOM2|V2R)' ;;
    OPN|RH|RHO|OPSIN) PATTERN='_(OPN|RHO|RH[0-9])' ;;
    *) echo "Unsupported family: $FAMILY. Choose OR, TAS1R, TAS2R, TAAR, V1R, V2R, or OPN." >&2; exit 1 ;;
esac

count=$("$SEQKIT" grep -i -r -C -p "$PATTERN" "$REFERENCE")
[ "$count" -gt 0 ] || { echo "No $FAMILY records in $REFERENCE" >&2; exit 1; }
(set -o noclobber; "$SEQKIT" grep -i -r -p "$PATTERN" "$REFERENCE" > "$OUTPUT")
printf 'Selected %s %s reference records: %s\n' "$count" "$FAMILY" "$OUTPUT"
