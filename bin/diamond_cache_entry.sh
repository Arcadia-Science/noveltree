#!/usr/bin/env bash
# Convert one DIAMOND hit table to or from a search cache entry.
#
#   diamond_cache_entry.sh pack   <hits.txt.gz>  <query> <target> <entry.txt.gz>
#   diamond_cache_entry.sh unpack <entry.txt.gz> <query> <target> <hits.txt.gz>
#
# OrthoFinder names proteins <species number>_<protein number>. Species numbers
# change when species are added or removed; protein numbers follow the order of
# each proteome and do not. An entry stores the hits with the species numbers
# removed from the first two columns, and unpacking puts the current numbers
# back. Every other byte of every line is kept.
set -euo pipefail

if [[ $# -ne 5 || ( $1 != pack && $1 != unpack ) ]]; then
    echo "usage: $0 pack|unpack <input.gz> <query> <target> <output.gz>" >&2
    exit 64
fi
mode=$1 input=$2 query=$3 target=$4 output=$5

gzip -t "$input"
if [[ $mode == pack ]]; then
    gzip -dc "$input" | awk -F '\t' -v OFS='\t' -v q="${query}_" -v t="${target}_" '
        index($1, q) != 1 || index($2, t) != 1 {
            printf "Unexpected protein IDs on line %d: %s %s (expected %s* %s*)\n", NR, $1, $2, q, t > "/dev/stderr"
            exit 65
        }
        { $1 = substr($1, length(q) + 1); $2 = substr($2, length(t) + 1); print }' \
        | gzip -n > "${output}.partial"
else
    gzip -dc "$input" | awk -F '\t' -v OFS='\t' -v q="${query}_" -v t="${target}_" '
        { $1 = q $1; $2 = t $2; print }' \
        | gzip -n > "${output}.partial"
fi
mv "${output}.partial" "$output"
