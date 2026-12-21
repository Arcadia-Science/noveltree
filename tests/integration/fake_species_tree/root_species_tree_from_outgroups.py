#!/usr/bin/env bash
# Stand-in for the outgroup and reference rooting scripts: copies the tree under a header
# naming the root source, and writes a one-line QC table.
set -euo pipefail
tree='' output='' qc='' source=''
while (( $# > 0 )); do
    case $1 in
        --species-tree) tree=$2 ;;
        --output) output=$2 ;;
        --qc-output) qc=$2 ;;
        --outgroups) source="outgroups $2" ;;
        --reference-chronogram) source="reference $(cksum < "$2" | tr ' ' '_')" ;;
    esac
    shift 2
done
{ echo "[rooted by $source]"; cat "$tree"; } > "$output"
printf 'root_source\t%s\n' "$source" > "$qc"
