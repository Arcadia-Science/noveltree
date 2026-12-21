#!/usr/bin/env bash
# Stand-in for prepare_species_tree.py: copies the tree under a header naming its species.
set -euo pipefail
supplied=no
if [[ $1 == --supplied ]]; then supplied=yes; shift; fi
source=$1 output=$2
shift 2
{ echo "[prepared supplied=$supplied species=$*]"; cat "$source"; } > "$output"
