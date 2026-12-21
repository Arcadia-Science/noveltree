#!/usr/bin/env bash
# Run from a family task directory. Keep every public output under its final relative path.
set -euo pipefail
method=$1 family=$2 fasta=$(realpath "$3") mapping=$(realpath "$4") threads=$5
trimmer=$6 min_length=$7 min_proteins=$8 min_species=$9 properties=${10}
prefix=$(basename "$3")
shift 10
prefix=${prefix%.*}
work=$PWD
mkdir -p alignments/original/species_protein_maps
cd alignments/original
postprocess_failure() {
    # Preserve a retry for a killed trimmer or properties process. Neither error should select FAMSA.
    if (( $1 >= 128 )); then exit 75; fi
    exit 65
}
alignment="${prefix}_${method}.fa"
report_primary_failure() {
    # Last attempt with PRIMARY_FAILURE_REPORT set: record why the primary aligner failed and
    # finish without an alignment, so the family can go to FAMSA without waiting for others.
    local status=$1
    if (( status == 65 || status == 75 )); then exit "$status"; fi
    cd "$work"
    rm -rf alignments
    mkdir -p alignments/fallback_events
    printf '%s\t%s\tfailed after %s attempt(s), exit %s\n' "$family" "$PRIMARY_FAILURE_ALIGNER" \
        "$PRIMARY_FAILURE_ATTEMPT" "$status" > "alignments/fallback_events/${family}.tsv"
    exit 0
}
if [[ -n ${PRIMARY_FAILURE_REPORT:-} && $method != famsa ]]; then
    trap 'report_primary_failure $?' ERR
fi
case "$method" in
    # One thread: MAFFT's multithreaded iterative refinement depends on thread timing,
    # so the same family gives different alignments from run to run under load.
    linsi) time mafft --thread 1 --localpair --maxiterate 1000 --anysymbol "$fasta" > "$alignment" ;;
    einsi) time mafft --thread 1 --genafpair --maxiterate 1000 --ep 0 --anysymbol "$fasta" > "$alignment" ;;
    emma)
        time light_emma.py --workdir alignment-work -i "$fasta" -o alignment-work/full.fa -t "$threads" \
            --prefilter auto --insertions lowercase --report "${prefix}_emma.json"
        trap 'postprocess_failure $?' ERR
        prepare_emma_alignment.py alignment-work/full.fa "$alignment" "${prefix}_emma_full.fa.gz" "${prefix}_emma.json" "$threads"
        rm -rf alignment-work
        ;;
    famsa) time famsa -t "$threads" "$@" "$fasta" "$alignment" ;;
    *) echo "Unknown aligner $method" >&2; exit 65 ;;
esac
# Only a primary aligner failure should send this family to FAMSA.
trap 'postprocess_failure $?' ERR
cp "$mapping" "species_protein_maps/${prefix}_map.link"
original="$PWD/$alignment"
cleaned=$original
cd "$work"
if [[ $trimmer != none ]]; then
    mkdir -p alignments/trimmed/species_protein_maps
    cd alignments/trimmed
    stem=${alignment%.fa}
    cleaned="$PWD/${stem}_${trimmer}.fa"
    case "$trimmer" in
        clipkit)
            if [[ -d /opt/trim/bin ]]; then export PATH="/opt/trim/bin:$PATH"; fi
            time clipkit "$original" -o unfiltered.fa
            width=$(awk '!/^>/{print length; exit}' unfiltered.fa)
            if (( width >= min_length )); then
                seqmagick convert --min-ungapped-length "$min_length" unfiltered.fa "$cleaned"
            fi
            rm unfiltered.fa
            ;;
        cialign)
            args=()
            if (( min_length )); then args+=(--remove_short "--remove_min_length=$min_length"); fi
            if [[ -d /opt/cialign/bin ]]; then export PATH="/opt/cialign/bin:$PATH"; fi
            time CIAlign --infile "$original" --outfile_stem="$stem" "${args[@]}" \
                --crop_divergent_min_prop_ident=0.25 --crop_divergent_min_prop_nongap=0.25 --crop_ends \
                --remove_insertions --insertion_min_size=5 --insertion_max_size=200 \
                --remove_divergent --remove_divergent_minperc=0.15
            mv "${stem}_cleaned.fasta" "$cleaned"
            mkdir removed_sites log_files
            mv *removed.txt removed_sites/
            mv *log.txt log_files/
            ;;
        *) echo "Unknown trimmer $trimmer" >&2; exit 65 ;;
    esac
    filtered_map="species_protein_maps/${stem}_map.link"
    if [[ -s $cleaned ]]; then
        subset_gene_species_map.py --mapping "$mapping" --fasta "$cleaned" --output "$filtered_map"
        n=$(wc -l < "$filtered_map")
        species=$(cut -f2 "$filtered_map" | sort -u | wc -l)
    else
        n=0 species=0
    fi
    if (( n < min_proteins || species < min_species )); then
        : > "$cleaned"
        : > "$filtered_map"
        echo '0 0' > "$work/alignment_dimensions.tsv"
        exit 0
    fi
else
    n=$(awk 'NF {n++} END {print n+0}' "$mapping")
fi
# Aligned sequences may be wrapped. Count every column in the first record.
width=$(awk '/^>/ {if (seen++) exit; next} {sub(/\r$/, ""); w+=length} END {print w+0}' "$cleaned")
printf '%d %d\n' "$n" "$width" > "$work/alignment_dimensions.tsv"
if [[ $properties == true ]]; then
    cd "$work"
    mkdir protein_properties
    cd protein_properties
    if [[ -d /opt/properties/bin ]]; then export PATH="/opt/properties/bin:$PATH"; fi
    time prepare_zoogle_properties.py "$family" "$fasta" "$cleaned"
fi
