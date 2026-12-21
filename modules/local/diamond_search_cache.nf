// Reuse of DIAMOND searches across runs (--diamond_search_cache).
//
// A stored search is found by a key made from:
//   - each species' proteins as OrthoFinder prepared them, with the species
//     number removed from protein names, plus the OrthoFinder and DIAMOND
//     versions that built its database (DIAMOND_CACHE_SPECIES_KEY);
//   - the DIAMOND version and options that search (DIAMOND_CACHE_SETTINGS).
// A stored result is reused only when every part matches.

// Same image as ORTHOFINDER_PREP, which builds the DIAMOND databases.
process DIAMOND_CACHE_SPECIES_KEY {
    tag "Species${species}"
    label 'process_single'

    container 'arcadiascience/orthofinder_2.5.4:1.0.0'

    input:
    path(fasta)

    output:
    tuple val(species), env(SPECIES_KEY), emit: key

    script:
    species = fasta.simpleName - 'Species'
    """
    orthofinder --versions > tool_versions.txt 2>&1 || true
    grep -q 'OrthoFinder version' tool_versions.txt
    if command -v diamond > /dev/null; then diamond version >> tool_versions.txt; fi
    sed -E 's/^>[0-9]+_/>/' ${fasta} > proteins.fa
    SPECIES_KEY=\$(cat tool_versions.txt proteins.fa | sha256sum | cut -c1-64)
    rm proteins.fa
    """
}

// Same image and options as the searches (shared ext.args in conf/modules.config).
process DIAMOND_CACHE_SETTINGS {
    tag "DIAMOND settings"
    label 'process_single'

    conda (params.enable_conda ? "bioconda::diamond=2.0.15" : null)
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/diamond:2.0.15--hb97b32f_0' :
        'quay.io/biocontainers/diamond:2.0.15--hb97b32f_0' }"

    output:
    env(SEARCH_SETTINGS), emit: settings

    script:
    """
    diamond version > diamond_version.txt
    SEARCH_SETTINGS="\$(head -n 1 diamond_version.txt) blastp --outfmt 6 --compress 1 ${task.ext.args ?: ''}"
    """
}

// Unpack stored searches for one query species under today's species numbers.
process RESTORE_DIAMOND_SEARCHES {
    tag "$id"
    label 'process_bundle'

    container 'arcadiascience/orthofinder_2.5.4:1.0.0'

    input:
    tuple val(id), val(query), val(prefix), val(targets), path(entries, stageAs: 'entries/*')

    output:
    path("${prefix}${query}_*.txt.gz"), emit: txt

    script:
    def steps = [targets, [entries].flatten()].transpose().collect { target, entry ->
        "diamond_cache_entry.sh unpack ${entry} ${query} ${target} ${prefix}${query}_${target}.txt.gz"
    }
    steps.join('\n')
}

// Pack this run's new searches for one query species; publishing stores them.
process SAVE_DIAMOND_SEARCHES {
    tag "$id"
    label 'process_bundle'

    container 'arcadiascience/orthofinder_2.5.4:1.0.0'

    input:
    tuple val(id), val(query), val(targets), val(keys), path(hits), val(cache_dir)

    output:
    path("cache_entries/*.txt.gz"), emit: entries

    script:
    def steps = [targets, keys, [hits].flatten()].transpose().collect { target, key, hit ->
        "diamond_cache_entry.sh pack ${hit.name} ${query} ${target} cache_entries/${key}.txt.gz"
    }
    (['mkdir cache_entries'] + steps).join('\n')
}
