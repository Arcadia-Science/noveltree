include { ASTRAL_PRO3; ASTRAL_PRO3_SIZED; PREPARE_SPECIES_TREE; PREPARE_SPECIES_TREE as VALIDATE_DATED_TREE; ROOT_ASTRAL_TREE; PREPARE_AND_ROOT_ASTRAL_TREE } from '../../modules/local/astral_pro3'
include { SPECIESRAX          } from '../../modules/local/speciesrax'
include { BUNDLE_SPECIESRAX_INPUTS; BUNDLE_S3_SPECIES_TREE_INPUTS } from '../../modules/local/bundle_speciesrax_inputs'

// Pin the worker GET to the object fingerprint used in the Nextflow cache key.
def s3SpeciesTreeRecords(shard, mappings, trees) {
    def pool = java.util.concurrent.Executors.newFixedThreadPool(8)
    try {
        return (0..<trees.size()).collect { i ->
            pool.submit({ ->
                def sources = [trees[i], mappings[i]].collect { p ->
                    def head = p.fileSystem.client.client.headObject { req -> req.bucket(p.bucket).key(p.key) }
                    [p.bucket, p.key, head.eTag()]
                }
                groovy.json.JsonOutput.toJson([shard, *sources])
            } as java.util.concurrent.Callable)
        }.collect { it.get() }
    } finally {
        pool.shutdownNow()
    }
}

// --species_tree_fast: the same manifest lines as s3SpeciesTreeRecords, for a list of
// [shard, mapping, tree] families from any shards, so each family can be looked up as it finishes.
def s3FamilyRecords(families) {
    def pool = java.util.concurrent.Executors.newFixedThreadPool(8)
    try {
        return families.collect { family ->
            def (shard, mapping, tree) = family
            pool.submit({ ->
                def sources = [tree, mapping].collect { p ->
                    def head = p.fileSystem.client.client.headObject { req -> req.bucket(p.bucket).key(p.key) }
                    [p.bucket, p.key, head.eTag()]
                }
                groovy.json.JsonOutput.toJson([shard, *sources])
            } as java.util.concurrent.Callable)
        }.collect { it.get() }
    } finally {
        pool.shutdownNow()
    }
}

workflow SPECIES_TREE {
    take:
    species_name_list
    core_gene_trees
    core_original_trees
    core_map_links
    reference_chronogram
    speciesrax_selection
    speciesrax_coverage

    main:
    if (params.dated_species_tree) {
        VALIDATE_DATED_TREE(file(params.dated_species_tree, checkIfExists: true), species_name_list, true)
        rooted = VALIDATE_DATED_TREE.out.tree
    } else {
        ch_speciesrax_family_inputs = core_map_links
            .join(params.species_tree_method == 'astral-pro3' ? core_original_trees : core_gene_trees,
                  failOnMismatch: true, failOnDuplicate: true)

        def speciesrax_bundle_size = params.speciesrax_bundle_size as int
        ch_sharded_families = ch_speciesrax_family_inputs
            .map { meta, map_link, gene_tree ->
                def matcher = meta.og =~ /^OG(\d+)$/
                if (!matcher.matches()) {
                    throw new IllegalArgumentException("Unexpected orthogroup identifier: ${meta.og}")
                }
                if ([map_link, gene_tree].any { it.name.tokenize('_').first() != meta.og }) {
                    throw new IllegalArgumentException("Species-tree input names disagree with family ${meta.og}: ${gene_tree.name}, ${map_link.name}")
                }
                def shard_number = (matcher[0][1] as long).intdiv(speciesrax_bundle_size)
                tuple(String.format('%08d', shard_number), meta, map_link, gene_tree)
            }
        ch_speciesrax_bundle_inputs = ch_sharded_families
            .groupTuple()
            .map { shard_id, metas, map_links, gene_trees ->
                def families = (0..<metas.size()).collect { index ->
                    [metas[index], map_links[index], gene_trees[index]]
                }
                def ordered = families.sort { left, right -> left[0].og <=> right[0].og }
                tuple(
                    shard_id,
                    ordered.collect { it[1] },
                    ordered.collect { it[2] },
                )
            }

        // --species_tree_fast: shorter species-tree step with the same tree (see docs/usage.md).
        def fast = params.species_tree_fast as boolean
        if (fast && params.species_tree_s3_python && workflow.workDir.toUri().scheme == 's3') {
            // Look up each family's S3 versions as soon as it finishes, in groups of up to 64,
            // instead of every family after the last one. The bundling job still downloads
            // exactly these versions, and the sorted manifest is the same as below.
            manifest = ch_sharded_families
                .map { shard, meta, map_link, gene_tree ->
                    if (![map_link, gene_tree].every { it.toUri().scheme == 's3' }) {
                        throw new IllegalStateException("Species-tree inputs of ${meta.og} are not in S3: ${gene_tree}, ${map_link}")
                    }
                    [shard, map_link, gene_tree]
                }
                .collate(64)
                .flatMap { families -> s3FamilyRecords(families) }
                .collectFile(name: 'species_tree_s3.jsonl', newLine: true, sort: true)
            BUNDLE_S3_SPECIES_TREE_INPUTS(manifest, file("${moduleDir}/../../bin/bundle_s3_species_tree.py"))
            bundles = BUNDLE_S3_SPECIES_TREE_INPUTS.out.archive
        } else if (params.species_tree_s3_python) {
            routes = ch_speciesrax_bundle_inputs.branch { shard, mappings, trees ->
                s3: (mappings + trees).every { it.toUri().scheme == 's3' }
                staged: true
            }
            manifest = routes.s3.flatMap { shard, mappings, trees ->
                s3SpeciesTreeRecords(shard, mappings, trees)
            }.collectFile(name: 'species_tree_s3.jsonl', newLine: true, sort: true)
            BUNDLE_S3_SPECIES_TREE_INPUTS(manifest, file("${moduleDir}/../../bin/bundle_s3_species_tree.py"))
            BUNDLE_SPECIESRAX_INPUTS(routes.staged)
            bundles = BUNDLE_SPECIESRAX_INPUTS.out.archive.mix(BUNDLE_S3_SPECIES_TREE_INPUTS.out.archive)
        } else {
            BUNDLE_SPECIESRAX_INPUTS(ch_speciesrax_bundle_inputs)
            bundles = BUNDLE_SPECIESRAX_INPUTS.out.archive
        }
        archives = bundles.collect(sort: { left, right -> left.name <=> right.name })
        if (params.species_tree_method == 'astral-pro3') {
            root_inputs = reference_chronogram.map { ref -> [reference: ref] }
                .combine(archives.map { files -> [archives: files] })
                .map { source, bundle -> tuple(source.reference, params.outgroups == 'none' && !source.reference ? bundle.archives : []) }
            if (fast) {
                // ASTRAL with a request sized to its input, then preparation and rooting in one job.
                ASTRAL_PRO3_SIZED(archives)
                PREPARE_AND_ROOT_ASTRAL_TREE(ASTRAL_PRO3_SIZED.out.tree, species_name_list, root_inputs, params.outgroups)
                rooted = PREPARE_AND_ROOT_ASTRAL_TREE.out.tree
            } else {
                ASTRAL_PRO3(archives)
                PREPARE_SPECIES_TREE(ASTRAL_PRO3.out.tree, species_name_list, false)
                ROOT_ASTRAL_TREE(PREPARE_SPECIES_TREE.out.tree, root_inputs, params.outgroups)
                rooted = ROOT_ASTRAL_TREE.out.tree
            }
        } else {
            SPECIESRAX(archives, reference_chronogram, species_name_list, params.outgroups, speciesrax_selection, speciesrax_coverage)
            rooted = SPECIESRAX.out.speciesrax_tree
        }
    }
    emit:
    tree = rooted
}
