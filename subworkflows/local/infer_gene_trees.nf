include { PROTEIN_PROPERTIES } from '../../modules/local/protein_properties'

// Explicit single-aligner routes.
if (!(params.aligner in ['auto','adaptive','nt-magus-emma'])) {
    if (params.aligner == "witch") {
        include { WITCH as ALIGN_SEQS             } from '../../modules/local/witch'
    } else if (params.aligner == "famsa") {
        include { FAMSA as ALIGN_SEQS             } from '../../modules/local/famsa'
    } else {
        include { MAFFT as ALIGN_SEQS             } from '../../modules/nf-core-modified/mafft'
    }
}

// Primary aligners and FAMSA fallback for size-based and EMMA routes.
if (params.aligner in ['auto','adaptive','nt-magus-emma']) {
    include { PROTEIN_PROPERTIES as BACKFILL_PROTEIN_PROPERTIES } from '../../modules/local/protein_properties'
    // --immediate_fallback swaps in a reporting copy under the same names, so settings that select
    // MAFFT_TIER1 or NT_MAGUS_EMMA still apply. Without it the processes are unchanged, so runs
    // started on an earlier version resume.
    if (params.containsKey('immediate_fallback') && params.immediate_fallback) {
        include { ALIGN_FAMILY_REPORTING as MAFFT_TIER1 } from '../../modules/local/align_family'
        include { ALIGN_FAMILY_REPORTING as NT_MAGUS_EMMA } from '../../modules/local/align_family'
    } else {
        include { ALIGN_FAMILY as MAFFT_TIER1 } from '../../modules/local/align_family'
        include { ALIGN_FAMILY as NT_MAGUS_EMMA } from '../../modules/local/align_family'
    }
    include { ALIGN_FAMILY as FAMSA_TIER3 } from '../../modules/local/align_family'
    include { ALIGN_FAMILY as FAMSA_FALLBACK } from '../../modules/local/align_family'
}

if (params.msa_trimmer == "clipkit") {
    include { CLIPKIT as TRIM_MSAS            } from '../../modules/local/clipkit'
} else if (params.msa_trimmer == 'cialign') {
    include { CIALIGN as TRIM_MSAS            } from '../../modules/local/cialign'
}

if (params.tree_method == "iqtree") {
    include { IQTREE as TREES                 } from '../../modules/nf-core-modified/iqtree'
    include { FASTTREE as FASTTREE_TIER2      } from '../../modules/local/fasttree'
} else {
    include { FASTTREE as TREES               } from '../../modules/local/fasttree'
}

// FastTree fallback for when IQ-TREE fails (only in fallback mode)
if (params.iqtree_fasttree_fallback && params.tree_method == "iqtree") {
    include { FASTTREE as FASTTREE_FALLBACK   } from '../../modules/local/fasttree'
}
include { IQTREE as SUPPORT_FASTTREE } from '../../modules/nf-core-modified/iqtree'

// Listing a directory once supplies all its object sizes on S3 without a HEAD per file.
def alignmentFileSizes() {
    def directories = { dir ->
        def sizes = [:]
        if (dir.exists()) java.nio.file.Files.newDirectoryStream(dir).withCloseable { files ->
            files.each { path ->
                try {
                    sizes[path.name] = java.nio.file.Files.size(path)
                } catch (java.nio.file.NoSuchFileException ignored) {
                    // A published symlink can outlive its work directory.
                }
            }
        }
        sizes
    }.memoize()
    return { path -> directories(path.parent).getOrDefault(path.name, -1L) }
}

// A plain relaunch has no Nextflow task cache. Recover this family's published
// outputs, including the intentionally empty alignment and map after trimming QC.
def storedFamilyAlignment(root, family, fasta, method, trimmer, storedSize) {
    def prefix = fasta.baseName
    def stem = "${prefix}_${method}"
    def original = root.resolve("alignments/original")
    def raw = original.resolve("${stem}.fa")
    def rawMap = original.resolve("species_protein_maps/${prefix}_map.link")
    def trimmed = root.resolve("alignments/trimmed")
    def msa = trimmer == 'none' ? raw : trimmed.resolve("${stem}_${trimmer}.fa")
    def mapping = trimmer == 'none' ? rawMap : trimmed.resolve("species_protein_maps/${stem}_map.link")
    def nonempty = [raw, rawMap]
    def required = [msa, mapping]
    if (trimmer == 'cialign') {
        required.addAll([trimmed.resolve("removed_sites/${stem}_removed.txt"), trimmed.resolve("log_files/${stem}_log.txt")])
    }
    if (method == 'emma') {
        def report = original.resolve("${stem}.json")
        nonempty << report
        def archive = original.resolve("${stem}_full.fa.gz")
        if (storedSize(report) > 0 && storedSize(archive) <= 0) {
            def details = new groovy.json.JsonSlurper().parseText(report.text)
            if (details.insertion_only_columns > 0) nonempty << archive
        }
    }
    def missing = nonempty.find { storedSize(it) <= 0 } ?: required.find { storedSize(it) < 0 }
    if (!missing && (storedSize(msa) == 0) == (storedSize(mapping) == 0)) {
        return [msa: msa, mapping: mapping, fasta: fasta]
    }
    // Never realign underneath a previously inferred tree, including native FastTree output.
    def trees = root.resolve('gene_family_trees')
    if ([trees.resolve("reconciliation_ready/${family}_reconciliation_ready.newick"),
         trees.resolve("original/${msa.baseName}_iqt.newick"), trees.resolve("original/${msa.baseName}_ft.newick"),
         trees.resolve("original/fasttree_native/${msa.baseName}_ft.newick")].any { storedSize(it) >= 0 }) {
        return [incomplete: missing ?: msa]
    }
    return null
}

def storedFamilyProperties(root, family, storedSize) {
    def base = root.resolve('protein_properties/aa-summary-stats/per-family-summaries')
    def stats = base.resolve("aa-physical-properties/${family}_summary_statistics.csv")
    def counts = root.resolve("protein_properties/family-counts/${family}.tsv")
    def tables = [stats, counts,
        base.resolve("aa-physical-property-sds/${family}_summary_statistics_sd.csv"),
        base.resolve("aa-physical-property-autocorr/${family}_summary_statistics_autocorr.csv"),
        base.resolve("aa-counts/${family}_aa_composition_counts.csv"),
        base.resolve("aa-proportions/${family}_aa_composition_percentages.csv")]
    tables.every { storedSize(it) > 0 } ? tuple(stats, counts) : null
}

// Published alignments from a plain relaunch and explicit single-aligner jobs
// have no in-memory dimensions. Read the small tip map and just the first FASTA record.
def alignmentDimensions(alignment, mapping) {
    def proteins = mapping.withReader { reader ->
        long count = 0
        reader.eachLine { if (it.trim()) count++ }
        count
    }
    def columns = alignment.withReader { reader ->
        long width = 0
        boolean first = false
        String line
        while ((line = reader.readLine()) != null) {
            if (line.startsWith('>')) {
                if (first) break
                first = true
            } else if (first) {
                width += line.trim().size()
            }
        }
        width
    }
    if (proteins < 1 || columns < 1) throw new IllegalStateException("Empty alignment or species map for ${alignment.name}")
    [proteins, columns]
}

// Reuse a previously successful search only when all products for this metric exist.
def storedTree(outdir, meta, aln, method, metric, storedSize) {
    def dir = file("${outdir}/gene_family_trees")
    def cutoff = metric == 'abayes' ? 85 : 80
    def prefix = "${aln.baseName}_${method}"
    def raw = dir.resolve("original/${prefix}.newick")
    def report = dir.resolve("original/reports/${prefix}.iqtree")
    def prep = dir.resolve("reconciliation_ready")
    def ready = prep.resolve("${meta.og}_reconciliation_ready.newick")
    def supports = prep.resolve("${meta.og}_treerecs_${metric}_t${cutoff}.newick")
    def qc = prep.resolve("${meta.og}_reconciliation_qc.tsv")
    [raw, report, ready, supports, qc].every { storedSize(it) >= 0 } ? tuple(meta, raw, ready, supports, cutoff, qc) : null
}

workflow INFER_GENE_TREES {
    take:
    fas

    main:
    def storedSize = alignmentFileSizes()

    if (params.aligner in ['auto','adaptive','nt-magus-emma']) {
        def root = file(params.outdir)
        def priorAlignments = root.resolve('alignments').exists()
        def checkPublished = !workflow.resume && (priorAlignments || root.resolve('gene_family_trees/original').exists())
        fas.branch { meta, fasta, mapping ->
            def small = params.aligner != 'nt-magus-emma' && meta.n_seq <= params.align_tier1_max
            def large = params.aligner == 'adaptive' && !small && meta.n_seq > params.align_tier2_max
            def fallback = !large && priorAlignments && (storedSize(root.resolve("alignments/original/${fasta.baseName}_famsa.fa")) >= 0 ||
                storedSize(root.resolve("alignments/fallback_events/${meta.og}.tsv")) >= 0)
            def method = (fallback || large) ? 'famsa' : small ? (params.mafft_mode ?: 'linsi') : 'emma'
            def saved = checkPublished ? storedFamilyAlignment(root, meta.og, fasta, method, params.msa_trimmer, storedSize) : null
            cached: saved != null
                if (saved.incomplete) throw new IllegalStateException("Incomplete alignment outputs for ${meta.og} (${saved.incomplete}) alongside a stored gene tree. Restore the missing or damaged outputs or use a fresh --outdir.")
                return tuple(meta, saved, fallback)
            previous_fallback: fallback
            tier1: small
            tier3: large
            tier2: true
        }.set { routed_alignments }

        MAFFT_TIER1(routed_alignments.tier1, params.mafft_mode ?: 'linsi')
        NT_MAGUS_EMMA(routed_alignments.tier2, 'emma')
        FAMSA_TIER3(routed_alignments.tier3, 'famsa')

        // With --immediate_fallback, a primary aligner's last attempt reports its failure
        // as an output, and the family goes to FAMSA at once.
        def reporting = params.containsKey('immediate_fallback') && params.immediate_fallback
        reported_failures = reporting ? MAFFT_TIER1.out.primary_failed.mix(NT_MAGUS_EMMA.out.primary_failed) : Channel.empty()
        reported_inputs = reported_failures.map { meta, event -> [meta.og] }
            .join(routed_alignments.tier1.mix(routed_alignments.tier2)
                .map { meta, fasta, family_map -> [meta.og, meta, fasta, family_map] })
            .map { og, meta, fasta, family_map -> [meta, fasta, family_map] }

        // A primary aligner that exhausts its retry without reporting emits nothing. Its
        // family is found once every family of its tier has finished, then sent to FAMSA.
        // Postprocessing failures stop the run.
        tier1_produced = MAFFT_TIER1.out.msas.mix(reporting ? MAFFT_TIER1.out.primary_failed : Channel.empty())
            .map { meta, out -> [meta.og, true] }
        newly_failed_tier1 = routed_alignments.tier1
            .map { meta, fasta, family_map -> [meta.og, true] }
            .join(tier1_produced, remainder: true)
            .filter { it[2] == null }          // no match in output → vanished
            .map { it[0] }                     // OG id
            .join(routed_alignments.tier1.map { meta, fasta, family_map -> [meta.og, meta, fasta, family_map] })
            .map { og, meta, fasta, family_map -> [meta, fasta, family_map] }

        tier2_produced = NT_MAGUS_EMMA.out.msas.mix(reporting ? NT_MAGUS_EMMA.out.primary_failed : Channel.empty())
            .map { meta, out -> [meta.og, true] }
        newly_failed_tier2 = routed_alignments.tier2
            .map { meta, fasta, family_map -> [meta.og, true] }
            .join(tier2_produced, remainder: true)
            .filter { it[2] == null }
            .map { it[0] }
            .join(routed_alignments.tier2.map { meta, fasta, family_map -> [meta.og, meta, fasta, family_map] })
            .map { og, meta, fasta, family_map -> [meta, fasta, family_map] }

        detected_inputs = newly_failed_tier1.mix(newly_failed_tier2, routed_alignments.previous_fallback)
        fallback_inputs = reported_inputs.mix(detected_inputs)
        FAMSA_FALLBACK(fallback_inputs, 'famsa')
        // Reported failures carry their event; it may not be published yet.
        fallback_rows = reported_failures.map { meta, event -> event.text.trim() }
            .mix(detected_inputs.map { meta, fa, mapping -> meta.og }
                .mix(routed_alignments.cached.filter { meta, saved, fallback -> fallback }.map { meta, saved, fallback -> meta.og })
                .map { family ->
                    def event = root.resolve("alignments/fallback_events/${family}.tsv")
                    event.exists() ? event.text.trim() : "${family}\tunknown\tprimary failure details unavailable"
                })

        ch_property_tables = MAFFT_TIER1.out.summary_stats.mix(NT_MAGUS_EMMA.out.summary_stats,
            FAMSA_TIER3.out.summary_stats, FAMSA_FALLBACK.out.summary_stats)
        if (params.msa_trimmer == 'none') {
            all_msas = MAFFT_TIER1.out.msas.mix(NT_MAGUS_EMMA.out.msas, FAMSA_TIER3.out.msas, FAMSA_FALLBACK.out.msas)
            all_map_links = MAFFT_TIER1.out.original_map.mix(NT_MAGUS_EMMA.out.original_map,
                FAMSA_TIER3.out.original_map, FAMSA_FALLBACK.out.original_map)
        } else {
            all_msas = MAFFT_TIER1.out.trimmed.mix(NT_MAGUS_EMMA.out.trimmed, FAMSA_TIER3.out.trimmed, FAMSA_FALLBACK.out.trimmed)
            all_map_links = MAFFT_TIER1.out.trimmed_map.mix(NT_MAGUS_EMMA.out.trimmed_map,
                FAMSA_TIER3.out.trimmed_map, FAMSA_FALLBACK.out.trimmed_map)
        }
        // storedFamilyAlignment checked both published file sizes and their QC status.
        saved_alignments = routed_alignments.cached.filter { meta, saved, fallback -> storedSize(saved.msa) > 0 }
        // A primary failure reported with --immediate_fallback has no dimensions; FAMSA's follow.
        alignment_sizes = MAFFT_TIER1.out.dimensions.mix(NT_MAGUS_EMMA.out.dimensions,
            FAMSA_TIER3.out.dimensions, FAMSA_FALLBACK.out.dimensions)
            .filter { meta, size -> size?.trim() }
            .map { meta, size -> tuple(meta, size.tokenize().collect { it as long }) }
            .mix(routed_alignments.cached.map { meta, saved, fallback -> tuple(meta, []) })
        if (params.zoogle) {
            saved_alignments
                .branch { meta, saved, fallback ->
                    def tables = storedFamilyProperties(root, meta.og, storedSize)
                    ready: tables != null
                        return tuple(meta, tables[0], tables[1])
                    missing: true
                        return tuple(meta, saved.fasta, saved.msa)
                }.set { cached_properties }
            BACKFILL_PROTEIN_PROPERTIES(cached_properties.missing)
            ch_property_tables = ch_property_tables.mix(cached_properties.ready, BACKFILL_PROTEIN_PROPERTIES.out.summary_stats)
        }
        cleaned_msas = all_msas.filter { meta, msa -> msa.size() > 0 }
            .mix(saved_alignments.map { meta, saved, fallback -> tuple(meta, saved.msa) })
        map_link = all_map_links.filter { meta, mapping -> mapping.size() > 0 }
            .mix(saved_alignments.map { meta, saved, fallback -> tuple(meta, saved.mapping) })
    } else {
        fallback_rows = Channel.empty()
        ch_property_tables = Channel.empty()
        ALIGN_SEQS(fas)
        all_msas = ALIGN_SEQS.out.msas
        all_map_links = ALIGN_SEQS.out.map_link
        if (params.msa_trimmer != 'none') {
            TRIM_MSAS(all_msas.join(all_map_links))
            // Filter out empty files (QC-failed OGs produce empty placeholders for storeDir)
            map_link = TRIM_MSAS.out.map_link.filter { meta, f -> f.size() > 0 }
            cleaned_msas = TRIM_MSAS.out.cleaned_msas.filter { meta, f -> f.size() > 0 }
        } else {
            map_link = all_map_links
            cleaned_msas = all_msas
        }
        alignment_sizes = cleaned_msas.map { meta, aln -> tuple(meta, []) }
        if (params.zoogle) {
            PROTEIN_PROPERTIES(fas.map { meta, fasta, mapping -> tuple(meta, fasta) }.join(cleaned_msas))
            ch_property_tables = PROTEIN_PROPERTIES.out.summary_stats
        }
    }

    if (params.tree_method == "iqtree") {
        // Direct very large families to FastTree instead of first waiting for
        // an expensive IQ-TREE failure or timeout.
        cleaned_msas.branch { meta, aln ->
            iqtree: params.tree_search != 'adaptive' || (meta.n_seq as int) <= (params.tree_iqtree_max as int)
            fasttree: true
        }.set { tree_tiered }

        FASTTREE_TIER2(tree_tiered.fasttree, params.tree_model)

        // On -resume let Nextflow return the original work paths so dependent tasks keep their cache keys.
        // Previously selected FastTree results can also be reused without a rerun.
        def store = "${params.outdir}/gene_family_trees/original"
        tree_tiered.iqtree.branch { meta, aln ->
            has_ft: params.iqtree_fasttree_fallback && storedSize(file("${store}/fasttree_native/${aln.baseName}_ft.newick")) >= 0
            cached: !workflow.resume && storedTree(params.outdir, meta, aln, "iqt", params.treerecs_support, storedSize) != null
            needs_iqtree: true
        }.set { routed }
        search_inputs = routed.needs_iqtree.join(map_link).join(alignment_sizes).map { meta, aln, mapping, size ->
            def fast = params.tree_search != 'full' && !(params.tree_search == 'adaptive' && meta.n_seq <= 200)
            def dimensions = fast ? (size ?: alignmentDimensions(aln, mapping)) : []
            tuple(meta, aln, mapping, [], dimensions)
        }
        TREES(search_inputs, params.tree_model)
        ft_trees = FASTTREE_TIER2.out.phylogeny

        if (params.iqtree_fasttree_fallback) {
            // Detect vanished OGs: present in IQ-TREE input but absent from output.
            tree_produced = TREES.out.phylogeny.map { meta, tree -> [meta.og, true] }
            newly_failed = routed.needs_iqtree
                .map { meta, aln -> [meta.og, meta, aln] }
                .join(tree_produced, remainder: true)
                .filter { og, meta, aln, succeeded -> succeeded == null }
                .map { og, meta, aln, succeeded -> tuple(meta, aln) }

            FASTTREE_FALLBACK(newly_failed.mix(routed.has_ft), params.tree_model)

            ft_trees = ft_trees.mix(FASTTREE_FALLBACK.out.phylogeny)
        }
    } else {
        // FastTree selected globally: run it on every family.
        TREES(cleaned_msas, params.tree_model)
        ft_trees = TREES.out.phylogeny
    }

    ft_trees.join(cleaned_msas).branch { meta, tree, aln ->
        cached: !workflow.resume && storedTree(params.outdir, meta, aln, "ft", params.treerecs_support, storedSize) != null
        fit: true
    }.set { fixed }
    SUPPORT_FASTTREE(fixed.fit.join(map_link)
        .map { meta, tree, aln, mapping -> tuple(meta, aln, mapping, tree, []) }, params.tree_model)
    cached = fixed.cached.map { meta, tree, aln -> storedTree(params.outdir, meta, aln, "ft", params.treerecs_support, storedSize) }
    if (params.tree_method == 'iqtree') {
        cached = cached.mix(routed.cached.map { meta, aln -> storedTree(params.outdir, meta, aln, 'iqt', params.treerecs_support, storedSize) })
        raw_phylogeny = TREES.out.phylogeny.mix(SUPPORT_FASTTREE.out.phylogeny)
        ready = TREES.out.tree.mix(SUPPORT_FASTTREE.out.tree)
        supported = TREES.out.treerecs.mix(SUPPORT_FASTTREE.out.treerecs)
        qc = TREES.out.qc.mix(SUPPORT_FASTTREE.out.qc)
    } else {
        raw_phylogeny = SUPPORT_FASTTREE.out.phylogeny
        ready = SUPPORT_FASTTREE.out.tree
        supported = SUPPORT_FASTTREE.out.treerecs
        qc = SUPPORT_FASTTREE.out.qc
    }

    raw_phylogeny = raw_phylogeny.mix(cached.map { m, raw, r, sup, cut, q -> tuple(m, raw) })
    ready = ready.mix(cached.map { m, raw, r, sup, cut, q -> tuple(m, r) })
    supported = supported.mix(cached.map { m, raw, r, sup, cut, q -> tuple(m, sup, cut) })
    qc = qc.mix(cached.map { m, raw, r, sup, cut, q -> tuple(m, q) })

    emit:
    property_tables = ch_property_tables
    fallback_rows
    phylogeny = ready
    treerecs_input = supported
    original_phylogeny = raw_phylogeny
    reconciliation_qc = qc
    map_link
    cleaned_msas
}

workflow SUMMARIZE_ALIGNMENT_FALLBACKS {
    take:
    rows

    main:
    rows.map { row -> row + '\n' }.ifEmpty('')
        .collectFile(name: 'famsa_fallbacks.tsv', storeDir: "${params.outdir}/alignments",
                     seed: 'family\tprimary_aligner\treason\n', newLine: false, sort: true)
}
