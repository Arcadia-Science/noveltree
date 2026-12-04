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
    include { ALIGN_FAMILY as MAFFT_TIER1 } from '../../modules/local/align_family'
    include { ALIGN_FAMILY as NT_MAGUS_EMMA } from '../../modules/local/align_family'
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

include { PREPARE_RECONCILIATION_TREE } from '../../modules/local/prepare_reconciliation_tree'

workflow INFER_GENE_TREES {
    take:
    fas

    main:

    if (params.aligner in ['auto','adaptive','nt-magus-emma']) {
        // ── Size-adaptive alignment routing ──────────────────────────────
        // Branch into tiers based on sequence count (meta.n_seq set in main.nf)
        fas.branch {
            tier1: params.aligner != 'nt-magus-emma' && it[0].n_seq <= params.align_tier1_max
            tier2: params.aligner != 'adaptive' || it[0].n_seq <= params.align_tier2_max
            tier3: true
        }.set { tiered }

        // ── storeDir-aware pre-filter for alignment fallback ─────────────
        // On resume, OGs that previously fell back to FAMSA have only a
        // _famsa.fa in storeDir — no MAFFT/NT-MAGUS-EMMA output.  Without this
        // filter, MAFFT/NT-MAGUS-EMMA would rerun them (and fail again) before
        // routing to FAMSA_FALLBACK.  We check storeDir upfront.
        def alnStore = "${params.outdir}/alignments/original"

        tiered.tier1.branch { meta, fasta, family_map ->
            has_famsa: file("${alnStore}/${fasta.baseName}_famsa.fa").exists()
            needs_aligner: true
        }.set { tier1_routed }

        tiered.tier2.branch { meta, fasta, family_map ->
            has_famsa: file("${alnStore}/${fasta.baseName}_famsa.fa").exists()
            needs_aligner: true
        }.set { tier2_routed }

        // Tier 1: MAFFT E-INS-i or L-INS-i (small families, ≤200 seqs)
        MAFFT_TIER1(tier1_routed.needs_aligner, params.mafft_mode ?: 'linsi')

        // Tier 2: NT-MAGUS-EMMA (above the small-family cutoff by default)
        NT_MAGUS_EMMA(tier2_routed.needs_aligner, 'emma')

        // Tier 3: FAMSA2 with accuracy flags (large families, >50,000 seqs)
        FAMSA_TIER3(tiered.tier3, 'famsa')

        // Detect vanished OGs: present in input but absent from output.
        // Any failure (tool or infrastructure) is ignored by Nextflow,
        // producing no output for that OG — route it to FAMSA_FALLBACK.
        tier1_produced = MAFFT_TIER1.out.msas.map { meta, aln -> [meta.og, true] }
        newly_failed_tier1 = tier1_routed.needs_aligner
            .map { meta, fasta, family_map -> [meta.og, true] }
            .join(tier1_produced, remainder: true)
            .filter { it[2] == null }          // no match in output → vanished
            .map { it[0] }                     // OG id
            .join(tier1_routed.needs_aligner.map { meta, fasta, family_map -> [meta.og, meta, fasta, family_map] })
            .map { og, meta, fasta, family_map -> [meta, fasta, family_map] }

        tier2_produced = NT_MAGUS_EMMA.out.msas.map { meta, aln -> [meta.og, true] }
        newly_failed_tier2 = tier2_routed.needs_aligner
            .map { meta, fasta, family_map -> [meta.og, true] }
            .join(tier2_produced, remainder: true)
            .filter { it[2] == null }
            .map { it[0] }
            .join(tier2_routed.needs_aligner.map { meta, fasta, family_map -> [meta.og, meta, fasta, family_map] })
            .map { og, meta, fasta, family_map -> [meta, fasta, family_map] }

        fallback_rows = newly_failed_tier1.mix(newly_failed_tier2, tier1_routed.has_famsa, tier2_routed.has_famsa)
            .map { meta, fa, mapping ->
                def event = file("${params.outdir}/alignments/fallback_events/${meta.og}.tsv")
                event.exists() ? event.text.trim() : "${meta.og}\tunknown\tprimary failure details unavailable"
            }

        // Run FAMSA fallback: fresh failures + pre-existing fallback OGs
        FAMSA_FALLBACK(
            newly_failed_tier1
                .mix(newly_failed_tier2)
                .mix(tier1_routed.has_famsa)
                .mix(tier2_routed.has_famsa), 'famsa'
        )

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
        cleaned_msas = all_msas.filter { meta, msa -> msa.size() > 0 }
        map_link = all_map_links.filter { meta, mapping -> mapping.size() > 0 }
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

        // Only successful IQ-TREE tasks publish their tree and support report.
        // Previously selected FastTree results can also be reused without a rerun.
        def store = "${params.outdir}/gene_family_trees/original"
        tree_tiered.iqtree.branch { meta, aln ->
            has_ft: params.iqtree_fasttree_fallback && file("${store}/fasttree_native/${aln.baseName}_ft.newick").exists()
            has_iqtree: file("${store}/${aln.baseName}_iqt.newick").exists() &&
                        file("${store}/reports/${aln.baseName}_iqt.iqtree").exists()
            needs_iqtree: true
        }.set { routed }
        cached_iqtree = routed.has_iqtree.map { meta, aln ->
            tuple(meta, file("${store}/${aln.baseName}_iqt.newick"))
        }
        TREES(routed.needs_iqtree.map { meta, aln -> tuple(meta, aln, []) }, params.tree_model)
        primary_trees = TREES.out.phylogeny.mix(cached_iqtree)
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
        primary_trees = Channel.empty()
    }

    def original = "${params.outdir}/gene_family_trees/original"
    ft_trees.join(cleaned_msas).branch { meta, tree, aln ->
        cached: file("${original}/${aln.baseName}_ft.newick").exists() &&
                file("${original}/reports/${aln.baseName}_ft.iqtree").exists()
        fit: true
    }.set { ft_support }
    SUPPORT_FASTTREE(ft_support.fit.map { meta, tree, aln -> tuple(meta, aln, tree) }, params.tree_model)
    reused_ft = ft_support.cached.map { meta, tree, aln -> tuple(meta, file("${original}/${aln.baseName}_ft.newick")) }
    raw_phylogeny = primary_trees.mix(SUPPORT_FASTTREE.out.phylogeny, reused_ft)

    // Preserve the tree inferer's output unchanged in gene_family_trees/original.
    // Reconciliation receives a separately validated, binary, numerically safe
    // copy so tool-specific constraints never mutate the scientific source tree.
    reconciliation_inputs = raw_phylogeny
        .map { meta, tree -> tuple(meta.og, meta, tree) }
        .join(map_link.map { meta, mapping -> tuple(meta.og, mapping) })
        .join(cleaned_msas.map { meta, alignment -> tuple(meta.og, alignment) })
        .map { og, meta, tree, mapping, alignment ->
            tuple(meta, tree, mapping, alignment)
        }
    PREPARE_RECONCILIATION_TREE(reconciliation_inputs)

    emit:
    property_tables = ch_property_tables
    fallback_rows
    phylogeny = PREPARE_RECONCILIATION_TREE.out.tree
    treerecs_input = PREPARE_RECONCILIATION_TREE.out.treerecs
    original_phylogeny = raw_phylogeny
    reconciliation_qc = PREPARE_RECONCILIATION_TREE.out.qc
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
