// Score families listed in a manifest with ZOOGLE_SCORING, to test how families
// are routed to bundled and single-family jobs.
include { ZOOGLE_SCORING } from '../../subworkflows/local/zoogle'

workflow {
    families = Channel.fromPath(params.family_manifest).splitCsv(header: true, sep: '\t').map { row ->
        // Without a reference species, ZOOGLE stages no relationship tables.
        params.without_relationships
            ? tuple([og: row.family, n_seq: row.proteins as int], file(row.tree), file(row.props), [], [])
            : tuple([og: row.family, n_seq: row.proteins as int], file(row.tree), file(row.props),
                    file(row.orthologs), file(row.paralogs))
    }
    ZOOGLE_SCORING(families, Channel.value('none'))
}
