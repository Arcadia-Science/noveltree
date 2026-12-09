include { IQTREE } from '../../modules/nf-core-modified/iqtree'

workflow {
    cases = Channel.fromPath(params.cases).splitCsv(header: true, sep: '\t').map { row ->
        def dimensions = [row.proteins as long, row.columns as long]
        tuple([og: row.family, n_seq: 500, max_len: 100], file('input.fa'), file('map.tsv'), [], dimensions)
    }
    IQTREE(cases, 'LG+F+G4')
}
