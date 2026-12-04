nextflow.enable.dsl=2
include { ZOOGLE_ANALYSIS } from '../../modules/local/zoogle_analysis'
workflow {
    def rows = [500, 501, 1001, 2501, 5001, 10001, 50000].collect { [og: "n${it}", n_seq: it] }
    rows += [[og:'unknown'], [og:'oom', n_seq:2500], [og:'nonoom', n_seq:2500]]
    inputs = Channel.fromList(rows).map { meta ->
        tuple(meta, file('tree'), file('props'), file('orth'), file('para'))
    }
    ZOOGLE_ANALYSIS(inputs, 'none')
}
