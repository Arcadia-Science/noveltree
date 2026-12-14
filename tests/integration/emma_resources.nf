// Exercise the production selector without reserving large containers.
process NT_MAGUS_EMMA {
    input:
    val meta

    output:
    stdout

    script:
    """
    echo "request ${meta.og} ${task.attempt} ${task.memory.toMega()}"
    if [[ "${meta.og}" == long && ${task.attempt} == 1 ]]; then exit 137; fi
    """
}

workflow {
    families = Channel.of(
        [og: 'small', n_seq: 300, max_len: 4999],
        [og: 'long', n_seq: 520, max_len: 5000],
        [og: 'extreme', n_seq: 300, max_len: 35213],
        [og: 'medium', n_seq: 5001, max_len: 500],
        [og: 'large', n_seq: 20000, max_len: 500],
        [og: 'capped', n_seq: 300, max_len: 50000]
    )
    NT_MAGUS_EMMA(families).view()
}
