#!/usr/bin/env nextflow
/*
    Submission-load test. Sends many tiny jobs through the same executor
    settings a real run uses, to measure how fast the control computer and
    AWS Batch can start and track work: submit rate, time from submit to start,
    and how many jobs run at once. Each job sleeps briefly and writes a small
    file, so the bill is almost all scheduling overhead.

        bench/run_bench.sh scaling -- --n_tasks 5000

    Read the result with tools/cost-report on the run's trace.
*/
nextflow.enable.dsl = 2

params.n_tasks      = 2000
params.task_seconds = 20
params.outdir       = null

process TINY_TASK {
    tag "${index}"
    cpus 1
    memory '1 GB'
    time '15 min'
    // A small image the pipeline already pulls, so pulls are cached.
    container 'quay.io/biocontainers/biopython@sha256:3d7918f3263e7ee3f379ce926c09b9e569d21109c342db59def27c4be6e06904'

    input:
    val index

    output:
    path "task_${index}.txt"

    script:
    """
    sleep ${params.task_seconds}
    echo "${index} \$(date -u +%s) \$(hostname)" > task_${index}.txt
    """
}

workflow {
    if (!params.outdir) error 'Set --outdir'
    TINY_TASK(Channel.of(1..(params.n_tasks as int)))
        .collectFile(name: 'tasks.txt', storeDir: params.outdir, newLine: false, sort: true)
}
