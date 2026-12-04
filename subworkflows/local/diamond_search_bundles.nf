include { DIAMOND_BLASTP } from '../../modules/nf-core-modified/diamond_blastp'
include { BUNDLE_BLAST_RESULTS } from '../../modules/local/bundle_blast_results'

// The receipt is written by the bundler after checking the archive's members.
// Check its dataset and published byte length without staging the archive.
def checkedBundle(archive, receipt, signature, id) {
    if (receipt.text.trim() != "${signature} ${id} ${java.nio.file.Files.size(archive)}") {
        throw new IllegalStateException("Invalid DIAMOND bundle checkpoint: ${archive}. If inputs or species numbering changed, use a fresh --outdir. For unchanged inputs, restore the archive and receipt or move both aside to rebuild this query.")
    }
    archive
}

// Never remove unrelated files. S3 has no real directories, and one DELETE per
// search would overwhelm the controller on large datasets.
def retireSearches(pending, expected) {
    def files = java.nio.file.Files.newDirectoryStream(pending).withCloseable { entries ->
        entries.findAll { expected.contains(it.name) }
    }
    if (pending.toUri().scheme == 's3') {
        def client = pending.fileSystem.client.client
        files.collate(1000).each { batch ->
            def objects = batch.collect { f -> { obj -> obj.key(f.key) } as java.util.function.Consumer }
            def reply = client.deleteObjects { request ->
                request.bucket(pending.bucket).delete { body ->
                    body.objects(objects as java.util.function.Consumer[]).quiet(true)
                }
            }
            if (reply.hasErrors()) throw new IOException(reply.errors().toString())
        }
    } else {
        files.each { java.nio.file.Files.deleteIfExists(it) }
        try {
            java.nio.file.Files.deleteIfExists(pending)
        } catch (java.nio.file.DirectoryNotEmptyException ignored) {
            // Only the expected, already bundled files belong to this operation.
        }
    }
}

workflow DIAMOND_SEARCH_BUNDLES {
    take:
    prepared
    dataset

    main:
    root = file(dataset == 'mcl_test' ? "${params.outdir}/mcl_test" : params.outdir)
    bundleDir = file("${params.outdir}/blast_bundles")
    // Preserve the documented per-pair layout when continuing older runs.
    existingPairs = root.resolve('blast').exists()
    keep = params.keep_diamond_pairs || existingPairs
    context = prepared.map { dir ->
        def text = dir.resolve('SpeciesIDs.txt').text
        def names = text.readLines().collectEntries { line ->
            def (key, name) = line.split(': ', 2)
            [(key): name.replaceFirst(/\.fa$/, '')]
        }
        def files = java.nio.file.Files.newDirectoryStream(dir).withCloseable { entries ->
            entries.collect { it.name } as Set
        }
        def expected = names.keySet().collectMany { n ->
            ["Species${n}.fa".toString(), "diamondDBSpecies${n}.dmnd".toString()]
        } + 'SequenceIDs.txt'
        def missing = expected.findAll { !files.contains(it) }
        if (missing) throw new IllegalStateException("Incomplete OrthoFinder preparation in ${dir}: missing ${missing.take(3)}")
        [names: names, signature: text.sha256()]
    }.first()
    numbered = prepared.combine(context)
    fastas = numbered.map { dir, ctx -> ctx.names.keySet().collect { n -> dir.resolve("Species${n}.fa") } }.first()
    databases = numbered.flatMap { dir, ctx -> ctx.names.keySet().collect { n -> dir.resolve("diamondDBSpecies${n}.dmnd") } }
    queries = fastas.flatten().combine(context).map { fasta, ctx ->
        def query = fasta.simpleName - 'Species'
        def id = "${dataset}_${query}"
        def archive = bundleDir.resolve("BlastBundle_${id}.tar")
        def receipt = bundleDir.resolve("BlastBundle_${id}.ready")
        if (params.keep_diamond_pairs && !existingPairs && receipt.exists()) {
            throw new IllegalArgumentException("This run already stores compact DIAMOND bundles. Extract the pairs you need from blast_bundles/, or set --keep_diamond_pairs in a fresh --outdir.")
        }
        def reuse = !keep && receipt.exists() && archive.exists()
        tuple(fasta, id, reuse ? checkedBundle(archive, receipt, ctx.signature, id) : null)
    }.branch {
        stored: it[2] != null
        pending: true
    }

    DIAMOND_BLASTP(queries.pending.map { fasta, id, archive -> fasta }, databases,
        dataset, context, keep)

    grouped = DIAMOND_BLASTP.out.txt.combine(context).map { result, ctx ->
        def prefix = dataset == 'mcl_test' ? 'TestBlast' : 'Blast'
        def m = result.name =~ /^${prefix}(\d+)_(\d+)\.txt\.gz$/
        if (!m.matches() || !ctx.names.containsKey(m[0][1]) || !ctx.names.containsKey(m[0][2])) {
            throw new IllegalArgumentException("Unexpected DIAMOND result: ${result.name}")
        }
        tuple(groupKey("${dataset}_${m[0][1]}", ctx.names.size()), result)
    }.groupTuple().map { key, hits -> tuple(key.groupTarget, hits) }

    BUNDLE_BLAST_RESULTS(grouped, context)
    finished = BUNDLE_BLAST_RESULTS.out.archive.combine(context).map { id, archive, receipt, ctx ->
        tuple(id, checkedBundle(archive, receipt, ctx.signature, id))
    }.mix(queries.stored.map { fasta, id, archive -> tuple(id, archive) })

    if (!keep) {
        // Independent of the channel feeding clustering. Only this workflow's
        // private, per-query search directory is eligible for removal.
        finished.combine(context).subscribe { id, archive, ctx ->
            def pending = root.resolve("diamond_pending/${ctx.signature}/${id}")
            if (!pending.exists()) return
            def query = id.tokenize('_').last()
            def prefix = dataset == 'mcl_test' ? 'TestBlast' : 'Blast'
            def expected = ctx.names.keySet().collect { target -> "${prefix}${query}_${target}.txt.gz".toString() }.toSet()
            try {
                retireSearches(pending, expected)
            } catch (Exception e) {
                log.warn "Could not finish DIAMOND cleanup for ${id}: ${e.message}. A rerun will retry."
            }
        }
    }
    bundles = finished.toList().map { rows -> [rows: rows] }.combine(context).map { collected, ctx ->
        def rows = collected.rows
        def expected = ctx.names.keySet().collect { n -> "${dataset}_${n}".toString() }.toSet()
        if (rows.size() != expected.size() || rows.collect { it[0].toString() }.toSet() != expected) {
            throw new IllegalStateException("Incomplete DIAMOND bundle set for ${dataset}")
        }
        rows.collect { it[1] }.sort { it.name }
    }.first()

    emit:
    archives = bundles
    numbered_fastas = fastas
}
