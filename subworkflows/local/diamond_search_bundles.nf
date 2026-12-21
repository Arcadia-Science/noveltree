include { DIAMOND_BLASTP; DIAMOND_BLASTP_GROUP } from '../../modules/nf-core-modified/diamond_blastp'
include { BUNDLE_BLAST_RESULTS } from '../../modules/local/bundle_blast_results'
include { DIAMOND_CACHE_SPECIES_KEY; DIAMOND_CACHE_SETTINGS; RESTORE_DIAMOND_SEARCHES; SAVE_DIAMOND_SEARCHES } from '../../modules/local/diamond_search_cache'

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

    def targetsPerJob = (params.diamond_targets_per_job ?: 1) as int
    def cacheRoot = params.containsKey('diamond_search_cache') ? params.diamond_search_cache : null
    if (targetsPerJob <= 1 && !cacheRoot) {
        DIAMOND_BLASTP(queries.pending.map { fasta, id, archive -> fasta }, databases,
            dataset, context, keep)
        searched = DIAMOND_BLASTP.out.txt
    } else {
        if (keep) throw new IllegalArgumentException("--diamond_targets_per_job and --diamond_search_cache need the compact layout. Leave --keep_diamond_pairs off, in a fresh --outdir for runs that stored per-pair results.")
        // Reuse finished pairs from the per-query checkpoint folder, listed once per
        // query, as DIAMOND_BLASTP's storeDir does; search the rest a group at a time.
        def prefix = dataset == 'mcl_test' ? 'TestBlast' : 'Blast'
        pairs = queries.pending.combine(context).flatMap { fasta, id, archive, ctx ->
            def query = fasta.simpleName - 'Species'
            def pending = root.resolve("diamond_pending/${ctx.signature}/${id}")
            def finished = pending.exists()
                ? java.nio.file.Files.newDirectoryStream(pending).withCloseable { entries -> entries.collect { it.name } as Set }
                : [] as Set
            ctx.names.keySet().collect { target ->
                def name = "${prefix}${query}_${target}.txt.gz".toString()
                tuple(query, fasta, target, finished.contains(name) ? pending.resolve(name) : null)
            }
        }.branch {
            stored: it[3] != null
            todo: true
        }
        toSearch = pairs.todo
        if (cacheRoot) {
            // One key per species and one for the search settings, then one listing of the
            // stored searches for these settings.
            DIAMOND_CACHE_SETTINGS()
            DIAMOND_CACHE_SPECIES_KEY(fastas.flatten())
            speciesKeys = DIAMOND_CACHE_SPECIES_KEY.out.key.toList()
                .map { rows -> rows.collectEntries { species, key -> [(species as String): key] } }
            cache = DIAMOND_CACHE_SETTINGS.out.settings.combine(speciesKeys).map { settings, keys ->
                def dir = file("${cacheRoot}/v1/${"noveltree-diamond-search\n${settings}".toString().sha256()}")
                def stored = dir.exists()
                    ? java.nio.file.Files.newDirectoryStream(dir).withCloseable { entries -> entries.collect { it.name } as Set }
                    : [] as Set
                [dir: dir, keys: keys, stored: stored]
            }
            lookup = pairs.todo.combine(cache).map { query, fasta, target, checkpoint, c ->
                def key = "${c.keys[query]}:${c.keys[target]}".toString().sha256()
                def entry = "${key}.txt.gz".toString()
                tuple(query, fasta, target, key, c.stored.contains(entry) ? c.dir.resolve(entry) : null)
            }.branch {
                stored: it[4] != null
                search: true
            }
            restore = lookup.stored
                .map { query, fasta, target, key, entry -> tuple(query, target, entry) }
                .groupTuple()
                .map { query, targets, entries -> tuple("${dataset}_${query}".toString(), query, prefix, targets, entries) }
            RESTORE_DIAMOND_SEARCHES(restore)
            restored = RESTORE_DIAMOND_SEARCHES.out.txt.flatten()
            toSearch = lookup.search.map { query, fasta, target, key, entry -> tuple(query, fasta, target, null) }
            // New searches are stored once all of a query's new searches have finished.
            newSearches = lookup.search.toList().map { rows ->
                [counts: rows.countBy { it[0] }, keys: rows.collectEntries { r -> [("${prefix}${r[0]}_${r[2]}.txt.gz".toString()): r[3]] }]
            }
        }
        // Targets in species order, so groups are the same from run to run.
        dbByTarget = databases.map { db -> [(db.simpleName - 'diamondDBSpecies'): db] }.collect().map { it.sum() }
        groups = toSearch.combine(dbByTarget)
            .map { query, fasta, target, stored, dbs -> tuple(query, fasta, target as int, dbs[target]) }
            .toSortedList { a, b -> (a[0] as int) <=> (b[0] as int) ?: a[2] <=> b[2] }
            .flatMap { rows ->
                rows.groupBy { it[0] }.collectMany { query, targets ->
                    targets.collate(targetsPerJob).collect { group -> tuple(query, group[0][1], group.collect { it[3] }) }
                }
            }
        DIAMOND_BLASTP_GROUP(groups, dataset, context)
        searched = DIAMOND_BLASTP_GROUP.out.txt.flatten().mix(pairs.stored.map { it[3] })
        if (cacheRoot) {
            searched = searched.mix(restored)
            toSave = DIAMOND_BLASTP_GROUP.out.txt.flatten().combine(newSearches).map { hits, fresh ->
                def m = hits.name =~ /^${prefix}(\d+)_(\d+)\.txt\.gz$/
                if (!m.matches()) throw new IllegalArgumentException("Unexpected DIAMOND result: ${hits.name}")
                def query = m[0][1]
                tuple(groupKey(query, fresh.counts[query]), m[0][2], fresh.keys[hits.name], hits)
            }.groupTuple().combine(cache).map { query, targets, keys, hits, c ->
                tuple("${dataset}_${query}".toString(), query.toString(), targets, keys, hits, c.dir.toUriString())
            }
            SAVE_DIAMOND_SEARCHES(toSave)
        }
    }

    grouped = searched.combine(context).map { result, ctx ->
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
