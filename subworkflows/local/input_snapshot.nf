// Bind one results directory to the validated samplesheet and the files it names.
import groovy.json.JsonOutput
import groovy.json.JsonSlurper
import java.nio.file.Files
import java.security.MessageDigest

def inputChecksum(path) {
    def digest = MessageDigest.getInstance('SHA-256')
    Files.newInputStream(path).withCloseable { stream ->
        byte[] buffer = new byte[1024 * 1024]
        int n
        while ((n = stream.read(buffer)) != -1) digest.update(buffer, 0, n)
    }
    digest.digest().encodeHex().toString()
}

def preparedFiles(out, species) {
    def dir = out.resolve('preprocessing/final_proteomes')
    ['.fa', '.protein_map.tsv', '.normalization_qc.json'].collect { dir.resolve(species + it) }
}

def pipelineRevision(projectDir, commitId) {
    if (commitId) return commitId.toString()
    // Local Nextflow launches do not always populate workflow.commitId.
    try {
        def git = new ProcessBuilder('git', '-C', projectDir.toString(), 'rev-parse', '--verify', 'HEAD').start()
        def revision = git.inputStream.text.trim()
        if (git.waitFor() == 0 && revision) return revision
    } catch (IOException ignored) { /* git is optional for an unpacked release */ }
    return 'unknown'
}

def checkInputSnapshot(csv, rows, out, preprocess, minLength, projectDir, commitId) {
    def samples = rows.sort(false) { it.species }.collect { row ->
        def sample = new TreeMap(row)
        // Database accessions identify snapshots. On reuse the workflow reads
        // the already prepared proteome. File inputs are identified by content.
        if (!(row.input_data ==~ /GC[AF]_\d+(\.\d+)?|UP\d{9,}/)) {
            sample.input_sha256 = inputChecksum(file(row.input_data, checkIfExists: true))
            sample.remove('input_data')
        }
        if (row.annotation_gff3) {
            sample.annotation_sha256 = inputChecksum(file(row.annotation_gff3, checkIfExists: true))
        }
        sample.remove('annotation_gff3')
        sample
    }
    // Bump preprocessing_version when the preparation rules can change proteins or IDs.
    def identity = [version: 2, preprocessing_version: 1, preprocess: preprocess,
                    min_length: preprocess ? minLength : null, samples: samples]
    def digest = MessageDigest.getInstance('SHA-256').digest(JsonOutput.toJson(identity).getBytes('UTF-8')).encodeHex().toString()
    def info = out.resolve('pipeline_info')
    def records = info.resolve('input_snapshots')
    def receipt = records.resolve(digest + '.json')
    def downstream = ['orthofinder', 'blast_bundles', 'orthology', 'alignments', 'gene_family_trees',
                      'species_trees', 'reconciliations', 'protein_properties', 'zoogle']
                     .any { Files.exists(out.resolve(it)) }
    def previous = Files.exists(records)
    if (!previous && (downstream || ['downloads', 'preprocessing'].any { Files.exists(out.resolve(it)) })) {
        return "Existing NovelTree results have no input record. Use a new --outdir so the existing analysis stays intact."
    }
    if (previous && !Files.isRegularFile(receipt)) {
        def saved = Files.newDirectoryStream(records, '*.json').withCloseable { it.toList() }
        def reason = 'The input record differs'
        if (saved.size() == 1) {
            def prior = new JsonSlurper().parseText(saved.first().text)
            def old = prior.samples.collectEntries { [(it.species): it] }
            if (prior.version != identity.version || prior.preprocessing_version != identity.preprocessing_version) {
                reason = 'The input record or preprocessing implementation version changed'
            } else if (old.keySet() != samples.species.toSet()) {
                reason = 'The set of species changed'
            } else {
                def changed = samples.find { it != old[it.species] }
                if (changed) {
                    def fields = changed.keySet().findAll { changed[it] != old[changed.species][it] }
                    reason = "Input changed for ${changed.species} (${fields.join(', ')})"
                } else {
                    reason = 'Proteome preprocessing settings changed'
                }
            }
        }
        return "${reason}. Use a new --outdir for the changed dataset."
    }
    if (!previous) {
        Files.createDirectories(records)
        def record = identity + [pipeline_revision: pipelineRevision(projectDir, commitId)]
        Files.write(receipt, (JsonOutput.prettyPrint(JsonOutput.toJson(record)) + '\n').getBytes('UTF-8'))
    }
    // Concurrent first launches with different inputs must never proceed on
    // each other's data. Keep each claim at a distinct path, including on S3.
    def conflicting = Files.newDirectoryStream(records).withCloseable { entries ->
        entries.any { it.fileName.toString() != receipt.fileName.toString() }
    }
    def recorded = new JsonSlurper().parseText(receipt.text)
    recorded.remove('pipeline_revision')
    if (conflicting || recorded != identity) {
        return "Conflicting or incomplete input records in ${out}. Use a new --outdir."
    }
    for (sample in samples) {
        def (fasta, ids, qc) = preparedFiles(out, sample.species)
        if ([fasta, ids, qc].every { Files.isRegularFile(it) }) {
            def report = new JsonSlurper().parseText(qc.text)
            if (inputChecksum(fasta) != report.fasta_sha256 || inputChecksum(ids) != report.protein_map_sha256) {
                return "Published proteome or ID map for ${sample.species} differs from its recorded checksum. Restore the original files or use a new --outdir."
            }
        } else if (downstream) {
            return "Prepared inputs for ${sample.species} are missing alongside downstream results. Restore the original files or use a new --outdir."
        }
    }
    def publishedSheet = info.resolve('complete_samplesheet.valid.csv')
    if (!previous && Files.exists(publishedSheet)) {
        Files.copy(csv, publishedSheet, java.nio.file.StandardCopyOption.REPLACE_EXISTING)
    } else if (!Files.exists(publishedSheet)) {
        try { Files.copy(csv, publishedSheet) }
        catch (java.nio.file.FileAlreadyExistsException ignored) { /* same dataset */ }
    }
    return null
}
