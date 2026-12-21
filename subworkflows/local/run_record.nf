/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Separate runs and run records (opt-in with --run_id)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    startRunRecord()    checks the run's folders, claims its results folder and writes
                        <outdir>/pipeline_info/run_record.json. Call it before any task runs.
    recordContainers()  adds each process's container image once the workflow is built.
    finishRunRecord()   adds the end time, exit status and task counts.

    nextflow.config places results and work under <run_root>/<run_id>/ when both are
    set. See docs/usage.md, "Separate runs and run records".
----------------------------------------------------------------------------------------
*/

import groovy.json.JsonOutput
import groovy.json.JsonSlurper
import java.nio.file.FileAlreadyExistsException
import java.nio.file.FileSystems
import java.nio.file.Files
import java.nio.file.Path
import java.nio.file.StandardOpenOption
import java.security.MessageDigest
import java.util.concurrent.TimeUnit

// Bump when a field changes meaning.
def runRecordVersion() { 1 }

// Seconds to wait before reading back the owner file on object stores such as S3,
// where creating a file only if it is absent is not atomic. Two runs that claim the
// same folder within this window both read the later claim, so only one proceeds.
def ownerSettleSeconds() { 5 }

def runHome() {
    params.run_root ? "${params.run_root.toString().replaceAll('/+$', '')}/${params.run_id}" : null
}

def ownerFile(String outdir) { file("${outdir}/pipeline_info/run_id.txt") }

def recordFile(String outdir) { file("${outdir}/pipeline_info/run_record.json") }

//
// Check the run's folders and claim its results folder, then write the first record.
//
def startRunRecord() {
    def id = params.run_id.toString()
    if (!(id ==~ /[A-Za-z0-9][A-Za-z0-9._-]{0,99}/)) {
        error "--run_id must start with a letter or digit and use only letters, digits, '.', '_' and '-' (at most 100 characters): '${id}'"
    }
    def outdir = params.outdir?.toString()
    def home = runHome()
    if (home) {
        if (outdir != "${home}/results".toString()) {
            error "--run_root puts this run's results in ${home}/results, but --outdir is ${outdir}. Leave out --outdir (on the command line and in any params file), or leave out --run_root."
        }
        if (workflow.workDir.normalize().toUriString() != file("${home}/work").normalize().toUriString()) {
            error "--run_root puts this run's work directory in ${home}/work, but -work-dir is ${workflow.workDir.toUriString()}. Leave out -work-dir, or leave out --run_root."
        }
    } else if (!outdir) {
        error "--run_id needs --run_root, or --outdir for this run's own results folder."
    }

    def owner = claimResults(outdir, id)
    if (owner != id) {
        error "Results folder ${outdir} belongs to run '${owner}' (see ${ownerFile(outdir).toUriString()}). " +
            "Give run '${id}' its own --run_root or --outdir, or relaunch run '${owner}' with --run_id ${owner}."
    }

    def previous = readRecord(outdir)
    def launches = (previous?.launches ?: []) as List
    def session = workflow.sessionId.toString()
    if (workflow.resume && !launches.any { it.session_id == session }) {
        def known = launches.collect { it.session_id }.unique()
        error "-resume picked session ${session}, which is not a launch of run '${id}'. " +
            (known ? "Resume this run with -resume ${known.last()}, or launch without -resume."
                   : "This run has no earlier launch to resume: launch without -resume.")
    }
    def running = launches.findAll { it.status == 'running' }
    if (running) {
        log.warn "Run '${id}' already has a launch marked running (session ${running.last().session_id}, started ${running.last().started}). " +
            "If that launch is still going, stop this one: two launches of one run write to the same results."
    }

    def secrets = [] as Set
    def record = [
        record_version: runRecordVersion(),
        run_id        : id,
        run_root      : params.run_root?.toString(),
        results       : file(outdir).toUriString(),
        work_dir      : workflow.workDir.toUriString(),
        status        : 'running',
        launch        : null,
        pipeline      : pipelineSource(),
        nextflow      : [version: nextflow.version.toString(), build: nextflow.build, timestamp: nextflow.timestamp],
        java          : [version: System.getProperty('java.version'), runtime: System.getProperty('java.runtime.version'),
                         vendor: System.getProperty('java.vendor'), vm: System.getProperty('java.vm.name')],
        os            : [name: System.getProperty('os.name'), version: System.getProperty('os.version'), arch: System.getProperty('os.arch')],
        plugins       : startedPlugins(),
        params        : plainValue(params, secrets),
        config_files  : workflow.configFiles.collect { [path: it.toUriString(), sha256: sha256(it)] },
        config        : effectiveConfig(secrets),
        containers    : null,
        launches      : launches,
    ]
    record.launch = [
        session_id  : session,
        run_name    : workflow.runName,
        resume      : workflow.resume,
        command_line: hideValues(workflow.commandLine, secrets),
        profile     : workflow.profile,
        launch_dir  : workflow.launchDir.toUriString(),
        project_dir : workflow.projectDir.toUriString(),
        started     : workflow.start.toString(),
    ]
    def earlier = launches ? launches.last() : null
    if (earlier && (earlier.commit != record.pipeline.commit || earlier.dirty || record.pipeline.dirty)) {
        log.warn "Run '${id}' was launched before from commit ${earlier.commit}${earlier.dirty ? ' with uncommitted changes' : ''}; " +
            "this launch uses ${record.pipeline.commit}${record.pipeline.dirty ? ' with uncommitted changes' : ''}. " +
            "Its results folder may now mix outputs of different code."
    }
    launches << [session_id: session, run_name: workflow.runName, resume: workflow.resume, started: workflow.start.toString(),
                 finished: null, status: 'running', commit: record.pipeline.commit, dirty: record.pipeline.dirty,
                 nextflow: record.nextflow.version]
    record.secrets = secrets
    writeRecord(record)
    log.info "Run '${id}': results in ${record.results}, work in ${record.work_dir}, record in ${recordFile(outdir).toUriString()}"
    return record
}

//
// Each process's container image, read once every process exists (end of the entry workflow).
//
def recordContainers(Map record) {
    record.containers = processContainers()
    writeRecord(record)
}

//
// Completion: end time, exit status and task counts. Plugins are read again because
// Nextflow starts some only when first needed.
//
def finishRunRecord(Map record) {
    def stats = workflow.stats
    record.status = workflow.success ? 'succeeded' : 'failed'
    record.plugins = startedPlugins()
    record.launch += [
        finished     : workflow.complete?.toString(),
        duration     : workflow.duration?.toString(),
        success      : workflow.success,
        exit_status  : workflow.exitStatus,
        error_message: workflow.errorMessage ? hideValues(workflow.errorMessage.toString(), record.secrets).take(2000) : null,
        tasks        : stats ? [succeeded: stats.succeededCount, cached: stats.cachedCount, failed: stats.failedCount,
                                ignored: stats.ignoredCount, retries: stats.retriesCount] : null,
    ]
    // Merge with the stored history in case another launch of this run wrote meanwhile.
    def stored = (readRecord(record.results)?.launches ?: record.launches) as List
    def entry = stored.find { it.session_id == record.launch.session_id && it.started == record.launch.started }
    if (!entry) { entry = [session_id: record.launch.session_id, started: record.launch.started]; stored << entry }
    entry.finished = record.launch.finished
    entry.status = record.status
    record.launches = stored
    writeRecord(record)
}

//
// Claim the results folder for run `id`; return the run that owns it.
//
def claimResults(String outdir, String id) {
    def owner = ownerFile(outdir)
    if (owner.exists()) return owner.text.trim()
    // Never adopt results written by a run without a run ID. Nextflow has already
    // created this launch's trace file under pipeline_info, so that folder is skipped.
    def root = file(outdir)
    def others = root.exists() ? (root.listFiles()?.findAll { it.name != 'pipeline_info' } ?: []) : []
    if (others) {
        error "Results folder ${outdir} already holds results (${others*.name.sort().take(3).join(', ')}) from a run without a run ID. " +
            "Use a new --run_root or --outdir for run '${id}', or relaunch without --run_id."
    }
    owner.parent.mkdirs()
    if (owner.fileSystem == FileSystems.default) {
        try {
            Files.write(owner, "${id}\n".toString().getBytes('UTF-8'), StandardOpenOption.CREATE_NEW, StandardOpenOption.WRITE)
        } catch (FileAlreadyExistsException e) {
            // Another launch claimed the folder first; its ID is read below.
        }
    } else {
        owner.text = "${id}\n"
        Thread.sleep(ownerSettleSeconds() * 1000L)
    }
    def claimed = owner.text.trim()
    if (!claimed) {
        // Another launch has created the file but not yet written its ID.
        Thread.sleep(1000L)
        claimed = owner.text.trim()
    }
    return claimed
}

def readRecord(String outdir) {
    def path = recordFile(outdir)
    if (!path.exists()) return null
    try {
        return new JsonSlurper().parseText(path.text) as Map
    } catch (Exception e) {
        error "Cannot read ${path.toUriString()}: ${e.message}. Restore or remove it, then relaunch."
    }
}

def writeRecord(Map record) {
    def path = recordFile(record.results)
    path.parent.mkdirs()
    def stored = record.findAll { key, value -> key != 'secrets' }
    path.text = JsonOutput.prettyPrint(JsonOutput.toJson(stored)) + '\n'
}

//
// The pipeline's source: Nextflow's own record for `nextflow run <repo> -r <revision>`,
// else git in the project folder. `dirty` means tracked files differ from the commit,
// as in bench/run_bench.sh; untracked files are listed separately. Changes are listed,
// not copied.
//
def pipelineSource() {
    def dir = workflow.projectDir.toString()
    def status = git(dir, 'status', '--porcelain', '--untracked-files=normal')
    def lines = status == null ? [] : status.readLines().findAll { it.length() > 3 }
    def changed = lines.findAll { !it.startsWith('??') }.collect { it.substring(3) }
    def untracked = lines.findAll { it.startsWith('??') }.collect { it.substring(3) }
    [
        name           : workflow.manifest.name,
        version        : workflow.manifest.version,
        repository     : scrub(workflow.repository ?: git(dir, 'config', '--get', 'remote.origin.url')),
        revision       : workflow.revision ?: git(dir, 'rev-parse', '--abbrev-ref', 'HEAD'),
        commit         : workflow.commitId ?: git(dir, 'rev-parse', 'HEAD'),
        dirty          : status == null ? null : !changed.isEmpty(),
        changed_files  : changed.take(100),
        untracked_files: untracked.take(100),
        main_script_id : workflow.scriptId,
    ]
}

def git(String dir, String... args) {
    try {
        def process = (['git', '-C', dir] + args.toList()).execute()
        def out = new StringBuilder()
        def err = new StringBuilder()
        process.consumeProcessOutput(out, err)
        if (!process.waitFor(30, TimeUnit.SECONDS)) {
            process.destroy()
            return null
        }
        // Strip only trailing space: porcelain status lines can start with a space.
        return process.exitValue() == 0 ? out.toString().replaceAll(/\s+$/, '') : null
    } catch (IOException e) {
        return null
    }
}

def startedPlugins() {
    try {
        def manager = nextflow.plugin.Plugins.manager
        return manager ? manager.startedPlugins.collect { [id: it.pluginId, version: it.descriptor.version] }.sort { it.id } : []
    } catch (Throwable e) {
        log.debug "Run record: cannot list plugins: ${e.message}"
        return null
    }
}

def sha256(Path path) {
    try {
        return MessageDigest.getInstance('SHA-256').digest(path.bytes).encodeHex().toString()
    } catch (Exception e) {
        return null
    }
}

//
// Container image of every process in the built workflow, as its tasks request it
// (Docker registry prefix included). `pinned` is true when the image names an immutable
// digest (@sha256:...), false when it names a tag that can move. A process given a
// fixed value input (e.g. ALIGN_FAMILY's aligner name) is resolved with that value; an
// image that depends on each task's own inputs is recorded as chosen per task.
//
def processContainers() {
    def session = nextflow.Global.session
    def engine = workflow.containerEngine
    def handler = engine in ['docker', 'podman'] ? new nextflow.container.ContainerHandler(session.getContainerConfig()) : null
    def result = [:]
    session.dag.vertices.findAll { it.process }.each { vertex ->
        def processor = vertex.process
        def entry
        try {
            def config = processor.config.createTaskConfig()
            def context = new nextflow.processor.TaskContext(processor, [:])
            context.put('task', config)
            processor.config.getInputs().each { input ->
                def channel = input.inChannel
                if (input instanceof nextflow.script.params.ValueInParam && channel instanceof groovyx.gpars.dataflow.DataflowVariable && channel.isBound()) {
                    context.put(input.name, channel.getVal())
                }
            }
            config.setContext(context)
            def image = config.getContainer()?.toString()
            if (image) {
                image = handler ? handler.normalizeImageName(image) : image
                entry = [process: processor.name, image: image, pinned: image.contains('@sha256:')]
            } else {
                entry = [process: processor.name, image: null, pinned: null, note: 'no container']
            }
        } catch (MissingPropertyException e) {
            entry = [process: processor.name, image: null, pinned: null, note: 'chosen per task from its inputs']
        } catch (Throwable e) {
            entry = [process: processor.name, image: null, pinned: null, note: "not resolved: ${e.message}".toString()]
        }
        result[processor.name] = entry
    }
    [engine: engine, processes: result.values().sort { it.process }]
}

//
// Nextflow's resolved configuration as config text, with secrets hidden. Values are the
// ones this run uses; closures (evaluated per task) are shown as their source text.
//
def effectiveConfig(Set secrets) {
    try {
        def session = nextflow.Global.session
        def copy = configValue(session.config, closureSources(), secrets)
        return nextflow.util.ConfigHelper.toCanonicalString(copy as Map, false)
    } catch (Throwable e) {
        log.warn "Run record: cannot render the effective configuration: ${e.message}"
        return null
    }
}

def closureSources() {
    try {
        def defaults = [nextflow.Const.APP_HOME_DIR.resolve('config'), workflow.projectDir.resolve('nextflow.config'),
                        workflow.launchDir.resolve('nextflow.config')]
        return new nextflow.config.ConfigBuilder()
            .setShowClosures(true)
            .setBaseDir(workflow.projectDir)
            .setCurrentDir(workflow.launchDir)
            .setProfile(workflow.profile)
            .setCliParams(new LinkedHashMap(params))
            .setUserConfigFiles(workflow.configFiles.findAll { !(it in defaults) })
            .buildConfigObject()
    } catch (Throwable e) {
        log.debug "Run record: closure source text unavailable: ${e.message}"
        return null
    }
}

def configValue(value, sources, Set secrets, String key = null) {
    if (key != null && secretKey(key) && value != null && !(value instanceof Map && value.isEmpty()) && value.toString()) {
        secrets << value.toString()
        return '[REDACTED]'
    }
    if (value instanceof Map) {
        def copy = new LinkedHashMap()
        value.each { k, v -> copy[k.toString()] = configValue(v, sources instanceof Map ? sources.get(k) : null, secrets, k.toString()) }
        return copy
    }
    if (value instanceof Closure) {
        return sources instanceof nextflow.config.ConfigClosurePlaceholder ? sources : '<closure>'
    }
    if (value instanceof Collection) return value.collect { configValue(it, null, secrets) }
    if (value instanceof CharSequence) return scrub(value.toString())
    return value
}

// Plain JSON values with secrets hidden.
def plainValue(value, Set secrets, String key = null) {
    if (key != null && secretKey(key) && value != null && value.toString()) {
        secrets << value.toString()
        return '[REDACTED]'
    }
    if (value instanceof Map) {
        def copy = new LinkedHashMap()
        value.each { k, v -> copy[k.toString()] = plainValue(v, secrets, k.toString()) }
        return copy
    }
    if (value instanceof Collection) return value.collect { plainValue(it, secrets) }
    if (value == null || value instanceof Boolean || value instanceof Number) return value
    if (value instanceof Path) return value.toUriString()
    return scrub(value.toString())
}

// Settings whose values are never written: passwords, tokens, keys, webhook URLs.
def secretKey(String key) {
    key ==~ /(?i).*(passw|passphrase|secret|token|credential|private.?key|access.?key|api.?key|authorization|hook.?url|webhook).*/ ||
        key ==~ /(?i)auth/
}

// Hide credentials inside text: AWS access key IDs, GitHub tokens, user:password@ in URLs.
def scrub(String text) {
    if (text == null) return null
    text.replaceAll(/\b(AKIA|ASIA)[A-Z0-9]{16}\b/, '[REDACTED]')
        .replaceAll(/\bgh[pousr]_[A-Za-z0-9]{20,}\b/, '[REDACTED]')
        .replaceAll(/([A-Za-z][A-Za-z0-9+.\-]*:\/\/)[^\/\s@:]+:[^\/\s@]+@/, '$1[REDACTED]@')
}

def hideValues(String text, Set secrets) {
    if (text == null) return null
    def result = scrub(text)
    secrets.findAll { it.size() >= 4 }.sort { -it.size() }.each { result = result.replace(it, '[REDACTED]') }
    return result
}
