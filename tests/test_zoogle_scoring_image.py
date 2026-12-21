"""Check installed scoring kernels and the thread limits inside forked workers."""
import subprocess

from container_helpers import CONTAINER_TESTS, INTEGRATION


@CONTAINER_TESTS
def test_compiled_scoring_workers():
    root = INTEGRATION.parents[1]
    image = "noveltree-zoogle-scoring:test"
    subprocess.run(
        ["docker", "build", "--platform", "linux/amd64", "-f", "docker/zoogle/Dockerfile.scoring",
         "-t", image, "."],
        cwd=root, check=True,
    )
    subprocess.run(
        ["docker", "run", "--rm", "-i", "--platform", "linux/amd64", "--read-only",
         "--tmpfs", "/tmp:exec", "-e", "OPENBLAS_NUM_THREADS=2", image, "Rscript", "-"],
        input="""
        trace("sourceCpp", where=asNamespace("Rcpp"), tracer=quote(stop("Runtime compilation")))
        for (script in c("phylo_multivariate_distance_functions.R", "protein_dist_permutation_tests.R",
                         "simple_protein_dist_signif_tests.R", "protein_distance_calculation_functions.R")) {
          source(script)
        }
        parent <- Sys.getpid()
        original_worker <- process_single_chunk
        process_single_chunk <- function(...) {
          stopifnot(Sys.getpid() != parent, set_blas_threads(1L) == 1L)
          original_worker(...)
        }
        options(mc.cores=2L)
        x <- matrix(seq_len(300), ncol=2)
        actual <- process_all_chunks(get_dist_pair_chunks(nrow(x), 10000), x, diag(2))
        stopifnot(isTRUE(all.equal(actual, unname(as.matrix(dist(x))))), set_blas_threads(2L) == 2L)
        chunks <- get_dist_pair_chunks(nrow(x), 10000)
        check_failure <- function(worker, expected) {
          assign("process_single_chunk", worker, envir=.GlobalEnv)
          msg <- tryCatch({process_all_chunks(chunks, x, diag(2)); ""},
                          error=conditionMessage)
          stopifnot(grepl(expected, msg, fixed=TRUE))
        }
        check_failure(function(pair_chunk, ...) {
          if (identical(pair_chunk, chunks[[1]])) tools::pskill(Sys.getpid(), 9L)
          original_worker(pair_chunk, ...)
        }, "Distance worker exited without a result")
        check_failure(function(...) stop("injected error"), "injected error")
        check_failure(function(pair_chunk, ...) list(pair_chunk=pair_chunk, distances=1),
                      "Incomplete distance result")
        """, text=True, check=True,
    )


@CONTAINER_TESTS
def test_block_wise_pairs_and_lookups_match_listing_every_pair():
    """Chunks of rows give bit-identical distances; filtered, block-wise table reads give the same relationships."""
    image = "noveltree-zoogle-scoring:test"
    subprocess.run(
        ["docker", "build", "--platform", "linux/amd64", "-f", "docker/zoogle/Dockerfile.scoring",
         "-t", image, "."],
        cwd=INTEGRATION.parents[1], check=True,
    )
    subprocess.run(
        ["docker", "run", "--rm", "-i", "--platform", "linux/amd64", "--read-only",
         "--tmpfs", "/tmp:exec", image, "Rscript", "-"],
        input="""
        suppressMessages(library(zoogleKernels))
        for (script in c("phylo_multivariate_distance_functions.R", "protein_distance_calculation_functions.R")) {
          suppressMessages(source(script))
        }
        set.seed(1)
        x <- matrix(rnorm(523 * 10), ncol = 10)
        inv_cov <- compute_inverse_covariance(x)
        # Every pair once, in combn order, chunk by chunk.
        chunks <- get_dist_pair_chunks(nrow(x), 1000)
        stopifnot(length(chunks) > 100,
                  identical(do.call(cbind, lapply(chunks, chunk_pairs, n = nrow(x))), combn(nrow(x), 2)))
        # The same kernel on the full pair list, as before, must give the same bits.
        every_pair <- combn(nrow(x), 2)
        listed <- compute_chunk_distances(x, inv_cov, every_pair)
        expected <- matrix(NA_real_, nrow(x), nrow(x))
        expected[t(every_pair)] <- listed
        expected[t(every_pair[2:1, ])] <- listed
        diag(expected) <- 0
        for (cores in c(1L, 3L)) {
          options(mc.cores = cores)
          for (wave in c(1e9, 5000)) {
            stopifnot(identical(process_all_chunks(chunks, x, inv_cov, pairs_per_wave = wave), expected))
          }
        }
        rownames(x) <- paste0("p", seq_len(nrow(x)))
        stopifnot(identical(unname(pairwise_mahalanobis(x)), expected))

        # Relationship tables: keep only rows naming a reference protein, read 7 rows at a time.
        genes <- paste0("Sp-", 1:4, "_g", 1:40)
        pairs <- t(combn(genes, 2))
        orth <- tempfile(fileext = ".tsv.gz"); para <- tempfile(fileext = ".tsv.gz")
        write.table(data.frame(gene1 = pairs[c(TRUE, FALSE), 1], gene2 = pairs[c(TRUE, FALSE), 2], og = "OG1"),
                    gzfile(orth), sep = "\t", quote = FALSE, row.names = FALSE)
        write.table(data.frame(gene1 = pairs[c(FALSE, TRUE), 1], gene2 = pairs[c(FALSE, TRUE), 2], og = "OG1"),
                    gzfile(para), sep = "\t", quote = FALSE, row.names = FALSE)
        ref <- genes[c(3, 17, 30)]
        keys <- c(paste(genes, rep(ref, each = length(genes)), sep = "|||"), "missing|||pair")
        everything <- build_relationship_lookup(orth, para)
        needed <- build_relationship_lookup(orth, para, keep_genes = ref, rows_per_read = 7L)
        stopifnot(nrow(everything) == 2 * nrow(pairs), nrow(needed) < nrow(everything),
                  identical(everything$relationship[match(keys, everything$key)],
                            needed$relationship[match(keys, needed$key)]))
        empty <- tempfile(fileext = ".tsv.gz")
        writeLines("gene1\tgene2\tog", gzfile(empty))
        stopifnot(nrow(build_relationship_lookup(empty, empty, keep_genes = ref)) == 0)
        """, text=True, check=True,
    )


@CONTAINER_TESTS
def test_scoring_memory_requests_and_retries(tmp_path):
    import csv

    for name in ("tree", "props", "orth", "para"):
        (tmp_path / name).touch()
    # Exercise scheduling only. Exiting before R starts avoids reserving real memory.
    config = tmp_path / "resources.config"
    config.write_text("""
        params.max_cpus = 1
        params.max_memory = '256 GB'
        executor.memory = '4096 GB'
        executor.cpus = 16
        trace.fields = 'tag,attempt,cpus,memory,exit'
        trace.raw = true
        process {
            maxRetries = 1
            beforeScript = { task.tag == 'oom' ? 'exit 137' : 'exit 1' }
            errorStrategy = { task.attempt == 1 && task.tag in ['oom', 'nonoom'] ? 'retry' : 'ignore' }
        }
    """)
    trace = tmp_path / "trace.tsv"
    subprocess.run(
        ["nextflow", "run", str(INTEGRATION / "zoogle_scoring_resources.nf"), "-c", str(config),
         "--outdir", str(tmp_path / "results"), "-with-trace", str(trace), "-ansi-log", "false"],
        cwd=tmp_path, check=True, timeout=240,
    )
    with trace.open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    first = {"n500": 4, "n501": 8, "n1001": 24, "n2501": 64, "n5001": 192,
             "n10001": 193, "n50000": 256, "unknown": 8, "oom": 24, "nonoom": 24}
    expected = {(tag, 1): gib for tag, gib in first.items()}
    expected.update({("oom", 2): 48, ("nonoom", 2): 24})
    assert {(r["tag"], int(r["attempt"])): int(r["memory"]) for r in rows} == {
        key: gib * 2**30 for key, gib in expected.items()
    }
    assert all(r["cpus"] == "1" for r in rows)
