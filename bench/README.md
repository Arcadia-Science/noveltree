# Benchmarks

Fixed inputs and one launcher for measuring NovelTree before and after a change.
Every set reads pinned copies of its inputs, every run gets a fresh location, and
every run leaves a record of exactly what ran. Nothing here changes a scientific
setting.

## Sets

| Set | What it is | Where it runs | What it is for |
| --- | --- | --- | --- |
| `tiny` | The `test` profile: 6 species, 59–91 proteins each | Laptop or CI (Docker) | Every pull request. Exact or within-noise results check. |
| `six-species` | Human, mouse, zebrafish, fly, yeast, *Neurospora*; 6k–27k proteins each, from pinned UniProt reference proteomes | AWS Batch | Full pipeline at real proteome size. Cost and time per stage. |
| `medium` | 15 flowering plants and a fern from the 218-species plant run | AWS Batch | Many families, deep and shallow splits, a polyploid (*Brassica napus*). |
| `giant-families` | The Zoogle step alone on 3 large plant families (4,187, 6,314 and 9,348 proteins) | AWS Batch | Zoogle time and memory on the families that drive cost. |
| `scaling` | Thousands of tiny jobs that only sleep | AWS Batch | How fast the control computer and Batch can start and track work. |

No set is larger than 20 species. Full 200-species runs are out of scope for
benchmarking because of their cost.

Inputs live under `s3://arcadia-noveltree/bench/inputs/<set>/`. Each set folder here
holds:

- `sources.tsv`: where each input was copied from.
- `manifest.tsv`: the pinned copy, its size and its ETag.
- `samplesheet.csv`: the pipeline input (whole-pipeline sets only), pointing at the
  pinned copies.

The six-species and medium sets also pin a reference time tree
(`reference_chronogram` in the manifest), so no benchmark depends on a live NCBI
or TimeTree lookup. The six-species proteomes are UniProt reference proteomes;
`six-species/uniprot_provenance.tsv` lists the proteome IDs and checksums of the
original downloads. The medium proteomes are the plant run's own downloads
(`salty-ag/results/downloads`), and the samplesheet keeps that run's per-species
settings, so the medium set is an exact subset of the plant run.

The giant-families set uses the dated tree, protein properties, orthologs and
paralogs that the plant run wrote for each family. Families above about 10,000
proteins have no such inputs, because the plant run did not finish them; the
memory target for those families is set in the "Cut Zoogle's memory" change.

## Running

```bash
bench/run_bench.sh tiny
bench/run_bench.sh six-species
bench/run_bench.sh medium
bench/run_bench.sh giant-families
bench/run_bench.sh scaling -- --n_tasks 5000
```

Pass Nextflow options after `--`. Add `--dry-run` to print the command and write
the record without launching. To send jobs to a separate test queue, pass
`-- --awsqueue <queue>`.

The launcher:

1. Refuses to run with uncommitted changes (set `BENCH_ALLOW_DIRTY=1` to record a
   dirty run with its diff) and refuses `-resume`.
2. Checks the pinned inputs still match the manifest.
3. Names the run `<set>-<commit>-<UTC time>-<random>` and gives it its own results and
   work folders: `bench-runs/<run>/` locally, `s3://arcadia-noveltree/bench/runs/<run>/`
   on AWS.
4. Writes `record.json`: commit, branch, Nextflow and Java versions, the exact
   command, host, start and end times, and exit status. On AWS it also copies the
   record and the Nextflow log next to the results. Whole-pipeline sets (`tiny`,
   `six-species`, `medium`) also pass `--run_id`, so the pipeline refuses a results
   folder owned by another run and writes its own `results/pipeline_info/run_record.json`
   with the resolved configuration, plugins and every process's container image
   (see "Separate runs and run records" in `docs/usage.md`).
5. Adds the `bench` profile, which turns on the extra trace columns that the cost
   report and results check use (container image, queue, host, peak memory, I/O).

AWS runs use the `arcadia` profile, so jobs carry the usual cost labels with
`Dataset = bench-<set>` and `RunId = <run>`.

## Inputs maintenance

```bash
bench/snapshot_inputs.py verify bench/medium/manifest.tsv
bench/snapshot_inputs.py snapshot bench/medium/sources.tsv \
    --dest s3://arcadia-noveltree/bench/inputs/medium --manifest bench/medium/manifest.tsv
```

`snapshot` copies inside S3 and never overwrites a pinned file. To change a set,
add a new set name rather than editing a pinned one, so old results stay
comparable.

## Repeatability

Two runs of the same code on the same inputs should give the same results, so that
any difference after a change is caused by the change. Known sources of run-to-run
differences:

| Source | Status |
| --- | --- |
| MAFFT L-INS-i/E-INS-i (families of 200 proteins or fewer) used two threads; its parallel refinement depends on thread timing. In two identical tiny runs, 26 of 46 alignments differed and every tree built on them changed branch lengths. | Fixed: MAFFT runs single-threaded on 1 CPU. Two concurrent tiny runs are now identical from preprocessing through gene trees. |
| Zoogle permutation tests seed from `std::random_device` (`bin/zoogle/perm_test_*.cpp`, `centroid_species_perm_test.cpp`). | Open: needs a rebuilt Zoogle image. Until then, p-value columns are compared within permutation noise (`compare_runs.py --mode noise`). |
| EMMA (families above 200 proteins) runs MAFFT `--add` with several threads. | Not yet measured; the tiny set has no family that large. First measured with two six-species runs. |
| treePL dates the species tree with a clock seed (one-second resolution) when its config has no `seed` line. Runs that start dating in different seconds get slightly different chronograms, and everything dated or scored after them follows. | Opt-in fix: `--treepl_seed N`. The results check seeds both sides when both support it. |

The `Results check` CI workflow (`.github/workflows/check-results.yml`) runs the
tiny test on a pull request's base and head and compares them: exactly for the core
pipeline, and with permutation p-values allowed to move within noise for the
Zoogle path (which uses `euk_test_data/reference_chronogram.nwk`).

The same workflow also checks resuming. It runs the tiny test on the base, resumes
that run with the base's own code as a control, then resumes it with the head's
code. With every new setting off, the head must not run any task that the control
did not. Nextflow's task cache key includes the source text of a process's
`script:` block (not only the command it renders) and the `bin/` scripts the
task calls, so even an unused `def` there, or a comment added to a called
script, makes every task of that process run again. A change that needs a
different script belongs in a new process or a new `bin/` script, used only
when its setting is on.
