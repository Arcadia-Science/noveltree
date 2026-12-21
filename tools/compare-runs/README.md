# Results check

`compare_runs.py` tells you whether two NovelTree runs gave the same science.
It compares every output file in two results folders, layer by layer, and names
every family that is missing or changed.

```bash
python3 tools/compare-runs/compare_runs.py BASE_RESULTS HEAD_RESULTS --report check.md
```

Python 3.9 or newer, no other packages. Results on S3 need copying down first:

```bash
aws s3 sync s3://arcadia-noveltree/bench/runs/<run>/results ./head
```

## What counts as the same

Each file pair is one of:

| Status | Meaning |
| --- | --- |
| identical | Same bytes. |
| equivalent | Same content once row order, tree rotation, compression or archive timestamps are ignored. |
| close | A small change that `--mode noise` allows (below). |
| different | Any other change. |
| only in base / head | Missing from one run. |

Files that hold run bookkeeping are skipped: `pipeline_info/`, HTML reports,
`versions.yml`, logs, IQ-TREE `.iqtree` reports (run times and host names) and
`.ready` markers. OrthoFinder's dated `Results_<date>` folders are matched across
dates.

The check understands the pipeline's main file types:

- **Proteomes and alignments (FASTA).** Sequence order does not matter. A changed
  alignment of the same sequences gets a total column score (TC): the share of
  alignment columns found in both runs. Trimmed alignments can keep different
  residues once the alignment under them moves; those get a column-match score and
  only pass in noise mode if identical runs showed the same thing.
- **Trees (Newick, NHX).** Same tips required. Reports the normalized
  Robinson–Foulds distance (nRF) between unrooted topologies, whether the root
  split matches, and, for the same topology, the largest branch-length change
  relative to tree length.
- **Tables (TSV, CSV).** Same rows in any order count as equivalent. Otherwise the
  largest relative change in a numeric cell. P-value columns are compared within
  the sampling error of a permutation test (`--permutations`, default 1,000, the
  smallest count Zoogle uses): a change passes if it is under z standard errors
  of the difference between two independent tests, plus 2 / permutations. z is
  set by how many p-values the comparison holds (Bonferroni), so that two runs of
  the same code fail somewhere about 1 time in 1,000; it is never below 4. With 4
  for every value, the tiny Zoogle test failed identical code in 2 of 36 CI runs,
  because the largest of thousands of changes sometimes passes four standard
  errors by chance. The report gives the count and z.
- **`.gz` and `.tar`** by their decompressed contents.

## Modes

- `--mode exact` (default): passes only if every file is identical or equivalent
  and nothing is missing. Use this when a change should not touch results at all.
- `--mode noise`: also allows numeric changes up to `--rel-tol` (default 1e-6) and
  p-value changes within permutation noise.
- `--mode noise --floor FLOOR.json`: also allows each layer to change as much as
  it changed between two runs of the same code. Make the floor with
  `--write-floor` from two such runs. A layer then passes if no tree moved further
  (nRF), no alignment matched less (TC), and the share of changed files is within
  the floor's share plus three standard errors.

Exit status is 0 for pass, 1 for fail. `--json` writes every non-identical file
with its metrics; `--report` writes the Markdown summary that is also printed.

## Tests

```bash
python3 -m pytest tools/compare-runs
```
