# Arcadia-Science/noveltree: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## Unreleased

### Added
- Opt-in `--treepl_seed` sets treePL's random seed when dating the species tree. By default treePL seeds from the clock, so runs that start dating in different seconds can give slightly different chronograms, and the dated gene trees and Zoogle scores that follow them.
- Opt-in DIAMOND search cache: `--diamond_search_cache <folder>` keeps each species-pair search in a folder shared between runs, keyed by both species' proteins, the OrthoFinder and DIAMOND versions and the search options. A run reuses a stored search only when every part matches, so adding a species searches only the new pairs. Hits are the same as a fresh search.
- Opt-in `--species_tree_fast`: ASTRAL-Pro3 reserves CPUs by input size (one per 2 MB of gene trees and maps, at least 4) but runs the same number of threads as today, so the species tree is the same. Preparing and rooting the ASTRAL tree run in one job. On S3, each family's file versions are looked up as soon as it finishes rather than after the last family. Off by default.
- Opt-in `--run_id` keeps runs apart and records each one. With `--run_root`, a run's results and work directory go to `<run_root>/<run_id>/`. A launch is refused if its results folder belongs to another run ID or holds results from a run without one, and `-resume` must pick one of the run's own sessions. `pipeline_info/run_record.json` records the command, session, pipeline commit, Nextflow, Java and plugin versions, parameters, config files and resolved configuration, and each process's container image, with secrets hidden. Without `--run_id` nothing changes.
- Opt-in AWS Batch transfer settings. `--aws_credential_wait` gives every job 5 seconds, instead of 1, to get instance credentials, as reconciliation jobs already have. `--aws_transfer_helpers` gives each task download and upload up to three tries, including `.command.env` and `.exitcode`, which Nextflow uploads once, and fetches each input file with one AWS CLI call instead of two. Results and the published layout are unchanged; the defaults keep today's behaviour.
- `tools/storage-requests` estimates a run's S3 requests by step from its trace, its results listing and sampled task wrappers.
- Opt-in DIAMOND search groups: `--diamond_targets_per_job N` searches one query species against up to N target species per job, running the same DIAMOND command per pair, so hits are identical to one job per pair. Finished pairs use the same checkpoint folder either way. The default keeps one job per pair.
- `--zoogle_scoring_container` selects the Zoogle scoring image, to try a newly built image or roll back.
- Opt-in `--immediate_fallback`: when MAFFT or NT-MAGUS-EMMA fails its last attempt, the family goes to FAMSA at once instead of waiting until every family of its tier has finished. The failure is still recorded under `alignments/fallback_events/` and in `famsa_fallbacks.tsv`. A task killed by the scheduler cannot report and still waits.
- Opt-in Zoogle scoring bundles: `--zoogle_bundle_size N` scores up to N families of at most `--zoogle_bundle_max_proteins` proteins (default 1,000) in one job, grouped by memory tier, with one R process per family. Results are identical to one job per family. A family that fails inside a bundle is scored again in its own job with the usual retries and memory increases. `--zoogle_max_forks` limits how many Zoogle jobs run at once. The defaults keep one job per family and no limit.
- Gene-family dating checks ancestor constraints more efficiently and selects the lowest-objective valid tree from 16 treePL starts. New per-family reports summarize fits and node ages. Use a fresh `--outdir` to regenerate downstream scores.
- Default Zoogle family processing uses five workers in sequence for alignment and trimming, tree inference and preparation, reconciliation and length fitting, dating, and scoring. Plain relaunches reuse completed alignment, trimming and property outputs from the results directory. Enabling `--zoogle` on a plain relaunch computes missing properties from the saved alignments and original proteins. Use `-resume` for Nextflow task-cache reuse and begin upgrades in a fresh output directory.
- Both family tracks default to MAFFT L-INS-i through 200 proteins and NT-MAGUS-EMMA above 200. Adaptive mode uses NT-MAGUS-EMMA for 201–50,000 proteins and FAMSA above 50,000.
- NCBI assembly inputs can supply annotated CDS translations when distributed proteins are unavailable. Shared protein accessions retain separate IDs for annotated loci.
- Opt-in `arcadia_large` profile containing the OrthoFinder, SpeciesRax, bundle, ClipKIT, and large-family FastTree allocations validated on a 218-species plant dataset. Ordinary process resources remain aligned with the v2.0.0 release.
- Canonical per-proteome and per-family protein-to-species mapping artifacts, with collision and leaf-set validation.
- A dedicated reconciliation-ready tree layer that preserves original inferred trees while resolving multifurcations and bounding invalid branch lengths for SpeciesRax/GeneRax.

### Changed
- Zoogle generates protein pairs in blocks inside each worker instead of listing every pair up front, and reads only the ortholog and paralog rows that name a reference protein. Scores are unchanged; peak memory on a 4,000-protein family fell from 5.3 to 3.0 GiB. These changes reach runs once the scoring image is rebuilt from `docker/zoogle/Dockerfile.scoring`.
- NT-MAGUS-EMMA reserves additional memory for long proteins when concurrent MAFFT additions can overlap.
- Default and adaptive MAFFT jobs scale memory with the longest input protein to accommodate unusually long sequences.
- Alignment jobs collect protein-property tables by their per-family filenames, avoiding repeated S3 directory walks before gene-tree inference.
- AWS Batch stages S3 gene trees and species maps in one bounded parallel transfer job for species-tree inference and rooting.
- The Treerecs family manifest and the three phylogenetic profile tables now sort rows by family filename, avoiding repeated S3 metadata lookups during sorting.
- Family alignment and tree recovery reuse S3 directory listings and skip checks for outputs specific to other alignment or trimming methods.
- Treerecs transfers each family’s reconciliation and orthology output directories in bulk on AWS Batch. Downstream analyses receive the individual files.
- AWS Batch reconciliation workers allow five seconds for instance metadata to respond when obtaining credentials for S3 transfers.
- IQ-TREE fast gene-tree searches use fixed CPU tiers based on retained protein count and request memory based on the dimensions of the alignment passed to IQ-TREE.
- Proteome preprocessing requests one CPU and 2 GiB when reference or GFF3-filtered proteins can skip CD-HIT.
- Treerecs emits per-family profile rows during reconciliation output conversion, eliminating a separate job for each family with a history.
- Treerecs writes each family’s ortholog, paralog, and HOG tables during reconciliation output conversion, saving a separate Batch job per family with a history.
- OrthoFinder uploads retained family FASTAs and species maps to S3 by directory. Each alignment task still stages its own FASTA and map. The family files are stored once under `orthofinder/mcl/`. Preparation stores the numbered search inputs together, and clustering stages the completed hits, FASTAs and ID tables.
- Zoogle scoring uses two CPUs by default and loads precompiled C++ functions. Memory requests scale with family size, and a memory-related retry doubles the request up to `--max_memory`.
- Reconciliation preparation records the final alignment width so dating can skip staging the alignment. Dating uses the original FASTA route for older QC files without a width. Zoogle records protein and species counts during property calculation so the headnode can check eligibility without downloading each property table. On reuse, previously stored property summaries without counts are regenerated once.
- DIAMOND bundles each query as its targets finish. New runs retain verified bundles and retire the temporary pair files. Use `--keep_diamond_pairs` for permanent per-pair output. Existing per-pair directories are retained.
- Ortholog and paralog pairs are written directly to gzip-compressed TSVs. Existing plain tables are left in place when a run produces its new compressed outputs. BUSCO, GeneRax and NT-MAGUS-EMMA also use pigz for their gzip archives.
- MCL inflation tests now store their subset separately from the full dataset and reuse the clustering result for each inflation value independently. Use a fresh `--outdir` if an earlier run used `--test_run_mcl` and shared those directories.
- DIAMOND searches stage only the numbered query FASTA and target database. OrthoFinder search bundles are stored once in `blast_bundles/`.
- Species-tree dating with treePL now uses fixed smoothing of 100 by default. Enable `--species_tree_cv` to select smoothing by cross-validation.
- Use a fresh output directory for dating with this revision. Earlier runs could publish undated families as dated and use the wrong treePL smoothing value. Gene dating now records skipped fits and reuses the original age bounds for shared calibrations.
- Infer species trees with ASTRAL-Pro3 and CASTLES-Pro by default. Supply a rooted dated tree with `--dated_species_tree` to bypass inference and species-tree calibration, or select the earlier inference route with `--species_tree_method speciesrax`. Samplesheets require at least two distinct species.
- Treerecs now reconciles gene families by default. Reconciliations are published under `reconciliations/treerecs/`. Use `--reconciliation_method generax` for the existing GeneRax analysis.
- Both gene-tree methods now produce a Treerecs input with one support per branch. The default is aBayes (cutoff 0.85); `--treerecs_support sh-alrt` selects SH-aLRT (cutoff 80%). Both use the original paired IQ-TREE scores.
- Gene-family inference now uses IQ-TREE 3 fast search at all sizes by default, with paired SH-aLRT and aBayes support. All FastTree gene-family topologies also receive fixed-topology IQ-TREE branch lengths and supports. IQ-TREE tasks use the workflow-wide wall-time limit. Use a fresh output directory when switching tree methods or upgrading an existing analysis.
- The small-family MAFFT default in adaptive mode changed from E-INS-i to L-INS-i. Use `--aligner adaptive --mafft_mode einsi` to restore the earlier MAFFT algorithm.
- Samplesheets require one row per normalized species name to keep proteomes and annotation records associated with a single input.
- SpeciesRax family-size constraints are applied to OrthoFinder's native gene-count table before alignment and tree inference; excluded multicopy families continue through ordinary gene-family analysis.
- Large-production resource scaling is isolated in `arcadia_large`; ordinary ClipKIT, FastTree, bundle, and OrthoFinder allocations follow the v2.0.0 resource policy.
- Explicit-outgroup runs use an optional empty reference input rather than a placeholder sentinel file.

### Removed
- Cross-orthogroup chimera flagging and mutation of OrthoFinder membership.
- Custom OrthoFinder checkpoint creation, restore, receipt, and cleanup stages; standard Nextflow caching and stable outputs provide resume behavior.
- The one-off dataset-specific FastTree resume-audit utility.

## v2.0.0 - 2026-03-30

### Added
- Zoogle analysis mode (`-profile zoogle`): end-to-end physicochemical protein distance analysis with time-calibrated gene family trees, phylogenetic correction, Mahalanobis distances, and permutation tests
  - PROTEIN_PROPERTIES, DATE_GENE_FAMILY_TREES, TIME_CALIBRATE_SPECIES_TREE, BUILD_REFERENCE_CHRONOGRAM, ZOOGLE_ANALYSIS modules
  - Centroid-based analysis mode (`--ref_species none`) for analysis without a reference species
- Simplified execution mode (`-profile simplified`): streamlined pipeline for large datasets (adaptive alignment default, no BUSCO, per-species GeneRax EVAL strategy only)
- Arcadia production profile (`-profile arcadia`): combines zoogle + AWS Batch
- Adaptive three-tier alignment routing (`--aligner adaptive`): MAFFT_TIER1 (≤200 seqs) → WITCH_TIER2 (≤3000) → FAMSA_TIER3 (larger), with automatic fallback between tiers
- FAMSA aligner option (`--aligner famsa`)
- IQ-TREE with automatic FastTree fallback (`--iqtree_fasttree_fallback`)
- PARSE_PHYLOHOGS module: per-OG ortholog/paralog inference and HOG membership directly from GeneRax NHX reconciliation (`extract_relationships_from_nhx.py`)
- PHYLO_PROFILES module for summarizing gene duplication, loss, and speciation events per species per gene family
- Optional proteome preprocessing (`--preprocess`): TransDecoder for transcriptomes, isoform filtering, minimum protein length filtering
- Samplesheet support for UniProt proteome IDs (`UP*`) and NCBI genome accessions (`GCA_*/GCF_*`) as data sources, with automatic download
- `--test_run_mcl` flag for optional MCL inflation parameter testing on species with UniProt accessions
- Dynamic resource allocation for GeneRax, WITCH, IQ-TREE, and MAFFT based on gene family size (sequence count and max length)
- RENAME_FASTAS process to standardize FASTA filenames before all downstream processes
- AWS Batch support (`-profile awsbatch`) with `--awsqueue` and `--awsregion` parameters
- Singularity support (`-profile singularity`) with automatic Docker-to-Singularity conversion and image caching
- `--test_run` flag: restrict analysis to gene families containing all species (fast smoke test)
- Eukaryote test dataset (6 Opisthokont species)
- `Makefile` for Docker image builds, `CITATIONS.md`, `docs/singularity.md`
- New dependencies: treePL, PATHd8, phangorn

### Changed
- Main workflow refactored from monolithic `main.nf` (~500 lines) to 7 focused subworkflows (INPUT_CHECK, PREPARE_INPUTS, INFER_ORTHOGROUPS, INFER_GENE_TREES, RECONCILE_TREES, RECONCILIATION_SUMMARIES, ZOOGLE)
- Default aligner: `witch` → `adaptive` (three-tier routing enabled by default)
- Default tree method: `fasttree` → `iqtree`
- Default MSA trimmer: `none` → `clipkit`
- `min_ungapped_length` default: 20 → 50
- `min_num_spp_per_og` default: 4 → 2
- `min_prop_spp_for_spptree` default: 0.25 → 0.50
- `max_copy_num_spp_tree` default: 5 → 10
- `mcl_inflation` default: `'1.5,2.0,2.5,3.0,3.5,4.0,4.5,5.0'` → `'1.5'`
- FastTree arguments updated to evidence-based maximum accuracy settings (`-lg -gamma -bionj -pseudo -spr 4 -mlacc 2 -slownni`; Zhou et al. 2018)
- GeneRax container updated to `generax_56f3ed0:1.1.3`
- GeneRax reconciliation model: `UndatedDTL` → `UndatedDL` (gene transfers removed)
- Rare amino acid handling: selenocysteine (U) and pyrrolysine (O) recoded as X before alignment and reconciliation
- Species name handling standardized: hyphens used throughout (underscores/spaces auto-converted)
- UniProt annotation retrieval rewritten to use ID Mapping API (replaces bioservices)
- MCL inflation selection uses only InterPro scoring (OMA removed — Sorensen-Dice incompatible with 1:1 OMA group IDs)
- Gene family tree dating uses speciation-only calibrations from GeneRax reconciliation with treePL fixed smoothing (smooth=10) and `--age_bracket` (default ±20%) calibration brackets (replaces congruification)
- FILTER_ORTHOGROUPS functionality absorbed into ORTHOFINDER_MCL
- `MAFFT_ADAPTIVE` renamed to `MAFFT_TIER1` for consistency with WITCH_TIER2 and FAMSA_TIER3
- Samplesheet redesigned: required columns reduced from 7 to 3 (`species`, `input_data`, `input_type`); all other columns are optional in any order. Column renames for clarity: `file` → `input_data`, `mode` → `input_type`, `uniprot` → `has_uniprot_ids`, `mcl_test` → `include_in_mcl_test`, `isoform` → `filter_isoforms`, `reference` → `reference_proteome`, `shallow_db` → `busco_shallow`, `broad_db` → `busco_broad`
- All samplesheet boolean columns standardized to `yes`/`no` (previously `uniprot` used `true`/`false`)

### Removed
- ORTHOFINDER_PHYLOHOGS module (replaced by PARSE_PHYLOHOGS using GeneRax NHX directly)
- FILTER_ORTHOGROUPS module (absorbed into ORTHOFINDER_MCL)
- PMSF two-pass tree inference (`iqtree_pmsf.nf`)
- `min_num_grp_per_og`, `max_copy_num_gene_trees`, `tree_model_pmsf` parameters
- `species_tree_prep` module
- OMA annotation collection and scoring from cogeqc analysis
- `bin/protein_annotation.R`, `bin/resolve_polytomies.R` (replaced by Python versions)
- `taxonomy` samplesheet column and taxonomy group counting from orthogroup summaries
- `bioservices` dependency (replaced by `requests` for UniProt ID Mapping API)
- Congruification approach for gene family tree dating (replaced by reconciliation-filtered speciation-only calibrations)
- Gene transfer (HGT) inference from GeneRax reconciliation (UndatedDTL → UndatedDL)
- Unused Docker build contexts (`orthoxml_phylohogs`, `prequal`, `queryup`)

## v1.0.1-alpha - 09/28/2023

Release of NovelTree that is associated with the pub ["NovelTree: Highly parallelized phylogenomic inference"](https://doi.org/10.57844/arcadia-z08x-v798). Includes small bug fix caused by including the `xref_tigrfam` return field when querying UniProt. 

## v1.0.0-alpha - 09/27/2023

Initial release of NovelTree. Do not use - this version is deprecated in favor of v1.0.1-alpha.
