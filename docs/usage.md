# Run the workflow on your own custom dataset

NovelTree includes an optional built-in preprocessing step (`--preprocess`) that handles TransDecoder for transcriptomes, isoform filtering, minimum protein length filtering, and redundancy removal. When enabled, per-species flags in the samplesheet control which steps run for each species.

Alternatively, the pipeline assumes that input proteomes have been sufficiently filtered externally. For a description of such a filtering procedure, see the following [GitHub repository](https://github.com/Arcadia-Science/2023-tsar-noveltree/tree/main/scripts/data-preprocessing).

## Verify your setup

```bash
nextflow run . -profile docker,test --outdir test_results
```

## Preparation

**1.** Prepare a samplesheet following the required format:

```
species,input_data,input_type
Homo-sapiens,UP000005640,proteins
```

The first 3 columns are required. All remaining columns are optional — include any subset in any order.

### Column Reference

| Column | Required | Default | Allowed Values | Description |
|--------|----------|---------|----------------|-------------|
| `species` | yes | — | `Genus-species` | Species name. Spaces and underscores are auto-converted to hyphens |
| `input_data` | yes | — | See [Data Sources](#data-sources) | Protein FASTA, nucleotide FASTA, URL, NCBI accession, or UniProt proteome ID |
| `input_type` | yes | — | `proteins` / `transcriptome` | `proteins` for protein FASTAs or NCBI assembly accessions. Use `transcriptome` for nucleotide transcripts. |
| `has_uniprot_ids` | no | `no` | `yes` / `no` | Whether FASTA headers contain UniProt accessions (needed for MCL testing and reference proteome validation) |
| `include_in_mcl_test` | no | `no` | `yes` / `no` | Include in MCL inflation parameter testing. Requires `has_uniprot_ids=yes` |
| `transdecoder` | no | `no` | `yes` / `no` | Run TransDecoder ORF prediction. Only valid with `input_type=transcriptome`. Auto-disabled if `input_type=proteins` |
| `filter_isoforms` | no | `no` | `yes` / `no` | Filter to longest isoform per gene. Auto-set to `yes` for NCBI accessions |
| `annotation_gff3` | no | blank | Local path or HTTPS/FTP/S3 location | Matched protein annotation (.gff/.gff3, optionally gzipped). Requires proteins, `--preprocess`, and `filter_isoforms=yes` |
| `reference_proteome` | no | `no` | `yes` / `no` | Curated reference proteome — skips redundancy removal. Requires `has_uniprot_ids=yes` |
| `busco_shallow` | no | `NA` | BUSCO lineage or `NA` | e.g. `primates_odb10`. Only used with `--busco true` |
| `busco_broad` | no | `NA` | BUSCO lineage or `NA` | e.g. `eukaryota_odb10`. Only used with `--busco true` |

### Data Sources

How to fill the `input_data` column:

**a) UniProt proteome ID** — e.g. `UP000005640`

Preferred for model organisms with curated reference proteomes. The pipeline queries the UniProt Proteomes API, resolves the taxonomy, and downloads the one-protein-per-gene FASTA from UniProt's FTP server.

- **When to use:** The organism has a reference proteome on [UniProt Proteomes](https://www.uniprot.org/proteomes/)
- **Format:** `UP` followed by 9+ digits
- **Recommended flags:** `input_type=proteins`, `has_uniprot_ids=yes`, `reference_proteome=yes`
- **Finding IDs:** Search UniProt Proteomes for your organism. Look for entries marked "Reference proteome"

#### NCBI assembly input

Add a row like this to your samplesheet. Use a versioned RefSeq (`GCF_`) or GenBank (`GCA_`) assembly accession. An unversioned accession resolves to the current assembly version when downloaded. Each normalized species name must be unique in the samplesheet.

```csv
species,input_data,input_type
Schizosaccharomyces-pombe,GCF_000002945.2,proteins
```

NovelTree uses NCBI’s `protein.faa` if it is present and nonempty. Otherwise it downloads the nucleotide genome and GFF3 for that accession and translates the annotated coding sequences (CDS). Leave `transdecoder` and `annotation_gff3` unset for this route. Translation works with or without `--preprocess`. Enable `--preprocess` to keep the longest protein isoform per annotated gene and apply protein cleanup.

For a local genome FASTA plus GFF3, first translate the CDS yourself and supply the resulting **protein FASTA**. You can provide its matching `annotation_gff3` for isoform filtering. The automatic genome download and translation route accepts an NCBI accession.

A protein accession can occur at several annotated loci. Both NCBI input routes give each such CDS its own ID and retain the original accession. This preserves gene-family copy counts even when several loci encode the same amino acid sequence. Those copies provide no sequence evidence for their relative branching order. With preprocessing off, alternative isoforms are also retained, so record counts can exceed gene counts. Without a matching annotation, a distributed FASTA alone cannot establish genomic copy number.

Both tasks use published container images. NovelTree keeps the downloaded GFF3 in the task work directory and records its checksum in the download report.

If you change inputs or preprocessing settings, use a fresh `--outdir`.

If the input task fails, check the accession and the reason in the task error. Missing or empty files and translation failures are reported separately. An assembly needs either distributed proteins or a genome with translatable CDS annotations. GFF3-based isoform filtering also needs a matching annotation when proteins are already available.

**c) Direct URL to protein FASTA** — full URL to `.fasta.gz`, `.fa.gz`, etc.

For explicit control over which file to download. Works with any HTTP/HTTPS/FTP/S3 URL pointing to a protein FASTA.

- **When to use:** You have a specific URL to a protein FASTA file
- **Recommended flags:** `input_type=proteins`, `filter_isoforms=yes` if the source includes multiple isoforms

**d) Direct URL to nucleotide transcriptome** — full URL to `.fsa_nt.gz` or `.fna.gz`

For organisms with only transcriptome data (e.g., Transcriptome Shotgun Assembly). The pipeline downloads the file and runs TransDecoder to predict ORFs.

- **When to use:** The organism has a transcriptome assembly but no annotated genome
- **Format:** URL ending in `.fsa_nt.gz` or `.fna.gz`
- **Recommended flags:** `input_type=transcriptome`, `transdecoder=yes`, `filter_isoforms=yes`
- **Warning:** TransDecoder is designed for transcripts, NOT genome assemblies. Introns in genomic sequences will break ORF prediction

**e) Local file path** — absolute or relative path to a FASTA file

For files already on disk, supply protein sequences or nucleotide transcripts.

- **Accepted extensions:** `.fasta`, `.fa`, `.fasta.gz`, `.fa.gz` (protein); additionally `.fna`, `.fna.gz` (nucleotide, with `transdecoder=yes`)

### Choosing a Data Source

```
Does the organism have a UniProt reference proteome?
  YES → Use UniProt ID, input_type=proteins, reference_proteome=yes
  NO  ↓
Does NCBI supply proteins or a genome with annotated CDS for this assembly?
  YES → Use NCBI accession, input_type=proteins
  NO  ↓
Does it have a Transcriptome Shotgun Assembly (TSA)?
  YES → Use URL to .fsa_nt.gz, input_type=transcriptome, transdecoder=yes
  NO  ↓
Do you have a local protein FASTA or transcript FASTA?
  → Use local path, set input_type accordingly
```

### Example Samplesheet

```csv
species,input_data,input_type,has_uniprot_ids,include_in_mcl_test,filter_isoforms,reference_proteome,transdecoder
Homo-sapiens,UP000005640,proteins,yes,yes,no,yes,no
Danio-rerio,GCF_000002035.6,proteins,no,no,yes,no,no
Nannochloropsis-sp,GCF_000240725.1,proteins,no,no,yes,no,no
Schizosaccharomyces-pombe,https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/002/945/GCF_000002945.1_ASM294v2/GCF_000002945.1_ASM294v2_rna_from_genomic.fna.gz,transcriptome,no,no,yes,no,yes
Saccharomyces-cerevisiae,UP000002311,proteins,yes,no,yes,yes,no
Neurospora-crassa,euk_test_data/proteomes/Neurospora-crassa.fasta,proteins,yes,no,no,no,no
```

| Species | Source Type | Notes |
|---------|-------------|-------|
| Homo sapiens | UniProt ID | Reference proteome, MCL testing enabled |
| Danio rerio | NCBI accession | Annotated genome, isoform filtering |
| Nannochloropsis sp. | NCBI accession | Annotated genome, isoform filtering |
| S. pombe | URL (nucleotide) | Transcriptome, TransDecoder + isoform filtering |
| S. cerevisiae | UniProt ID | Reference proteome |
| N. crassa | Local file | Pre-existing protein FASTA |

### Preprocessing Behavior (when `--preprocess true`)

For local or URL-based NCBI proteins, supply the matching annotation explicitly:

```csv
species,input_data,input_type,filter_isoforms,annotation_gff3
Lytechinus-pictus,/data/pictus.faa.gz,proteins,yes,/data/pictus.gff3.gz
Lytechinus-variegatus,GCF_018143015.1,proteins,yes,
```

GFF3 filtering matches exact FASTA accessions (including versions) to CDS
`protein_id`, follows transcript/gene parents, and groups by `GeneID` or an
unambiguous parent gene feature. It does not group by display names or strip
accession versions. Every input protein must map unambiguously: unmapped IDs,
duplicate FASTA IDs, conflicting gene assignments and broken ancestry stop
preprocessing with diagnostics. Use proteins and annotation from the same
annotation release. Arbitrary TransDecoder products are not supported by
this mapping route.

The longest protein per gene is retained; one terminal stop is excluded from
the length comparison, and equal lengths are resolved by lexical protein ID.
Distinct genes remain distinct even if their protein sequences are identical:
GFF3-verified representatives skip CD-HIT, but still undergo the existing
residue cleanup and minimum-length filtering. Other inputs retain their
existing header-based filtering/CD-HIT behavior. Header filtering warns when
it cannot identify gene groups; it is not a substitute for matched annotation.

Successful filtering writes `preprocessing/isofiltered/<species>_isoform_selection.tsv`
and `<species>_isoform_qc.json`: input IDs, gene assignments, representatives,
selection reasons, counts and source checksums. On failure, inspect these
diagnostics in the failing task's work directory; failed-task outputs are not
published by Nextflow. Original selected IDs connect the ledger to
`preprocessing/final_proteomes/<species>.protein_map.tsv` after canonicalization.
Translation follows strand, CDS phase, and the annotated genetic code. Annotated pseudogenes and exceptional translations are excluded and listed in the metadata. Successful translations use the protein accession when available and the CDS feature ID otherwise.

The download report identifies the protein source and any excluded CDS. [Output filenames](outputs.md#ncbi-input-reports)

Supplied annotations are staged as actual task files, including S3 objects.
Quote CSV fields containing commas; normalized species names must be unique.

| `reference_proteome` | `transdecoder` | `filter_isoforms` | What Happens |
|---------------------|---------------|-------------------|--------------|
| `yes` | `no` | any | Quality cleanup only (no CD-HIT) |
| `no` | `yes` | `yes` | TransDecoder → isoform filter → CD-HIT 97% |
| `no` | `no` | `yes` | GFF3-based filtering keeps distinct genes with identical proteins. Header-based filtering is followed by CD-HIT at 100% identity. |
| `no` | `no` | `no` | Quality cleanup → CD-HIT 100% (exact dedup) |

On the first attempt, preprocessing requests 1 CPU and 2 GiB when it skips
CD-HIT and 16 CPUs and 12 GiB when it runs CD-HIT. Your resource caps apply to both.

Optional preprocessing removes stop codons, replaces ambiguous J/B/Z residues
with X, and filters sequences shorter than `--min_protein_length` (default: 50
aa). The subsequent mandatory canonicalization step converts selenocysteine (U)
and pyrrolysine (O) to X for both preprocessed and unprocessed inputs.

### FASTA Headers

All inputs pass through `RENAME_FASTAS`, including local files when
`--preprocess false`. The process creates collision-checked
`Genus-species_protein-id` identifiers once, replaces underscores inside the
protein portion with hyphens, normalizes U/O residues to X, and writes an
original-to-canonical mapping. Downstream family mappings are joined from that
table; they are not reconstructed by splitting protein names. When
`has_uniprot_ids=yes`, the original protein identifier should still be a
UniProt accession so annotation lookup remains possible.

**2.** Create a parameter file (see [Parameters](#parameters) for all options):

```json
{
  "input": "/full/path/to/samplesheet.csv",
  "outdir": "results",
  "mcl_inflation": "1.5",
  "aligner": "adaptive",
  "msa_trimmer": "clipkit",
  "tree_method": "iqtree",
  "ref_species": "Genus-species"
}
```

**3.** Start running your own analysis!

```bash
nextflow run . -profile docker -params-file <PARAMS.JSON>
```

Alternatively, you can use the test dataset provided by Arcadia Science [here](https://github.com/Arcadia-Science/test-datasets/noveltree).

---

## Parameters

### Core

| Parameter | Default | Description |
|-----------|---------|-------------|
| `input` | — | Complete filepath to input samplesheet (local path, S3 URI, or URL) |
| `outdir` | `results` | Output directory path |
| `run_id` | — | Name of this run. Refuses a results folder that belongs to another run and writes `pipeline_info/run_record.json`. See [Separate runs and run records](#separate-runs-and-run-records) |
| `run_root` | — | With `--run_id`, results go to `<run_root>/<run_id>/results` and the work directory to `<run_root>/<run_id>/work`. Leave out `--outdir` and `-work-dir` |
| `ref_species` | `Homo-sapiens` | Reference species for distance comparisons. Set to `'none'` for centroid-only analysis. Must match a samplesheet species name (format: `Genus-species`). Underscores and spaces are auto-converted to hyphens |
| `ncbi_email` | — | Email for NCBI Entrez queries. Required for zoogle mode when `reference_time_tree` is not provided |
| `reference_time_tree` | — | Path to a reference time-calibrated tree (Newick). If not provided in zoogle mode, a chronogram is auto-built from TimeTree.org |
| `zoogle_bundle_size` | `1` | Families scored per Zoogle job. `1` runs one job per family. Larger values score small families together, one R process per family, to save container start-up and idle time. Results are the same; a family that fails inside a bundle is scored again in its own job with the usual retries |
| `zoogle_bundle_max_proteins` | `1000` | Families with more proteins than this are always scored in their own Zoogle job |
| `zoogle_max_forks` | `0` | Most Zoogle scoring jobs running at once; `0` means no limit |
| `zoogle_scoring_container` | — | Zoogle scoring image. Defaults to the Zoogle 1.3.1 image pinned in `modules/local/zoogle_analysis.nf`. Use it to try a scoring image built from `docker/zoogle/Dockerfile.scoring`, or to roll back |
| `test_run` | `false` | Restrict analysis to gene families containing all species for fast smoke testing |
| `diamond_targets_per_job` | `1` | Target species searched per DIAMOND job for each query species. `1` runs one job per species pair. Larger values submit fewer, longer jobs, one DIAMOND command per pair with the same threads and options, so the hits are the same. Each job's time limit scales with its number of targets. Not available with `--keep_diamond_pairs` |
| `diamond_search_cache` | — | Folder (local or `s3://`) where DIAMOND searches are kept for later runs. A run reuses a stored search only when both species' proteins, the OrthoFinder and DIAMOND versions and the search options all match, so adding one species to a set searches only the new pairs. Species numbering may change between runs. Not available with `--keep_diamond_pairs` |
| `test_run_mcl` | `false` | Enable MCL inflation parameter testing on species with UniProt accessions. When false, uses `--mcl_inflation` directly |
| `preprocess` | `false` | Enable built-in proteome preprocessing (TransDecoder, isoform filtering, min length, redundancy removal) |
| `simplified` | `true` | Enable simplified mode (skip BUSCO and supplementary per-family GeneRax) |
| `busco` | `false` | Enable BUSCO quality assessment (full mode only) |
| `reconciliation_method` | `treerecs` | Reconcile each family using Treerecs or GeneRax (`generax`). Use a fresh output directory when changing the backend or support criterion. |
| `generax_per_family` | `false` | Enable per-family GeneRax analysis (full mode only) |

### Orthology & Filtering

| Parameter | Default | Description |
|-----------|---------|-------------|
| `mcl_inflation` | `"1.5"` | Quoted, comma-separated MCL inflation parameters for orthogroup clustering. A single value skips testing. Recommended single value: `2.5` ([rationale](https://doi.org/10.57844/arcadia-z08x-v798)) |
| `min_num_spp_per_og` | `4` | Minimum number of species a gene family must contain for phylogenetic inference |
| `min_prop_spp_for_spptree` | `0.50` | Minimum proportion of species for inclusion in species tree inference |
| `max_copy_num_spp_tree` | `10` | Maximum per-species gene copy number for species tree inference |
| `species_tree_method` | `astral-pro3` | Infer the topology and substitution lengths from selected gene trees. Use `speciesrax` for MiniNJ and SpeciesRax. |
| `dated_species_tree` | — | Use a rooted dated Newick or Nexus tree directly for reconciliation and gene-tree dating. |
| `species_tree_s3_python` | Set by AWS Batch profile | Worker Python executable with botocore for S3 tree and mapping transfers. Set this to the mounted Python path when customizing the Batch CLI installation. |
| `speciesrax_bundle_size` | `128` | Numeric orthogroup IDs per uncompressed SpeciesRax tree/mapping staging shard |
| `species_tree_fast` | `false` | Shorten the species-tree step without changing the tree. ASTRAL-Pro3 reserves one CPU per 2 MB of gene trees and maps (at least 4, at most the 36 it reserves today) but runs the same number of threads as today. Preparing and rooting the ASTRAL tree run in one job instead of two. On S3, each family's tree and mapping versions are looked up as soon as the family finishes instead of after the last family. The SpeciesRax and `--dated_species_tree` routes are unchanged apart from that lookup |
| `speciesrax_min_species_occupancy` | `0.50` | Upstream minimum fraction of represented species for species-tree inference |
| `speciesrax_max_mean_copies` | `4.0` | Upstream maximum mean copies among represented species for species-tree inference |
| `speciesrax_max_copies_per_species` | `8` | Upstream maximum copies in any one species for species-tree inference |
| `speciesrax_max_total_leaves_factor` | `4.0` | Upstream maximum family leaves as a multiple of the species count for species-tree inference |
| `min_protein_length` | `50` | Minimum amino acid sequence length during preprocessing (only when `--preprocess` enabled) |

On AWS Batch, one worker fetches the selected S3 trees and protein-to-species maps through eight connections and writes a portable archive. The driver checks each object's ETag with up to eight simultaneous requests. A resumed run can reuse the archive when all selected paths and ETags match. Local inputs and shards containing a mix of storage providers use normal Nextflow staging. Both paths preserve the per-family files used by ASTRAL-Pro3 and SpeciesRax.

With `--species_tree_fast`, the driver checks each family's ETags as soon as the family finishes, in groups of up to 64, so only the last few remain after the last family. The archive and its manifest are the same as without the setting, so a resumed run can still reuse it. This route needs every species-tree input in S3 when the work directory is in S3; a family stored elsewhere stops the run with an error. ASTRAL-Pro3 keeps the thread count it would otherwise use (36 per attempt, at most `--max_cpus`), because its result can depend on the thread count but not on the CPUs it gets. Turning the setting on or off for a resumed run reruns ASTRAL-Pro3, rooting and the steps after them, with the same results; bundling is reused.

### Alignment

| Parameter | Default | Description |
|-----------|---------|-------------|
| `aligner` | `"auto"` | MAFFT through 200 proteins, then NT-MAGUS-EMMA. Other options: `nt-magus-emma`, `adaptive` (MAFFT → NT-MAGUS-EMMA → FAMSA by family size), `witch`, `mafft`, `famsa` |
| `align_tier1_max` | `200` | Max sequences for tier-1 MAFFT alignment; families above this enter the next adaptive tier |
| `align_tier2_max` | `50000` | Max sequences for tier-2 NT-MAGUS-EMMA alignment; families above this use FAMSA in adaptive mode |
| `immediate_fallback` | `false` | Send a family to FAMSA as soon as MAFFT or NT-MAGUS-EMMA fails its last attempt. By default a failed family waits until every family of its tier has finished. Alignments are the same either way; a task killed by the scheduler still waits |
| `mafft_mode` | `"linsi"` | MAFFT algorithm for tier-1. Options: `einsi` (E-INS-i, conserved motifs) or `linsi` (L-INS-i, local pairwise alignment) |
| `msa_trimmer` | `"clipkit"` | Trimming method. Options: `clipkit`, `cialign`, `none` |
| `min_ungapped_length` | `50` | Minimum ungapped length of cleaned/trimmed alignments |

### Tree Inference

| Parameter | Default | Description |
|-----------|---------|-------------|
| `tree_method` | `"iqtree"` | Tree inference method. Options: `iqtree`, `fasttree`. IQ-TREE failures fall back to FastTree on the same cleaned alignment by default |
| `treerecs_support` | `"abayes"` | Support field for the Treerecs input tree. Use aBayes at 0.85 (Treerecs `-t 85`) or `sh-alrt` at 80% (`-t 80`) for either starting-tree method. |
| `tree_search` | `"fast"` | IQ-TREE 3 search. `fast` uses `--fast` at every size; `full` uses the standard search. `adaptive` uses standard search through 200 input proteins, then fast search through the configured ceiling. |
| `tree_iqtree_max` | `50000` | Adaptive search only: larger families go directly to FastTree. |
| `tree_model` | `"LG+F+G4"` | Amino acid substitution model for phylogenetic inference |
| `outgroups` | — | Comma-separated species IDs defining an outgroup split on the inferred species tree |
| `iqtree_fasttree_fallback` | `true` | Automatically fall back to FastTree for IQ-TREE failures |

IQ-TREE fast searches use a fixed thread count based on the proteins retained in the alignment supplied to IQ-TREE.

| Retained proteins | Threads |
|---:|---:|
| Up to 500 | 1 |
| 501–1,000 | 2 |
| 1,001–2,000 | 4 |
| 2,001–10,000 | 8 |
| Above 10,000 | 12 |

For a fast search with `N` retained proteins and `W` aligned columns, the initial memory request in GiB is `max(2, ceil(1 + (896 × N × W + 32 × N²) / 2³⁰))`. The column count includes gaps. Full searches and IQ-TREE support calculations on fixed FastTree topologies use automatic thread selection with up to 12 CPUs. The workflow-wide `--max_cpus` and `--max_memory` caps apply.

### Time Calibration (Zoogle Mode)

| Parameter | Default | Description |
|-----------|---------|-------------|
| `time_calibration_method` | `"treePL"` | Species tree calibration method. Options: `treePL`, `PATHd8`. Gene families use treePL with two or more calibrations and a strict clock with one |
| `species_tree_cv` | `false` | Select smoothing by cross-validation when dating an inferred species tree with treePL. The default fits the tree once with smoothing 100. |
| `treepl_seed` | — | Random seed for treePL when dating the species tree. By default treePL seeds from the clock, so runs that start dating in different seconds can give slightly different chronograms. Set a seed to make the species chronogram repeatable. Gene-family dating already uses fixed seeds. |
| `age_bracket` | `0.20` | Fractional window around each calibration age. Gene families inherit the reference bounds for directly calibrated species nodes. |

### AWS Batch

These change only how tasks reach S3, not what they compute or publish. They apply with the `awsbatch`, `arcadia` and `arcadia_large` profiles.

| Parameter | Default | Description |
|-----------|---------|-------------|
| `aws_credential_wait` | `false` | Every job waits up to 5 seconds, instead of the AWS CLI's 1 second, for the instance metadata service to hand out credentials (`AWS_METADATA_SERVICE_TIMEOUT=5`, set on the container as reconciliation jobs already do). Busy hosts can be slow to answer, and the AWS CLI then fails with "Unable to locate credentials" |
| `aws_transfer_helpers` | `false` | Wraps Nextflow's S3 helpers in each job. Every download and upload gets up to three tries, 10 and 20 seconds apart, including `.command.env` and `.exitcode`, which Nextflow uploads only once; a missing `.command.env` stops the whole run. A file input takes one AWS CLI call instead of two; a folder input falls back to Nextflow's own download |

---

## Workflow Modes

See the [README Workflow Modes section](../README.md#workflow-modes) for full descriptions and command examples for Full, Simplified, and Zoogle modes.

### Additional examples

**Centroid-only mode** (no reference species):

```bash
nextflow run . -profile docker,zoogle \
  -params-file params.json \
  --ncbi_email user@example.com \
  --ref_species none
```

When `--ref_species none` is set, only centroid-based analyses are produced. Every gene family meeting the minimum size requirements (≥4 proteins, ≥2 species with ≥2 proteins each) will be analyzed.

**Combining profiles** with container engines:

```bash
# Simplified mode with Singularity
nextflow run . -profile singularity,simplified -params-file params.json

# Zoogle mode on AWS Batch (auto-build chronogram)
nextflow run . -profile awsbatch,zoogle \
  --awsqueue my-queue \
  --awsregion us-east-1 \
  -work-dir s3://bucket/work \
  --outdir s3://bucket/results \
  --ncbi_email user@example.com \
  --ref_species Genus-species
```

> **Supported container engines:** NovelTree is designed and tested to run with **Docker** or **Singularity/Apptainer**. While `conda`/`mamba` profiles exist (from the nf-core template), NovelTree does not ship curated Conda environments for its custom modules, so these profiles are not supported.

---

## Running on AWS Batch / Singularity

See the README for [AWS Batch](../README.md#running-on-aws-batch) and [Singularity](../README.md#running-with-singularity) setup instructions.

For large AWS Batch runs on Nextflow 25.10.4, an optional submission profile caps adaptive submissions at 25 per second and permits one rate reduction per 15 seconds of repeated Batch errors. Install the pinned plugin on the Linux head node, then add the config to the usual launch command:

```bash
export NXF_VER=25.10.4
nextflow -version
python3 tools/aws-batch-pacing/install.py
nextflow run . -profile arcadia -c conf/awsbatch-pacing.config [usual run options]
```

Use a single Amazon plugin pin in the launch configuration. When using a separate plugin directory, export the same `NXF_PLUGINS_DIR` for installation and launch.

Use `-profile arcadia` for ordinary Arcadia production runs. Use
`-profile arcadia_large` only when the dataset requires the validated
On-Demand allocations for monolithic OrthoFinder MCL and SpeciesRax tasks. It
also enables the large-run scheduling footprint for bundle, ClipKIT, and very
large FastTree jobs. The large profile changes resources only—not biological
parameters, family eligibility, or method selection.

### Nextflow Tower (Publication Example)

When applying NovelTree to the dataset used in [the associated pub](https://doi.org/10.57844/arcadia-z08x-v798), we launched the workflow via Nextflow Tower to run on AWS Batch with:

1. `max_cpus = 5000`: Maximum CPUs (as spot instances) across all concurrent processes.
2. `max_memory = 30000.GB`: Maximum memory across all concurrent processes.
3. `max_time = 2400.h`: Maximum time across all concurrent processes.
4. 32 CPUs allocated to the head node for efficient job monitoring and submission.

---

## Family tasks and resumption

Start a fresh `--outdir` when upgrading to the consolidated family tasks or changing inputs or alignment settings. For an unchanged run, use `-resume` when the original launch and work directories are available. **If the work directory was deleted, omit `-resume` and point `--outdir` at the existing results.** A plain launch reuses published alignments, species maps, trimming results and gene trees, including previous FAMSA fallbacks and trimming QC exclusions. A family with incomplete alignment outputs can rerun if it has no stored tree. If it already has a tree, NovelTree names the family and stops so you can restore its files or use a fresh directory.

To add Zoogle to an existing run, relaunch with `--zoogle`, the same `--outdir` and no `-resume`. NovelTree reuses complete property tables and computes missing properties from the original protein FASTA for sequences retained in the saved alignment. Families excluded by trimming QC stay excluded.

Alignment, trimming and protein properties share one worker under `auto`, `adaptive` and `nt-magus-emma`. Explicit single-aligner routes retain the standalone trimmer and properties tasks. Property calculations use the original residues of proteins retained by alignment QC. If a trimming or properties subprocess is killed, the primary alignment worker retries once. Persistent postprocessing errors stop the workflow. Custom worker images supplied through `--family_alignment_container` (MAFFT/FAMSA) or `--nt_magus_emma_container` must include the requested trimmer and, for Zoogle, the protein-property dependencies.

IQ-TREE prepares reconciliation inputs after a successful search or fixed-topology support calculation. FastTree's native topology remains a checkpoint. Each Treerecs task writes the family’s events, pair tables and profile rows before fitting substitution lengths. An ordinary fit failure publishes those biological results and a fit status. A killed worker retries the whole family. Dating consumes successfully fitted trees, and Zoogle scoring consumes dated trees with eligible properties.

## Separate runs and run records

`storeDir` reuses any file already in the results folder, even one left by a different run, so two runs that share a results folder can mix results without warning. `--run_id` keeps runs apart and records how each one ran. It is off by default; without it nothing changes.

```bash
nextflow run . -profile arcadia \
  --input samplesheet.csv \
  --run_root s3://bucket/projects/plants \
  --run_id plants-2026-12-21
```

With `--run_id` and `--run_root`:

- Results go to `<run_root>/<run_id>/results` and the work directory to `<run_root>/<run_id>/work`. Leave out `--outdir` and `-work-dir`. A launch that sets either one somewhere else is refused.
- The results folder belongs to the run: `pipeline_info/run_id.txt` names it. A launch with another run ID that points at this folder is refused, and so is a run ID pointed at a folder that already holds results from a run without one.
- A plain relaunch or a `-resume` with the same run ID continues the run as before. `-resume` must pick one of this run's own sessions.
- On AWS, the `RunId` cost label (`--cost_run_id`) defaults to the run ID.

With `--outdir` instead of `--run_root`, the ownership check and the record still apply; give the run its own `-work-dir`.

Nextflow keeps its resume cache in the launch folder (`.nextflow/`). A bare `-resume` picks the latest session started from that folder, which may belong to another run; NovelTree then refuses the launch. Resume with the session ID from the record: `-resume <launch.session_id>`.

The record, `pipeline_info/run_record.json`, is written when the run starts, before any task, and completed when it ends:

- `run_id`, `run_root`, `results`, `work_dir` and `status` (`running`, `succeeded` or `failed`).
- `launch`: session ID, run name, command line, profile, launch and project folders, start and end times, exit status, error message and task counts.
- `pipeline`: repository, revision, commit, and whether tracked files differed from the commit (`dirty`), with the changed and untracked file names. The changes themselves are not copied, so commit them before a run you want to repeat exactly.
- `nextflow` (version and build), `java`, `os`, and the started `plugins` with their versions.
- `params`: every parameter as the run resolved it.
- `config_files`: the path and SHA-256 of each config file Nextflow read. `config`: Nextflow's resolved configuration as config text; settings evaluated per task appear as their source.
- `containers`: the image each process uses, with the Docker registry prefix applied. `pinned` is `true` for an image named by digest (`@sha256:`), which cannot change, and `false` for a tag, which can later point at a different image. An image that depends on each task's own inputs is marked as chosen per task; none does in the default or Zoogle workflow.
- `launches`: one entry per launch of this run, with its session, times, status and commit. A relaunch from a different commit or with uncommitted changes logs a warning, because the results folder may then mix outputs of different code.

Secrets are replaced by `[REDACTED]`: values of settings whose names suggest a credential (passwords, tokens, secret, access and API keys, webhook URLs such as `--hook_url`), and AWS access key IDs, GitHub tokens and `user:password@` in URLs wherever they appear.

To repeat a run, check out `pipeline.commit`, set `NXF_VER` to `nextflow.version`, and launch `launch.command_line` with config files whose SHA-256 match, under a new run ID.

Limits:

- On S3, claiming a results folder is not atomic. A launch writes its run ID, waits 5 seconds and reads it back; only the launch whose ID remains goes on.
- Nextflow creates its report files before NovelTree can check the folder, so a refused launch leaves its own report files, named with its run ID, in `pipeline_info/`.
- Launches without `--run_id` are not checked.

## Pipeline steps

1. `INPUT_CHECK`: Proteomes are staged locally (including downloaded from S3 or other cloud storage if necessary)
2. When a list of mcl inflation values is provided, the pipeline performs these additional steps to select the best-performing MCL inflation parameter on a reduced set of proteomes for which UniProt protein accessions are available:
   1. `PROTEIN_ANNOTATION`: Proteomes for which sequence names include [`UniProt`](https://www.uniprot.org/) protein accessions are annotated with InterPro domains via the [UniProt ID Mapping API](https://www.uniprot.org/help/id_mapping)
   2. `ORTHOFINDER_PREP`: Proteomes are staged/reformated for analysis with [`OrthoFinder`](https://github.com/davidemms/OrthoFinder)
   3. `DIAMOND_BLASTP`: Determine all-v-all (within and among species) protein sequence similarity using [`Diamond`](https://github.com/bbuchfink/diamond) BlastP ultra-sensitive
   4. `ORTHOFINDER_MCL`: Cluster [`UniProt`](https://www.uniprot.org/) sequences into orthogroups/gene-families using [`OrthoFinder`](https://github.com/davidemms/OrthoFinder)'s implementation of [`MCL`](http://micans.org/mcl/) clustering using a specified set of inflation scores
   5. `COGEQC`: Summarization and quantification of gene family inference performance using a set of summary statistics, including the functional annotation score using [`COGEQC`](https://almeidasilvaf.github.io/cogeqc/index.html) applied to [`InterPro`](https://ebi.ac.uk/interpro/) domain annotations.
   6. `SELECT_INFLATION`: Based on the above summaries, select the (mean) inflation parameter that performs best (e.g. orthogroups are most homogenous in protein domain annotations, penalizing against dispersal of annotations across orthogroups), accounting for diminishing returns with increasing or decreasing parameter values.
3. `BUSCO` _(full mode only)_: Each proteome is summarized using [`BUSCO`](https://busco.ezlab.org/) completeness at both user-specified shallow (e.g. Eukaryota) and taxon-specific scales
4. `ORTHOFINDER_PREP`: All proteomes are staged/reformated for analysis with [`OrthoFinder`](https://github.com/davidemms/OrthoFinder)
5. `DIAMOND_BLASTP`: Determine all-v-all (within and among species) protein sequence similarity using [`Diamond`](https://github.com/bbuchfink/diamond) BlastP ultra-sensitive.
6. `ORTHOFINDER_MCL`: Cluster [`UniProt`](https://www.uniprot.org/) sequences into orthogroups/gene-families using [`OrthoFinder`](https://github.com/davidemms/OrthoFinder)'s implementation of [`MCL`](http://micans.org/mcl/) clustering using a specified set of inflation scores
7. `ORTHOFINDER_MCL` also summarizes the distribution of orthogroups across species and per-species copy number, filtering into a conservative subset for species tree inference and one for gene-family tree inference.



8. Align each family using MAFFT L-INS-i through 200 proteins and NT-MAGUS-EMMA above 200 by default. Both family tracks support the same adaptive and single-aligner options.
9. `TRIM_SEQS` _(optional)_: Trim uninformative/memory-consuming/gappy segments of alignments with either [`CIAlign`](https://github.com/KatyBrown/CIAlign) or [`ClipKit`](https://jlsteenwyk.com/ClipKIT/)
10. `INFER_TREES`: Infer gene family trees using either [`IQ-TREE`](http://www.iqtree.org/) (default) or [`FastTree2`](http://www.microbesonline.org/fasttree/)
11. `BUILD_REFERENCE_CHRONOGRAM`: When no explicit outgroup is provided, load a user-supplied rooted chronogram or build one from TimeTree.org. Zoogle mode reuses this exact tree for calibration.
12. **Species tree.** ASTRAL-Pro3 infers a topology from the selected multi-copy gene trees. CASTLES-Pro estimates branch lengths in substitutions per site. NovelTree roots the tree using the explicit outgroup first, otherwise the supplied or automatically built reference chronogram, otherwise SpeciesRax. The dated-tree input bypasses inference and rooting.
13. `GENERAX_PER_FAMILY` _(full mode only)_: Reconcile gene family trees with the species tree, inferring rates of gene duplication and loss using [`GeneRax`](https://github.com/BenoitMorel/GeneRax) under the per-family model (rates are constant across all species/branches)
14. **Family reconciliation.** Treerecs uses the rooted species tree and the selected branch support (aBayes 85 or SH-aLRT 80 on a 0–100 scale) to root and correct each family tree. It returns one history with duplication cost 2 and loss cost 1. RAxML-NG fits branch lengths on that topology using the cleaned alignment. The two edges incident to the reconciled root each receive half the fitted unrooted edge length. With `--reconciliation_method generax`, `GENERAX_PER_SPECIES` runs instead. Reconcile gene family trees with the species tree, inferring rates of gene duplication and loss using [`GeneRax`](https://github.com/BenoitMorel/GeneRax) under the per-species model (each species/branch has own rates). Uses SPR strategy in full mode, EVAL strategy in simplified/zoogle modes.
15. Parse ortholog/paralog relationships and HOG membership from the selected reconciliation output
16. Collect per-family duplication, loss, and speciation profiles into three run-wide tables.
17. `TIME_CALIBRATE_SPECIES_TREE` _(zoogle mode only)_: Validate that the inferred root still matches the shared reference chronogram, then time-calibrate it using treePL penalized likelihood
18. `DATE_GENE_FAMILY_TREES` _(zoogle mode only)_: Time-calibrate gene family trees using speciation node ages from the dated species tree. Only speciation nodes from reconciliation are used as calibration points.
19. Protein properties _(Zoogle mode only)_. The alignment worker computes amino acid composition and physicochemical properties for families that pass alignment QC
20. `ZOOGLE` _(zoogle mode only)_: Calculate phylogenetically-corrected protein distances using Mahalanobis distances and permutation tests



---

# Advanced Usage

The sections below describe advanced usage of `NovelTree`, including per-module parameter specifications and outputs.

## Per-module parameter specification

We have set sensible parameter choices as default for each module, however several modules have parameters that are best-suited to user specification on a per-analysis basis. This section describes, for each module, fixed parameter names, or what default parameters specifications may be. Where necessary, refer to the documentation of each respective software for a more complete list of possible parameter choices.

Certain modules have parameters/flags that are specified in [`conf/modules.config`](../conf/modules.config); these are indicated as necessary. Custom specifications may be made following the same convention (example below, [documented here](https://nf-co.re/developers/modules#general)):

```
process {
    withName: 'MAFFT' {
        ext.args = [
            '--localpair',
            '--maxiterate 1000',
            '--anysymbol'
        ].join(' ')
    }
}
```

### Module: select each to follow links to corresponding module file.

#### 1. [`BUSCO`](../modules/nf-core-modified/busco.nf):

- `config_file`: Optional config file used used by BUSCO.
- `busco_lineages_path`: Optional path to locally stored BUSCO lineage datasets
- [BUSCO documentation](https://busco.ezlab.org/busco_userguide.html)

#### 2. [`ANNOTATE_UNIPROT`](../modules/local/annotate_uniprot.nf):

- Downloads InterPro domain annotations required for COGEQC gene family quality assessment via the UniProt ID Mapping API.

#### 3. [`DIAMOND_BLASTP`](../modules/nf-core-modified/diamond_blastp.nf):

- `--ultra-sensitive`: Specified in [`conf/modules.config`](../conf/modules.config). By default, sequence similarity is assessed using the most sensitive (albeit slowest) method.
- Once a query species has hits files for every target, NovelTree bundles them while other queries can continue. Resuming reuses verified bundles and any finished pairs from incomplete queries. For direct access to loose pair files, set `--keep_diamond_pairs` when starting the run.
- `--diamond_targets_per_job N` runs up to N searches of one query species per job. Finished pairs are kept in the same per-query checkpoint folder as single-pair jobs, so a relaunch reuses them whichever setting wrote them.
- `--diamond_search_cache <folder>` keeps every new search in a shared folder, keyed by the two species' proteins (as OrthoFinder prepared them, without species numbers), the OrthoFinder and DIAMOND versions and the search options. Later runs with this setting unpack matching searches under their own species numbers instead of searching again. Searches from runs without the setting are not added.
- [Diamond documentation](https://github.com/bbuchfink/diamond/wiki)

#### 4. [`ORTHOFINDER_MCL`](../modules/local/orthofinder_mcl.nf):

- `mcl_inflation`: Comma-separated list of inflation parameter values to be used in testing. MCL inflation testing is optional. Set `--test_run_mcl true` to enable. When disabled (default), the pipeline uses the `--mcl_inflation` value directly.
- OrthoFinder's native membership and gene-count tables remain unchanged.
  Normal Nextflow task caching and stable published outputs provide `-resume`;
  NovelTree does not create a separate OrthoFinder checkpoint archive.
- [OrthoFinder2 documentation](https://github.com/davidemms/OrthoFinder)

#### 5. `ALIGN_SEQS`

##### [`MAFFT`](../modules/nf-core-modified/mafft.nf):

- Parameters specified in [`conf/modules.config`](../conf/modules.config). See MAFFT documentation for detailed description of options.
- `--localpair --maxiterate 1000 --anysymbol`: Runs MAFFT L-INS-i. Iterative refinement method incorporating local pairwise alignment information. Highly accurate, but slower.
- [MAFFT documentation](https://mafft.cbrc.jp/alignment/software/)

##### NT-MAGUS-EMMA

NovelTree selects up to 1,000 proteins within 25% of the median length for the backbone. FAMSA and FastTree supply a guide tree for MAGUS, which uses two merge samples. EMMA reuses that tree to add remaining proteins. At 2,500 or more input proteins, MMseqs2 shortlists profiles for each query, with full scoring when no profile matches. MAFFT additions run in parallel within the task CPU allocation. When a column contains residues only from added proteins, NovelTree retains the full alignment in a compressed FASTA with those residues in lowercase. Trimming and tree inference use the backbone-supported columns. A failed NT-MAGUS-EMMA task gets one retry with increased memory and time up to the configured limits. With no queries the backbone is the alignment. If too few sequences qualify for the backbone, the workflow aligns the family together. Families of up to three proteins use MAFFT L-INS-i.

We use MAFFT L-INS-i through 200 proteins because it was as fast or faster and slightly more accurate on the small families we tested. At 600 proteins, it took 5–11 times longer than NT-MAGUS-EMMA without improving gene-tree accuracy.

Initial task requests for the default alignment route:

| Proteins | Aligner | vCPUs | Memory | Time limit |
|---|---|---:|---:|---:|
| ≤200 | MAFFT L-INS-i | 2 | ≥4 GiB | 6 h |
| 201–5,000 | NT-MAGUS-EMMA | 2 | ≥4 GiB | 6 h |
| 5,001–19,999 | NT-MAGUS-EMMA | 8 | ≥30 GiB | 12 h |
| ≥20,000 | NT-MAGUS-EMMA | 16 | ≥60 GiB | 48 h |

The MAFFT tier estimates 40 × L² bytes for the longest input protein of L residues, rounded up to whole GiB with a 4 GiB minimum. A 35,213-residue protein requests 47 GiB. Larger postprocessing requirements take precedence. The retry doubles the base request, subject to `--max_memory`.

For 201–5,000 proteins, default ClipKIT trimming brings the minimum to 4 GiB. With trimming and Zoogle both disabled, the minimum is 3.5 GiB.

NT-MAGUS-EMMA can run multiple MAFFT `--add` jobs concurrently. For families with at least one protein of 5,000 residues or longer, it requests at least 12 GiB to accommodate overlapping additions. The same 40 × L² allowance applies once per family when larger. NovelTree uses the largest of these estimates and the existing worker, family and postprocessing requirements, subject to `--max_memory`.

For faster turnaround, a Nextflow configuration can override CPUs for `NT_MAGUS_EMMA`. Four workers request at least 10 GiB. Lowering the CPU count preserves the family’s memory allowance, subject to `--max_memory`.

If primary alignment fails in default or adaptive mode, NovelTree sends the original proteins and species map to FAMSA. Use a fresh `--outdir` when changing alignment strategies because downstream trees may already exist.

##### [`WITCH`](../modules/nf-core-modified/witch.nf):

- Parameters specified in [`conf/modules.config`](../conf/modules.config).
- See [WITCH documentation](https://github.com/c5shen/WITCH) for detailed description of options.
- **Known limitation (non-determinism):** WITCH selects its alignment backbone with an unseeded random sample, and the upstream `witch-msa` package exposes no option to set a random seed. As a result, WITCH alignments (and anything downstream of them) may vary slightly between runs on the same input. The proper long-term fix is an upstream `--seed` feature ([c5shen/WITCH](https://github.com/c5shen/WITCH)); we deliberately do not patch the third-party package internals.

##### [`FAMSA`](../modules/local/famsa.nf):

- Fast and accurate multiple sequence alignment algorithm optimized for large protein families
- Parameters specified in [`conf/modules.config`](../conf/modules.config)
- Default: Uses standard FAMSA parameters with automatic thread detection
- Common options (can be added to modules.config):
  - `-medoidtree`: Use medoid tree heuristic for faster alignment of very large families
  - `-gt upgma/sl/parttree`: Guide tree method selection (default: upgma)
  - `-t <n>`: Number of threads (automatically set from task.cpus)
- [FAMSA documentation](https://github.com/refresh-bio/FAMSA)

#### 6. `TRIM_SEQS`

##### [`CLIPKIT`](../modules/local/clipkit.nf):

- Defaults used. Custom parameters should be specified in [`conf/modules.config`](../conf/modules.config).
- [ClipKIT documentation](https://jlsteenwyk.com/ClipKIT/)

##### [`CIALIGN`](../modules/local/cialign.nf):

- Custom parameters specified in [`conf/modules.config`](../conf/modules.config).
- See [CIALIGN documentation](https://github.com/KatyBrown/CIAlign) for detailed description of options.
- `--crop_divergent_min_prop_ident=0.25 --crop_divergent_min_prop_nongap=0.25 --crop_ends --remove_insertions --insertion_min_size=5 --insertion_max_size=200 --remove_divergent --remove_divergent_minperc=0.15`

#### 7. `INFER_TREES`

##### [`FASTTREE`](../modules/nf-core-modified/fasttree.nf):

- Custom parameters specified in [`conf/modules.config`](../conf/modules.config).
- See [FastTree2 documentation](http://www.microbesonline.org/fasttree/) for detailed description of options.
- `-lg -gamma -bionj -pseudo -spr 4 -mlacc 2 -slownni`

##### [`IQTREE`](../modules/nf-core-modified/iqtree.nf):

- `tree_model`: Model of amino acid substitution to be used for phylogenetic inference. Specified in parameter-file.
- The default search reports SH-aLRT (1,000 resamplings) and aBayes together on the inferred topology. If IQ-TREE fails, NovelTree tries FastTree once the failed family is identified. With `--iqtree_fasttree_fallback false`, an IQ-TREE failure stops the run. Use a fresh output directory when changing the search strategy or fallback setting.
- Both IQ-TREE searches and fixed-topology support calculations get one Nextflow attempt and use the workflow-wide `--max_time` (default 240 hours). Across all jobs in the AWS Batch profiles, a reported EC2 host termination allows one Batch retry on the same queue before Nextflow handles the outcome.
- We selected aBayes 0.85 and SH-aLRT 80 in matched Treerecs simulations spanning 500, 1,000, and 5,000 proteins and two alignment lengths. Each threshold ranked highest within its support measure when we combined duplication F1, loss F1, and gene-tree topology error across complete conditions, for both IQ-TREE and FastTree starting trees.
- Whenever FastTree infers a gene-family tree, IQ-TREE fits branch lengths and calculates SH-aLRT and aBayes on a fixed topology using the same alignment and configured protein model. Multifurcations are first resolved with a fixed random seed (20261029), retaining all original splits. Added branches carry their measured IQ-TREE support so reconciliation can collapse them at the chosen threshold. This includes explicit FastTree runs, adaptive routing, and failure fallback. If scoring fails, already submitted tasks can finish before the workflow exits. The native FastTree tree is saved for reuse. Alignment guide trees are internal to the aligner.
- [IQ-TREE documentation](http://www.iqtree.org/)

#### Species tree inputs

The samplesheet must contain at least two distinct species.

Use `--dated_species_tree dated.nwk` to carry an existing chronogram directly into reconciliation and Zoogle dating. Supply one rooted, bifurcating, ultrametric tree containing exactly the analysis species, with finite nonnegative lengths in time units (millions of years for Zoogle). Tip names follow the samplesheet's space/underscore-to-hyphen convention. NovelTree skips reference-tree construction, species-tree inference, rerooting and species-tree calibration on this route. Use a fresh output directory when changing the species tree or inference settings.

The pinned Linux ASTRAL-Pro3 executable requires an x86-64-v3 CPU.

With the default inferred route, `--reference_time_tree` provides a root split and, in Zoogle mode, reference dates. Set `--ncbi_email` to build that reference if needed. Zoogle requires a calibration reference when inferring the species tree. When neither an outgroup nor a reference is available, SpeciesRax uses its undated duplication, transfer, and loss model (`UndatedDTL`) to choose the root on the fixed ASTRAL-Pro3 tree. The original substitution lengths and local posterior probabilities are retained when the inferred tree is rerooted.

#### 8. MiniNJ initialization (explicit SpeciesRax inference)

MiniNJ is run inside [`SPECIESRAX`](../modules/local/speciesrax.nf) as an
initialization-only pass. It uses all selected core gene trees under MPI, with
species-tree search and reconciliation disabled. NovelTree then replaces its
arbitrary serialized root using the trusted chronogram or explicit outgroups.

#### 9. [`SPECIESRAX`](../modules/local/speciesrax.nf):

##### **PLEASE** read the [SpeciesRax documentation](https://github.com/BenoitMorel/GeneRax/wiki/GeneRax) to GeneRax and SpeciesRax for a more detailed explanation, both of these options as well as other possible parameter specifications.

- The following parameters are specified within the [SpeciesRax module file](../modules/local/speciesrax.nf)
- `--strategy SKIP --si-estimate-bl`

- The following parameters are specified in [`conf/modules.config`](../conf/modules.config).
- `--rec-model UndatedDL --si-strategy SKIP --si-quartet-support`

NovelTree applies the SpeciesRax scaling guard directly to OrthoFinder's native
gene-count table, before alignment and gene-tree inference. Families must have
at least 50% species occupancy, have no more than four mean copies among
represented species, have no more than eight copies in any one species, and
contain no more than four times the dataset species count in total leaves. This
retains multicopy information for duplication/loss-aware inference while
preventing exceptionally expanded families from consuming upstream compute or
dominating SpeciesRax runtime. Families excluded from SpeciesRax are still
routed through ordinary gene-family tree inference and reconciliation.
`speciesrax_family_selection.tsv` records every decision and exclusion reason,
and `speciesrax_selected_species_coverage.tsv` reports retained coverage by
species.

Every inferred source tree is preserved byte-for-byte in
`gene_family_trees/original`. A separate reconciliation-preparation process
checks exact tree/alignment/mapping leaf agreement, resolves multifurcations,
and bounds only invalid or numerically unsafe branch lengths. SpeciesRax and
GeneRax consume these audited copies from `gene_family_trees/reconciliation_ready`.

#### 10. [`GENERAX_PER_FAMILY`](../modules/local/generax_per_family.nf):

- The following parameters are specified within the [GeneRax per-family module file](../modules/local/generax_per_family.nf)
- `--prune-species-tree --reconciliation-samples 100`

- The following parameters are specified in [`conf/modules.config`](../conf/modules.config).
- `--rec-model UndatedDL --strategy SPR`

- [GeneRax documentation](https://github.com/BenoitMorel/GeneRax/wiki/GeneRax)

#### 11. [`GENERAX_PER_SPECIES`](../modules/local/generax_per_species.nf):

- The following parameters are specified within the [GeneRax per-species module file](../modules/local/generax_per_species.nf)
- `--prune-species-tree --reconciliation-samples 100 --per-species-rates`

- The following parameters are specified in [`conf/modules.config`](../conf/modules.config).
- `--rec-model UndatedDL --strategy SPR`

- [GeneRax documentation](https://github.com/BenoitMorel/GeneRax/wiki/GeneRax)

#### 12. Orthology and paralogy tables

Treerecs writes these tables while converting each family’s reconciliation. GeneRax runs the same writer in a separate `PARSE_PHYLOHOGS` task. Zoogle receives each family’s tables independently.

- Extracts ortholog/paralog pairs and hierarchical orthogroup (HOG) membership from the selected reconciliation output
- Inputs: `_reconciliated.nhx` file + labeled species tree
- Outputs: `{OG}_orthologs.tsv.gz`, `{OG}_paralogs.tsv.gz`, `{OG}_hog_membership.tsv`, `spp_tree_node_lookup.tsv`

#### 13. Phylogenetic profiles

Treerecs emits the three profile rows when converting a family’s reconciliation. GeneRax generates the same rows with `PHYLO_PROFILES`. The workflow collects each event type into a table with one row per family and one column per terminal species.

- Generates phylogenetic profiles from branch event counts and species coverage
- Summarizes gene duplication, loss, and speciation events across species
- No parameters required

#### 14a. [`BUILD_REFERENCE_CHRONOGRAM`](../modules/local/build_reference_chronogram.nf) _(zoogle mode only)_:

- Automatically builds a reference chronogram by querying TimeTree.org for pairwise divergence times
- Resolves each scientific name or documented synonym to a single NCBI species. For a named strain or subspecies, it uses the species ancestor in NCBI Taxonomy. Ambiguous matches are skipped. The `species-v2:` records in `taxid_cache.json` give the submitted name, match status, and, for a successful match, the accepted name and taxon IDs.
- Requests species-pair dates first. If a date is unavailable, it can query two distinct genera from the verified lineages. For an unresolved species name it can use an unambiguous genus name. `timetree_queries.json` records the IDs queried and the IDs returned by TimeTree. They can differ when TimeTree uses a higher taxon to estimate the split. If a returned taxon contains both query taxa, or both returned IDs are identical, the pair has no usable age and the report records `overlapping_returned_taxa`. Use a fresh `--outdir` to rebuild a previously stored reference.
- Uses greedy-drop to remove species with the most missing pairwise times until a complete distance matrix is obtained (requires ≥4 species)
- Constructs UPGMA tree via scipy, producing an ultrametric Newick tree
- **Requires**: `ncbi_email` parameter for NCBI Entrez queries
- Skipped when `reference_time_tree` is provided

#### 14b. [`TIME_CALIBRATE_SPECIES_TREE`](../modules/local/time_calibrate_species_tree.nf) _(zoogle mode only)_:

- Time-calibrates the inferred species tree against the reference chronogram (auto-built or user-provided)
- Matches shared taxa between the inferred and reference trees, then uses treePL penalized likelihood to date the species tree
- Applies `age_bracket` (default ±20%) around reference ages. treePL uses fixed smoothing of 100. To select the value with the lowest finite cross-validation score, run with `--species_tree_cv` and a fresh `--outdir`. PATHd8 requires one fixed age, so it anchors the oldest retained calibration and applies the window to the others. Set the bracket to zero for exact calibrations.
- **Optional**: `reference_time_tree` parameter with path to reference timetree (Newick format). If not provided, a chronogram is auto-built from TimeTree.org.
- `time_calibration_method`: Method for calibration - "treePL" (default)

#### 15. [`DATE_GENE_FAMILY_TREES`](../modules/local/date_gene_family_trees.nf) _(zoogle mode only)_:

- Time-calibrates gene family trees using speciation node ages from the dated species tree
- Uses the reconciled gene tree to identify speciation nodes — only speciation events are used as calibration points (duplications are excluded)
- Internal node labels (S/D) are stripped before dating to avoid confusing treePL
- With two or more calibrations, one family task prepares constraints once and runs 16 treePL fits with seeds 31–46 and fixed `smooth=10`. Zoogle receives the validated tree with the lowest finite final objective. Ties favor the lower seed. The task skips the family if all fits are invalid.
- The original family protein count determines the request below, subject to `--max_cpus` and `--max_memory`. Each fit uses one worker. An exit of 137 doubles memory on retry. Use a fresh `--outdir` when upgrading so older Zoogle scores cannot be reused with newly dated trees.

| Proteins | CPUs | Initial memory |
|---|---:|---:|
| ≤200 | 1 | 2 GiB |
| 201–500 | 2 | 2 GiB |
| 501–1,000 | 4 | 2 GiB |
| 1,001–10,000 | 8 | 4 GiB |
| >10,000 | 16 | 8 GiB |

- Gene speciations mapped to a directly calibrated species node reuse its original reference interval, including the reference interval around the PATHd8 anchor. Other species nodes, including nodes from a user-supplied dated tree, get one window around their fitted or supplied age.
- With one calibration, NovelTree anchors a strict molecular clock at the fitted or supplied species age. A single interval alone cannot identify both the rate and the absolute timescale. Families lacking a calibration or a valid fit retain their reconciled tree and receive a skip reason. Only successfully dated trees reach Zoogle.

#### 16. [`PROTEIN_PROPERTIES`](../modules/local/protein_properties.nf) _(zoogle mode only)_:

- Computes properties for proteins retained after alignment QC. The default alignment worker does this during a fresh Zoogle run. The standalone task also runs for explicit single-aligner routes and when adding missing properties to a completed alignment.
- Computes 20 amino acid frequencies and properties (molecular weight, aromaticity, GRAVY, isoelectric point, etc.)
- No parameters required

#### 17. [`ZOOGLE`](../modules/local/zoogle.nf) _(zoogle mode only)_:

- Scoring uses two CPUs, subject to `--max_cpus`. The phylogenetic transformation can use both cores. During pairwise distance calculation, each R worker uses one BLAS thread.
- Memory is based on the input protein count. The initial requests are 4 GiB through 500 proteins, 8 GiB through 1,000, 24 GiB through 2,500, 64 GiB through 5,000, and 192 GiB through 10,000. An unknown size starts at 8 GiB. Above 10,000 proteins the request scales with the square of the count from the 192 GiB tier. This last tier is an extrapolation.
- A retry after exit 137 (including an R allocation failure or a distance worker that exits without returning its results) doubles the previous memory request up to `--max_memory`. Other retries retain the previous allocation. Before Nextflow 24.10, the previous task trace is unavailable, and the memory request grows with the attempt number.
- Calculates phylogenetically-corrected protein distances using Mahalanobis distances
- **Universal centroid analysis**: For all gene families, computes Mahalanobis distance from each protein to the family centroid, with protein-level rank p-values and species-level permutation p-values
- **Reference analysis** _(optional)_: When `ref_species` is set (not `'none'`), performs permutation tests to identify proteins exceptionally (dis)similar to the reference species
- Processes all gene families with ≥4 proteins from ≥2 species (each with ≥2 proteins)
- Set `--ref_species none` for centroid-only analysis without a reference species
