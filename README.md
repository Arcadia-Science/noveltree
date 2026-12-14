# NovelTree: Highly parallelized phylogenomic inference

**Arcadia-Science/noveltree** is a Nextflow pipeline for phylogenomic inference from whole-proteome amino acid data — automating orthology inference, multiple sequence alignment, gene-family and species tree estimation, and reconciliation-based evolutionary analysis. Input proteomes can be preprocessed using the built-in `--preprocess` flag or filtered externally (see [preprocessing scripts](https://github.com/Arcadia-Science/2023-tsar-noveltree/tree/main/scripts/data-preprocessing)).

`NovelTree` is built using [Nextflow](https://www.nextflow.io), a workflow tool to run tasks across multiple compute infrastructures in a very portable manner. It uses Docker containers making installation trivial and results highly reproducible. The [Nextflow DSL2](https://www.nextflow.io/docs/latest/dsl2.html) implementation of this pipeline uses one container per process which makes it much easier to maintain and update software dependencies.

> **Detailed documentation:** For thorough descriptions of samplesheet preparation, all parameters, per-module options, and output files, see [`docs/usage.md`](docs/usage.md) and [`docs/outputs.md`](docs/outputs.md). This README provides a concise overview to get started quickly.

---

## Quick Start

**Platform:** NovelTree is tested on Linux x86_64, and all Docker images are built for `linux/amd64`. It is not natively compatible with Apple silicon/ARM architectures (e.g. M1/M2/M3 chips). On Apple silicon, run the pipeline inside an x86_64 VM — see the provided [`lima-x86-rosetta.yaml`](lima-x86-rosetta.yaml) Lima configuration (Rosetta emulation with Apptainer) and [`docs/singularity.md`](docs/singularity.md).

**1.** Install [`Nextflow`](https://www.nextflow.io/docs/latest/getstarted.html#installation) (`>=21.10.3`).

**2.** Install [`Docker`](https://docs.docker.com/engine/installation/).

**3.** Run the pipeline with the minimal test dataset:

```bash
nextflow run . -profile docker,test --outdir results
```

To constrain resource usage (e.g. on a laptop), specify limits:

```bash
nextflow run . -profile docker,test --outdir results --max_cpus 12 --max_memory 16GB
```

Reduce `--max_memory` by ~2 GB below your available memory to leave room for Nextflow overhead.

> **Note:** Pre-built Docker images are pulled automatically. You only need `make docker-all` if you've modified the pipeline code.

**NOTE: Docker and Singularity/Apptainer are the supported execution profiles. The legacy `conda`/`mamba` profiles are not supported for NovelTree (no curated Conda environments are provided for custom modules).**

---

## Samplesheet

NovelTree takes a CSV samplesheet as input. Only 3 columns are required:

```csv
species,input_data,input_type
Homo-sapiens,UP000005640,proteins
Mus-musculus,GCF_000001635.27,proteins
Drosophila-melanogaster,/path/to/Dmel.fasta,proteins
Saccharomyces-cerevisiae,https://example.com/Scer.fasta.gz,proteins
```

| Column | Description |
|--------|-------------|
| `species` | Species name in `Genus-species` format |
| `input_data` | Local file path, URL, UniProt proteome ID (`UP*`), or NCBI accession (`GCF_*`/`GCA_*`) |
| `input_type` | `proteins` or `transcriptome` |

For an NCBI assembly, enter its versioned accession and set `input_type=proteins`, as in the mouse example above. NovelTree uses the assembly’s protein FASTA if available. Otherwise it downloads the genome and GFF3 and translates the annotated coding sequences. Both routes work with preprocessing on or off. [NCBI input and copy handling](docs/usage.md#ncbi-assembly-input)

Optional columns (`annotation_gff3`, `has_uniprot_ids`, `transdecoder`, `filter_isoforms`, `reference_proteome`, `include_in_mcl_test`, `busco_shallow`, `busco_broad`) can be added in any order after the required 3. Leave `annotation_gff3` blank to use the NCBI annotation. See the [full samplesheet documentation](docs/usage.md#preparation) for details on all columns, data source types, and preprocessing options.

---

## Workflow Modes

NovelTree supports three workflow modes to accommodate different use cases and computational constraints:

| Feature                      |   Full   | Simplified | Zoogle   |
| ---------------------------- | :------: | :--------: | :------: |
| BUSCO quality assessment     |    ✓     |     ✗      |    ✗     |
| Default aligner              | MAFFT → NT-MAGUS-EMMA | MAFFT → NT-MAGUS-EMMA | MAFFT → NT-MAGUS-EMMA |
| Per-family GeneRax           |    ✓     |     ✗      |    ✗     |
| Default family reconciliation | Treerecs | Treerecs | Treerecs |
| Optional GeneRax strategy             |   SPR    |    EVAL    |   EVAL   |
| Phylogenetic profiles        |    ✓     |     ✓      |    ✓     |
| Physicochemical properties   |    ✗     |     ✗      |    ✓     |
| Time-calibrated species tree |    ✗     |     ✗      |    ✓     |
| Phylo-dist analysis          |    ✗     |     ✗      |    ✓     |

_Adaptive mode routes families through MAFFT (≤200 seqs), NT-MAGUS-EMMA (201–50,000), and FAMSA (>50,000)._

**Which mode should I use?** Use **simplified** mode (the default) for most analyses. Use **full** for smaller datasets (≤30 species) where you want additional analyses (BUSCO, per-family GeneRax). Use **zoogle** when you need physicochemical distance analysis for organism prioritization.

### Full Mode

The complete pipeline with all optional analyses enabled. Best for comprehensive phylogenomic studies where accuracy is prioritized over speed.

```bash
nextflow run . -profile docker --input samplesheet.csv --outdir results
```

### Simplified Mode (Default)

A streamlined variant optimized for large datasets. Skips BUSCO quality assessment, uses Treerecs to infer duplication and loss events in each family.

```bash
nextflow run . -profile docker,simplified --input samplesheet.csv --outdir results
```

### Zoogle Mode

Inherits simplified mode settings and adds analyses for organism prioritization: physicochemical protein properties, time calibration of the species tree, and phylogenetically-corrected protein distance analysis. Optionally specify a reference species for pairwise distance analysis, or use `--ref_species none` for centroid-only analysis.

**Recommended** (auto-build reference chronogram from TimeTree.org):

```bash
nextflow run . -profile docker,zoogle \
  --input samplesheet.csv \
  --outdir results \
  --ncbi_email user@example.com \
  --ref_species Genus-species
```

The pipeline queries TimeTree.org for pairwise divergence times among species in your samplesheet and builds a UPGMA reference chronogram automatically.

**Alternative** (provide your own reference tree):

```bash
nextflow run . -profile docker,zoogle \
  --input samplesheet.csv \
  --outdir results \
  --reference_time_tree /path/to/reference_timetree.newick \
  --ref_species Genus-species
```

---

## Running on AWS Batch

NovelTree includes a dedicated AWS Batch profile optimized for cloud-scale analyses:

```bash
nextflow run . \
  -profile awsbatch \
  --awsqueue <your-batch-queue> \
  --awsregion <your-aws-region> \
  -work-dir s3://<your-bucket>/work \
  --outdir s3://<your-bucket>/results \
  --input s3://<your-bucket>/samplesheet.csv
```

The `awsbatch` profile includes optimized executor settings (queue size of 1000 jobs) and automatic report overwriting for seamless pipeline resumption.

Arcadia's normal production profile keeps ordinary datasets on baseline
allocations. For exceptionally large datasets, opt into the high-memory
OrthoFinder and SpeciesRax allocations validated on a 218-species plant
plant run:

```bash
nextflow run . -profile arcadia_large \
  --input samplesheet.csv \
  --outdir 's3://bucket/results' \
  -work-dir 's3://bucket/work' \
  --ncbi_email you@example.com
```

Only OrthoFinder MCL and SpeciesRax are moved to the configured On-Demand
queue. The profile also restores the empirically validated scheduling footprint
for bundle tasks and input-size-aware ClipKIT and large-family FastTree jobs.
Biological parameters and method selection are unchanged.

**Requirements:**

- AWS Batch compute environment and job queue configured
- EC2-backed Batch compute environments need enough local container/scratch
  storage for OrthoFinder. For datasets with hundreds of species, configure
  the compute environment launch template with a large root/Docker volume
  (1 TB recommended as a starting point).
- Work directory (`-work-dir`) and output directory (`--outdir`) must be S3 paths
- Input samplesheet and proteome files accessible from S3
- Appropriate IAM permissions for Batch and S3 access

See the [Nextflow Tower publication example](docs/usage.md#nextflow-tower-publication-example) in usage.md for cloud-scale configuration tips.

---

## Running with Singularity

NovelTree supports Singularity as an alternative to Docker, which is useful for HPC environments where Docker may not be available:

```bash
nextflow run . -profile singularity --input samplesheet.csv --outdir results
```

Docker images are automatically pulled and converted to Singularity format. Converted images are cached in `${outdir}/singularity_cache` to avoid repeated conversions on subsequent runs.

For detailed Singularity instructions, see the [Singularity documentation](docs/singularity.md).

---

## Building Docker Images

Pre-built Docker images are pulled automatically when running the pipeline. If you've modified the pipeline code or are using a custom fork, rebuild with:

```bash
make docker-all
```

Building R-based images (zoogle) may take 15-20 minutes due to package compilation. Images are built for `linux/amd64`.

The `bin/zoogle/` directory contains code vendored from the [2024-organismal-selection](https://github.com/Arcadia-Science/2024-organismal-selection) repository. See `bin/zoogle/README.md` for provenance details.

---

## How it works

1. **Orthology inference** — OrthoFinder normalizes sequence similarity scores and clusters proteins into gene families via MCL. An optional test step selects the best MCL inflation parameter using InterPro domain coherence (COGEQC).
2. **Alignment & trimming** — MAFFT L-INS-i through 200 proteins, then NT-MAGUS-EMMA with FAMSA fallback, trimmed with ClipKIT.
3. **Tree inference** — Gene family trees via IQ-TREE 3 fast search with SH-aLRT and aBayes branch support. If the search fails, FastTree supplies the topology. IQ-TREE estimates branch support on every FastTree gene-family topology. ASTRAL-Pro3 combines selected multi-copy family trees and CASTLES-Pro estimates species-tree branch lengths in substitutions per site. A supplied dated tree bypasses this step.
4. **Reconciliation** — Treerecs roots each gene tree against the species tree and resolves weakly supported branches under a duplication/loss model. RAxML-NG fits substitution lengths on the resulting topology. Ortholog/paralog relationships and HOGs are parsed from reconciliation output.
5. **Phylogenetic profiles** — Species × gene-family matrices of duplication, loss, and speciation events per species-tree node per gene family.
6. **Zoogle analyses** _(zoogle mode)_ — Physicochemical protein properties, time-calibrated trees, and phylogenetically-corrected protein distances for organism prioritization.

On the default Zoogle route, each eligible family runs five tasks after orthogroup inference. Alignment includes trimming and protein properties. Gene-tree inference includes support preparation. Treerecs produces event and relationship tables, profile rows, and the refitted tree on one worker. Dating and Zoogle scoring each run independently once their inputs are ready. The species tree is shared across families.

The pipeline distributes tasks in a highly parallel manner across available computational resources, supporting local execution, [AWS Batch](#running-on-aws-batch), and SLURM schedulers ([see Nextflow executor documentation](https://www.nextflow.io/docs/latest/executor.html)).

### Pipeline overview

```mermaid
flowchart TD
    INPUT["Samplesheet + Proteomes"] --> PREP["PREPARE_INPUTS<br/>Download · Preprocess · Rename"]

    PREP --> BUSCO_Q{"BUSCO?<br/>(full mode)"}
    BUSCO_Q -.->|yes| BUSCO["BUSCO<br/>Shallow + Broad QC"]
    PREP --> ORTHO

    subgraph ORTHO["INFER_ORTHOGROUPS"]
        direction LR
        MCL_SEL["MCL inflation<br/>selection<br/><i>(optional)</i>"] --> OF_PREP["OrthoFinder Prep<br/>+ DIAMOND"] --> MCL["MCL Clustering<br/>+ Filtering"]
    end

    ORTHO -->|"conservative subset<br/>(high coverage, low copy #)"| GT1["INFER_GENE_TREES<br/>species-tree families"]
    ORTHO -->|"remaining subset<br/>(≥4 species)"| GT2["INFER_GENE_TREES<br/>remaining families"]

    GT1 --> RECON
    GT2 --> RECON
    subgraph RECON["RECONCILE_TREES"]
        direction LR
        SP["ASTRAL-Pro3 + CASTLES-Pro,<br/>SpeciesRax, or supplied dated tree"] --> GRAX["Treerecs (default)<br/>or GeneRax"]
    end

    RECON --> SUMM
    subgraph SUMM["RECONCILIATION_SUMMARIES"]
        direction LR
        PP["Collect duplication, loss, and speciation profiles"]
    end

    GRAX -.->|"per-family ortholog and paralog tables"| ZOOG
    RECON -.->|zoogle mode| ZOOG
    GT1 -.->|protein properties| ZOOG
    GT2 -.->|protein properties| ZOOG
    subgraph ZOOG["ZOOGLE"]
        direction LR
        PHYSCHEM["Properties from<br/>family alignment"] ~~~ TCAL["Time<br/>Calibration"] --> DATE["Date Gene<br/>Family Trees"] --> PDIST["Phylo-dist<br/>Analysis"]
    end

    style BUSCO_Q fill:none,stroke:#999
    style BUSCO fill:#f0f0f0,stroke:#999,stroke-dasharray: 5 5
    style ZOOG fill:#e8f4e8,stroke:#2d8a2d,color:#000
```

<details>
<summary><b>Input Preparation</b></summary>

```mermaid
flowchart TD
    SS["Samplesheet CSV"] --> IC["INPUT_CHECK<br/>Validate + stage"]
    IC -->|remote files| DL["DOWNLOAD_INPUT<br/>S3 / URL / accession"]
    IC -->|local files| MIX["All proteomes"]
    DL --> MIX

    MIX --> PPQ{"Preprocessing<br/>enabled?"}
    PPQ -->|yes| PP["PREPROCESS_PROTEOMES<br/>TransDecoder · Isoform filter<br/>Min length · Redundancy removal"]
    PPQ -->|no| RENAME
    PP --> RENAME["RENAME_FASTAS<br/>Canonical IDs · residue cleanup<br/>authoritative mapping"]
    RENAME --> OUT["Canonical proteomes + maps<br/>(ready for OrthoFinder)"]
```

</details>

<details>
<summary><b>Orthogroup Inference</b></summary>

```mermaid
flowchart TD
    PROTS["Renamed Proteomes"] --> MCL_Q{"MCL testing<br/>enabled?"}

    MCL_Q -->|"yes<br/>(multiple inflation values)"| ANNOT["ANNOTATE_UNIPROT<br/>InterPro domains"]
    MCL_Q -->|"no<br/>(single value)"| USE_DEFAULT["Use provided<br/>inflation value"]

    ANNOT --> PREP_TEST["ORTHOFINDER_PREP<br/>(test subset)"]
    PREP_TEST --> BLAST_TEST["DIAMOND_BLASTP<br/>(test subset)"]
    BLAST_TEST --> BUNDLE_TEST["Bundle completed queries"]
    BUNDLE_TEST --> MCL_TEST["ORTHOFINDER_MCL<br/>(per inflation value)"]
    MCL_TEST --> COGEQC["COGEQC<br/>Domain coherence scoring"]
    COGEQC --> SELECT["SELECT_INFLATION<br/>Best parameter"]
    SELECT --> BEST["Best inflation"]
    USE_DEFAULT --> BEST

    PROTS --> PREP_ALL["ORTHOFINDER_PREP<br/>(all species)"]
    PREP_ALL --> BLAST_ALL["DIAMOND_BLASTP<br/>(all-vs-all)"]
    BLAST_ALL --> BUNDLE_ALL["Bundle completed queries"]
    BUNDLE_ALL --> MCL_ALL["ORTHOFINDER_MCL"]
    BEST --> MCL_ALL
    MCL_ALL -->|"conservative set<br/>(high coverage, low copy #)"| SPP_FAMS["Species-tree<br/>families"]
    MCL_ALL -->|"remaining set<br/>(≥4 species)"| GEN_FAMS["Gene-tree<br/>families"]
```

</details>

<details>
<summary><b>Gene Tree Inference</b> (runs once per subset)</summary>

```mermaid
flowchart TD
    FAS["Gene Family FASTAs"] --> MODE{"Aligner?"}

    MODE -->|adaptive| BRANCH{"Family size?"}
    BRANCH -->|"≤200 seqs"| MAFFT["MAFFT<br/>(E-INS-i / L-INS-i)"]
    MODE -->|default| AUTO{"Family size?"}
    AUTO -->|"≤200"| MAFFT
    AUTO -->|">200"| NT["NT-MAGUS-EMMA"]
    BRANCH -->|"201–50,000"| NT
    BRANCH -->|">50,000"| FAMSA["FAMSA"]
    MAFFT -.->|failure| FAMSA_FB["FAMSA<br/>(fallback)"]
    NT -.->|failure| FAMSA_FB
    MODE -->|explicit NT-MAGUS-EMMA| NT
    MODE -->|other single aligner| SINGLE["Selected Aligner"]

    MAFFT --> MSA["All MSAs"]
    NT --> MSA
    FAMSA --> MSA
    FAMSA_FB --> MSA
    SINGLE --> MSA

    MSA --> TRIM{"Trimmer?"}
    TRIM -->|clipkit| CLIPKIT["ClipKIT"]
    TRIM -->|cialign| CIALIGN["CIAlign"]
    TRIM -->|none| NOTRIM["No trimming"]
    CLIPKIT --> CLEAN["Cleaned MSAs"]
    CIALIGN --> CLEAN
    NOTRIM --> CLEAN

    CLEAN --> TREEQ{"Tree method?"}
    TREEQ -->|"default: IQ-TREE"| IQTREE["IQ-TREE 3 fast search<br/>SH-aLRT / aBayes + reconciliation inputs"]
    IQTREE -.->|failure| FT_FB["FastTree<br/>(fallback)"]
    TREEQ -->|"explicit FastTree or above adaptive ceiling"| FT["FastTree"]
    IQTREE --> TREES["Gene Family Trees"]
    FT_FB --> SUPPORT["IQ-TREE on fixed topology<br/>SH-aLRT / aBayes + reconciliation inputs"]
    FT --> SUPPORT
    SUPPORT --> TREES
```

</details>

<details>
<summary><b>Species Tree & Reconciliation</b></summary>

```mermaid
flowchart TD
    CORE["Selected multi-copy gene trees"] --> ASTRAL["ASTRAL-Pro3 topology and support<br/>CASTLES-Pro substitution lengths"]
    ASTRAL --> ROOT["Root by outgroup, reference chronogram,<br/>or SpeciesRax"]
    ROOT --> SPP["Rooted species tree"]
    CORE --> LEGACY["Optional SpeciesRax inference"] --> SPP
    DATED["User-supplied dated tree"] --> SPP

    CORE --> ALL["All gene families"]
    REM["Remaining gene trees"] --> ALL

    SPP --> GRAX_F
    ALL --> GRAX_F{"Per-family<br/>GeneRax?<br/>(full mode)"}
    GRAX_F -.->|yes| PF["GENERAX_PER_FAMILY<br/>SPR strategy"]

    SPP --> GRAX_S["Treerecs family job<br/>reconcile · write event, pair, HOG and profile tables<br/>fit lengths with RAxML-NG · restore root"]
    SPP --> ALT["Optional GeneRax reconciliation"]
    ALL --> ALT
    ALT --> OUT
    ALL --> GRAX_S

    GRAX_S --> OUT["Reconciled trees<br/>Duplication and loss counts<br/>NHX files · Labeled species tree"]
```

</details>

<details>
<summary><b>Zoogle Analyses</b> (zoogle mode only)</summary>

```mermaid
flowchart TD
    OG_FAS["Original FASTAs<br/>+ Cleaned MSAs"] --> PHYSCHEM["Properties from the alignment worker<br/>AA composition · MW · pI<br/>GRAVY · Aromaticity · ..."]

    REFQ{"Reference tree<br/>provided?"}
    REFQ -->|no| BUILD["BUILD_REFERENCE_CHRONOGRAM<br/>TimeTree.org → UPGMA"]
    REFQ -->|yes| USER["User-provided tree"]
    BUILD --> REF["Reference Chronogram"]
    USER --> REF

    SPP["Inferred species tree"] --> TCAL["TIME_CALIBRATE_SPECIES_TREE<br/>treePL penalized likelihood"]
    REF --> TCAL
    TCAL --> DATED_SPP["Dated species tree"]

    GFT["Reconciled gene<br/>family trees"] --> DATE["DATE_GENE_FAMILY_TREES<br/>Speciation-only calibrations"]
    SUPPLIED["User-supplied dated tree"] --> DATE
    DATED_SPP --> DATE
    DATE --> FITS["Fit selection and node-age summaries"]
    DATE --> DATED_GFT["Dated gene family trees"]

    DATED_GFT --> ZOOG["ZOOGLE_ANALYSIS<br/>Mahalanobis distances<br/>Permutation tests"]
    PHYSCHEM --> ZOOG
    RELS["Ortholog / Paralog<br/>relationships"] --> ZOOG

    ZOOG --> CENT["Centroid-based distances<br/>(all families)"]
    ZOOG --> REFD["Reference-based distances<br/>(families with ref species)"]
```

</details>

---

## Credits

NovelTree was originally written by Arcadia Science.

## Feedback, contributions, and reuse

We try to be as open as possible with our work and make all of our code both available and usable.
We love receiving feedback at any level, through comments on our pubs or Twitter and issues or pull requests here on GitHub.
In turn, we routinely provide public feedback on other people’s work by [commenting on preprints](https://sciety.org/lists/f8459240-f79c-4bb2-bb55-b43eae25e4f6), filing issues on repositories when we encounter bugs, and contributing to open-source projects through pull requests and code review.

Anyone is welcome to contribute to our code.
When we publish new versions of pubs, we include a link to the "Contributions" page for the relevant GitHub repo in the Acknowledgements/Contributors section.
If someone’s contribution has a substantial impact on our scientific direction, the biological result of a project, or the functionality of our code, the pub’s point person may add that person as a formal contributor to the pub with "Critical Feedback" specified as their role.

Our policy is that external contributors cannot be byline-level authors on pubs, simply because we need to ensure that our byline authors are accountable for the quality and integrity of our work, and we must be able to enforce quick turnaround times for internal pub review.
We apply this same policy to feedback on the text and other non-code content in pubs.

If you make a substantial contribution, you are welcome to publish it or use it in your own work (in accordance with the license — our pubs are CC BY 4.0 and our code is openly licensed).
We encourage anyone to build upon our efforts.

## Citations

If you use Arcadia-Science/noveltree for your analysis, please cite it using the following doi: [10.57844/arcadia-z08x-v798](https://doi.org/10.57844/arcadia-z08x-v798)

An extensive list of references for the tools used by the pipeline can be found in the [`CITATIONS.md`](CITATIONS.md) file.

This pipeline uses code and infrastructure developed and maintained by the [nf-core](https://nf-co.re) community, reused here under the [MIT license](https://github.com/nf-core/tools/blob/master/LICENSE).

---

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
