## Outputs

Note that a detailed walkthrough of how the results of NovelTree may be summarized and visualized, as applied to a dataset of 36 species of Telenemids, Stramenopiles, Alveolates, and Rhizarians, [may be found here](https://github.com/Arcadia-Science/2023-tsar-noveltree/tree/main/scripts/noveltree-summarization).

> **Mode-specific outputs**: Some outputs are only produced in certain workflow modes. These are marked with *(full mode only)* or *(zoogle mode only)*. Outputs without annotations are produced in all modes.

**0.** `preprocessing/final_proteomes/`: Canonical analysis inputs. Each
proteome is written as `{species}.fa` with collision-checked
`Genus-species_protein-id` identifiers. The adjacent `*.protein_map.tsv`
records original-to-canonical IDs and `*.normalization_qc.json` records input
counts plus U/O-to-X residue normalization. These mappings, rather than header
parsing, are the authoritative source of protein-to-species identity downstream.

**1.** `busco/` *(full mode only)*: Contains output of all BUSCO analyses. Primary directory includes:  

- Short summary results for each species, to each lineage dataset (shallow or broad) in text and json formats.  
- Batch summary results for each species, to each lineage dataset.  
- Directory for each species' busco analysis with more detailed output.  

**2.** `protein_annotations/`: InterPro domain annotations obtained per each species for which UniProt accessions are available. Used by COGEQC to assess orthogroup quality during MCL inflation parameter selection.

**3.** `blast_bundles/` holds one tar archive per query species. Each archive contains the original gzipped DIAMOND hits, including files for searches with no hits. Full-run bundles use `complete_<query>` and MCL test bundles use `mcl_test_<query>`. Species numbers follow each dataset’s own `SpeciesIDs.txt`.

The adjacent `.ready` file records the species-map digest, query identifier, and archive byte length after the member names have been checked. Keep it with the archive for restart. Incomplete queries keep their finished pairs under `diamond_pending/<species-map-digest>/` (under `mcl_test/` for the subset). After a bundle is stored and verified, its temporary pairs are removed. If you need loose files, start with `--keep_diamond_pairs`. That retains `blast/<query>_vs_<target>/` for the full set and `mcl_test/blast/` for the subset. Existing runs with those directories retain their loose files. In a versioned S3 bucket, normal cleanup leaves noncurrent object versions. Reclaiming their storage depends on the bucket’s retention policy. NovelTree leaves that policy under the bucket owner’s control.

**4.** `orthofinder/`: contains all results from OrthoFinder runs, including the MCL testing stage (`mcl_test_dataset`) and the full analysis using the best-performing inflation parameter (`complete_dataset`).

- `mcl_test_dataset/`: Contains one directory per tested inflation parameter. The subset’s prepared inputs and reusable clustering results are stored under `mcl_test/orthofinder/prep/` and `mcl_test/orthofinder/mcl/` at the root of the output directory. Directory structure follows OrthoFinder convention - gene family sequences are not retained to save space.
- `complete_dataset/`: Contains OrthoFinder output for the best-performing inflation parameter following standard convention (using OrthoFinder's -os flag). Also contains the filtered orthogroup FASTAs:
  - `species_tree_og_fas/`: FASTA files for gene families used in species tree inference (conservative set: high species coverage, low copy number).
  - `gene_tree_og_fas/`: FASTA files for gene families used in gene-family tree inference (broader set: ≥4 species).
  - `all_ogs_counts.csv`: comma-separated CSV listing, for all orthogroups, the number of included species, total copy number, mean copy number, and number of higher-level taxonomic groups included.
  - `spptree_core_ogs_counts.csv` / `genetree_core_ogs_counts.csv`: the same as above, but for only the two respective subsets of gene families.
  - `family_maps/`: Authoritative GeneRax protein-to-species mappings for every retained family.
  - `speciesrax_family_selection.tsv`: Upstream SpeciesRax eligibility decisions and exclusion reasons derived from the native gene-count table.
  - `speciesrax_selected_species_coverage.tsv`: Per-species coverage among families routed to SpeciesRax.

The family FASTA directories and `family_maps/` live under `orthofinder/mcl/`. Older runs may also have copies directly under `orthofinder/`. The full run records each retained family and its track in `orthofinder/mcl/og_fasta_metadata.tsv`. NovelTree checks that every listed FASTA and species map is present before passing individual paths to alignment. If a stored upload is incomplete, restore the missing files or move `orthofinder/mcl/` aside and resume. NovelTree can then rebuild clustering from the stored DIAMOND bundles.

OrthoFinder's native orthogroup membership and gene-count tables are retained
unchanged. Normal Nextflow task caching and the stable published outputs support
`-resume`; NovelTree does not maintain a second custom OrthoFinder checkpoint.

Each reconciled family has two gzip-compressed pair tables under `orthology/<family>/`, named `<family>_orthologs.tsv.gz` and `<family>_paralogs.tsv.gz`. Read them directly with R’s `read.delim()` or pandas’ `read_csv(..., sep="\t")`. Both contain the columns `gene1`, `gene2`, and `og`. The HOG membership and species-tree node lookup remain plain TSV files.

**5.** `orthogroup_summaries/`: Results from COGEQC.

- A table reporting all calculated summary statistics for the orthogroups inferred for each inflation parameter.
- A text file that lists the best-performing inflation parameter.
- A PDF plotting the summary statistics as a function of inflation parameter value.

**6.** `alignments/`: Multiple sequence alignments organized by processing stage.

- `original/`: Raw alignments from the selected aligner (NT-MAGUS-EMMA, WITCH, MAFFT, or FAMSA). NT-MAGUS-EMMA writes `*_emma.fa` and a per-family `*_emma.json` alignment report. Families with query-only insertion columns also have a complete `*_emma_full.fa.gz`. The `alignments/famsa_fallbacks.tsv` report lists families routed to fallback or reusing a previous FAMSA alignment. The Nextflow trace provides task exit codes. When using WITCH, this contains the pre-masking alignments.
- `trimmed/`: Cleaned/trimmed alignments. Contains WITCH's internally cleaned alignments (`*_witch_cleaned.fa`), and/or ClipKIT or CIAlign trimmed alignments if an external trimmer is used.
- `species_protein_maps/`: Protein-to-species mapping files (`*_map.link`) used by downstream reconciliation tools.

**7.** `gene_family_trees/`: Gene family trees organized by processing stage.

- `reconciliation_ready/*_treerecs_{metric}_t{cutoff}.newick`: the scored topology with one support per internal branch on the 0–100 scale. The filename gives the Treerecs threshold. Low-support branches, including seeded resolutions of FastTree multifurcations, remain available for Treerecs to contract. GeneRax uses its separate reconciliation-ready copy.
- `original/`: Gene family trees with IQ-TREE branch lengths and supports. Files are named `{alignment_prefix}_{method}.newick` where method is `ft` (FastTree) or `iqt` (IQ-TREE), and the alignment prefix encodes the aligner and trimmer used (e.g., `OG0000001_witch_clipkit_iqt.newick`).
  IQ-TREE 3 writes paired internal branch labels as `SH-aLRT/aBayes` (percent and probability, respectively). The matching IQ-TREE report in `original/reports/` records the support definitions and fitted model. Reconciliation receives a binary copy with the paired labels removed. For a FastTree topology, `*_ft.newick` contains the IQ-TREE estimates and `reports/*_ft.iqtree` records the fit. The untouched FastTree output and its seeded binary refinement are in `original/fasttree_native/`. The scored tree retains any added branches with their measured support. A failed IQ-TREE task writes its attempt and exit status under `gene_family_trees/fallback_events/`; an intentional adaptive size cutoff does not create a failure record.

- `reconciliation_ready/`: Validated copies used by SpeciesRax and GeneRax. Leaf sets are checked against the cleaned alignment and authoritative mapping, multifurcations are resolved deterministically, and only missing, non-finite, non-positive, or out-of-bound branch lengths are clamped. Per-family `*_reconciliation_qc.tsv` files record every adjustment and the number of columns in the final alignment, including gaps. Gene-family dating reads this width directly. The corresponding trees in `original/` are never modified.
- `reconciled/`: Rooted gene trees with substitution lengths. Treerecs families appear here after RAxML-NG successfully fits their branch lengths.

Treerecs writes a run-wide index at `reconciliations/treerecs/family_manifest.tsv`. For branch-length analyses, select rows with `status=ok` and read the path in `gene_tree` (Newick) or `fitted_nhx` (with event labels).

| Family status | Available results |
|---|---|
| `ok` | Duplication/loss history and a tree with fitted substitution lengths. |
| `fit_failed` | Event history, counts, and the fit log. Both fitted-tree paths are empty. |
| `no_reconciliation` | Status record only. This family contributes no counts to the profiles. |

Each family's files are in `reconciliations/treerecs/{OG}/`. The event NHX (`_reconciliated.nhx`) and `_observed.newick` omit branch lengths. The XML describes the reconciliation, and `_intermediate/` holds species coverage and event counts from that single history. Treerecs models duplication and loss. The zero-filled transfer fields in the legacy count format do not measure transfer.

GeneRax runs retain their existing `reconciliations/generax_per_species/` layout. Readers that select families by directory should use the directory for the backend that produced the run.
- `time_calibrated/` *(zoogle mode only)*: Time-calibrated gene family trees dated using speciation node ages from the species tree.
  - `{OG}_dated.newick`: Gene family tree with validated dates, written only for successful fits.
  - `{OG}_dating_fits.tsv` lists treePL seeds, final objectives for eligible fits, the selected fit and rejection reasons. Only families with at least two usable calibrations run treePL.
  - `{OG}_dating_nodes.tsv` reports the valid fit count, mean, sample SD, minimum and maximum age in millions of years for each internal node (ape numbering on the reconciled input). SD measures sensitivity to optimizer starts and is undefined for one valid fit. The table has only a header when no treePL fit is valid.
  - `{OG}_dating_status.tsv`: Whether the family was dated or skipped, the number of usable calibrations, and the reason for a skip. Zoogle uses only families whose status is `dated`. When reading an older results directory, check this status before using a dated Newick file.
  - `{OG}_calibrations.csv`: Speciation-node calibrations used for dating, with columns: `gf_mrca` (gene tree node), `age_mya` (species tree age), `tipA`/`tipB` (MRCA-defining tips), `n_desc_tips`, `events_node`, `min_mya`, `max_mya` (the bounds used in the fit).

**8.** `species_trees/`: Species trees organized by inference method.

- `astral-pro3/`: The default inferred tree (`inferred_species_tree.newick`) carries local posterior probabilities and CASTLES-Pro branch lengths in substitutions per site. `astral_quartets.newick` is ASTER's original output with support for all three quartet resolutions around each internal branch. The log and rooting report accompany the trees.
- `speciesrax/`: Rooted species tree from [SpeciesRax](https://github.com/BenoitMorel/GeneRax/wiki/SpeciesRax). Contains inferred species trees with support values (`inferred_species_tree.newick`, `species_tree_*.newick`, `starting_species_tree.newick`), the exact retained family manifest (`speciesrax_selected_families.tsv`), family-level filtering decisions (`speciesrax_family_selection.tsv`), retained coverage by species (`speciesrax_selected_species_coverage.tsv`), per-species event and coverage summaries, and run statistics.
- `time_calibrated/`: Validated supplied chronogram, or the tree dated by Zoogle. Both routes write `time_calibrated_species_tree.newick`. When it fits species dates, Zoogle also writes the calibration log and `species_calibrations.tsv`, which identifies each reference constraint by its two species and records its original age and bounds.

**9.** `reconciliations/generax_per_species/` (GeneRax runs): Results from GeneRax gene-family tree/species tree reconciliation with joint optimization of gene tree topology and duplication/loss rates. Each gene family directory contains the key output files in a flat structure, plus a compressed archive of the full GeneRax output.

- `per_family_rates/` *(full mode only)*: Results using the per-family rate model. One directory per gene family containing:
  - `{OG}_reconciled_gft.newick`: Reconciled gene family tree.
  - `{OG}_eventCounts.txt`: Counts of duplication and loss events.
  - `{OG}_speciesEventCounts.txt`: Event counts per species-tree node.
  - `{OG}_full_output.tar.gz`: Compressed archive of the complete GeneRax output for this gene family.
- `per_species_rates/`: Results using the per-species rate model. One directory per gene family containing the same files as above, plus:
  - `{OG}_perSpeciesCoverage.txt`: Per-species coverage statistics.

**10.** `gene_family_evolution/`: Collected phylogenetic profiles and event summaries.

- `duplication_count_per_species_per_gene_family.tsv`: Matrix of duplication events with species-tree nodes as rows and gene families as columns.
- `loss_count_per_per_species_gene_family.tsv`: Matrix of gene loss events per species-tree node per gene family.
- `speciation_count_per_species_per_gene_family.tsv`: Matrix of speciation events per species-tree node per gene family.

**11.** `protein_properties/` *(zoogle mode only)*: Amino acid composition and physicochemical property summaries computed for surviving proteins during alignment on the default route.

- `family-counts/{OG}.tsv` records the protein and species counts in the property summary. Zoogle uses the counts to select eligible families.
- `aa-summary-stats/across-family-summaries/`: Aggregated statistics across all gene families.
- `aa-summary-stats/per-family-summaries/`: Per-family directories containing property summaries for each protein.
  - Contains CSV files with 20 amino acid frequencies and physicochemical properties (molecular weight, aromaticity, instability, flexibility, GRAVY, isoelectric point, charge at pH 3/5/7/9, helix/sheet fractions, extinction coefficients).

**12.** `zoogle/` *(zoogle mode only)*: Phylogenetically-corrected protein distance analyses from ZOOGLE module. Produced for all gene families with at least 4 proteins from at least 2 species (each with ≥2 proteins).

*Universal outputs (always produced):*

- `phylo-corrected-data/`: Physicochemical property data after phylogenetic correction.
- `protein-dist-mats/`: Raw protein-protein distance matrices based on physicochemical properties.
- `protein-phylo-dist-mats/`: Phylogenetically-corrected Mahalanobis distance matrices.
- `centroid-dists/`: Mahalanobis distance from each protein to the family centroid (column means of GLS-transformed data). Includes rank and empirical protein-level p-values.
- `centroid-summary-tables/`: Comprehensive centroid summary tables with gene family, protein, species, centroid distance, rank, protein-level p-value, and species-level permutation p-value.

*Reference-specific outputs (only when `ref_species` is set and present in the gene family):*

- `protein-dists-to-reference/`: Distances from each protein to reference species proteins.
- `species-dists-to-reference/`: Species-level average distances to reference.
- `protein-pvals/`: Statistical significance (p-values) of protein distances to reference species.
- `species-pvals/`: Statistical significance (p-values) of species-level distances to reference.
- `pairwise-protein-dist-perm-test/`: Permutation test results for pairwise protein comparisons.
- `final_protein_pair_summary_tables/`: Comprehensive summary tables combining distance metrics, p-values, and protein metadata for each gene family.

**13.** `pipeline_info/`: Nextflow execution reports and pipeline metadata.

- `execution_timeline_*.html`: Interactive timeline showing when each process started and completed.
- `execution_report_*.html`: Detailed execution report with resource usage statistics.
- `execution_trace_*.txt`: Tab-separated file with detailed metrics for each task.
- `pipeline_dag_*.html`: Directed acyclic graph visualization of the workflow.
- `run_record.json` and `run_id.txt` (only with `--run_id`): the run's record and the ID of the run that owns this results folder. See [Separate runs and run records](usage.md#separate-runs-and-run-records).

### NCBI input reports

Each NCBI input writes `downloads/{species}_download_metadata.json` with the resolved assembly version, protein source, output checksum, and availability of a matching annotation. For distributed proteins, `expanded_accessions` maps each shared protein accession to its emitted CDS IDs and annotated genes when a GFF3 is available. For translations, `translated_proteins` gives the count and `excluded_cds` lists skipped pseudogenes and exceptional translations.
