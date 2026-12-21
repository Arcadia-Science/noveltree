import csv

import pytest

from container_helpers import CONTAINER_TESTS, INTEGRATION, invoke


@pytest.fixture
def family_args(tmp_path):
    family = "family"
    fasta = tmp_path / "family.fa"
    fasta.write_bytes((INTEGRATION / "fixtures/OGwitch.fa").read_bytes())
    mapping = tmp_path / "family.map"
    mapping.write_text("".join(f"{s}_p\t{s}\n" for s in "ABCDEFGH"))
    species = tmp_path / "species.nwk"
    species.write_text("(((A:4,B:4):4,(C:4,D:4):4):8,((E:4,F:4):4,(G:4,H:4):4):8);\n")
    manifest = tmp_path / "families.tsv"
    manifest.write_text(f"family\tproteins\tlongest\tfasta\tmapping\n{family}\t8\t60\t{fasta}\t{mapping}\n")
    return ["-c", str(INTEGRATION / "family_jobs.config"), "--dated_species_tree", str(species),
            "--family_manifest", str(manifest)]


@CONTAINER_TESTS
def test_default_zoogle_family_uses_five_jobs(tmp_path, family_args):
    family = "family"
    results = tmp_path / "results"
    trace = tmp_path / "trace.tsv"
    args = [*family_args, "-with-trace", str(trace)]
    invoke(tmp_path, "family_jobs.nf", results, args)
    with trace.open() as handle:
        jobs = [row["name"].split(":")[-1] for row in csv.DictReader(handle, delimiter="\t")]
    assert sorted(jobs) == sorted(["LABEL_SPECIES_TREE", *[f"{process} ({family})" for process in
        ("MAFFT_TIER1", "TREES", "RECONCILE_FAMILY", "DATE_GENE_FAMILY_TREES", "ZOOGLE_ANALYSIS")]])
    assert (results / "zoogle/protein-dist-mats/family_protein_dists.tsv").is_file()
    assert (results / "protein_properties/family-counts/family.tsv").read_text().splitlines()[1] == "8\t8"
    summaries = results / "protein_properties/aa-summary-stats/per-family-summaries"
    for directory, filename in [
        ("aa-physical-property-sds", "family_summary_statistics_sd.csv"),
        ("aa-physical-property-autocorr", "family_summary_statistics_autocorr.csv"),
        ("aa-counts", "family_aa_composition_counts.csv"),
        ("aa-proportions", "family_aa_composition_percentages.csv"),
    ]:
        assert (summaries / directory / filename).stat().st_size > 0
    cleaned, = (results / "alignments/trimmed").glob("*.fa")
    records = cleaned.read_text().split(">")[1:]
    width = len("".join(records[0].splitlines()[1:]))
    for filename in ("alignment_dimensions.tsv", "tree_input_dimensions.tsv"):
        sizes, = (tmp_path / "work").glob(f"*/*/{filename}")
        assert sizes.read_text().split() == [str(len(records)), str(width)]
    resumed = invoke(tmp_path, "family_jobs.nf", results, [*args[:-2], "-resume"])
    assert "Submitted process" not in resumed

    fresh = tmp_path / "plain_relaunch"
    fresh.mkdir()
    # Force scoring to consume the restored property channel.
    distances = results / "zoogle/protein-dist-mats/family_protein_dists.tsv"
    distances.unlink()
    plain = invoke(fresh, "family_jobs.nf", results, args[:-2])
    submitted = [line for line in plain.splitlines() if "Submitted process" in line]
    assert not any("MAFFT_TIER1 (family)" in line or "TREES (family)" in line for line in submitted)
    assert any("ZOOGLE_ANALYSIS (family)" in line for line in submitted)
    assert distances.stat().st_size

    # A stored tree must not mask a truncated alignment on a fresh launch.
    cleaned.write_bytes(b"")
    with pytest.raises(AssertionError, match="Incomplete alignment outputs for family"):
        invoke(fresh, "family_jobs.nf", results, args[:-2])

    filtered = tmp_path / "filtered"
    rejected = invoke(tmp_path, "family_jobs.nf", filtered, [*args[:-2], "--min_ungapped_length", "5000"])
    assert "MAFFT_TIER1 (family)" in rejected
    assert (filtered / "alignments/trimmed/family_linsi_clipkit.fa").read_bytes() == b""
    assert not (filtered / "protein_properties/family-counts/family.tsv").exists()
    assert not any(name in rejected for name in ("TREES (family)", "RECONCILE_FAMILY (family)", "ZOOGLE_ANALYSIS (family)"))
    again = invoke(fresh, "family_jobs.nf", filtered, [*args[:-2], "--min_ungapped_length", "5000"])
    assert not any("(family)" in line for line in again.splitlines() if "Submitted process" in line)


@CONTAINER_TESTS
def test_enable_zoogle_on_plain_relaunch(tmp_path, family_args):
    # One extra protein fails trimming QC. Its residues must stay out of the summaries.
    fasta = tmp_path / "family.fa"
    with fasta.open("a") as stream:
        stream.write(">A_short\nMA\n")
    with (tmp_path / "family.map").open("a") as stream:
        stream.write("A_short\tA\n")
    manifest = tmp_path / "families.tsv"
    manifest.write_text(manifest.read_text().replace("family\t8\t", "family\t9\t"))
    rejected = tmp_path / "rejected.fa"
    rejected.write_text("\n".join(fasta.read_text().splitlines()[:6]) + "\n")
    mapping = tmp_path / "rejected.map"
    mapping.write_text("A_p\tA\nB_p\tB\nC_p\tC\n")
    with manifest.open("a") as stream:
        stream.write(f"rejected\t3\t60\t{rejected}\t{mapping}\n")

    results = tmp_path / "results"
    props = results / "protein_properties"
    invoke(tmp_path, "family_jobs.nf", results, [*family_args, "--zoogle", "false"])
    assert not props.exists()
    assert not (results / "zoogle").exists()
    assert (results / "alignments/trimmed/rejected_linsi_clipkit.fa").stat().st_size == 0
    files = [path for folder in ("alignments", "gene_family_trees/original")
             for path in (results / folder).rglob("*") if path.is_file()]
    original = {path: (path.stat().st_mtime_ns, path.read_bytes()) for path in files}

    fresh = tmp_path / "new_launch"
    fresh.mkdir()

    def relaunch():
        log = invoke(fresh, "family_jobs.nf", results, [*family_args, "--zoogle", "true"])
        return [line.split("process > ")[-1].split(":")[-1] for line in log.splitlines() if "Submitted process" in line]

    submitted = relaunch()
    assert [job for job in submitted if job.startswith("BACKFILL_PROTEIN_PROPERTIES")] == [
        "BACKFILL_PROTEIN_PROPERTIES (family)"
    ]
    assert "ZOOGLE_ANALYSIS (family)" in submitted
    assert not any(job.startswith(("MAFFT_TIER1 ", "TREES ")) for job in submitted)
    assert {path: (path.stat().st_mtime_ns, path.read_bytes()) for path in files} == original
    assert (props / "family-counts/family.tsv").read_text().splitlines()[1] == "8\t8"
    assert not (props / "family-counts/rejected.tsv").exists()
    assert (results / "zoogle/protein-dist-mats/family_protein_dists.tsv").stat().st_size

    tables = {p: p.read_bytes() for p in props.rglob("*") if p.is_file()}
    assert len(tables) == 6
    summary, = props.rglob("family_summary_statistics.csv")
    with summary.open() as handle:
        assert {row["id"] for row in csv.DictReader(handle)} == {f"{species}_p" for species in "ABCDEFGH"}
    # An existing empty table must also be regenerated even if every file name exists.
    (props / "family-counts/family.tsv").write_bytes(b"")
    assert "BACKFILL_PROTEIN_PROPERTIES (family)" in relaunch()
    assert {p: p.read_bytes() for p in tables} == tables
    assert "BACKFILL_PROTEIN_PROPERTIES (family)" not in relaunch()


@CONTAINER_TESTS
def test_bundled_zoogle_matches_single_family_jobs(tmp_path):
    """Scoring two families in one bundle gives the same results as one job per family."""
    species = tmp_path / "species.nwk"
    species.write_text("(((A:4,B:4):4,(C:4,D:4):4):8,((E:4,F:4):4,(G:4,H:4):4):8);\n")
    rows = ["family\tproteins\tlongest\tfasta\tmapping"]
    for family in ("famA", "famB"):
        fasta = tmp_path / f"{family}.fa"
        fasta.write_bytes((INTEGRATION / "fixtures/OGwitch.fa").read_bytes())
        mapping = tmp_path / f"{family}.map"
        mapping.write_text("".join(f"{s}_p\t{s}\n" for s in "ABCDEFGH"))
        rows.append(f"{family}\t8\t60\t{fasta}\t{mapping}")
    manifest = tmp_path / "families.tsv"
    manifest.write_text("\n".join(rows) + "\n")
    args = ["-c", str(INTEGRATION / "family_jobs.config"), "--dated_species_tree", str(species),
            "--family_manifest", str(manifest)]

    outputs = {}
    for name, extra in (("single", []), ("bundled", ["--zoogle_bundle_size", "2"])):
        launch = tmp_path / name
        launch.mkdir()
        trace = launch / "trace.tsv"
        invoke(launch, "family_jobs.nf", launch / "results", [*args, *extra, "-with-trace", str(trace)])
        with trace.open() as handle:
            names = [row["name"].split(":")[-1] for row in csv.DictReader(handle, delimiter="\t")]
        scoring = sorted(n for n in names if n.startswith("ZOOGLE_ANALYSIS"))
        outputs[name] = launch / "results/zoogle"
        if name == "single":
            assert scoring == ["ZOOGLE_ANALYSIS (famA)", "ZOOGLE_ANALYSIS (famB)"]
        else:
            assert len(scoring) == 1 and scoring[0].startswith("ZOOGLE_ANALYSIS_BUNDLE (fam")

    # Permutation p-values are not seeded yet, so compare only the outputs that repeat exactly.
    for family in ("famA", "famB"):
        for pattern in ("phylo-corrected-data/{}_phylo_corr_dat.tsv", "protein-dist-mats/{}_protein_dists.tsv",
                        "protein-phylo-dist-mats/{}_phylo_dists.tsv", "centroid-dists/{}_centroid_dists.tsv"):
            single = (outputs["single"] / pattern.format(family)).read_bytes()
            assert single and single == (outputs["bundled"] / pattern.format(family)).read_bytes()
        assert (outputs["bundled"] / f"centroid-summary-tables/{family}_centroid_summary_table.tsv").stat().st_size
