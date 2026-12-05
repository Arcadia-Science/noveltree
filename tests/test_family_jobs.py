import csv

from container_helpers import CONTAINER_TESTS, INTEGRATION, invoke


@CONTAINER_TESTS
def test_default_zoogle_family_uses_five_jobs(tmp_path):
    family = "family"
    fasta = tmp_path / "family.fa"
    fasta.write_bytes((INTEGRATION / "fixtures/OGwitch.fa").read_bytes())
    mapping = tmp_path / "family.map"
    mapping.write_text("".join(f"{s}_p\t{s}\n" for s in "ABCDEFGH"))
    species = tmp_path / "species.nwk"
    species.write_text("(((A:4,B:4):4,(C:4,D:4):4):8,((E:4,F:4):4,(G:4,H:4):4):8);\n")
    manifest = tmp_path / "families.tsv"
    manifest.write_text(f"family\tproteins\tlongest\tfasta\tmapping\n{family}\t8\t60\t{fasta}\t{mapping}\n")
    results = tmp_path / "results"
    trace = tmp_path / "trace.tsv"
    args = ["-c", str(INTEGRATION / "family_jobs.config"), "--dated_species_tree", str(species),
            "--family_manifest", str(manifest), "-with-trace", str(trace)]
    invoke(tmp_path, "family_jobs.nf", results, args)
    with trace.open() as handle:
        jobs = [row["name"].split(":")[-1] for row in csv.DictReader(handle, delimiter="\t")]
    assert sorted(jobs) == sorted(["LABEL_SPECIES_TREE", *[f"{process} ({family})" for process in
        ("MAFFT_TIER1", "TREES", "RECONCILE_FAMILY", "DATE_GENE_FAMILY_TREES", "ZOOGLE_ANALYSIS")]])
    assert (results / "zoogle/protein-dist-mats/family_protein_dists.tsv").is_file()
    assert (results / "protein_properties/family-counts/family.tsv").read_text().splitlines()[1] == "8\t8"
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

    filtered = tmp_path / "filtered"
    rejected = invoke(tmp_path, "family_jobs.nf", filtered, [*args[:-2], "--min_ungapped_length", "5000"])
    assert "MAFFT_TIER1 (family)" in rejected
    assert (filtered / "alignments/trimmed/family_linsi_clipkit.fa").read_bytes() == b""
    assert not (filtered / "protein_properties/family-counts/family.tsv").exists()
    assert not any(name in rejected for name in ("TREES (family)", "RECONCILE_FAMILY (family)", "ZOOGLE_ANALYSIS (family)"))
    again = invoke(fresh, "family_jobs.nf", filtered, [*args[:-2], "--min_ungapped_length", "5000"])
    assert not any("(family)" in line for line in again.splitlines() if "Submitted process" in line)
