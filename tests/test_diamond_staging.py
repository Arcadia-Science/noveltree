import csv
import gzip
import random
import tarfile

from container_helpers import CONTAINER_TESTS, INTEGRATION, invoke


def write_proteomes(tmp_path):
    rng = random.Random(18)
    proteins = ["".join(rng.choices("ACDEFGHIKLMNPQRSTVWY", k=120)) for _ in range(4)]
    species = ["Alpha", "Beta", "Gamma"]
    for name in species:
        (tmp_path / f"{name}.fa").write_text("".join(
            f">{name}_{i}\n{seq}\n" for i, seq in enumerate(proteins)
        ))
        (tmp_path / f"{name}.protein_map.tsv").write_text(
            "species\tcanonical_protein_id\n" + "".join(f"{name}\t{name}_{i}\n" for i in range(4))
        )
    (tmp_path / "samples.csv").write_text("species\n" + "\n".join(species) + "\n")
    return species


@CONTAINER_TESTS
def test_diamond_staging_and_bundle_reuse(tmp_path):
    species = write_proteomes(tmp_path)
    results = tmp_path / "results"
    args = ["-c", str(INTEGRATION / "orthogroups.config"), "--inputs", str(tmp_path)]
    invoke(tmp_path, "orthogroups.nf", results, args)
    searches = [p.parent for p in (tmp_path / "work").glob("*/*/.command.sh")
                if "--query " in p.read_text() and "--db " in p.read_text()]
    assert len(searches) == len(species) ** 2
    for work in searches:
        inputs = sorted(p.name for p in work.iterdir() if p.is_symlink())
        assert len(inputs) == 2
        assert inputs[0].startswith("Species") and inputs[0].endswith(".fa")
        assert inputs[1].startswith("diamondDBSpecies") and inputs[1].endswith(".dmnd")

    pairs = list((results / "blast").glob("*/*.txt.gz"))
    assert {p.parent.name for p in pairs} == {f"{a}_vs_{b}" for a in species for b in species}
    assert len(pairs) == 9
    pair_data = {p.name: p.read_bytes() for p in pairs}
    bundles = sorted(results.rglob("BlastBundle_*.tar"))
    assert bundles == [results / "blast_bundles" / f"BlastBundle_complete_{i}.tar" for i in range(3)]
    for i, bundle in enumerate(bundles):
        with tarfile.open(bundle) as archive:
            assert sorted(archive.getnames()) == [f"Blast{i}_{j}.txt.gz" for j in range(3)]
            for member in archive.getmembers():
                assert member.isfile()
                assert archive.extractfile(member).read() == pair_data[member.name]
                assert gzip.decompress(pair_data[member.name]).strip()

    table, = (results / "orthofinder/mcl").rglob("Orthogroups.tsv")
    memberships = {frozenset(row.split("\t")[1:]) for row in table.read_text().splitlines()[1:]}
    assert memberships == {frozenset(f"{name}_{i}" for name in species) for i in range(4)}
    stamps = {p: p.stat().st_mtime_ns for p in [*pairs, *bundles, table]}
    log = invoke(tmp_path, "orthogroups.nf", results, [*args, "-resume"])
    assert "Submitted process" not in log
    assert stamps == {p: p.stat().st_mtime_ns for p in stamps}


@CONTAINER_TESTS
def test_mcl_subset_and_full_run_share_outdir(tmp_path):
    write_proteomes(tmp_path)
    # Exercise the real search and clustering processes. Supply deterministic
    # annotation and scoring commands so this storage test runs offline.
    tools = tmp_path / "tools"
    tools.mkdir()
    commands = {
        "protein_annotation.py": 'touch "${1}_cogeqc_annotations.tsv"',
        "cogeqc_summarize_ogs.R": """
test -s "$1/Orthogroups/Orthogroups.tsv"
printf 'inflation\n%s\n' "${1##*_}" > "${1##*_}_cogeqc_summary.tsv"
touch version.txt
""",
        "select_inflation.R": """
grep -Fxq 1.5 cogeqc_results.tsv
grep -Fxq 2.0 cogeqc_results.tsv
echo '[1] 1.5' > best_inflation_param.txt
touch inflation_summaries.pdf version.txt
""",
    }
    for name, script in commands.items():
        exe = tools / name
        exe.write_text("#!/bin/sh\nset -eu\n" + script + "\n")
        exe.chmod(0o755)

    results = tmp_path / "results"
    args = ["-c", str(INTEGRATION / "orthogroups.config"),
            "-c", str(INTEGRATION / "mcl_subset.config"), "--inputs", str(tmp_path)]
    invoke(tmp_path, "orthogroups.nf", results, args)
    for root, species, prefix, dataset, inflations in [
        (results, ["Alpha", "Beta", "Gamma"], "Blast", "complete_dataset", ["1.5"]),
        (results / "mcl_test", ["Beta", "Gamma"], "TestBlast", "mcl_test_dataset", ["1.5", "2.0"]),
    ]:
        ids, = (root / "orthofinder/prep").rglob("SpeciesIDs.txt")
        names = {int(i): name.strip() for i, name in
                 (line.split(": ", 1) for line in ids.read_text().splitlines())}
        assert names == {i: f"{name}.fa" for i, name in enumerate(species)}
        for i, query in enumerate(species):
            for j, target in enumerate(species):
                hits, = (root / "blast" / f"{query}_vs_{target}").glob("*.txt.gz")
                assert hits.name == f"{prefix}{i}_{j}.txt.gz"
                rows = gzip.decompress(hits.read_bytes()).decode().splitlines()
                assert rows and all(row.split()[0].startswith(f"{i}_") and
                                    row.split()[1].startswith(f"{j}_") for row in rows)
        for inflation in inflations:
            table = root / "orthofinder/mcl" / dataset / f"Results_Inflation_{inflation}/Orthogroups/Orthogroups.tsv"
            with table.open() as handle:
                rows = csv.DictReader(handle, delimiter="\t")
                assert rows.fieldnames == ["Orthogroup", *species]
                members = {tuple(row[name] for name in species) for row in rows}
            assert members == {tuple(f"{name}_{i}" for name in species) for i in range(4)}

    log = invoke(tmp_path, "orthogroups.nf", results, [*args, "-resume"])
    assert "Submitted process" not in log
