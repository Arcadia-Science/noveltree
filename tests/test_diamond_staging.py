import gzip
import random
import tarfile

from container_helpers import CONTAINER_TESTS, INTEGRATION, invoke


@CONTAINER_TESTS
def test_diamond_staging_and_bundle_reuse(tmp_path):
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
