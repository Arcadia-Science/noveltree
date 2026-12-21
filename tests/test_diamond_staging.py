import csv
import gzip
import random
import shutil
import subprocess
import tarfile

import pytest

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
    args = ["-c", str(INTEGRATION / "orthogroups.config"), "--inputs", str(tmp_path), "--keep_diamond_pairs", "true"]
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

    for directory in ["species_tree_og_fas", "gene_tree_og_fas", "family_maps"]:
        assert not (results / "orthofinder" / directory).exists()
    assert (results / "orthofinder/complete_dataset/Results_Inflation_1.5/Orthogroups/Orthogroups.tsv").is_file()
    prep = results / "orthofinder/prep"
    assert not list(prep.glob("*.fa"))
    assert len(list(prep.rglob("*.dmnd"))) == len(species)
    clustering, = [p.parent for p in (tmp_path / "work").glob("*/*/.command.sh")
                   if "Expand one archive per query" in p.read_text()]
    assert not list(clustering.glob("*.dmnd"))

    table, = (results / "orthofinder/mcl").rglob("Orthogroups.tsv")
    memberships = {frozenset(row.split("\t")[1:]) for row in table.read_text().splitlines()[1:]}
    assert memberships == {frozenset(f"{name}_{i}" for name in species) for i in range(4)}
    stamps = {p: p.stat().st_mtime_ns for p in [*pairs, *bundles, table]}
    log = invoke(tmp_path, "orthogroups.nf", results, [*args, "-resume"])
    assert "Submitted process" not in log
    assert stamps == {p: p.stat().st_mtime_ns for p in stamps}

    # A partial directory can still satisfy Nextflow's storeDir check. Never
    # release families from that directory until the missing member is restored.
    family_map = next((results / "orthofinder/mcl/family_maps").glob("*_map.link"))
    saved = tmp_path / family_map.name
    family_map.rename(saved)
    with pytest.raises(AssertionError, match="Incomplete OrthoFinder output"):
        invoke(tmp_path, "orthogroups.nf", results, [*args, "-resume"])
    saved.rename(family_map)
    log = invoke(tmp_path, "orthogroups.nf", results, [*args, "-resume"])
    assert "Submitted process" not in log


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
        assert not list((root / "diamond_pending").rglob("*.txt.gz"))
        route = dataset.removesuffix("_dataset")
        for i in range(len(species)):
            with tarfile.open(results / "blast_bundles" / f"BlastBundle_{route}_{i}.tar") as archive:
                for j in range(len(species)):
                    hits = archive.extractfile(f"{prefix}{i}_{j}.txt.gz").read()
                    rows = gzip.decompress(hits).decode().splitlines()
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


@CONTAINER_TESTS
def test_query_checkpoint_overlap_and_partial_recovery(tmp_path):
    write_proteomes(tmp_path)
    results = tmp_path / "results"
    options = ["-c", str(INTEGRATION / "orthogroups.config"), "--inputs", str(tmp_path)]
    gate = tmp_path / "interrupt.config"
    gate.write_text("""
process {
    withName: 'DIAMOND_BLASTP' {
        errorStrategy = 'finish'
        beforeScript = {
            if (fasta.simpleName != 'Species1' || db.simpleName != 'diamondDBSpecies2') return 'true'
            return '''
            for i in {1..90}; do
                if [[ -s /fixture/results/blast_bundles/BlastBundle_complete_0.ready &&
                      -s /fixture/results/blast_bundles/BlastBundle_complete_2.ready &&
                      -s /fixture/results/diamond_pending/MAP_DIGEST/complete_1/Blast1_0.txt.gz &&
                      -s /fixture/results/diamond_pending/MAP_DIGEST/complete_1/Blast1_1.txt.gz ]]; then
                    echo "Injected interruption after other queries were bundled" >&2
                    exit 88
                fi
                sleep 1
            done
            exit 89
            '''.replace('MAP_DIGEST', species_context.signature)
        }
    }
}
""".replace("/fixture/results", str(results)))
    with pytest.raises(AssertionError, match="Injected interruption"):
        invoke(tmp_path, "orthogroups.nf", results, [*options, "-c", str(gate)])

    bundles = results / "blast_bundles"
    signature = (bundles / "BlastBundle_complete_0.ready").read_text().split()[0]
    pending = results / "diamond_pending" / signature
    first = bundles / "BlastBundle_complete_0.tar"
    stamp = first.stat().st_mtime_ns
    # Save only interrupted searches to exercise a partial rebuild after renumbering.
    rebuilt = tmp_path / "rebuilt"
    shutil.copytree(pending / "complete_1", rebuilt / "diamond_pending" / signature / "complete_1")
    # Old development runs also left unsigned numeric filenames.
    shutil.copytree(pending / "complete_1", rebuilt / "diamond_pending" / "complete_1")
    # Recreate the state left by an interruption partway through cleanup.
    leftover = pending / "complete_0/Blast0_1.txt.gz"
    leftover.parent.mkdir(exist_ok=True)
    with tarfile.open(first) as archive:
        leftover.write_bytes(archive.extractfile(leftover.name).read())

    log = invoke(tmp_path, "orthogroups.nf", results, [*options, "-resume"])
    submitted = [line for line in log.splitlines() if "Submitted process" in line]
    searches = [line for line in submitted if ":DIAMOND_BLASTP " in line]
    assert len(searches) == 1 and "Beta_vs_Gamma" in searches[0]
    assert not list(pending.rglob("*.txt.gz"))
    assert first.stat().st_mtime_ns == stamp

    # A tar without its receipt cannot stand in for an unfinished query.
    receipt = bundles / "BlastBundle_complete_0.ready"
    receipt.unlink()
    with tarfile.open(first) as archive:
        for member in archive.getmembers():
            path = pending / "complete_0" / member.name
            path.parent.mkdir(exist_ok=True)
            path.write_bytes(archive.extractfile(member).read())
    log = invoke(tmp_path, "orthogroups.nf", results, options)
    submitted = [line for line in log.splitlines() if "Submitted process" in line]
    assert len(submitted) == 1 and "BUNDLE_BLAST_RESULTS (complete_0)" in submitted[0]
    assert receipt.exists() and not list(pending.rglob("*.txt.gz"))

    # Reverse the protein order so genuine Alpha-vs-Aardvark hits differ
    # from stale Beta-vs-Alpha hits despite their identical numeric filename.
    sequences = (tmp_path / "Alpha.fa").read_text().splitlines()[1::2]
    (tmp_path / "Aardvark.fa").write_text("".join(
        f">Aardvark_{i}\n{seq}\n" for i, seq in enumerate(reversed(sequences))
    ))
    (tmp_path / "Aardvark.protein_map.tsv").write_text(
        "species\tcanonical_protein_id\n" + "".join(f"Aardvark\tAardvark_{i}\n" for i in range(4))
    )
    with (tmp_path / "samples.csv").open("a") as handle:
        handle.write("Aardvark\n")

    log = invoke(tmp_path, "orthogroups.nf", rebuilt, options)
    searches = [line for line in log.splitlines() if "Submitted process" in line and ":DIAMOND_BLASTP " in line]
    assert len(searches) == 16
    clean = tmp_path / "clean"
    invoke(tmp_path, "orthogroups.nf", clean, options)
    for i in range(4):
        bundle = f"blast_bundles/BlastBundle_complete_{i}.tar"
        with tarfile.open(rebuilt / bundle) as actual, tarfile.open(clean / bundle) as expected:
            for j in range(4):
                member = f"Blast{i}_{j}.txt.gz"
                hits = gzip.decompress(actual.extractfile(member).read())
                assert hits == gzip.decompress(expected.extractfile(member).read())
                if (i, j) == (1, 0):
                    pairs = {tuple(row.split()[:2]) for row in hits.decode().splitlines()}
                    assert pairs == {(f"1_{k}", f"0_{3-k}") for k in range(4)}
    rebuilt_table, = (rebuilt / "orthofinder/mcl").rglob("Orthogroups.tsv")
    clean_table, = (clean / "orthofinder/mcl").rglob("Orthogroups.tsv")
    assert rebuilt_table.read_bytes() == clean_table.read_bytes()


def bundle_members(results):
    """Raw bytes of every search result in the bundles, by file name."""
    members = {}
    for bundle in sorted((results / "blast_bundles").glob("BlastBundle_*.tar")):
        with tarfile.open(bundle) as archive:
            for member in archive.getmembers():
                members[member.name] = archive.extractfile(member).read()
    return members


def hits(members):
    return {name: gzip.decompress(data) for name, data in members.items()}


def search_jobs(work):
    return [p.parent for p in work.glob("*/*/.command.sh") if "--query " in p.read_text() and "--db " in p.read_text()]


@CONTAINER_TESTS
def test_grouped_searches_match_one_job_per_pair(tmp_path):
    write_proteomes(tmp_path)
    args = ["-c", str(INTEGRATION / "orthogroups.config"), "--inputs", str(tmp_path)]
    single, grouped = tmp_path / "single", tmp_path / "grouped"
    for launch in (single, grouped):
        launch.mkdir()
    invoke(single, "orthogroups.nf", single / "results", args)
    invoke(grouped, "orthogroups.nf", grouped / "results", [*args, "--diamond_targets_per_job", "2"])
    assert len(search_jobs(single / "work")) == 9
    # Three query species, each searched against three targets in groups of 2 and 1.
    jobs = search_jobs(grouped / "work")
    assert len(jobs) == 6
    assert sorted(p.read_text().count("--db ") for p in (job / ".command.sh" for job in jobs)) == [1, 1, 1, 2, 2, 2]
    expected = hits(bundle_members(single / "results"))
    assert len(expected) == 9 and hits(bundle_members(grouped / "results")) == expected
    assert not list((grouped / "results/diamond_pending").rglob("*.txt.gz"))

    # An interrupted query: its bundle is missing and two of its three searches were checkpointed.
    results = grouped / "results"
    finished = bundle_members(results)
    for path in results.glob("blast_bundles/BlastBundle_complete_1.*"):
        path.unlink()
    signature = (results / "blast_bundles/BlastBundle_complete_0.ready").read_text().split()[0]
    checkpoint = results / "diamond_pending" / signature / "complete_1"
    checkpoint.mkdir(parents=True)
    for name in ("Blast1_0.txt.gz", "Blast1_2.txt.gz"):
        (checkpoint / name).write_bytes(finished[name])
    relaunch = grouped / "relaunch"
    relaunch.mkdir()
    invoke(relaunch, "orthogroups.nf", results, [*args, "--diamond_targets_per_job", "2"])
    jobs = search_jobs(relaunch / "work")
    assert len(jobs) == 1 and (jobs[0] / ".command.sh").read_text().count("--db ") == 1
    assert "--db diamondDBSpecies1.dmnd" in (jobs[0] / ".command.sh").read_text()
    assert hits(bundle_members(results)) == expected
    assert not checkpoint.exists()


def write_related_proteomes(directory, species, seed=31, families=40):
    """Distinct proteomes per species, each a mutated copy of shared ancestors, so searches find hits.

    OrthoFinder fits bit score against the product of query and hit lengths for every species
    pair before clustering, so the ancestors vary in length and there are enough of them for
    that fit and for MCL to recover one orthogroup per ancestor.
    """
    rng = random.Random(seed)
    ancestors = ["".join(rng.choices("ACDEFGHIKLMNPQRSTVWY", k=rng.randint(80, 400))) for _ in range(families)]
    directory.mkdir()
    for name in species:
        rng_species = random.Random(f"{seed}-{name}")
        proteins = ["".join(a if rng_species.random() > 0.08 else rng_species.choice("ACDEFGHIKLMNPQRSTVWY")
                            for a in ancestor) for ancestor in ancestors]
        (directory / f"{name}.fa").write_text("".join(f">{name}_{i}\n{seq}\n" for i, seq in enumerate(proteins)))
        (directory / f"{name}.protein_map.tsv").write_text(
            "species\tcanonical_protein_id\n" + "".join(f"{name}\t{name}_{i}\n" for i in range(families)))
    (directory / "samples.csv").write_text("species\n" + "\n".join(species) + "\n")


def searched_pairs(work):
    return sum((job / ".command.sh").read_text().count("--db ") for job in search_jobs(work))


@CONTAINER_TESTS
def test_search_cache_reuses_pairs_after_species_are_renumbered(tmp_path):
    three, four = tmp_path / "three_species", tmp_path / "four_species"
    write_related_proteomes(three, ["Alpha", "Beta", "Gamma"])
    # Aardvark sorts first, so every species from the first run gets a new number.
    write_related_proteomes(four, ["Aardvark", "Alpha", "Beta", "Gamma"])
    cache = tmp_path / "search_cache"
    config = ["-c", str(INTEGRATION / "orthogroups.config")]
    runs, stored = {}, {}
    for name, inputs, extra in [("first", three, ["--diamond_search_cache", str(cache)]),
                                ("added", four, ["--diamond_search_cache", str(cache)]),
                                ("again", four, ["--diamond_search_cache", str(cache)]),
                                ("fresh", four, [])]:
        launch = tmp_path / name
        launch.mkdir()
        invoke(launch, "orthogroups.nf", launch / "results", [*config, "--inputs", str(inputs), *extra])
        runs[name] = launch
        stored[name] = len(list(cache.glob("v1/*/*.txt.gz")))
    assert searched_pairs(runs["first"] / "work") == 9
    assert stored["first"] == 9
    # Only the 7 pairs with the new species are searched; the other 9 come from the cache.
    assert searched_pairs(runs["added"] / "work") == 7
    assert stored["added"] == 16
    assert searched_pairs(runs["again"] / "work") == 0
    assert stored["again"] == stored["fresh"] == 16
    assert searched_pairs(runs["fresh"] / "work") == 16
    expected = hits(bundle_members(runs["fresh"] / "results"))
    assert len(expected) == 16 and any(expected.values())
    for name in ("added", "again"):
        assert hits(bundle_members(runs[name] / "results")) == expected
        table, = (runs[name] / "results/orthofinder/mcl").rglob("Orthogroups.tsv")
        reference, = (runs["fresh"] / "results/orthofinder/mcl").rglob("Orthogroups.tsv")
        assert table.read_text() == reference.read_text()


@CONTAINER_TESTS
def test_diamond_hits_do_not_depend_on_thread_count(tmp_path):
    """Cache keys leave out the thread count, which changes with retries; check that is safe."""
    inputs = tmp_path / "inputs"
    write_related_proteomes(inputs, ["Alpha", "Beta"])
    image = "quay.io/biocontainers/diamond:2.0.15--hb97b32f_0"
    def diamond(*args):
        subprocess.run(["docker", "run", "--rm", "--platform", "linux/amd64", "-v", f"{inputs}:/data", "-w", "/data",
                        image, "diamond", *args], check=True, capture_output=True)
    diamond("makedb", "--in", "Beta.fa", "--db", "Beta")
    for threads in ("1", "4"):
        diamond("blastp", "--query", "Alpha.fa", "--db", "Beta", "--out", f"hits{threads}.txt", "--outfmt", "6",
                "--threads", threads, "--ultra-sensitive")
    assert (inputs / "hits1.txt").read_text() == (inputs / "hits4.txt").read_text()
    assert (inputs / "hits1.txt").read_text().strip()
