"""Test the tree stage with existing family alignments and real container binaries."""
import csv
import re
import subprocess
import sys
from pathlib import Path

import pytest
from container_helpers import CONTAINER_TESTS, INTEGRATION, invoke

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
from prepare_reconciliation_tree import leaf_labels, parse_newick, walk

pytestmark = CONTAINER_TESTS


def test_fast_scheduling_uses_retained_dimensions(tmp_path):
    cases = tmp_path / 'cases.tsv'
    tier = {500: 1, 501: 2, 1000: 2, 1001: 4, 2000: 4, 2001: 8, 10000: 8, 10001: 12, 20000: 12}
    shapes = [(n, 100) for n in tier] + [(2000, 8000), (20000, 8000)]
    cases.write_text('family\tproteins\tcolumns\n' + ''.join(f'{n}x{w}\t{n}\t{w}\n' for n, w in shapes))
    for fixture in ('input.fa', 'map.tsv'):
        (tmp_path / fixture).touch()
    config = tmp_path / 'resources.config'
    # Inspect actual Nextflow requests without launching a large inference.
    config.write_text("""
        params.max_cpus = 16
        params.max_memory = '140 GB'
        executor.cpus = 32
        executor.memory = '400 GB'
        trace.fields = 'tag,cpus,memory,exit'
        trace.raw = true
        process.beforeScript = 'exit 42'
        process.errorStrategy = 'ignore'
    """)
    trace = tmp_path / 'trace.tsv'
    subprocess.run(['nextflow', 'run', str(INTEGRATION / 'iqtree_resources.nf'), '-c', str(config),
                    '--cases', str(cases), '--outdir', str(tmp_path / 'results'), '-with-trace', str(trace),
                    '-ansi-log', 'false'], cwd=tmp_path, check=True, timeout=240)
    with trace.open() as handle:
        measured = {r['tag']: (int(r['cpus']), int(r['memory']), int(r['exit'])) for r in csv.DictReader(handle, delimiter='\t')}
    for n, w in shapes:
        gib = min(140, max(2, 1 + (896*n*w + 32*n*n + 2**30 - 1) // 2**30))
        assert measured[f'{n}x{w}'] == (tier[n], gib * 2**30, 42)


def internal_splits(newick):
    tree = parse_newick(newick)
    leaves = frozenset(leaf_labels(tree))
    splits = set()
    for node in walk(tree):
        side = frozenset(leaf_labels(node))
        other = leaves - side
        if min(len(side), len(other)) >= 2:
            splits.add(frozenset((side, other)))
    return splits


@pytest.mark.parametrize('search', ['fast', 'adaptive'])
def test_supported_gene_trees_and_fallback(tmp_path, search):
    fixtures = tmp_path / 'families'
    fixtures.mkdir()
    out = tmp_path / 'out'
    stored = out / 'alignments/original'
    maps = stored / 'species_protein_maps'
    maps.mkdir(parents=True)
    alignment = (INTEGRATION / 'fixtures/OGwitch.fa').read_text()
    names = [line[1:] for line in alignment.splitlines() if line.startswith('>')]
    mapping = ''.join(f"{name}\t{name.split('_')[0]}\n" for name in names)
    families = ['OGbackbone', 'Size201', 'Size50000', 'Size50001', 'OGfailure']
    if search == 'fast':
        families.append('OGtimeout')
    for family in families:
        family_alignment = alignment
        if family == 'OGfailure':
            # Three identical proteins force FastTree to return a multifurcation.
            lines = alignment.splitlines()
            lines[3] = lines[5] = lines[1]
            family_alignment = '\n'.join(lines) + '\n'
        (fixtures / f'{family}.fa').write_text(family_alignment)
        (stored / f'{family}_famsa.fa').write_text(family_alignment)
        (fixtures / f'{family}.map.link').write_text(mapping)
        (maps / f'{family}_map.link').write_text(mapping)

    args = ['-c', str(INTEGRATION / 'gene_trees.config'), '--fixtures', str(fixtures), '--tree_search', search]
    metric = 'sh-alrt' if search == 'adaptive' else 'abayes'
    cutoff = 80 if metric == 'sh-alrt' else 85
    if metric == 'sh-alrt':
        args.extend(['--treerecs_support', metric])
    invoke(tmp_path, 'alignments.nf', out, args)
    trees = out / 'gene_family_trees'
    for family in families:
        prefix = f'{family}_famsa'
        direct_fasttree = search != 'fast' and family == 'Size50001'
        failed = family in ('OGfailure', 'OGtimeout')
        method = 'ft' if direct_fasttree or failed else 'iqt'
        original = (trees / 'original' / f'{prefix}_{method}.newick').read_text()
        ready = (trees / 'reconciliation_ready' / f'{family}_reconciliation_ready.newick').read_text()
        for tree in [original, ready]:
            assert sorted(re.findall(r'([A-H]_p):', tree)) == sorted(names)
        report = trees / 'original/reports' / f'{prefix}_{method}.iqtree'
        supports = re.findall(r'\)([\d.]+)/([\d.]+):', original)
        assert len(supports) == len(names) - 3
        assert all(0 <= float(a) <= 100 and 0 <= float(b) <= 1 for a, b in supports)
        assert 'SH-aLRT support (%) / aBayes support' in report.read_text()
        selected = (trees / 'reconciliation_ready' / f'{family}_treerecs_{metric}_t{cutoff}.newick').read_text()
        assert internal_splits(selected) == internal_splits(original)
        observed = [float(x) for x in re.findall(r'\)([\d.]+):', selected)]
        expected = [float(sh) if metric == 'sh-alrt' else 100 * float(ab) for sh, ab in supports]
        assert observed == pytest.approx(expected)
        assert '/' not in ready
        if method == 'ft':
            native = trees / 'original/fasttree_native' / f'{prefix}_ft.newick'
            native_splits = internal_splits(native.read_text())
            if family == 'OGfailure':
                assert native_splits < internal_splits(original)
            else:
                assert native_splits == internal_splits(original)
        event = trees / 'fallback_events' / f'{family}.tsv'
        assert event.exists() == failed
        if family == 'OGtimeout':
            assert '2147483647' not in event.read_text()
        if family == 'OGfailure':
            assert 'exit 42' in event.read_text()
    scripts = [p.read_text() for p in (tmp_path / 'work').glob('*/*/.command.sh')]
    for family in ('OGbackbone', 'Size201'):
        script, = [s for s in scripts if 'iqtree3 ' in s and f"-s '{family}_famsa.fa'" in s]
        fast = search != 'adaptive' or family == 'Size201'
        assert ('--fast' in script) == fast
        assert ('-nt 1 -mem' if fast else '-nt AUTO -ntmax 1 -mem') in script
    scored = [s for s in scripts if 'iqtree3 -te fixed.nwk' in s]
    assert scored and all('-nt AUTO -ntmax 1 -mem' in s for s in scored)
    assert 'Submitted process' not in invoke(tmp_path, 'alignments.nf', out, args)


def test_invalid_mapping_cannot_select_fasttree(tmp_path):
    fixtures = tmp_path / "families"
    fixtures.mkdir()
    out = tmp_path / "out"
    stored = out / "alignments/original"
    maps = stored / "species_protein_maps"
    maps.mkdir(parents=True)
    fasta = (INTEGRATION / "fixtures/OGwitch.fa").read_bytes()
    for path in [fixtures / "invalid.fa", stored / "invalid_famsa.fa"]:
        path.write_bytes(fasta)
    for path in [fixtures / "invalid.map.link", maps / "invalid_map.link"]:
        path.write_text("A_p\tA\n")
    args = ["-c", str(INTEGRATION / "gene_trees.config"), "--fixtures", str(fixtures)]
    with pytest.raises(AssertionError, match="exit status \\(65\\)"):
        invoke(tmp_path, "alignments.nf", out, args)
    assert not (out / "gene_family_trees/fallback_events/invalid.tsv").exists()
    assert not list((out / "gene_family_trees/original").glob("*.newick"))
