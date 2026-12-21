"""Exercise both family tracks with the release container and existing downstream tools."""
import json

import pytest
from container_helpers import CONTAINER_TESTS, INTEGRATION, invoke

pytestmark = CONTAINER_TESTS


@pytest.mark.parametrize('trimmer', ['clipkit', 'cialign', 'none'])
def test_alignment_tracks(tmp_path, trimmer):
    fixtures = tmp_path / 'families'
    fixtures.mkdir()
    sequences = (INTEGRATION / 'fixtures/OGwitch.fa').read_text().splitlines()[1::2]
    for family, count in [('OGbackbone', 8), ('OGquery', 16), ('OGfallback', 8), ('OGsmallfallback', 6)]:
        with (fixtures / f'{family}.fa').open('w') as fasta, (fixtures / f'{family}.map.link').open('w') as mapping:
            for i in range(count):
                species = f'S{i}'
                sequence = sequences[i % len(sequences)]
                if family == 'OGquery' and i == count - 1:
                    sequence = sequence[:20]
                fasta.write(f'>{species}_p\n{sequence}\n')
                mapping.write(f'{species}_p\t{species}\n')
    out = tmp_path / 'out'
    args = ['-c', str(INTEGRATION / 'alignment.config'), '--fixtures', str(fixtures),
            '--aligner', 'auto', '--align_tier1_max', '6', '--msa_trimmer', trimmer]
    invoke(tmp_path, 'alignments.nf', out, args)
    fallbacks = {'OGsmallfallback': 'MAFFT', 'OGfallback': 'NT-MAGUS-EMMA'}
    for family in ('OGbackbone', 'OGquery', *fallbacks):
        original = out / 'alignments/original'
        suffix = 'famsa' if family in fallbacks else 'emma'
        aligned = (original / f'{family}_{suffix}.fa').read_text().splitlines()
        expected = (fixtures / f'{family}.fa').read_text().splitlines()
        assert sorted(x for x in aligned if x.startswith('>')) == sorted(x for x in expected if x.startswith('>'))
        assert (original / f'species_protein_maps/{family}_map.link').read_bytes() == (fixtures / f'{family}.map.link').read_bytes()
        assert (out / f'gene_family_trees/reconciliation_ready/{family}_reconciliation_ready.newick').stat().st_size
    query_report = json.loads((original / 'OGquery_emma.json').read_text())
    assert not query_report['prefilter']['enabled']
    if query_report['insertion_only_columns'] > 0:
        assert (original / 'OGquery_emma_full.fa.gz').stat().st_size
    if trimmer == 'cialign':
        for family in ('OGbackbone_emma', 'OGsmallfallback_famsa'):
            assert (out / f'alignments/trimmed/removed_sites/{family}_removed.txt').is_file()
            assert (out / f'alignments/trimmed/log_files/{family}_log.txt').is_file()
    report = (out / 'alignments/famsa_fallbacks.tsv').read_text().splitlines()
    assert report[0] == 'family\tprimary_aligner\treason'
    events = []
    for family, aligner in fallbacks.items():
        event = f"{family}\t{aligner}\tfailed after 2 attempt(s), exit 42"
        assert (out / f"alignments/fallback_events/{family}.tsv").read_text().strip() == event
        events.append(event)
    assert sorted(report[1:]) == sorted(events)
    repeated = invoke(tmp_path, 'alignments.nf', out, [*args, '-resume'])
    assert 'Submitted process' not in repeated
    assert (out / 'alignments/famsa_fallbacks.tsv').read_text().splitlines() == report

    fresh = tmp_path / 'new_launch'
    fresh.mkdir()
    paths = [p for p in (out / 'alignments').rglob('*') if p.is_file() and p.name != 'famsa_fallbacks.tsv']
    previous = {p: p.stat().st_mtime_ns for p in paths}
    relaunched = invoke(fresh, 'alignments.nf', out, args)
    assert 'Submitted process' not in relaunched
    assert {p: p.stat().st_mtime_ns for p in paths} == previous
    assert (out / 'alignments/famsa_fallbacks.tsv').read_text().splitlines() == report

    if trimmer == 'clipkit':
        # Incomplete stage-out must never put a newly generated MSA under a stored tree.
        missing = out / 'alignments/trimmed/species_protein_maps/OGbackbone_emma_map.link'
        missing.unlink()
        with pytest.raises(AssertionError, match='Incomplete alignment outputs for OGbackbone'):
            invoke(fresh, 'alignments.nf', out, args)
        # An interruption before tree inference only needs the incomplete family rebuilt.
        for path in (out / 'gene_family_trees').rglob('OGbackbone*'):
            if path.is_file():
                path.unlink()
        recovered = invoke(fresh, 'alignments.nf', out, args)
        submitted = [line for line in recovered.splitlines() if 'Submitted process' in line]
        assert any('NT_MAGUS_EMMA (OGbackbone)' in line for line in submitted)
        assert all('(OGbackbone)' in line for line in submitted)
        assert missing.stat().st_size


@pytest.mark.parametrize('mode,largest_method', [('auto', 'emma'), ('adaptive', 'famsa')])
def test_size_boundaries(tmp_path, mode, largest_method):
    fixtures = tmp_path / 'families'
    fixtures.mkdir()
    source = (INTEGRATION / 'fixtures/OGwitch.fa').read_text()
    ids = [line[1:] for line in source.splitlines() if line.startswith('>')]
    mapping = ''.join(f"{gene}\t{gene.split('_')[0]}\n" for gene in ids)
    tiers = {200: 'linsi', 201: 'emma', 50000: 'emma', 50001: largest_method}
    for count in tiers:
        (fixtures / f'Size{count}.fa').write_text(source)
        (fixtures / f'Size{count}.map.link').write_text(mapping)
    out = tmp_path / 'out'
    args = ['-c', str(INTEGRATION / 'alignment.config'), '--fixtures', str(fixtures),
            '--aligner', mode, '--mafft_mode', 'linsi', '--msa_trimmer', 'none']
    invoke(tmp_path, 'alignments.nf', out, args)
    for count, method in tiers.items():
        assert (out / f'alignments/original/Size{count}_{method}.fa').stat().st_size
    relaunch = tmp_path / 'plain_relaunch'
    relaunch.mkdir()
    assert 'Submitted process' not in invoke(relaunch, 'alignments.nf', out, args)
    assert (out / 'alignments/famsa_fallbacks.tsv').read_text().splitlines() == ['family\tprimary_aligner\treason']


def test_emma_memory_requests(tmp_path):
    import subprocess

    config = tmp_path / "resources.config"
    config.write_text("executor.memory = '128 GB'\nexecutor.cpus = 16\n")
    result = subprocess.run(
        ["nextflow", "-C", f"{INTEGRATION.parents[1] / 'nextflow.config'},{config}",
         "run", str(INTEGRATION / "emma_resources.nf"), "-ansi-log", "false",
         "--max_cpus", "16", "--max_memory", "64 GB", "--outdir", str(tmp_path / "out"),
         "--custom_config_base", str(tmp_path / "offline")],
        cwd=tmp_path, capture_output=True, text=True, timeout=180,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    requests = {line for line in result.stdout.splitlines() if line.startswith("request ")}
    assert requests == {
        "request small 1 4096", "request long 2 24576", "request medium 1 30720",
        "request large 1 61440", "request capped 1 65536", "request extreme 1 48128",
    }


def test_immediate_fallback_does_not_wait_for_the_tier(tmp_path):
    """A failed MAFFT family reaches FAMSA before a slow MAFFT family finishes, with the same results."""
    import csv

    fixtures = tmp_path / 'families'
    fixtures.mkdir()
    sequences = (INTEGRATION / 'fixtures/OGwitch.fa').read_text().splitlines()[1::2]
    for family in ('OGfails', 'OGslow', 'OGquick'):
        with (fixtures / f'{family}.fa').open('w') as fasta, (fixtures / f'{family}.map.link').open('w') as mapping:
            for i in range(6):
                fasta.write(f'>S{i}_p\n{sequences[i % len(sequences)]}\n')
                mapping.write(f'S{i}_p\tS{i}\n')
    # A real MAFFT failure inside the container on both attempts, and a primary job that takes 40 s.
    timing = tmp_path / 'timing.config'
    timing.write_text("""
        process {
            withName: 'MAFFT_TIER1' {
                containerOptions = { task.tag == 'OGfails' ? '-e MAFFT_BINARIES=/nonexistent' : '' }
                beforeScript = { task.tag == 'OGslow' ? 'sleep 40' : 'true' }
            }
        }
        trace.fields = 'name,tag,status,exit,submit,start,complete'
        trace.raw = true
    """)
    runs = {}
    for mode, extra in (('waits', []), ('immediate', ['--immediate_fallback'])):
        launch = tmp_path / mode
        launch.mkdir()
        out = launch / 'out'
        args = ['-c', str(INTEGRATION / 'alignment.config'), '-c', str(timing), '--fixtures', str(fixtures),
                '--aligner', 'auto', '--align_tier1_max', '6', '--msa_trimmer', 'none',
                '-with-trace', str(launch / 'trace.tsv'), *extra]
        invoke(launch, 'alignments.nf', out, args)
        with (launch / 'trace.tsv').open() as handle:
            rows = {row['name'].split(':')[-1]: row for row in csv.DictReader(handle, delimiter='\t')
                    if row['status'] == 'COMPLETED'}
        runs[mode] = out, rows

    for mode, (out, rows) in runs.items():
        slow_done = int(rows['MAFFT_TIER1 (OGslow)']['complete'])
        fallback_start = int(rows['FAMSA_FALLBACK (OGfails)']['start'])
        if mode == 'immediate':
            assert fallback_start < slow_done
        else:
            assert fallback_start >= slow_done
        assert (out / 'alignments/fallback_events/OGfails.tsv').read_text() == \
            'OGfails\tMAFFT\tfailed after 2 attempt(s), exit 1\n'

    # Same published alignments, event and summary either way.
    waits, immediate = runs['waits'][0], runs['immediate'][0]
    published = sorted(p.relative_to(waits) for p in (waits / 'alignments').rglob('*') if p.is_file())
    assert published == sorted(p.relative_to(immediate) for p in (immediate / 'alignments').rglob('*') if p.is_file())
    assert all((waits / p).read_bytes() == (immediate / p).read_bytes() for p in published)
    assert (immediate / 'alignments/original/OGfails_famsa.fa').stat().st_size
    assert not (immediate / 'alignments/original/OGfails_linsi.fa').exists()
