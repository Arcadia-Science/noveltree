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
    assert not json.loads((original / 'OGquery_emma.json').read_text())['prefilter']['enabled']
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
    invoke(tmp_path, 'alignments.nf', out, [
        '-c', str(INTEGRATION / 'alignment.config'), '--fixtures', str(fixtures),
        '--aligner', mode, '--mafft_mode', 'linsi', '--msa_trimmer', 'none',
    ])
    for count, method in tiers.items():
        assert (out / f'alignments/original/Size{count}_{method}.fa').stat().st_size
