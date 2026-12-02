from pathlib import Path
import sys
from unittest.mock import Mock

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
import build_reference_chronogram as reference


@pytest.mark.parametrize("matches,expected", [(["10088"], "10088"), (["1", "2"], None)])
def test_genus_requires_one_ranked_match(monkeypatch, tmp_path, matches, expected):
    monkeypatch.setattr(reference, "NCBI_RATE_LIMIT", 0)
    replies = [{"IdList": matches, "Count": len(matches)}]
    if expected:
        replies.append([{"TaxId": expected, "Rank": "genus", "LineageEx": [{"TaxId": "9989"}]}])
    request = Mock(side_effect=replies)
    monkeypatch.setattr(reference, "taxonomy_request", request)
    cache = {"Mus": "862507", "genus:Mus": "10088"}  # old caches lack the lineage
    result = reference.ncbi_taxid_lookup("Mus", "test@example.org", cache, tmp_path / "ids", genus=True)
    assert result["taxid"] == expected
    if expected:
        assert result["lineage_taxids"] == ["9989", expected]
    assert request.call_args_list[0].kwargs["term"] == '"Mus"[Scientific Name] AND genus[Rank]'


def test_pair_records_actual_source_and_propagates_service_errors(monkeypatch):
    species = {"Mus musculus": "10090", "Rattus norvegicus": "10116"}
    genera = {"Mus musculus": "10088", "Rattus norvegicus": "10114"}
    lineages = {sp: {tid, genera[sp], "9989"} for sp, tid in species.items()}
    estimate = {"age_mya": 19.4, "returned_taxids": ["10088", "10114"]}
    query = Mock(side_effect=[None, estimate])
    monkeypatch.setattr(reference, "query_timetree", query)
    key, record = reference.query_timetree_pair(*species, species, genera, lineages, {})
    assert record == {"source": "genus", "taxids": ["10088", "10114"], **estimate}
    query.side_effect = OSError("service unavailable")
    with pytest.raises(OSError, match="service unavailable"):
        reference.query_timetree_pair(*species, species, genera, lineages, {key: record})


def test_species_identity_and_lineage():
    genus = dict(TaxId="7652", ScientificName="Lytechinus", Rank="genus")
    species = dict(TaxId="7653", ScientificName="Lytechinus pictus", Rank="species")
    record = dict(species, LineageEx=[genus], OtherNames={"Synonym": ["Psammechinus pictus"],
                                                          "CommonName": ["painted urchin"]})
    strain = dict(TaxId="sample", ScientificName="Lytechinus pictus sample", Rank="no rank",
                  LineageEx=[genus, species])
    r = reference.resolve_species
    assert r("Lytechinus pictus", [genus, record])["taxid"] == "7653"
    assert r("Psammechinus pictus", [record])["status"] == "synonym"
    assert r("Lytechinus pictus sample", [strain])["scientific_name"] == "Lytechinus pictus"
    assert r("painted urchin", [record])["status"] == "no_scientific_match"
    assert r("Lytechinus", [genus])["status"] == "wrong_rank"
    assert r("Lytechinus pictus", [record, dict(record, TaxId="other")])["status"] == "ambiguous"


def test_species_lookup_rechecks_legacy_entry(monkeypatch, tmp_path):
    search = {"IdList": ["7653"], "Count": "1"}
    fetch = [{"TaxId": "7653", "ScientificName": "Lytechinus pictus", "Rank": "species"}]
    request = Mock(side_effect=[search, fetch])
    monkeypatch.setattr(reference, "taxonomy_request", request)
    cache = {"Lytechinus pictus": "123", "species-v2:Lytechinus pictus": {"taxid": "7653"}}
    for _ in range(2):
        result = reference.ncbi_taxid_lookup("Lytechinus pictus", "test@example.org", cache, tmp_path/"ids")
        assert result["taxid"] == "7653"
    assert request.call_count == 2


def test_pairwise_records_returned_taxa(monkeypatch):
    from io import BytesIO
    body = b"taxon_a_id,taxon_b_id,precomputed_age\n31185,9606,626.57\n"
    monkeypatch.setattr(reference, "urlopen", lambda *a, **kw: BytesIO(body))
    assert reference.query_timetree("7653", "9606") == {
        "age_mya": 626.57, "returned_taxids": ["31185", "9606"]
    }


@pytest.mark.parametrize("cached", [False, True])
@pytest.mark.parametrize("returned,allowed", [
    (["genusB", "speciesA"], True), (["family", "genusA"], False),
    (["genusA", "family"], False), (["family", "family"], False),
])
def test_substitutions_on_distinct_lineages(monkeypatch, cached, returned, allowed):
    species = {"A": "speciesA", "B": "speciesB"}
    genera = {"A": "genusA", "B": "genusB"}
    lineages = {sp: {taxid, genera[sp], "family"} for sp, taxid in species.items()}
    estimate = {"returned_taxids": returned, "age_mya": 12}
    prior = {"source": "species", "taxids": list(species.values()), **estimate}
    query = Mock(return_value=estimate)
    monkeypatch.setattr(reference, "query_timetree", query)
    _, record = reference.query_timetree_pair("B", "A", species, genera, lineages,
                                              {"A|B": prior} if cached else {})
    assert query.call_count == int(not cached)
    assert record["returned_taxids"] == returned
    if allowed:
        assert record == prior
    else:
        assert record["age_mya"] is None
        assert record["reason"] == "overlapping_returned_taxa"


def test_genus_only_proxy_cannot_span_both_genera(monkeypatch):
    species = {"A": "speciesA"}
    genera = {"A": "genusA", "B": "genusB"}
    lineages = {"A": {"speciesA", "genusA", "family"}, "B": {"genusB", "family"}}
    query = Mock(return_value={"returned_taxids": ["genusB", "family"], "age_mya": 12})
    monkeypatch.setattr(reference, "query_timetree", query)
    _, record = reference.query_timetree_pair("A", "B", species, genera, lineages, {})
    query.assert_called_once_with("genusA", "genusB")
    assert record["query_level"] == "genus"
    assert record["age_mya"] is None
