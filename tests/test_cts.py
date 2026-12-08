from __future__ import annotations

from json import dumps

import pytest

from moleculeresolver import MoleculeResolver


def _match(query, query_type, cid, smiles, name):
    return {
        "query": query,
        "query_type": query_type,
        "found_match": True,
        "match_level": "Exact",
        "matches": [
            {
                "identifier": cid,
                "smiles": smiles,
                "compound_name": name,
            }
        ],
        "error_message": "",
    }


def _no_match(query, query_type):
    return {
        "query": query,
        "query_type": query_type,
        "found_match": False,
        "match_level": "",
        "matches": None,
        "error_message": "No compound found",
    }


# recorded from https://cts-lite.metabolomics.us/match on 2026-10-21
RESPONSES = {
    "CCO": _match("CCO", "smiles", "702", "CCO", "Ethanol"),
    "OCS": _match("OCS", "converted_smiles", "13737095", "C(O)S", "Sulfanylmethanol"),
    "CO": _match("CO", "formula", "281", "[C-]#[O+]", "Carbon monoxide"),
    "CCl4": _match("CCl4", "formula", "5943", "C(Cl)(Cl)(Cl)Cl", "Carbon Tetrachloride"),
    "962": _match("962", "pubchem_id", "962", "O", "Water"),
    "64-17-5": _match("64-17-5", "cas", "702", "CCO", "Ethanol"),
    "citric acid": _match("citric acid", "name", "311", "C(C(=O)O)C(CC(=O)O)(C(=O)O)O", "Citric acid"),
}


@pytest.fixture(autouse=True)
def skip_java_detection(monkeypatch):
    monkeypatch.setattr(MoleculeResolver, "get_java_path", lambda self: None)


@pytest.fixture
def mr(monkeypatch):
    mr = MoleculeResolver()
    requests_sent = []

    def fake_request(url, json=None, **_):
        queries = json["queries"]
        requests_sent.append((url, queries))
        return dumps([RESPONSES[q] for q in queries])

    monkeypatch.setattr(mr, "_resilient_request", fake_request)
    mr.requests_sent = requests_sent
    return mr


def test_cts_supported_modes():
    mr = MoleculeResolver()
    assert mr.supported_modes_by_services["cts"] == [
        "smiles",
        "inchi",
        "inchikey",
        "formula",
        "cid",
        "name",
        "cas",
    ]
    assert "cts" in mr._available_services_with_batch_capabilities


def test_cts_lite_accepts_matching_query_types(mr):
    results = mr._get_molecules_from_CTS_lite(["CCO", "OCS"], "smiles")

    assert results[0][0].SMILES == "CCO"
    assert results[0][0].mode == "smiles"
    assert results[0][0].additional_information == "pubchem cid: 702"
    assert results[1][0].SMILES == "C(O)S"
    assert "inchikey calculated from smiles" in results[1][0].additional_information
    assert "first_block_matches=false" in mr.requests_sent[0][0]
    assert "top_hit_only=true" in mr.requests_sent[0][0]
    assert "query_type=smiles" in mr.requests_sent[0][0]


def test_cts_lite_forces_formula_type(mr):
    results = mr._get_molecules_from_CTS_lite(["CO", "CCl4"], "formula")

    assert results[0][0].SMILES == "[C-]#[O+]"
    assert results[1][0].SMILES == "C(Cl)(Cl)(Cl)Cl"
    assert "query_type=formula" in mr.requests_sent[0][0]


def test_cts_lite_sends_names_with_spaces_as_array(mr):
    results = mr._get_molecules_from_CTS_lite(["citric acid", ""], "name")

    assert results[0][0].identifier == "citric acid"
    assert results[1] is None
    assert mr.requests_sent[0][1] == ["citric acid"]
    assert "query_type=name" in mr.requests_sent[0][0]


@pytest.mark.parametrize(("mode", "query", "expected_type"), [
    ("cas", "64-17-5", "cas"), ("cid", "962", "pubchem_id"),
])
def test_cts_lite_maps_query_types(mr, mode, query, expected_type):
    assert mr._get_molecules_from_CTS_lite([query], mode)[0]
    assert f"query_type={expected_type}" in mr.requests_sent[0][0]


def test_cts_lite_uses_only_first_match(mr, monkeypatch):
    response = _match("CCO", "smiles", "702", "CCO", "Ethanol")
    response["matches"].append(_match("CCO", "smiles", "887", "CO", "Methanol")["matches"][0])
    monkeypatch.setattr(mr, "_resilient_request", lambda *_, **__: dumps([response]))
    result = mr._get_molecules_from_CTS_lite(["CCO"], "smiles")
    assert len(result[0]) == 1
    assert result[0][0].SMILES == "CCO"


def test_cts_batchmode_splits_into_batches(mr, monkeypatch):
    calls = []

    def fake_batch(identifiers, mode):
        calls.append(list(identifiers))
        return [None] * len(identifiers)

    monkeypatch.setattr(mr, "get_molecules_from_CTS_batchmode", fake_batch)

    identifiers = [[str(i)] for i in range(2500)]
    mr.get_molecules_using_batchmode_from(
        identifiers, [["cid"]] * len(identifiers), "cts"
    )

    assert [len(c) for c in calls] == [1000, 1000, 500]


def test_cts_lite_raises_on_result_count_mismatch(mr, monkeypatch):
    monkeypatch.setattr(
        mr, "_resilient_request", lambda *_, **__: dumps([RESPONSES["CCO"]])
    )

    with pytest.raises(RuntimeError):
        mr._get_molecules_from_CTS_lite(["CCO", "962"], "smiles")
