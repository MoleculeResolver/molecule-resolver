"""Offline tests of the PubChem service with mocked PUG REST responses."""

from __future__ import annotations

from json import dumps

import pytest

from moleculeresolver import MoleculeResolver

ETHANOL_INCHI = "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3"


def _prop(label, name, value):
    return {"urn": {"label": label, "name": name}, "value": {"sval": value}}


def _compound(cid, smiles, inchi, iupac=None, smiles_name="Isomeric"):
    props = [_prop("InChI", "Standard", inchi)]
    if smiles is not None:
        props.append(_prop("SMILES", smiles_name, smiles))
    if iupac:
        props.append(_prop("IUPAC Name", "Preferred", iupac))
    return {"PC_Compounds": [{"id": {"id": {"cid": cid}}, "props": props}]}


ETHANOL = _compound(702, "CCO", ETHANOL_INCHI, iupac="ethanol")
ETHANOL_SYNONYMS = "ethanol\nethyl alcohol\n64-17-5\nAlcohol\nSCHEMBL7\nDTXSID9020584\n"


@pytest.fixture(autouse=True)
def skip_java_detection(monkeypatch):
    monkeypatch.setattr(MoleculeResolver, "get_java_path", lambda self: None)


@pytest.fixture
def mr(monkeypatch, tmp_path):
    with MoleculeResolver(molecule_cache_db_path=str(tmp_path / "cache.db")) as resolver:
        resolver.urls_requested = []
        resolver.responses = {}

        def fake_request(url, **_):
            resolver.urls_requested.append(url)
            for fragment, body in resolver.responses.items():
                if fragment in url:
                    if body is None or isinstance(body, str):
                        return body
                    return dumps(body)
            return None

        monkeypatch.setattr(resolver, "_resilient_request", fake_request)
        yield resolver


def test_name_lookup_returns_structure_cas_and_synonyms(mr):
    mr.responses = {"name/json?name=ethanol": ETHANOL, "cid/702/synonyms": ETHANOL_SYNONYMS}

    molecule = mr.get_molecule_from_pubchem("ethanol", "name")

    assert molecule.SMILES == "CCO"
    assert molecule.service == "pubchem"
    assert molecule.mode == "name"
    assert molecule.additional_information == 702
    assert molecule.CAS == ["64-17-5"]
    assert molecule.synonyms[0] == "ethanol"
    assert "ethyl alcohol" in molecule.synonyms
    assert not any("SCHEMBL" in s or "DTXSID" in s for s in molecule.synonyms)


def test_cas_is_searched_as_name(mr):
    mr.responses = {"name/json?name=64-17-5": ETHANOL, "cid/702/synonyms": ETHANOL_SYNONYMS}

    molecule = mr.get_molecule_from_pubchem("64-17-5", "cas")

    assert molecule.SMILES == "CCO"
    assert molecule.mode == "cas"
    assert mr.urls_requested[0].endswith("name/json?name=64-17-5")


def test_identifier_is_url_quoted(mr):
    mr.get_molecule_from_pubchem("N,N-dimethyl formamide", "name")
    assert mr.urls_requested[0].endswith("name/json?name=N%2CN-dimethyl%20formamide")


def test_not_found_is_cached(mr):
    assert mr.get_molecule_from_pubchem("no such molecule", "name") is None
    assert len(mr.urls_requested) == 1

    assert mr.get_molecule_from_pubchem("no such molecule", "name") is None
    assert len(mr.urls_requested) == 1  # answered from the cache


def test_found_molecule_is_cached(mr):
    mr.responses = {"name/json?name=ethanol": ETHANOL, "cid/702/synonyms": ETHANOL_SYNONYMS}
    first = mr.get_molecule_from_pubchem("ethanol", "name")
    requests_made = len(mr.urls_requested)

    second = mr.get_molecule_from_pubchem("ethanol", "name")

    assert len(mr.urls_requested) == requests_made
    assert second.SMILES == first.SMILES
    assert second.CAS == first.CAS


def test_required_formula_filters_out_wrong_structures(mr):
    mr.responses = {"name/json?name=ethanol": ETHANOL, "cid/702/synonyms": ETHANOL_SYNONYMS}
    assert mr.get_molecule_from_pubchem("ethanol", "name", required_formula="C3H8O") is None


def test_falls_back_to_the_InChI_structure(mr):
    broken = _compound(702, "C1CC", ETHANOL_INCHI)  # unparsable SMILES
    mr.responses = {"name/json?name=ethanol": broken, "cid/702/synonyms": ""}
    assert mr.get_molecule_from_pubchem("ethanol", "name").SMILES == "CCO"


def test_uses_absolute_SMILES_when_isomeric_is_missing(mr):
    compound = _compound(702, "CCO", ETHANOL_INCHI, smiles_name="Absolute")
    mr.responses = {"name/json?name=ethanol": compound, "cid/702/synonyms": ""}
    assert mr.get_molecule_from_pubchem("ethanol", "name").SMILES == "CCO"


def test_missing_synonyms_still_give_a_molecule(mr):
    mr.responses = {"name/json?name=ethanol": ETHANOL}  # synonym request fails
    molecule = mr.get_molecule_from_pubchem("ethanol", "name")
    assert molecule.SMILES == "CCO"
    assert molecule.synonyms == ["ethanol"]  # from the IUPAC name
    assert molecule.CAS == []


def test_formula_search_follows_the_listkey(mr):
    mr.responses = {
        "formula/C2H6O/json": {"Waiting": {"ListKey": "123"}},
        "listkey/123/cids": {"IdentifierList": {"CID": [702]}},
        "cid/json?cid=702": ETHANOL,
        "cid/702/synonyms": ETHANOL_SYNONYMS,
    }

    molecule = mr.get_molecule_from_pubchem("C2H6O", "formula")

    assert molecule.SMILES == "CCO"
    assert molecule.mode == "formula"
    assert mr.urls_requested[0].endswith("compound/formula/C2H6O/json")


def test_adapter_wraps_the_result(mr):
    mr.responses = {"name/json?name=ethanol": ETHANOL, "cid/702/synonyms": ETHANOL_SYNONYMS}
    adapter = mr._service_adapters.get("pubchem")

    result = adapter.resolve(mr, ["unknown", "ethanol"], ["name", "name"], None, None, None)

    assert result.molecule.SMILES == "CCO"
    assert result.identifier_used == "ethanol"
    assert result.additional_information == "pubchem id: 702"
    assert result.cas == {"64-17-5"}


def test_adapter_skips_unsupported_modes(mr):
    adapter = mr._service_adapters.get("pubchem")
    assert adapter.resolve_one(mr, "x", "unsupported", None, None, None) is None
    assert mr.urls_requested == []
