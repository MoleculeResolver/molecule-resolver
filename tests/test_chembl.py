from __future__ import annotations

from json import dumps

import pytest

from moleculeresolver import MoleculeResolver


def _entity(chembl_id, smiles, pref_name, synonyms=()):
    return {
        "molecule_chembl_id": chembl_id,
        "pref_name": pref_name,
        "molecule_structures": {"canonical_smiles": smiles} if smiles else None,
        "molecule_synonyms": [{"molecule_synonym": s} for s in synonyms],
    }


ASPIRIN = _entity(
    "CHEMBL25",
    "CC(=O)Oc1ccccc1C(=O)O",
    "ASPIRIN",
    ["Acetylsalicylic acid", "50-78-2", "Ecotrin"],
)
BIOLOGIC = _entity("CHEMBL1201", None, "SOMEPROTEIN")


@pytest.fixture(autouse=True)
def skip_java_detection(monkeypatch):
    monkeypatch.setattr(MoleculeResolver, "get_java_path", lambda self: None)


@pytest.fixture
def mr(monkeypatch, tmp_path):
    with MoleculeResolver(molecule_cache_db_path=str(tmp_path / "cache.db")) as mr:
        yield from _prepare(mr, monkeypatch)


def _prepare(mr, monkeypatch):
    mr.urls_requested = []
    mr.responses = {}

    def fake_request(url, **_):
        mr.urls_requested.append(url)
        for fragment, body in mr.responses.items():
            if fragment in url:
                return None if body is None else dumps(body)
        return None

    monkeypatch.setattr(mr, "_resilient_request", fake_request)
    yield mr


def test_chembl_is_registered():
    mr = MoleculeResolver()
    assert mr.supported_modes_by_services["chembl"] == ["name", "smiles", "inchikey"]
    assert "chembl" in mr._available_services
    assert mr._service_adapters.get("chembl") is not None


def test_chembl_name_uses_exact_synonym_filter(mr):
    mr.responses = {"molecule_synonym__iexact=aspirin": {"molecules": [ASPIRIN]}}

    molecule = mr.get_molecule_from_ChEMBL("aspirin", "name")

    assert molecule.SMILES == "CC(=O)Oc1ccccc1C(=O)O"
    assert molecule.service == "chembl"
    assert molecule.mode == "name"
    assert molecule.additional_information == "CHEMBL25"
    assert "50-78-2" in molecule.CAS
    assert "Acetylsalicylic acid" in molecule.synonyms
    assert len(mr.urls_requested) == 1


def test_chembl_name_falls_back_to_preferred_name(mr):
    mr.responses = {
        "molecule_synonym__iexact": {"molecules": []},
        "pref_name__iexact=aspirin": {"molecules": [ASPIRIN]},
    }

    molecule = mr.get_molecule_from_ChEMBL("aspirin", "name")

    assert molecule.additional_information == "CHEMBL25"
    assert len(mr.urls_requested) == 2


def test_chembl_inchikey_queries_by_key_and_parses_single_entity(mr):
    key = "BSYNRYMUTXBXSQ-UHFFFAOYSA-N"
    mr.responses = {f"/molecule/{key}.json": ASPIRIN}

    molecule = mr.get_molecule_from_ChEMBL(key, "inchikey")

    assert molecule.SMILES == "CC(=O)Oc1ccccc1C(=O)O"
    assert molecule.mode == "inchikey"


def test_chembl_smiles_uses_flexmatch(mr):
    mr.responses = {"canonical_smiles__flexmatch": {"molecules": [ASPIRIN]}}

    molecule = mr.get_molecule_from_ChEMBL("CC(=O)Oc1ccccc1C(=O)O", "smiles")

    assert molecule.additional_information == "CHEMBL25"
    assert "flexmatch" in mr.urls_requested[0]


def test_chembl_url_encodes_identifier(mr):
    mr.responses = {"molecules": None}

    mr.get_molecule_from_ChEMBL("2-methyl propane/1", "name")

    assert "2-methyl%20propane%2F1" in mr.urls_requested[0]


def test_chembl_skips_entries_without_structure(mr):
    mr.responses = {"molecule_synonym__iexact": {"molecules": [BIOLOGIC]}}

    assert mr.get_molecule_from_ChEMBL("someprotein", "name") is None


def test_chembl_not_found_returns_none(mr):
    mr.responses = {"molecules": None}

    assert mr.get_molecule_from_ChEMBL("notamolecule", "name") is None


def test_chembl_respects_required_formula(mr):
    mr.responses = {"molecule_synonym__iexact": {"molecules": [ASPIRIN]}}

    assert mr.get_molecule_from_ChEMBL("aspirin", "name", required_formula="C9H8O4")
    assert (
        mr.get_molecule_from_ChEMBL("aspirin", "name", required_formula="C2H6O") is None
    )


def test_chembl_rejects_unsupported_mode(mr):
    with pytest.raises(ValueError):
        mr.get_molecule_from_ChEMBL("64-17-5", "cas")


def test_chembl_adapter_builds_result(mr):
    mr.responses = {"molecule_synonym__iexact": {"molecules": [ASPIRIN]}}
    adapter = mr._service_adapters.get("chembl")

    result = adapter.resolve(mr, ["aspirin"], ["name"], None, None, None)

    assert result.current_service == "chembl"
    assert result.additional_information == "chembl id: CHEMBL25"
    assert "50-78-2" in result.cas


def test_chembl_adapter_skips_unsupported_mode(mr):
    adapter = mr._service_adapters.get("chembl")

    assert adapter.resolve(mr, ["64-17-5"], ["cas"], None, None, None) is None
    assert mr.urls_requested == []


@pytest.mark.parametrize(
    ("mode", "identifier", "response_key"),
    [
        ("name", "aspirin", "molecule_synonym__iexact"),
        ("smiles", "CC(=O)Oc1ccccc1C(=O)O", "flexmatch"),
        ("inchikey", "BSYNRYMUTXBXSQ-UHFFFAOYSA-N", "BSYNRYMUTXBXSQ"),
    ],
)
def test_chembl_requests_only_the_fields_that_are_read(mr, mode, identifier, response_key):
    mr.responses = {response_key: {"molecules": [ASPIRIN]}}
    if mode == "inchikey":
        mr.responses = {response_key: ASPIRIN}

    assert mr.get_molecule_from_ChEMBL(identifier, mode) is not None

    url = mr.urls_requested[0]
    assert "only=molecule_chembl_id,pref_name,molecule_structures,molecule_synonyms" in url
    if mode != "inchikey":
        # only the first molecule with a structure is used
        assert "limit=1" in url
        assert "molecule_structures__isnull=false" in url
