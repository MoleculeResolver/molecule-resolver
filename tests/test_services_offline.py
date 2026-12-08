"""Offline regression tests of the service clients with mocked HTTP responses.

Each test pins down a bug that was found in a service client: wrong parsing,
crashes on missing responses, and results that were filtered by the caller's
requirements before they were cached (which cached "not found" for good).
"""

from __future__ import annotations

from json import dumps
import re

import pytest

from moleculeresolver import MoleculeResolver
from moleculeresolver import ServiceRequestError, TransientServiceError
import moleculeresolver.services.pubchem as pubchem_module

ETHANOL_INCHI = "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3"
FAILED = ServiceRequestError("Request failed after 11 tries (HTTP status code: 503)")
API_KEYS = {"chemeo": "abc_123", "cas_registry": "abc123"}


@pytest.fixture(autouse=True)
def skip_java_detection(monkeypatch):
    monkeypatch.setattr(MoleculeResolver, "get_java_path", lambda self: None)


@pytest.fixture
def mr(monkeypatch, tmp_path):
    """A resolver whose requests are answered from ``mr.responses``.

    ``mr.responses`` maps a URL fragment to a body: a string, None (not found),
    an exception to raise (failed request), a JSON-serialisable object, or a
    callable(url, kwargs, json). Unknown URLs are not found.
    """
    with MoleculeResolver(
        molecule_cache_db_path=str(tmp_path / "cache.db"),
        available_service_API_keys=dict(API_KEYS),
    ) as resolver:
        resolver.requests_made = []
        resolver.responses = {}

        def fake_request(url, kwargs=None, **kw):
            resolver.requests_made.append((url, kw.get("json"), kwargs))
            for fragment, body in resolver.responses.items():
                if fragment in url:
                    if isinstance(body, Exception):
                        raise body
                    if callable(body):
                        return body(url, kwargs, kw.get("json"))
                    if body is None or isinstance(body, str):
                        return body
                    return dumps(body)
            return None

        monkeypatch.setattr(resolver, "_resilient_request", fake_request)
        yield resolver


# --- cache ------------------------------------------------------------------


def test_transient_failures_are_not_cached(mr):
    with pytest.warns(UserWarning, match="tried again next time"):
        with mr.query_molecule_cache("pubchem", "name", "ethanol") as (available, molecules):
            assert not available
            raise TransientServiceError("down")
    assert not mr.molecule_cache.exists("pubchem", "name", "ethanol")

    with mr.query_molecule_cache("pubchem", "name", "ethanol") as (available, molecules):
        assert not available
    assert mr.molecule_cache.exists("pubchem", "name", "ethanol")


# --- CIR --------------------------------------------------------------------


def _cir_xml(*blocks):
    data = "".join(
        f'<data id="{i}" resolver="{resolver}">'
        + "".join(f'<item id="{j}">{v}</item>' for j, v in enumerate(values, 1))
        + "</data>"
        for i, (resolver, values) in enumerate(blocks, 1)
    )
    return f'<?xml version="1.0"?><request string="x" representation="smiles">{data}</request>'


def test_cir_ambiguous_answers_from_several_resolvers_give_none(mr):
    # live CIR reads "CO" as SMILES (methanol) and as a name (cobalt)
    mr.responses = {"/CO/smiles/xml": _cir_xml(("smiles", ["CO"]), ("name_by_cir", ["[Co]"]))}
    assert mr.get_molecule_from_CIR("CO", "formula") is None


def test_cir_reads_items_from_all_data_blocks(mr):
    xml = _cir_xml(("smiles", ["CCO"]), ("name_by_cir", ["CCO"]))
    mr.responses = {"/smiles/xml": xml}
    assert mr._get_info_from_CIR("CCO", "smiles", None, 1) == ["CCO"]


def test_cir_without_data_block_finds_nothing(mr):
    mr.responses = {"/smiles/xml": '<?xml version="1.0"?><request string="x"></request>'}
    assert not mr._get_info_from_CIR("xyz", "smiles", None, 1)


# --- CTS --------------------------------------------------------------------


def _cts(url, kwargs, json_body):
    # CTS-Lite echoes each query with the surrounding whitespace removed
    return dumps(
        [
            {
                "query": q.strip(),
                "query_type": "cas" if "query_type=cas" in url else "name",
                "found_match": True,
                "matches": [{"identifier": "702", "smiles": "CCO", "compound_name": "Ethanol"}],
            }
            for q in json_body["queries"]
        ]
    )


def test_cts_accepts_identifiers_with_surrounding_whitespace(mr):
    mr.responses = {"cts-lite": _cts}
    assert mr.get_molecule_from_CTS("ethanol ", "name").SMILES == "CCO"
    results = mr.get_molecules_from_CTS_batchmode(["benzene", " ethanol "], "name")
    assert [r[0].SMILES for r in results] == ["CCO", "CCO"]


def test_cts_keeps_the_CAS_number_of_a_CAS_query(mr):
    mr.responses = {"cts-lite": _cts}
    assert mr.get_molecule_from_CTS("64-17-5", "cas").CAS == ["64-17-5"]
    assert mr.get_molecule_from_CTS("ethanol", "name").CAS == []


# --- SRS --------------------------------------------------------------------


def _srs_record(itn, cas, smiles, name, synonyms=()):
    return {
        "internalTrackingNumber": itn,
        "epaName": name,
        "iupacName": None,
        "systematicName": name,
        "currentCasNumber": cas,
        "smilesNotation": smiles,
        "inchiNotation": None,
        "synonyms": [{"synonymName": s} for s in synonyms],
    }


def test_srs_requirements_do_not_poison_the_cache(mr):
    mr.responses = {"substance/cas/": [_srs_record("3822", "64-17-5", "OCC", "Ethanol")]}
    assert mr.get_molecule_from_SRS("64-17-5", "cas", required_formula="C3H8O") is None
    assert mr.get_molecule_from_SRS("64-17-5", "cas").SMILES == "CCO"
    assert len(mr.requests_made) == 1


def test_srs_two_records_with_the_same_CAS_do_not_crash(mr):
    records = [
        _srs_record("1", "50-00-0", "C=O", "Formaldehyde"),
        _srs_record("2", "50-00-0", "OCO", "Formaldehyde, hydrate"),
    ]
    mr.responses = {"substance/cas/": records, "substances/cas": records}
    assert mr.get_molecule_from_SRS("50-00-0", "cas") is None
    assert not any(mr.get_molecules_from_SRS_batchmode(["50-00-0"], "cas"))


def test_srs_batch_urls_stay_below_2000_characters(mr):
    names = [f"some rather long chemical name number {i}" for i in range(120)]
    mr.responses = {"substances/name": []}
    mr.get_molecules_from_SRS_batchmode(names, "name")
    lengths = [len(url) for url, _, _ in mr.requests_made]
    assert len(lengths) > 1
    assert max(lengths) < 2000
    sent = sum(url.count("%7C") + 1 for url, _, _ in mr.requests_made)
    assert sent == len(names)


# --- Chemeo -----------------------------------------------------------------


def test_chemeo_unknown_compound_gives_none(mr):
    mr.responses = {"convert/": None}
    assert mr.get_molecule_from_Chemeo("notachemical", "name") is None


def test_chemeo_failed_search_is_not_cached(mr):
    mr.responses = {"convert/": {"cid": 5}, "search?q=5": FAILED}
    with pytest.warns(UserWarning):
        assert mr.get_molecule_from_Chemeo("ethanol", "name") is None
    assert not mr.molecule_cache.exists("chemeo", "name", "ethanol")


def test_chemeo_uses_only_the_compounds_returned(mr):
    mr.responses = {
        "convert/": {"cid": 5},
        "search?q=5": {"total": 2, "comps": [{"id": "x", "smiles": "CCO"}]},
    }
    assert mr.get_molecule_from_Chemeo("ethanol", "name").SMILES == "CCO"


# --- CAS registry -----------------------------------------------------------


def test_cas_registry_requirements_do_not_poison_the_cache(mr):
    details = {
        "name": "Ethanol",
        "synonyms": ["Ethyl alcohol"],
        "smile": "",
        "canonicalSmile": "C(C)O",
        "inchi": ETHANOL_INCHI,
    }
    mr.responses = {"search?q=": {"results": [{"rn": "64-17-5"}]}, "detail?cas_rn=": details}
    assert mr.get_molecule_from_CAS_registry("64-17-5", "cas", required_formula="C3H8O") is None
    requests_made = len(mr.requests_made)
    assert mr.get_molecule_from_CAS_registry("64-17-5", "cas").SMILES == "CCO"
    assert len(mr.requests_made) == requests_made


# --- CompTox ----------------------------------------------------------------


def test_comptox_failed_details_request_is_not_cached(mr):
    mr.responses = {
        "search/chemical/equal/": [{"dtxsid": "DTXSID9020584", "rank": 5}],
        "chemical/details/": FAILED,
    }
    with pytest.warns(UserWarning):
        assert mr.get_molecule_from_CompTox("ethanol", "name") is None
    assert not mr.molecule_cache.exists("comptox", "name", "ethanol")


def test_comptox_missing_details_are_cached_as_not_found(mr):
    mr.responses = {"search/chemical/equal/": [{"dtxsid": "DTXSID9020584", "rank": 5}]}
    assert mr.get_molecule_from_CompTox("ethanol", "name") is None
    assert mr.molecule_cache.exists("comptox", "name", "ethanol")


def test_comptox_batch_survives_a_failed_job_submission(mr):
    results = mr.get_molecules_from_CompTox_batchmode(["ethanol"], "name")
    assert not any(results)


# --- NIST -------------------------------------------------------------------

NIST_ETHANOL = (
    "<html><body><main id=\"main\">"
    '<h1 id="Top">Ethanol</h1>'
    '<a href="/cgi/cbook.cgi?ID=C64175&amp;Units=SI">x</a>'
    "<ul><li><strong>IUPAC Standard InChI:</strong>\n"
    f'<span class="inchi-text">{ETHANOL_INCHI}</span>\n<button>Copy</button></li>\n'
    "<li><strong>CAS Registry Number:</strong> 64-17-5</li>\n"
    "<li><strong>Other names:</strong>\nEthyl alcohol;\nAlcohol</li></ul>"
    "</main></body></html>"
)


def test_nist_supports_inchi(mr):
    assert "inchi" in mr.supported_modes_by_services["nist"]


def test_nist_unconvertible_SMILES_gives_none_without_a_request(mr, monkeypatch):
    monkeypatch.setattr(mr, "SMILES_to_InChI", lambda SMILES: None)
    assert mr.get_molecule_from_NIST("CCO", "smiles") is None
    assert mr.requests_made == []


def test_nist_failed_request_is_not_cached(mr):
    mr.responses = {"cbook.cgi": FAILED}
    with pytest.warns(UserWarning):
        assert mr.get_molecule_from_NIST("ethanol", "name") is None
    assert not mr.molecule_cache.exists("nist", "name", "ethanol")


def test_nist_not_found_is_cached(mr):
    assert mr.get_molecule_from_NIST("ethanol", "name") is None
    assert mr.molecule_cache.exists("nist", "name", "ethanol")


def test_nist_requirements_do_not_poison_the_cache(mr):
    mr.responses = {"cbook.cgi": NIST_ETHANOL}
    assert mr.get_molecule_from_NIST("ethanol", "name", required_formula="C3H8O") is None
    molecule = mr.get_molecule_from_NIST("ethanol", "name")
    assert molecule.SMILES == "CCO"
    assert molecule.CAS == ["64-17-5"]
    assert len(mr.requests_made) == 1


# --- OPSIN ------------------------------------------------------------------

OPSIN_ETHANOL = {"status": "SUCCESS", "smiles": "CCO", "inchi": ETHANOL_INCHI}
OPSIN_BUTENE = {
    "status": "WARNING",
    "smiles": "CC=CC",
    "inchi": "InChI=1S/C4H8/c1-3-4-2/h3-4H,1-2H3",
    "warnings": ["stereo"],
}


def test_opsin_unparsable_name_is_cached_as_not_found(mr):
    mr.responses = {"opsin/ws/": {"status": "FAILURE", "message": "unparsable"}}
    assert mr.get_molecule_from_OPSIN("notachemicalxyz") is None
    assert mr.molecule_cache.exists("opsin", "name", "notachemicalxyz")


def test_opsin_unreachable_without_java_is_not_cached(mr):
    mr.responses = {"opsin/ws/": FAILED}
    with pytest.warns(UserWarning):
        assert mr.get_molecule_from_OPSIN("ethanol") is None
    assert not mr.molecule_cache.exists("opsin", "name", "ethanol")


def test_opsin_offline_fallback_gives_text_information(mr, monkeypatch):
    mr.responses = {"opsin/ws/": FAILED}
    monkeypatch.setattr(mr, "_java_path", "java")
    monkeypatch.setattr(
        mr, "_get_and_run_OPSIN_executable", lambda names, allow_uninterpretable_stereo=False: ["CCO"]
    )
    assert mr.get_molecule_from_OPSIN("ethanol").SMILES == "CCO"
    molecule = mr.get_molecule_from_OPSIN("butene", allow_warnings=True)
    assert molecule.additional_information == "allow_uninterpretable_stereo"


def test_opsin_requirements_do_not_poison_the_cache(mr):
    mr.responses = {"opsin/ws/": OPSIN_ETHANOL}
    assert mr.get_molecule_from_OPSIN("ethanol", required_formula="C3H8O") is None
    assert mr.get_molecule_from_OPSIN("ethanol").SMILES == "CCO"
    assert len(mr.requests_made) == 1


def test_opsin_allow_warnings_is_applied_after_the_cache(mr):
    mr.responses = {"opsin/ws/": OPSIN_BUTENE}
    assert mr.get_molecule_from_OPSIN("2-butene") is None
    molecule = mr.get_molecule_from_OPSIN("2-butene", allow_warnings=True)
    assert molecule.SMILES == "CC=CC"
    assert molecule.additional_information.startswith("WARNINGS")
    assert len(mr.requests_made) == 1


# --- PubChem ----------------------------------------------------------------


def _pubchem_compound(cid, smiles, inchi):
    props = [
        {"urn": {"label": "InChI", "name": "Standard"}, "value": {"sval": inchi}},
        {"urn": {"label": "SMILES", "name": "Isomeric"}, "value": {"sval": smiles}},
    ]
    return {"PC_Compounds": [{"id": {"id": {"cid": cid}}, "props": props}]}


def test_pubchem_requirements_do_not_poison_the_cache(mr):
    mr.responses = {"name/json?name=ethanol": _pubchem_compound(702, "CCO", ETHANOL_INCHI)}
    assert mr.get_molecule_from_pubchem("ethanol", "name", required_formula="C3H8O") is None
    assert mr.get_molecule_from_pubchem("ethanol", "name").SMILES == "CCO"


def test_pubchem_formula_search_caches_the_compounds_unfiltered(mr):
    mr.responses = {
        "formula/C2H6O/json": {"Waiting": {"ListKey": "1"}},
        "listkey/1/cids": {"IdentifierList": {"CID": [702]}},
        "cid/json?cid=702": _pubchem_compound(702, "CCO", ETHANOL_INCHI),
    }
    assert mr.get_molecule_from_pubchem("C2H6O", "formula", required_charge=1) is None
    assert mr.get_molecule_from_pubchem("702", "cid").SMILES == "CCO"
    assert mr.get_molecule_from_pubchem("C2H6O", "formula").SMILES == "CCO"


def test_pubchem_ion_search_skips_CIDs_that_are_not_found(mr):
    mr.responses = {
        "pccompound/?term=": '<div class="rprt"><p>CID: 1</p></div><div class="rprt"><p>CID: 176</p></div>',
        "cid/json?cid=176": _pubchem_compound(
            176, "CC(=O)[O-].[Na+]", "InChI=1S/C2H4O2.Na/c1-2(3)4;/h1H3,(H,3,4);/q;+1/p-1"
        ),
    }
    results = mr.get_molecule_for_ion_from_partial_pubchem_search("acetate", "C2H3O2", -1)
    assert results and results[0][0].SMILES == "CC(=O)[O-]"


class FakePUG:
    """PubChem's power user gateway: answers jobs from the CIDs it knows."""

    def __init__(self, cids_by_name, smiles_by_cid, download_scheme="https"):
        self.cids_by_name = cids_by_name
        self.smiles_by_cid = smiles_by_cid
        self.download_scheme = download_scheme
        self.files = {}
        self.posts = []

    def __call__(self, url, kwargs=None, **_):
        data = kwargs["data"].decode()
        self.posts.append(data)
        if "PCT-Request_reqid" in data:
            request_id = re.search(r"<PCT-Request_reqid>(.*)</PCT-Request_reqid>", data).group(1)
            return f"<PCT-Download-URL_url>{self.download_scheme}://host/{request_id}.gz</PCT-Download-URL_url>"
        request_id = f"r{len(self.posts)}"
        if "PCT-QueryUids_synonyms_E" in data:
            names = re.findall(r"<PCT-QueryUids_synonyms_E>(.*?)</PCT-QueryUids_synonyms_E>", data)
            lines = [f"{n}\t{self.cids_by_name.get(n, '')}" for n in names]
        else:
            cids = [int(c) for c in re.findall(r"<PCT-ID-List_uids_E>(\d+)</PCT-ID-List_uids_E>", data)]
            kind = re.search(r'output-type value="(\w+)"', data).group(1)
            values = {
                "iupac": {cid: f"compound {cid}" for cid in self.smiles_by_cid},
                "synonyms": {},
                "smiles": self.smiles_by_cid,
            }[kind]
            lines = [f"{cid}\t{values[cid]}" for cid in cids if cid in values]
        self.files[f"https://host/{request_id}.gz"] = "\n".join(lines) + "\n"
        return f"<PCT-Waiting_reqid>{request_id}</PCT-Waiting_reqid>"

    def urlopen(self, url):
        import gzip
        import io

        return io.BytesIO(gzip.compress(self.files[url].encode()))


@pytest.fixture
def pug(mr, monkeypatch):
    fake = FakePUG({"ethanol": 702, "fish &amp; chips": 999}, {702: "CCO", 241: "c1ccccc1"})
    monkeypatch.setattr(mr, "_resilient_request", fake)
    monkeypatch.setattr(pubchem_module.urllib.request, "urlopen", fake.urlopen)
    sleeps = []

    def fake_sleep(seconds):
        sleeps.append(seconds)
        if len(sleeps) > 100:
            raise RuntimeError("PubChem batch mode keeps looping")

    monkeypatch.setattr(pubchem_module.time, "sleep", fake_sleep)
    fake.sleeps = sleeps
    return fake


def test_pubchem_batch_with_https_download_urls_finishes(mr, pug):
    results = mr.get_molecules_from_pubchem_batchmode(["ethanol", "nothing"], "name")
    assert results[0][0].SMILES == "CCO"
    assert not results[1]
    # one job each for the CIDs, IUPAC names, synonyms and SMILES
    assert sum("PCT-Request_reqid" not in p for p in pug.posts) == 4


def test_pubchem_batch_escapes_identifiers_in_the_query(mr, pug):
    mr.get_molecules_from_pubchem_batchmode(["fish & chips"], "name")
    assert "<PCT-QueryUids_synonyms_E>fish &amp; chips</PCT-QueryUids_synonyms_E>" in pug.posts[0]


def test_pubchem_batch_by_cid(mr, pug):
    results = mr.get_molecules_from_pubchem_batchmode(["241", "702"], "cid")
    assert [r[0].SMILES for r in results] == ["c1ccccc1", "CCO"]


# --- failed requests vs. not found --------------------------------------------


@pytest.mark.parametrize(
    "call, service, mode, identifier, url_fragment",
    [
        (lambda mr: mr.get_molecule_from_pubchem("ethanol", "name"), "pubchem", "name", "ethanol", "pubchem"),
        (lambda mr: mr.get_molecule_from_CIR("ethanol", "name"), "cir", "name", "ethanol", "cactus"),
        (lambda mr: mr.get_molecule_from_SRS("64-17-5", "cas"), "srs", "cas", "64-17-5", "substance"),
        (lambda mr: mr.get_molecule_from_CTS("ethanol", "name"), "cts", "name", "ethanol", "cts-lite"),
        (lambda mr: mr.get_molecule_from_CAS_registry("64-17-5", "cas"), "cas_registry", "cas", "64-17-5", "search?q="),
    ],
    ids=["pubchem", "cir", "srs", "cts", "cas_registry"],
)
def test_failed_requests_are_not_cached_but_not_found_is(mr, call, service, mode, identifier, url_fragment):
    mr.responses = {url_fragment: FAILED}
    with pytest.warns(UserWarning, match="tried again next time"):
        assert call(mr) is None
    assert not mr.molecule_cache.exists(service, mode, identifier)

    mr.responses = {}  # every URL answers "not found"
    assert call(mr) is None
    assert mr.molecule_cache.exists(service, mode, identifier)


def test_failed_batch_is_not_cached_and_gives_no_results(mr):
    mr.responses = {"cts-lite": FAILED}
    with pytest.warns(UserWarning, match="batch of 2"):
        results, modes = mr.get_molecules_using_batchmode_from(
            [["ethanol"], ["water"]], [["name"], ["name"]], "cts"
        )
    assert results["name"] == [None, None]
    assert mr.molecule_cache.exists(["cts"] * 2, ["name"] * 2, ["ethanol", "water"]) == [False, False]


@pytest.mark.parametrize(
    "service, call",
    [
        ("chemeo", lambda mr: mr.get_molecule_from_Chemeo("ethanol", "name")),
        ("cas_registry", lambda mr: mr.get_molecule_from_CAS_registry("ethanol", "name")),
    ],
)
def test_missing_API_key_is_not_cached_as_not_found(tmp_path, service, call):
    with MoleculeResolver(molecule_cache_db_path=str(tmp_path / "cache.db")) as resolver:
        with pytest.warns(UserWarning, match="API token"):
            assert call(resolver) is None
        assert not resolver.molecule_cache.exists(service, "name", "ethanol")
