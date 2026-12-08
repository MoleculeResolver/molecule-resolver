"""Offline tests of name handling, argument validation and the HTTP retry logic."""

from __future__ import annotations

import pytest
import requests

from moleculeresolver import MoleculeResolver, ServiceRequestError


@pytest.fixture(autouse=True)
def skip_java_detection(monkeypatch):
    monkeypatch.setattr(MoleculeResolver, "get_java_path", lambda self: None)


@pytest.fixture
def mr(tmp_path):
    with MoleculeResolver(molecule_cache_db_path=str(tmp_path / "cache.db")) as resolver:
        yield resolver


# --- CAS and synonyms --------------------------------------------------------


def test_filter_and_sort_CAS_keeps_only_valid_numbers(mr):
    assert mr.filter_and_sort_CAS(["ethanol", " 64-17-5 ", "64-17-6", "abc 64-17-5"]) == ["64-17-5"]
    assert mr.filter_and_sort_CAS(["ethanol"]) == []
    assert mr.filter_and_sort_CAS([]) == []
    assert mr.filter_and_sort_CAS(None) == []


def test_filter_and_sort_CAS_prefers_the_most_frequent_number(mr):
    assert mr.filter_and_sort_CAS(["50-00-0", "64-17-5", "64-17-5"]) == ["64-17-5"]


def test_filter_and_sort_CAS_breaks_ties_with_the_lowest_first_group(mr):
    assert mr.filter_and_sort_CAS(["64-17-5", "50-00-0"]) == ["50-00-0"]
    assert mr.filter_and_sort_CAS(["50-00-0", "64-17-5"]) == ["50-00-0"]


def test_filter_and_sort_synonyms_drops_catalogue_ids_and_numbers(mr):
    synonyms = mr.filter_and_sort_synonyms(
        ["ethanol", "SCHEMBL123", "AKOS000123", "DTXSID9020584", "64-17-5", "ethanol 95%",
         "Ethyl alcohol|alcohol", "ethanol"]
    )
    assert synonyms == ["ethanol", "Ethyl alcohol", "alcohol"]


def test_filter_and_sort_synonyms_lowercases_all_caps_names_and_counts_them(mr):
    assert mr.filter_and_sort_synonyms(["Alcohol", "ETHANOL", "ethanol"])[0] == "ethanol"


def test_filter_and_sort_synonyms_limits_the_number_returned(mr):
    names = ["methanol", "ethanol", "propanol", "butanol", "pentanol", "hexanol"]
    assert mr.filter_and_sort_synonyms(names, number_of_synonyms_to_take=2) == names[:2]


def test_filter_and_sort_synonyms_strict_returns_nothing_when_all_are_filtered(mr):
    assert mr.filter_and_sort_synonyms(["SCHEMBL1", "123-456"], strict=True) == []
    assert len(mr.filter_and_sort_synonyms(["SCHEMBL1", "123-456"])) == 1
    assert mr.filter_and_sort_synonyms([]) == []


@pytest.mark.parametrize(
    "name, cleaned",
    [
        ("  alpha-pinene ", "alpha-pinene"),
        ("2, 3-dimethylbutane", "2,3-dimethylbutane"),
        ("N, N-dimethylformamide", "N,N-dimethylformamide"),
        ("1,1,1-trichloro  ethane", "1,1,1-trichloro ethane"),
        ("ethanol\x00", "ethanol"),
        ("bis(2-ethylhexyl) phthalate", "bis(2-ethylhexyl) phthalate"),
    ],
)
def test_clean_chemical_name(mr, name, cleaned):
    assert mr.clean_chemical_name(name) == cleaned


def test_clean_chemical_name_greek_letters_and_filenames(mr):
    assert mr.clean_chemical_name("α-pinene") == "α-pinene"
    assert mr.clean_chemical_name("α-pinene", spell_out_greek_characters=True) == "alpha-pinene"
    assert mr.clean_chemical_name("a/b:c", for_filename=True) == "abc"


def test_replace_non_printable_characters(mr):
    assert all(c.isprintable() for c in mr.replace_non_printable_characters("ab​c\x07d"))


# --- argument validation -----------------------------------------------------


@pytest.mark.parametrize(
    "kwargs",
    [
        {"modes": "name"},
        {"services": "pubchem"},
        {"modes": "name", "services": "opsin"},
        {"required_charges": 1},
        {"required_charges": "positive"},
        {"required_structure_types": "salt"},
        {"required_formulas": "C2H6O"},
        {"identifiers": "CCO", "modes": "smiles"},
    ],
)
def test_check_parameters_accepts_valid_arguments(mr, kwargs):
    mr._check_parameters(**kwargs)


@pytest.mark.parametrize(
    "kwargs, error",
    [
        ({"modes": "smell"}, ValueError),
        ({"services": "nope"}, ValueError),
        ({"modes": "cas", "services": "opsin"}, ValueError),
        ({"required_charges": "very"}, ValueError),
        ({"required_structure_types": "solid"}, ValueError),
        ({"required_formulas": 5}, TypeError),
    ],
)
def test_check_parameters_rejects_invalid_arguments(mr, kwargs, error):
    with pytest.raises(error):
        mr._check_parameters(**kwargs)


def test_check_and_flatten_identifiers_and_modes(mr):
    identifiers, modes, synonyms, cas, smiles = mr._check_and_flatten_identifiers_and_modes(
        [["ethanol", "alcohol"], ["64-17-5"]], ["name", "cas"]
    )
    assert identifiers == ["ethanol", "alcohol", "64-17-5"]
    assert modes == ["name", "name", "cas"]
    assert synonyms == ["ethanol", "alcohol"]
    assert cas == {"64-17-5"}
    assert smiles is None


# --- HTTP retries ------------------------------------------------------------


class FakeResponse:
    def __init__(self, status_code, text="body"):
        self.status_code = status_code
        self.text = text


class FakeSession:
    """Answers requests from a script of status codes or exceptions."""

    def __init__(self, *script):
        self.script = list(script)
        self.calls = []

    def _next(self, method, url, kwargs):
        self.calls.append((method, url, kwargs))
        item = self.script.pop(0) if len(self.script) > 1 else self.script[0]
        if isinstance(item, Exception):
            raise item
        return FakeResponse(item, text=f"answer {item}")

    def get(self, url, **kwargs):
        return self._next("get", url, kwargs)

    def post(self, url, **kwargs):
        return self._next("post", url, kwargs)


def request(mr, session, url="https://example.org/x", **kwargs):
    mr._session = session
    kwargs.setdefault("sleep_time", 0)
    return mr._resilient_request(url, **kwargs)


def test_request_returns_the_text_of_an_accepted_response(mr):
    session = FakeSession(200)
    assert request(mr, session) == "answer 200"
    assert len(session.calls) == 1


def test_request_retries_until_the_status_is_accepted(mr):
    session = FakeSession(500, 503, 200)
    assert request(mr, session, max_retries=5) == "answer 200"
    assert len(session.calls) == 3


def test_request_returns_none_for_rejected_status_without_retrying(mr):
    session = FakeSession(404)
    assert request(mr, session) is None
    assert len(session.calls) == 1


def test_request_raises_after_max_retries(mr):
    session = FakeSession(500)
    with pytest.raises(ServiceRequestError, match="status code: 500") as error:
        request(mr, session, max_retries=2)
    assert len(session.calls) == 3
    assert error.value.status_code == 500
    assert error.value.url == "https://example.org/x"


def test_request_returns_none_only_for_a_rejected_status(mr):
    # 404 is a legitimate "not found", 500 is a failure
    assert request(mr, FakeSession(404)) is None
    with pytest.raises(ServiceRequestError):
        request(mr, FakeSession(500), max_retries=0)
    assert request(mr, FakeSession(400), rejected_status_codes=[400, 404]) is None


def test_request_hides_api_keys_in_error_messages(mr):
    session = FakeSession(500)
    headers = {"x-api-key": "SECRET-KEY", "Authorization": "Bearer SECRET-TOKEN", "accept": "json"}
    with pytest.raises(ServiceRequestError) as error:
        request(mr, session, max_retries=0, kwargs={"headers": headers})
    out = str(error.value)
    assert "SECRET" not in out
    assert "***" in out
    assert "json" in out


def test_request_raises_when_the_service_reports_offline(mr):
    with pytest.raises(requests.exceptions.ConnectionError):
        request(mr, FakeSession(503), max_retries=1, offline_status_codes=[503])


def test_request_reraises_connection_errors_after_retries(mr):
    session = FakeSession(requests.exceptions.ConnectionError("down"))
    with pytest.raises(requests.exceptions.ConnectionError):
        request(mr, session, max_retries=1)
    assert len(session.calls) == 2


def test_request_raises_after_repeated_timeouts(mr):
    session = FakeSession(requests.exceptions.ReadTimeout("slow"))
    with pytest.raises(ServiceRequestError, match="ReadTimeout") as error:
        request(mr, session, max_retries=1)
    assert error.value.status_code is None
    assert len(session.calls) == 2


def test_request_sets_a_user_agent_and_a_default_timeout(mr):
    session = FakeSession(200)
    request(mr, session)
    kwargs = session.calls[0][2]
    assert kwargs["headers"]["user-agent"].startswith("MoleculeResolver/")
    assert kwargs["timeout"] == 5


def test_request_keeps_a_given_user_agent(mr):
    session = FakeSession(200)
    request(mr, session, kwargs={"headers": {"User-Agent": "mine"}})
    headers = session.calls[0][2]["headers"]
    assert headers == {"User-Agent": "mine"}


def test_request_does_not_change_the_callers_kwargs(mr):
    kwargs = {"headers": {"accept": "json"}}
    request(mr, FakeSession(200), kwargs=kwargs)
    assert kwargs == {"headers": {"accept": "json"}}


def test_request_post_and_return_response(mr):
    session = FakeSession(200)
    response = request(mr, session, request_type="post", json={"a": 1}, return_response=True)
    assert response.status_code == 200
    assert session.calls[0][0] == "post"
    assert session.calls[0][2]["json"] == {"a": 1}
    with pytest.raises(ValueError):
        request(mr, session, request_type="put")


def test_comptox_requests_use_their_own_session(mr):
    default, comptox = FakeSession(200), FakeSession(200)
    mr._session, mr._session_CompTox = default, comptox
    mr._resilient_request("https://api-ccte.epa.gov/comptox/x", sleep_time=0)
    assert len(comptox.calls) == 1
    assert default.calls == []
