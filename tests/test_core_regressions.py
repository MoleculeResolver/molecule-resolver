"""Offline regression tests for bugs fixed in the chemistry, name, resolution and cache code."""

from __future__ import annotations

from datetime import datetime, timedelta, timezone
import threading

import pytest
from rdkit import Chem

from moleculeresolver import MoleculeResolver
from moleculeresolver.molecule import Molecule
from moleculeresolver.services import ServiceAdapter, ServiceSearchResult
from moleculeresolver.SqliteMoleculeCache import SqliteMoleculeCache


@pytest.fixture(autouse=True)
def skip_java_detection(monkeypatch):
    monkeypatch.setattr(MoleculeResolver, "get_java_path", lambda self: None)


@pytest.fixture
def mr(tmp_path):
    with MoleculeResolver(molecule_cache_db_path=str(tmp_path / "cache.db")) as resolver:
        yield resolver


class FakeAdapter(ServiceAdapter):
    """A service answering from a dict: identifier -> list of (SMILES, synonym)."""

    supported_modes = ("name", "cas", "formula", "smiles")

    def __init__(self, name, matches_by_identifier, cas=None):
        self.name = name
        self.matches_by_identifier = matches_by_identifier
        self.cas = cas or {}
        self.calls = []

    def resolve_one(self, resolver, identifier, mode, required_formula, required_charge, required_structure_type):
        self.calls.append((identifier, mode, required_formula))
        molecules = [
            Molecule(smiles, [synonym] if synonym else [], list(self.cas.get(smiles, [])),
                     f"{self.name}-{i}", mode, self.name, 1, identifier)
            for i, (smiles, synonym) in enumerate(self.matches_by_identifier.get(identifier, []))
        ]
        cmp = resolver.filter_and_combine_molecules(
            molecules, required_formula, required_charge, required_structure_type
        ) if molecules else None
        if cmp is None:
            return None
        return ServiceSearchResult(
            molecule=cmp, mode_used=mode, identifier_used=identifier,
            additional_information=cmp.additional_information, current_service=self.name,
            synonyms=list(cmp.synonyms), cas=set(cmp.CAS),
        )


def register(mr, name, matches, cas=None):
    adapter = FakeAdapter(name, matches, cas)
    mr._service_adapters.register(adapter)
    return adapter


# --- chemistry --------------------------------------------------------------


@pytest.mark.parametrize(
    "SMILES, expected",
    [
        # charges are conserved: the metal takes what its neighbours give
        ("C[Sn](C)(C)Cl", "[CH3-].[CH3-].[CH3-].[Cl-].[Sn+4]"),
        ("[Na]C(C)C", "C[CH-]C.[Na+]"),
        # already ionic or bonded to unmatched atoms (N, O): left alone
        ("CC(=O)[O-].[Na+]", "CC(=O)[O-].[Na+]"),
        ("Cl[Pt]1(Cl)NCCN1", "Cl[Pt]1(Cl)NCCN1"),
    ],
)
def test_try_disconnect_more_metals(mr, SMILES, expected):
    assert mr.try_disconnect_more_metals(SMILES) == expected


def test_convert_zwitterion_to_sulfynil_converts_one_oxygen_per_sulfur(mr):
    dmso = mr.convert_zwitterion_to_sulfynil(Chem.MolFromSmiles("C[S+]([O-])C"))
    assert Chem.MolToSmiles(dmso) == "CS(C)=O"
    sulfinate = mr.convert_zwitterion_to_sulfynil(Chem.MolFromSmiles("C[S+]([O-])[O-]"))
    assert Chem.MolToSmiles(sulfinate) == "CS(=O)[O-]"


def test_get_resonance_SMILES_of_unparsable_SMILES(mr):
    assert mr.get_resonance_SMILES("C1CC") == ["C1CC"]


def test_get_from_SMILES_rejects_broken_SMILES_but_keeps_hypervalent_halogens(mr):
    assert mr.get_from_SMILES("C1CC") is None
    assert mr.get_from_SMILES("CC(C)(C)(C)(C)C") is None  # pentavalent carbon
    assert mr.get_from_SMILES("FCl(F)F") is not None


def test_empty_input_gives_none(mr):
    assert mr.SMILES_to_InChI("") is None
    assert mr.get_SMILES_from_Mol_format(molblock="") is None
    assert mr.get_SMILES_from_Mol_format(molblock="junk\n") is None


# --- names ------------------------------------------------------------------


def test_clean_chemical_name_unescapes_html_before_cleaning(mr):
    assert mr.clean_chemical_name("&#945;-pinene") == "α-pinene"
    assert mr.clean_chemical_name("&amp;") == "&"


def test_filter_and_sort_synonyms_fallback_splits_pipes(mr):
    assert mr.filter_and_sort_synonyms(["SCHEMBL1|ethanol|alcohol"]) == ["ethanol", "alcohol"]
    assert mr.filter_and_sort_synonyms(["123|ethanol"]) == ["ethanol"]


def test_expand_name_heuristically_accepts_a_dict_of_replacements(mr):
    names = mr.expand_name_heuristically("ethanol, anhydrous", maps_to_replace={"anhydrous": "absolute"})
    assert "ethanol, absolute" in names


def test_parse_items_from_html_without_required_indices(mr):
    html = "<div>a CID: 5</div><div>b CID: 6</div>"
    assert mr.parse_items_from_html(html, "<div>", [("text", r"CID: (\d+)", [])]) == [["5"], ["6"]]


# --- resolution -------------------------------------------------------------


def test_group_molecules_by_structure_across_services(mr):
    a = Molecule("CCO", ["ethanol"], ["64-17-5"], "a", "name", "pubchem", 1, "x")
    b = Molecule("OCC", ["ethyl alcohol"], [], "b", "name", "cir", 1, "x")
    c = Molecule("CCO", ["alcohol"], [], "c", "name", "pubchem", 1, "x")
    groups = mr.group_molecules_by_structure([a, b, c], True)
    assert len(groups) == 1
    assert sorted(m.service for m in next(iter(groups.values()))) == ["cir", "pubchem", "pubchem"]
    assert mr.filter_and_combine_molecules([a, b]).SMILES == "CCO"


@pytest.fixture
def water_and_ethanol(mr):
    return register(mr, "pubchem", {
        "water": [("O", "water")], "ethanol": [("CCO", "ethanol")], "methanol": [("CO", "methanol")],
    })


@pytest.mark.parametrize("modes", [["name"], "name"])
def test_find_multiple_applies_a_single_mode_to_every_identifier(mr, water_and_ethanol, modes):
    results = mr.find_multiple_molecules_parallelized(
        ["water", "ethanol"], modes, services_to_use=["pubchem"], progressbar=False
    )
    assert [r.SMILES for r in results] == ["O", "CCO"]


def test_find_multiple_keeps_order_and_accepts_zero_crosschecks(mr, water_and_ethanol):
    identifiers = ["methanol", "water", "ethanol", "water", "unknown"]
    for crosschecks in (1, 0, None):
        results = mr.find_multiple_molecules_parallelized(
            identifiers, "name", services_to_use=["pubchem"], progressbar=False,
            minimum_number_of_crosschecks=crosschecks, max_workers=4,
        )
        assert [r and r.SMILES for r in results] == ["CO", "O", "CCO", "O", None]


def test_find_multiple_broadcasts_a_single_required_formula(mr, water_and_ethanol):
    results = mr.find_multiple_molecules_parallelized(
        ["methanol", "water"], "name", services_to_use=["pubchem"], progressbar=False,
        required_formulas="CH4O",
    )
    assert [r and r.SMILES for r in results] == ["CO", None]


def test_batch_results_line_up_with_the_identifiers(mr):
    class FakeBatch(ServiceAdapter):
        name = "pubchem"
        supported_modes = ("name", "cas")
        batch_method_name = "fake"

        def fetch_batch(self, resolver, identifiers, mode):
            return [[Molecule("CCO", [i], [], "", mode, "pubchem", 1, i)] for i in identifiers]

        def resolve_one(self, *args):
            return None

    mr._service_adapters.register(FakeBatch())
    identifiers = [["64-17-5"], ["water"], ["ethanol"]]
    results, modes = mr.get_molecules_using_batchmode_from(
        identifiers, [["cas"], ["name"], ["name"]], "pubchem", batch_size=None
    )
    assert [r and r[0].identifier for r in results["cas"]] == ["64-17-5", None, None]
    assert [r and r[0].identifier for r in results["name"]] == [None, "water", "ethanol"]


@pytest.mark.parametrize(
    "identifiers, modes",
    [(["C2H6O"], ["formula"]), ("C2H6O", "formula"), (["ethanol", "C2H6O"], ["name", "formula"])],
)
def test_required_formula_is_derived_from_formula_identifiers(mr, identifiers, modes):
    adapter = register(mr, "pubchem", {"C2H6O": [("CCO", "ethanol")]})
    assert mr.find_single_molecule(identifiers, modes, services_to_use=["pubchem"]).SMILES == "CCO"
    assert all(required == "C2H6O" for _, _, required in adapter.calls)


@pytest.mark.parametrize("strategy", ["first_hit", "exhaustive", "all_matches"])
def test_search_strategies_keep_the_given_synonyms_and_CAS(mr, strategy):
    register(mr, "pubchem", {"ethanol": [("CCO", None)], "64-17-5": [("CCO", None)]})
    molecule = mr.find_single_molecule(
        ["ethanol", "64-17-5"], ["name", "cas"], services_to_use=["pubchem"], search_strategy=strategy
    )
    assert "ethanol" in molecule.synonyms
    assert "64-17-5" in molecule.CAS


def test_services_listed_twice_are_rejected(mr):
    register(mr, "pubchem", {"x": [("CCO", "ethanol")]})
    with pytest.raises(ValueError):
        mr.find_single_molecule_crosschecked(
            ["x"], ["name"], services_to_use=["pubchem", "pubchem"], minimum_number_of_crosschecks=2
        )


def crosscheck(mr, services, minimum=1, **kwargs):
    return mr.find_single_molecule_crosschecked(
        ["ethanol", "CCO"], ["name", "smiles"], services_to_use=services,
        minimum_number_of_crosschecks=minimum, **kwargs
    )


@pytest.mark.parametrize("strategy", ["first_hit", "exhaustive"])
def test_services_without_a_hit_do_not_agree(mr, strategy):
    register(mr, "pubchem", {})
    register(mr, "srs", {})
    services = ["pubchem", "srs"]
    assert crosscheck(mr, services, 2, search_strategy=strategy) is None

    result = crosscheck(mr, services, search_strategy=strategy, include_evidence=True)
    assert (result.best_molecule.SMILES, result.best_molecule.number_of_crosschecks) == ("CCO", 0)
    assert result.ranked_candidates[0].service_agreement_count == 0


@pytest.mark.parametrize("strategy", ["first_hit", "exhaustive"])
def test_only_services_with_a_hit_are_crosschecks(mr, strategy):
    register(mr, "pubchem", {"CCO": [("CCO", "ethanol")]})
    register(mr, "srs", {})
    services = ["srs", "pubchem"]
    assert crosscheck(mr, services, 2, search_strategy=strategy) is None

    molecule = crosscheck(mr, services, search_strategy=strategy)
    assert (molecule.service, molecule.number_of_crosschecks) == ("pubchem", 1)


def test_given_structure_is_overruled_by_two_services_only(mr):
    register(mr, "srs", {})
    register(mr, "pubchem", {"ethanol": [("CCC", "propane")]})
    register(mr, "nist", {"ethanol": [("CCC", "propane")]})

    one = crosscheck(mr, ["srs", "pubchem"], include_evidence=True)
    assert (one.best_molecule.SMILES, one.best_molecule.number_of_crosschecks) == ("CCO", 0)
    assert set(one.grouped_by_structure) == {"CCO", "CCC"}

    two = crosscheck(mr, ["srs", "pubchem", "nist"], 2)
    assert (two.SMILES, two.number_of_crosschecks) == ("CCC", 2)


def test_shared_ion_search_is_not_a_crosscheck(mr, monkeypatch):
    monkeypatch.setattr(
        mr, "get_molecule_for_ion_from_partial_pubchem_search",
        lambda *args: [(Molecule("[Na+]", service="pubchem"), 1)],
    )
    register(mr, "pubchem", {})
    register(mr, "srs", {})

    def search(minimum):
        return mr.find_single_molecule_crosschecked(
            ["sodium"], ["name"], required_charge=1, services_to_use=["pubchem", "srs"],
            minimum_number_of_crosschecks=minimum,
        )

    assert search(2) is None
    assert (search(1).SMILES, search(1).number_of_crosschecks) == ("[Na+]", 0)


def test_all_matches_counts_a_service_once(mr):
    register(mr, "pubchem", {"ethanol": [("CCO", "ethanol")], "CCO": [("CCO", "ethanol")]})
    register(mr, "srs", {})
    assert crosscheck(mr, ["pubchem", "srs"], 2, search_strategy="all_matches") is None
    assert crosscheck(mr, ["pubchem", "srs"], search_strategy="all_matches").number_of_crosschecks == 1


def test_all_matches_keeps_given_structure_without_service_agreement(mr):
    register(mr, "srs", {})
    register(mr, "pubchem", {})
    services = ["srs", "pubchem"]
    result = crosscheck(mr, services, search_strategy="all_matches", include_evidence=True)
    assert (result.best_molecule.SMILES, result.best_molecule.number_of_crosschecks) == ("CCO", 0)
    assert result.ranked_candidates[0].service_agreement_count == 0
    assert crosscheck(mr, services, 2, search_strategy="all_matches") is None

    register(mr, "pubchem", {"ethanol": [("CCC", "propane")]})
    result = crosscheck(mr, services, search_strategy="all_matches")
    assert (result.SMILES, result.number_of_crosschecks) == ("CCO", 0)
    register(mr, "nist", {"ethanol": [("CCC", "propane")]})
    result = crosscheck(mr, services + ["nist"], 2, search_strategy="all_matches")
    assert (result.SMILES, result.number_of_crosschecks) == ("CCC", 2)


# --- cache ------------------------------------------------------------------


def test_resolver_can_be_reused_in_another_thread(tmp_path):
    resolver = MoleculeResolver(molecule_cache_db_path=str(tmp_path / "cache.db"))
    counts, errors = [], []

    def worker():
        for _ in range(2):
            try:
                with resolver:
                    counts.append(resolver.molecule_cache.count())
            except Exception as error:  # noqa: BLE001 - collected for the assertion
                errors.append(error)

    thread = threading.Thread(target=worker)
    thread.start()
    thread.join()
    assert errors == []
    assert counts == [0, 0]


def test_cache_exists_for_a_list_gives_booleans(mr):
    mr.molecule_cache.save("pubchem", "name", "a", None)
    assert mr.molecule_cache.exists(["pubchem"] * 2, ["name"] * 2, ["a", "b"]) == [True, False]


def test_cache_saves_a_repeated_identifier_once(mr):
    identifiers = ["water", "water"]
    with mr.query_molecule_cache_batchmode("pubchem", "name", identifiers) as (to_search, indices, results):
        for index, identifier in zip(indices, to_search):
            results[index] = [Molecule("O", ["water"], [], "962", "name", "pubchem", 1, identifier)]
    assert len(mr.molecule_cache.search("pubchem", "name", "water")) == 1

    with mr.query_molecule_cache("pubchem", "name", "water") as (available, molecules):
        assert available
    assert len(mr.molecule_cache.search("pubchem", "name", "water")) == 1


def test_cache_rejects_pipes_in_CAS_numbers(mr):
    with pytest.raises(ValueError):
        mr.molecule_cache.save(
            "pubchem", "name", "foo", Molecule("C", ["methane"], ["74-82-8|x"], "", "name", "pubchem", 1, "foo")
        )


@pytest.mark.parametrize(
    "expiration",
    [datetime.now() - timedelta(minutes=30), datetime.now(timezone.utc) - timedelta(minutes=30)],
    ids=["local", "utc"],
)
def test_delete_expired_keeps_entries_newer_than_the_expiration(tmp_path, expiration):
    db = str(tmp_path / "cache.db")
    with SqliteMoleculeCache(db) as cache:
        cache.save("pubchem", "name", "x", None)
    with SqliteMoleculeCache(db, expiration) as cache:
        assert cache.count() == 1
    with SqliteMoleculeCache(db, datetime.now() + timedelta(minutes=30)) as cache:
        assert cache.count() == 0


# --- case-insensitive names in the cache ------------------------------------


def _save(cache, identifier, SMILES, mode="name"):
    molecule = Molecule(SMILES, [], [], "", mode, "pubchem", 1, identifier) if SMILES else None
    cache.save("pubchem", mode, identifier, molecule)


def test_cache_saves_names_differing_in_case_once(mr):
    identifiers = ["water", "Water", "WATER"]
    with mr.query_molecule_cache_batchmode("pubchem", "name", identifiers) as (to_search, indices, results):
        for index, identifier in zip(indices, to_search):
            results[index] = [Molecule("O", ["water"], [], "962", "name", "pubchem", 1, identifier)]
    assert mr.molecule_cache.count() == 1
    assert [m.SMILES for m in mr.molecule_cache.search("pubchem", "name", "wAtEr")] == ["O"]


def test_cache_does_not_mix_spellings_saved_by_older_versions(mr):
    cache = mr.molecule_cache
    _save(cache, "water", None)  # e.g. a failed request cached as "not found"
    _save(cache, "Water", "O")
    _save(cache, "CO", "[C-]#[O+]")
    _save(cache, "Co", "[Co]")

    assert [m.SMILES for m in cache.search("pubchem", "name", "water")] == ["O"]  # has a structure
    assert [m.SMILES for m in cache.search("pubchem", "name", "Co")] == ["[Co]"]  # exact spelling
    assert [m.SMILES for m in cache.search("pubchem", "name", "co")] == ["[C-]#[O+]"]  # saved first
    results = cache.search(["pubchem"] * 3, ["name"] * 3, ["WATER", "Co", "CO"])
    assert [[m.SMILES for m in r] for r in results] == [["O"], ["[Co]"], ["[C-]#[O+]"]]
    assert cache.exists(["pubchem"] * 2, ["name"] * 2, ["wAtEr", "nothing"]) == [True, False]


def test_cache_is_case_sensitive_for_formulas_and_SMILES(mr):
    cache = mr.molecule_cache
    _save(cache, "CO", "[C-]#[O+]", mode="formula")
    _save(cache, "c1ccccc1", "c1ccccc1", mode="smiles")
    assert cache.search("pubchem", "formula", "Co") is None
    assert cache.search("pubchem", "smiles", "C1CCCCC1") is None

