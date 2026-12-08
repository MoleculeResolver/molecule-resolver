from __future__ import annotations

import pytest

from moleculeresolver import MoleculeResolver
from moleculeresolver.molecule import Molecule
from moleculeresolver.moleculeresolver import _MATCH_COLLECTOR
from moleculeresolver.services import ServiceAdapter, ServiceSearchResult

PROPANOL = "CCCO"
ISOPROPANOL = "CC(C)O"
METHANOL = "CO"


class FakeAdapter(ServiceAdapter):
    """Returns the given structures through the real filter_and_combine_molecules."""

    def __init__(self, name, matches_by_identifier):
        self.name = name
        self.matches_by_identifier = matches_by_identifier

    def resolve_one(self, resolver, identifier, mode, rf, rc, rst):
        molecules = [
            Molecule(smiles, [synonym], [], f"{self.name}-{i}", mode, self.name, 1, identifier)
            for i, (smiles, synonym) in enumerate(
                self.matches_by_identifier.get(identifier, [])
            )
        ]
        if not molecules:
            return None
        cmp = resolver.filter_and_combine_molecules(molecules, rf, rc, rst)
        if cmp is None:
            return None
        return ServiceSearchResult(
            molecule=cmp,
            mode_used=mode,
            identifier_used=identifier,
            additional_information=cmp.additional_information,
            current_service=self.name,
            synonyms=list(cmp.synonyms),
            cas=set(cmp.CAS),
        )


@pytest.fixture
def mr(monkeypatch):
    monkeypatch.setattr(MoleculeResolver, "get_java_path", lambda self: None)
    return MoleculeResolver()


def _register(mr, name, matches):
    mr._service_adapters.register(FakeAdapter(name, matches))


def test_collector_sees_all_matches_but_return_value_is_unchanged(mr):
    molecules = [
        Molecule(PROPANOL, ["propanol"], [], "a", "name", "pubchem", 1, "x"),
        Molecule(ISOPROPANOL, ["isopropanol"], [], "b", "name", "pubchem", 1, "x"),
    ]
    matches = []
    token = _MATCH_COLLECTOR.set(matches)
    try:
        result = mr.filter_and_combine_molecules(molecules)
    finally:
        _MATCH_COLLECTOR.reset(token)

    assert result.SMILES == PROPANOL  # legacy behaviour: first one only
    assert [m.SMILES for m in matches] == [PROPANOL, ISOPROPANOL]


def test_collector_is_inactive_by_default(mr):
    assert _MATCH_COLLECTOR.get() is None
    mr.filter_and_combine_molecules(
        [Molecule(PROPANOL, ["propanol"], [], "a", "name", "pubchem", 1, "x")]
    )
    assert _MATCH_COLLECTOR.get() is None


def test_collect_all_matches_returns_ranked_candidates(mr):
    _register(mr, "pubchem", {"p": [(PROPANOL, "propanol"), (ISOPROPANOL, "iso")]})

    candidates = mr._collect_all_matches("pubchem", [("p", "name")], None, None, None)

    assert [(c["SMILES"], c["provider_rank"]) for c in candidates] == [
        (PROPANOL, 0),
        (ISOPROPANOL, 1),
    ]
    assert all(c["service"] == "pubchem" for c in candidates)
    assert _MATCH_COLLECTOR.get() is None


def test_collect_all_matches_merges_same_structure_over_identifiers(mr):
    _register(
        mr,
        "pubchem",
        {
            "a": [(METHANOL, "methanol-a"), (PROPANOL, "propanol-a")],
            "b": [(PROPANOL, "propanol-b")],
        },
    )

    candidates = mr._collect_all_matches(
        "pubchem", [("a", "name"), ("b", "name")], None, None, None
    )

    by_smiles = {c["SMILES"]: c for c in candidates}
    assert len(candidates) == 2
    assert by_smiles[PROPANOL]["synonyms"] == ["propanol-a", "propanol-b"]
    # best rank over the identifiers: second for "a", first for "b"
    assert by_smiles[PROPANOL]["provider_rank"] == 0
    assert by_smiles[METHANOL]["provider_rank"] == 0


def test_collect_all_matches_resets_collector_on_error(mr):
    class Boom(FakeAdapter):
        def resolve_one(self, *args, **kwargs):
            raise RuntimeError("boom")

    mr._service_adapters.register(Boom("pubchem", {}))

    with pytest.raises(RuntimeError):
        mr._collect_all_matches("pubchem", [("a", "name")], None, None, None)

    assert _MATCH_COLLECTOR.get() is None


def test_collect_all_matches_unknown_service_is_empty(mr):
    assert mr._collect_all_matches("nonexistent", [("a", "name")], None, None, None) == []


def _two_services(mr):
    # pubchem ranks propanol first, but cir agrees with pubchem's second match
    _register(mr, "pubchem", {"x": [(PROPANOL, "propanol"), (ISOPROPANOL, "isopropanol")]})
    _register(mr, "cir", {"x": [(ISOPROPANOL, "isopropanol")]})


def test_find_single_molecule_all_matches_prefers_structure_most_services_support(mr):
    _two_services(mr)

    exhaustive = mr.find_single_molecule(
        ["x"], ["name"], services_to_use=["pubchem", "cir"], search_strategy="exhaustive"
    )
    all_matches = mr.find_single_molecule(
        ["x"], ["name"], services_to_use=["pubchem", "cir"], search_strategy="all_matches"
    )

    # exhaustive only sees pubchem's first match, so the structures tie 1:1
    assert exhaustive.SMILES == PROPANOL
    assert all_matches.SMILES == ISOPROPANOL


def test_find_single_molecule_all_matches_counts_services_not_identifiers(mr):
    # pubchem lists propanol under two identifiers, cir lists isopropanol once;
    # counting entries would make propanol win 2:1, counting services ties 1:1
    # and the better provider rank decides (both are rank 0, so first seen wins)
    _register(mr, "pubchem", {"a": [(PROPANOL, "alpha propanol")], "b": [(PROPANOL, "beta propanol")]})
    _register(mr, "cir", {"a": [(ISOPROPANOL, "gamma isopropanol")]})

    result = mr.find_single_molecule(
        ["a", "b"],
        ["name", "name"],
        services_to_use=["pubchem", "cir"],
        search_strategy="all_matches",
    )

    assert result.SMILES == PROPANOL
    assert {"alpha propanol", "beta propanol"} <= set(result.synonyms)


def test_find_single_molecule_all_matches_returns_none_without_matches(mr):
    _register(mr, "pubchem", {})

    assert (
        mr.find_single_molecule(
            ["x"], ["name"], services_to_use=["pubchem"], search_strategy="all_matches"
        )
        is None
    )


def test_crosschecked_all_matches_groups_across_services(mr):
    _two_services(mr)

    result = mr.find_single_molecule_crosschecked(
        ["x"],
        ["name"],
        services_to_use=["pubchem", "cir"],
        search_strategy="all_matches",
    )

    assert result.SMILES == ISOPROPANOL
    assert result.number_of_crosschecks == 2
    assert {"pubchem", "cir"} == set(result.service.split("; "))


def test_crosschecked_all_matches_same_service_twice_does_not_raise(mr):
    # same service finds the same structure through two identifiers; this must
    # be one vote, and combining must not fail on the differing identifiers
    _register(mr, "pubchem", {"a": [(PROPANOL, "alpha propanol")], "b": [(PROPANOL, "beta propanol")]})
    _register(mr, "cir", {"a": [(PROPANOL, "delta propanol")]})

    result = mr.find_single_molecule_crosschecked(
        ["a", "b"],
        ["name", "name"],
        services_to_use=["pubchem", "cir"],
        search_strategy="all_matches",
        minimum_number_of_crosschecks=2,
    )

    assert result.SMILES == PROPANOL
    assert result.number_of_crosschecks == 2


def test_crosschecked_all_matches_respects_minimum_crosschecks(mr):
    _register(mr, "pubchem", {"x": [(PROPANOL, "p")]})
    _register(mr, "cir", {"x": [(ISOPROPANOL, "i")]})

    assert (
        mr.find_single_molecule_crosschecked(
            ["x"],
            ["name"],
            services_to_use=["pubchem", "cir"],
            search_strategy="all_matches",
            minimum_number_of_crosschecks=2,
        )
        is None
    )


def test_crosschecked_all_matches_include_evidence(mr):
    _two_services(mr)

    result = mr.find_single_molecule_crosschecked(
        ["x"],
        ["name"],
        services_to_use=["pubchem", "cir"],
        search_strategy="all_matches",
        include_evidence=True,
    )

    assert result.best_molecule.SMILES == ISOPROPANOL
    assert set(result.grouped_by_structure) == {PROPANOL, ISOPROPANOL}


def test_crosschecked_all_matches_ignore_exceptions(mr):
    class Boom(FakeAdapter):
        def resolve_one(self, *args, **kwargs):
            raise RuntimeError("boom")

    mr._service_adapters.register(Boom("pubchem", {}))
    _register(mr, "cir", {"x": [(PROPANOL, "p")]})

    with pytest.raises(RuntimeError):
        mr.find_single_molecule_crosschecked(
            ["x"], ["name"], services_to_use=["pubchem", "cir"], search_strategy="all_matches"
        )

    result = mr.find_single_molecule_crosschecked(
        ["x"],
        ["name"],
        services_to_use=["pubchem", "cir"],
        search_strategy="all_matches",
        ignore_exceptions=True,
    )
    assert result.SMILES == PROPANOL


def test_invalid_search_strategy_is_rejected(mr):
    with pytest.raises(ValueError, match="all_matches"):
        mr.find_single_molecule(["x"], ["name"], search_strategy="nope")


def test_parallelized_all_matches_runs_each_molecule_independently(mr):
    # worker threads must not see each other's collected matches
    _register(mr, "pubchem", {"x": [(PROPANOL, "propanol"), (ISOPROPANOL, "isopropanol")],
                              "y": [(METHANOL, "methanol")]})
    _register(mr, "cir", {"x": [(ISOPROPANOL, "isopropanol")], "y": [(METHANOL, "methanol")]})

    results = mr.find_multiple_molecules_parallelized(
        [["x"], ["y"]],
        [["name"], ["name"]],
        services_to_use=["pubchem", "cir"],
        progressbar=False,
        search_strategy="all_matches",
    )

    assert [m.SMILES for m in results] == [ISOPROPANOL, METHANOL]
    assert _MATCH_COLLECTOR.get() is None
