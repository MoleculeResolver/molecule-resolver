"""Names that do not determine the structure: isotopic labels and stereo descriptors."""

from __future__ import annotations

from types import SimpleNamespace

import pytest

from moleculeresolver import MoleculeResolver
from moleculeresolver.chem.name_claims import (
    IsotopeClaim,
    audit_name_against_structure,
    apply_uniform_label,
    extract_isotope_claims,
    label_notation_variants,
    label_parent_name,
    NameParse,
    name_parse_from_opsin_xml,
    name_diagnostics_from_text,
    name_states_ring_form,
    stereo_descriptor_class,
    structure_carries_claimed_label,
    sugar_ring_form,
)
from moleculeresolver.molecule import Molecule
from moleculeresolver.services.opsin import (
    _is_acceptable_OPSIN_result,
    _split_OPSIN_verbose_log,
    _split_OPSIN_stderr_by_sentinel,
)

CAFFEINE = "Cn1cnc2c1c(=O)n(C)c(=O)n2C"
# Caffeine-d9 as sold: 1,3,7-tris(trideuteriomethyl)
CAFFEINE_D9 = (
    "[2H]C([2H])([2H])n1cnc2c1c(=O)n(C([2H])([2H])[2H])c(=O)n2C([2H])([2H])[2H]"
)
# OPSIN's choice for "Caffeine-d9": eight D on the methyls, one on C8
CAFFEINE_D9_OPSIN = (
    "[2H]c1nc2c(c(=O)n(C([2H])([2H])[2H])c(=O)n2C([2H])([2H])[2H])n1C([2H])[2H]"
)


@pytest.mark.parametrize(
    "name, expected",
    [
        ("Caffeine-d9", "D9"),
        ("Caffeine-D9", "D9"),
        ("d3-atropine", "D3"),
        ("[2H9]-caffeine", "D9"),
        ("(2H3)atropine", "D3"),
        ("Glucose-13C6", "13C6"),
        ("[13C6]-glucose", "13C6"),
        ("Urea-13C", "13C1"),
        ("Urea-15N2", "15N2"),
        ("L-Lysine-13C6,15N2", "13C6+15N2"),
        ("Carbamazepine-d10", "D10"),
        ("Caffeine", ""),
        ("D-glucose", ""),
        ("Vitamin D3", ""),
        ("2H-pyran-2-one", ""),
        ("pyrido[2,3-d]pyrimidine", ""),
    ],
)
def test_extract_isotope_claims(name, expected):
    claims = extract_isotope_claims(name)
    assert "+".join(c.display() for c in claims) == expected


def test_claims_are_merged_per_isotope():
    assert extract_isotope_claims("x-d3-d2") == (IsotopeClaim("H", 2, 5),)


@pytest.mark.parametrize(
    "name, expected",
    [
        ("alanine", "none"),
        ("glucose", "none"),
        ("menthol", "none"),
        ("S-adenosylmethionine", "none"),
        ("L-alanine", "explicit"),
        ("D-glucose", "explicit"),
        ("(2S,3R)-2,3-dihydroxybutanoic acid", "explicit"),
        ("(E)-but-2-ene", "explicit"),
        ("trans-2-hexene", "explicit"),
        ("17beta-estradiol", "explicit"),
        ("(+)-(R)-2-butanol", "explicit"),
        ("rac-ibuprofen", "explicit"),
        ("(-)-menthol", "rotation_only"),
        ("(+)-naproxen", "rotation_only"),
        ("l-menthol", "rotation_only"),
    ],
)
def test_stereo_descriptor_class(name, expected):
    assert stereo_descriptor_class(name) == expected


def test_audit_label_dropped():
    assert "isotope_label_missing" in audit_name_against_structure("Caffeine-d9", CAFFEINE)


def test_audit_label_counts_match_but_positions_unverified():
    flags = audit_name_against_structure("Caffeine-d9", CAFFEINE_D9)
    assert flags == ["isotope_position_unverified"]


def test_audit_label_count_mismatch_and_unexpected_label():
    assert "isotope_count_mismatch" in audit_name_against_structure(
        "Caffeine-d3", CAFFEINE_D9
    )
    assert "isotope_label_unexpected" in audit_name_against_structure("Caffeine", CAFFEINE_D9)


def test_audit_reports_opsin_diagnostics():
    flags = audit_name_against_structure(
        "Caffeine-d9", CAFFEINE_D9_OPSIN, ["APPEARS_AMBIGUOUS"]
    )
    assert flags[0] == "isotope_position_ambiguous"


def test_audit_stereo_from_convention_and_rotation_only():
    assert "stereo_assumed_by_source" in audit_name_against_structure(
        "alanine", "C[C@H](N)C(=O)O"
    )
    assert "stereo_assumed_by_source" not in audit_name_against_structure(
        "L-alanine", "C[C@H](N)C(=O)O"
    )
    # unassigned centres: honest, nothing chosen
    assert audit_name_against_structure("lactic acid", "CC(O)C(=O)O") == []
    assert "stereo_rotation_only" in audit_name_against_structure(
        "(-)-menthol", "CC(C)C1CCC(C)CC1O"
    )


def test_audit_optical_rotation_in_name():
    menthol = audit_name_against_structure("(-)-menthol", "CC(C)C1CCC(C)CC1O")
    assert "stereo_rotation_in_name" in menthol
    assert "stereo_rotation_only" in menthol
    # an (R) fixes the structure: the rotation is still in the name, not load-bearing
    butanol = audit_name_against_structure("(+)-(R)-2-butanol", "CC[C@@H](C)O")
    assert "stereo_rotation_in_name" in butanol
    assert "stereo_rotation_only" not in butanol
    assert "stereo_rotation_in_name" not in audit_name_against_structure(
        "(R)-2-butanol", "CC[C@@H](C)O"
    )
    assert "stereo_rotation_in_name" not in audit_name_against_structure(
        "(+/-)-menthol", "CC(C)C1CCC(C)CC1O"
    )


def test_name_diagnostics_from_merged_information():
    text = "chebi id: 1; WARNINGS: APPEARS_AMBIGUOUS, STEREOCHEMISTRY_IGNORED"
    assert name_diagnostics_from_text(text) == [
        "APPEARS_AMBIGUOUS",
        "STEREOCHEMISTRY_IGNORED",
    ]
    assert name_diagnostics_from_text("WARNINGS: stereo") == []


# --- OPSIN ------------------------------------------------------------------


def test_opsin_stderr_is_assigned_to_names_by_sentinel():
    tag = "ABCD1234"
    stderr = "\n".join(
        [
            "APPEARS_AMBIGUOUS: Position of hydrogen isotope on caffein",
            f"MRSENTINEL0X{tag} is unparsable due to ...",
            f"MRSENTINEL1X{tag} is unparsable due to ...",
            "STEREOCHEMISTRY_IGNORED: Optical rotation cannot be ...",
            f"MRSENTINEL2X{tag} is unparsable due to ...",
            "d3-atropine is unparsable due to ...",
            f"MRSENTINEL3X{tag} is unparsable due to ...",
        ]
    )
    assert _split_OPSIN_stderr_by_sentinel(stderr, 4, tag) == [
        ["APPEARS_AMBIGUOUS"],
        [],
        ["STEREOCHEMISTRY_IGNORED"],
        [],
    ]


@pytest.mark.parametrize(
    "information, smiles, allowed",
    [
        ("", "CCO", True),
        ("WARNINGS: stereo", "CC=CC", False),
        ("WARNINGS: APPEARS_AMBIGUOUS", CAFFEINE_D9_OPSIN, True),
        # the ignored (+)/(-) carried the stereochemistry: not acceptable
        ("WARNINGS: STEREOCHEMISTRY_IGNORED", "CC(C)C1CCC(C)CC1O", False),
        # (+)-(R)-2-butanol: the (R) supplies what the (+) cannot
        ("WARNINGS: STEREOCHEMISTRY_IGNORED", "CC[C@@H](C)O", True),
        ("WARNINGS: APPEARS_AMBIGUOUS, stereo", CAFFEINE_D9_OPSIN, False),
        ("allow_uninterpretable_stereo", "CCO", False),
    ],
)
def test_opsin_name_diagnostics_acceptance(information, smiles, allowed):
    molecule = Molecule(smiles, additional_information=information)
    assert _is_acceptable_OPSIN_result(molecule, False, True) is allowed
    if information:
        assert _is_acceptable_OPSIN_result(molecule, False, False) is False
    assert _is_acceptable_OPSIN_result(molecule, True, False) is True


# --- selection --------------------------------------------------------------


def _adapter_result(smiles, information=""):
    return SimpleNamespace(
        molecule=SimpleNamespace(SMILES=smiles),
        synonyms=["Caffeine-d9"],
        cas=set(),
        additional_information=information,
        mode_used="name",
        identifier_used="Caffeine-d9",
    )


def _resolver(monkeypatch, answers):
    mr = MoleculeResolver()
    # deterministic: no java run; the OPSIN reading is tested on its own below
    mr.name_parser = "regex"
    services = list(answers)
    mr.supported_modes_by_services = {s: ["name"] for s in services}
    mr._available_services = services
    monkeypatch.setattr(mr, "_check_parameters", lambda **_: None)
    monkeypatch.setattr(
        mr,
        "_check_and_flatten_identifiers_and_modes",
        lambda identifiers, modes: (list(identifiers), list(modes), list(identifiers), set(), None),
    )
    calls = []

    def fake_resolve(service, identifiers, modes, *_):
        calls.append(service)
        return answers[service]

    monkeypatch.setattr(mr, "_resolve_service_with_adapter", fake_resolve)
    return mr, calls


def test_first_hit_skips_an_unlabelled_hit_for_a_labelled_name(monkeypatch):
    mr, calls = _resolver(
        monkeypatch,
        {
            "svc1": _adapter_result(CAFFEINE),
            "svc2": _adapter_result(CAFFEINE_D9),
        },
    )
    result = mr.find_single_molecule(["Caffeine-d9"], ["name"])
    assert calls == ["svc1", "svc2"]
    assert result.service == "svc2"
    assert result.name_flags == ["isotope_position_unverified"]


def test_first_hit_prefers_registry_label_over_opsin_placement(monkeypatch):
    mr, _ = _resolver(
        monkeypatch,
        {
            "opsin": _adapter_result(CAFFEINE_D9_OPSIN, "WARNINGS: APPEARS_AMBIGUOUS"),
            "pubchem": _adapter_result(CAFFEINE_D9),
        },
    )
    result = mr.find_single_molecule(["Caffeine-d9"], ["name"])
    assert result.service == "pubchem"


def test_first_hit_falls_back_and_flags_when_no_service_keeps_the_label(monkeypatch):
    mr, _ = _resolver(
        monkeypatch,
        {
            "svc1": _adapter_result(CAFFEINE),
            "opsin": _adapter_result(CAFFEINE_D9_OPSIN, "WARNINGS: APPEARS_AMBIGUOUS"),
            "svc3": None,
        },
    )
    result = mr.find_single_molecule(["Caffeine-d9"], ["name"])
    # a labelled, arbitrarily placed structure beats the unlabelled parent
    assert result.service == "opsin"
    assert result.name_flags == [
        "isotope_position_ambiguous",
        "isotope_position_unverified",
    ]

    mr, _ = _resolver(monkeypatch, {"svc1": _adapter_result(CAFFEINE), "svc2": None})
    result = mr.find_single_molecule(["Caffeine-d9"], ["name"])
    assert result.service == "svc1"
    assert result.name_flags == ["isotope_label_missing"]


def test_unlabelled_name_is_unaffected(monkeypatch):
    mr, calls = _resolver(
        monkeypatch,
        {"svc1": _adapter_result(CAFFEINE), "svc2": _adapter_result(CAFFEINE_D9)},
    )
    result = mr.find_single_molecule(["Caffeine"], ["name"])
    assert calls == ["svc1"]
    assert result.name_flags == []


@pytest.mark.parametrize(
    "name, expected",
    [
        ("d3-atropine", ["atropine-d3"]),
        ("(2H3)atropine", ["atropine-d3"]),
        ("[2H9]-caffeine", ["caffeine-d9"]),
        ("caffeine-[D9]", ["caffeine-d9"]),
        ("Caffeine-D9", ["Caffeine-d9"]),
        ("[13C6]-glucose", ["glucose-13C6"]),
        ("[15N]urea", ["urea-15N"]),
        # already in suffix notation, or nothing to move
        ("Caffeine-d9", []),
        ("L-Lysine-13C6,15N2", []),
        ("Urea-13C", []),
        # locants are kept as given, not rewritten
        ("Testosterone-16,16,17-d3", []),
        # no label
        ("caffeine", []),
        ("2H-pyran", []),
        ("D-glucose", []),
        ("Vitamin D3", []),
    ],
)
def test_label_notation_variants(name, expected):
    assert label_notation_variants(name) == expected
    for variant in expected:
        assert extract_isotope_claims(variant) == extract_isotope_claims(name)


def test_expand_name_heuristically_keeps_the_label_before_dropping_it():
    mr = MoleculeResolver()
    names = mr.expand_name_heuristically("[2H9]-caffeine")
    assert names[0] == "[2H9]-caffeine"
    assert names.index("caffeine-d9") < names.index("caffeine")
    assert mr.expand_name_heuristically("d3-atropine") == ["d3-atropine", "atropine-d3"]


def _same(a, b):
    from rdkit import Chem

    return Chem.MolToInchiKey(Chem.MolFromSmiles(a)) == Chem.MolToInchiKey(Chem.MolFromSmiles(b))


def _name_dependent_resolver(monkeypatch, answers):
    """Services that answer only for certain names: answers[service][name] -> SMILES."""
    mr, _ = _resolver(monkeypatch, {s: None for s in answers})
    queried = []

    def fake_resolve(service, identifiers, modes, *_):
        queried.append(list(identifiers))
        for identifier in identifiers:
            smiles = answers[service].get(identifier)
            if smiles:
                return _adapter_result(smiles)
        return None

    monkeypatch.setattr(mr, "_resolve_service_with_adapter", fake_resolve)
    return mr, queried


def test_label_in_other_notation_is_retried_in_suffix_notation(monkeypatch):
    mr, queried = _name_dependent_resolver(
        monkeypatch, {"svc1": {"caffeine-d9": CAFFEINE_D9}, "svc2": {}}
    )
    result = mr.find_single_molecule(["[2H9]-caffeine"], ["name"])
    assert _same(result.SMILES, CAFFEINE_D9)
    assert "result_name_rewritten" in result.name_flags
    assert "isotope_position_unverified" in result.name_flags
    # first pass with the name as given, retry with the rewritten name added
    assert queried[0] == ["[2H9]-caffeine"]
    assert queried[-1] == ["[2H9]-caffeine", "caffeine-d9"]


def test_retry_replaces_an_ambiguous_opsin_placement(monkeypatch):
    mr, _ = _resolver(monkeypatch, {"opsin": None, "pubchem": None})

    def fake_resolve(service, identifiers, modes, *_):
        if service == "opsin":
            return _adapter_result(CAFFEINE_D9_OPSIN, "WARNINGS: APPEARS_AMBIGUOUS")
        if "caffeine-d9" in identifiers:
            return _adapter_result(CAFFEINE_D9)
        return None

    monkeypatch.setattr(mr, "_resolve_service_with_adapter", fake_resolve)
    result = mr.find_single_molecule(["[2H9]-caffeine"], ["name"])
    assert _same(result.SMILES, CAFFEINE_D9)
    assert "isotope_position_ambiguous" not in result.name_flags
    assert "result_name_rewritten" in result.name_flags


def test_no_retry_when_the_label_is_honoured_or_nothing_to_rewrite(monkeypatch):
    mr, queried = _name_dependent_resolver(
        monkeypatch, {"svc1": {"[2H9]-caffeine": CAFFEINE_D9}}
    )
    result = mr.find_single_molecule(["[2H9]-caffeine"], ["name"])
    assert result.name_flags == ["isotope_position_unverified"]
    assert queried == [["[2H9]-caffeine"]]

    mr, queried = _name_dependent_resolver(monkeypatch, {"svc1": {}})
    assert mr.find_single_molecule(["Caffeine-d9"], ["name"]) is None
    # nothing to rewrite; only the parent is looked up, for a possible build
    assert queried == [["Caffeine-d9"], ["Caffeine"]]


def test_retry_result_is_kept_only_if_it_honours_the_label_better(monkeypatch):
    mr, _ = _name_dependent_resolver(
        monkeypatch,
        {"svc1": {"d3-atropine": CAFFEINE, "atropine-d3": CAFFEINE}},
    )
    result = mr.find_single_molecule(["d3-atropine"], ["name"])
    assert result.name_flags == ["isotope_label_missing"]
    assert "result_name_rewritten" not in result.name_flags


LYSINE = "NCCCC[C@H](N)C(=O)O"
LYSINE_13C6_15N2 = "[15NH2][13CH2][13CH2][13CH2][13CH2][13C@H]([15NH2])[13C](=O)O"


@pytest.mark.parametrize(
    "name, parent",
    [
        ("L-Lysine-13C6,15N2", "L-Lysine"),
        ("d3-atropine", "atropine"),
        ("[2H9]-caffeine", "caffeine"),
        ("Testosterone-16,16,17-d3", None),
        ("caffeine", None),
    ],
)
def test_label_parent_name(name, parent):
    assert label_parent_name(name) == parent


@pytest.mark.parametrize(
    "name, parent, built",
    [
        ("L-Lysine-13C6,15N2", LYSINE, LYSINE_13C6_15N2),
        ("Urea-13C", "NC(N)=O", "N[13C](N)=O"),
        ("Benzene-d6", "c1ccccc1", "[2H]c1c([2H])c([2H])c([2H])c([2H])c1[2H]"),
        # positions would be a choice: not built
        ("Caffeine-d9", CAFFEINE, None),
        ("Glycine-13C", "NCC(=O)O", None),
        # the parent is already labelled
        ("Urea-13C", "N[13C](N)=O", None),
    ],
)
def test_apply_uniform_label(name, parent, built):
    result = apply_uniform_label(parent, extract_isotope_claims(name))
    if built is None:
        assert result is None
    else:
        assert _same(result, built)


def test_label_position_is_not_unverified_when_every_atom_is_labelled():
    assert audit_name_against_structure("L-Lysine-13C6,15N2", LYSINE_13C6_15N2) == []
    assert audit_name_against_structure("Urea-13C", "N[13C](N)=O") == []
    assert audit_name_against_structure("Glycine-15N", "[15NH2]CC(=O)O") == []
    assert audit_name_against_structure("Glycine-2-13C", "NC[13C](=O)O") == [
        "isotope_position_unverified"
    ]


def test_label_is_built_on_the_parent_when_no_source_has_the_labelled_compound(monkeypatch):
    mr, queried = _name_dependent_resolver(
        monkeypatch, {"svc1": {"L-Lysine": LYSINE}, "svc2": {}}
    )
    result = mr.find_single_molecule(["L-Lysine-13C6,15N2"], ["name"])
    assert _same(result.SMILES, LYSINE_13C6_15N2)
    assert result.name_flags == ["result_built_from_parent"]
    assert result.CAS == []
    assert result.additional_information.startswith("label built: 13C6,15N2")
    assert "'L-Lysine' (svc1)" in result.additional_information
    assert ["L-Lysine"] in queried


def test_label_is_not_built_when_positions_would_be_a_choice(monkeypatch):
    mr, _ = _name_dependent_resolver(monkeypatch, {"svc1": {"Caffeine": CAFFEINE}})
    assert mr.find_single_molecule(["Caffeine-d9"], ["name"]) is None


def test_label_is_not_built_when_a_source_has_the_labelled_compound(monkeypatch):
    mr, queried = _name_dependent_resolver(
        monkeypatch,
        {"svc1": {"L-Lysine-13C6,15N2": LYSINE_13C6_15N2, "L-Lysine": LYSINE}},
    )
    result = mr.find_single_molecule(["L-Lysine-13C6,15N2"], ["name"])
    assert "result_built_from_parent" not in result.name_flags
    assert queried == [["L-Lysine-13C6,15N2"]]


def test_opsin_bonus_is_withheld_from_underdetermined_opsin_results():
    from moleculeresolver.resolution.models import build_structure_group_candidates

    mr = MoleculeResolver()
    ambiguous = Molecule(
        CAFFEINE_D9_OPSIN,
        mode="name",
        service="opsin",
        additional_information="WARNINGS: APPEARS_AMBIGUOUS",
    )
    plain = Molecule("CCO", mode="name", service="opsin")
    candidates = build_structure_group_candidates(
        mr, {CAFFEINE_D9_OPSIN: [ambiguous], "CCO": [plain]}
    )
    support = {c.smiles: c.supports_opsin_name_match for c in candidates}
    assert support == {CAFFEINE_D9_OPSIN: False, "CCO": True}


def test_registry_label_beats_opsin_placement_in_consensus():
    mr = MoleculeResolver()
    groups = {
        CAFFEINE_D9_OPSIN: [
            Molecule(CAFFEINE_D9_OPSIN, service="opsin", additional_information="WARNINGS: APPEARS_AMBIGUOUS")
        ],
        CAFFEINE_D9: [Molecule(CAFFEINE_D9, service="pubchem")],
    }
    kept = mr._prefer_registry_labels(groups, lambda m: m.additional_information)
    assert list(kept) == [CAFFEINE_D9]
    only_opsin = {CAFFEINE_D9_OPSIN: groups[CAFFEINE_D9_OPSIN]}
    assert mr._prefer_registry_labels(only_opsin, lambda m: m.additional_information) == only_opsin


# --- ChEBI ------------------------------------------------------------------


def test_chebi_name_normalisation():
    from moleculeresolver.services.chebi import _normalized_name

    mr = MoleculeResolver()
    assert _normalized_name(mr, "caffeine-<em>d</em><small><sub>9</sub></small>") == _normalized_name(
        mr, "Caffeine-d9"
    )
    assert _normalized_name(mr, "dichloro(difluoro)methane") == _normalized_name(
        mr, "dichlorodifluoromethane"
    )
    assert _normalized_name(mr, "β-alanine") == _normalized_name(mr, "beta-alanine")
    assert _normalized_name(mr, "(-)-menthol") != _normalized_name(mr, "menthol")
    assert _normalized_name(mr, "(-)-menthol") != _normalized_name(mr, "(+)-menthol")
    assert _normalized_name(mr, "glucose 6-monomycolate") != _normalized_name(mr, "glucose")


def test_chebi_smiles_that_contradicts_its_inchi_is_replaced():
    from moleculeresolver.services.chebi import _entity_SMILES

    mr = MoleculeResolver()
    # CHEBI:177330, caffeine-d9: the SMILES lost its deuterium labels
    entity = {
        "default_structure": {
            "smiles": "CC(C)(C)n1c(=O)c2c(ncn2C(C)(C)C)n(C(C)(C)C)c1=O",
            "standard_inchi": "InChI=1S/C8H10N4O2/c1-10-4-9-6-5(10)7(13)12(3)8(14)11(6)2/h4H,1-3H3/i1D3,2D3,3D3",
            "standard_inchi_key": "RYYVLZVUVIJVGH-GQALSZNTSA-N",
        }
    }
    smiles = _entity_SMILES(mr, entity)
    assert structure_carries_claimed_label("Caffeine-d9", smiles)
    consistent = {"default_structure": {"smiles": "CCO", "standard_inchi": "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3", "standard_inchi_key": "LFQSCWFLJHTTHZ-UHFFFAOYSA-N"}}
    assert _entity_SMILES(mr, consistent) == "CCO"


# --- OPSIN's parse tree decides where OPSIN parses the name -------------------

LEUCINE_15N_TREE = """<molecule name="L-Leucine-15N">
  <wordRule wordRule="simple" type="full" value="L-Leucine-15N">
    <word type="full" value="L-Leucine-15N">
      <root>
        <stereoChemistry type="dlStereochemistry" value="l" subsequentUnsemanticToken="-">l</stereoChemistry>
        <group type="aminoAcid" subType="endInIne" value="N[C@@H](CC(C)C)C">leuc</group>
        <ine value="ine">ine</ine>
        <isotopeSpecification type="boughtonSystem">-15N</isotopeSpecification>
      </root>
    </word>
  </wordRule>
</molecule>"""


def test_name_parse_from_opsin_xml():
    parse = name_parse_from_opsin_xml(LEUCINE_15N_TREE)
    assert parse.parsed
    assert parse.isotope_tokens == ("-15N",)
    assert parse.stereo_types == ("dlStereochemistry",)
    assert not name_parse_from_opsin_xml("").parsed
    assert not name_parse_from_opsin_xml("<molecule").parsed


def test_opsin_verbose_log_is_assigned_to_names_by_sentinel():
    log = "\n".join(
        [
            "DEBUG - L-Leucine-15N",
            "DEBUG - " + LEUCINE_15N_TREE,
            "DEBUG - <molecule name=\"L-Leucine-15N\"><root/></molecule>",
            "DEBUG - MRSENTINEL0XTAG is unparsable",
            "DEBUG - d3-atropine",
            "DEBUG - d3-atropine is unparsable due to ...",
            "DEBUG - MRSENTINEL1XTAG is unparsable",
        ]
    )
    leucine, atropine = _split_OPSIN_verbose_log(log, 2, "TAG")
    # the first tree, which still holds every token
    assert leucine.isotope_tokens == ("-15N",)
    assert not atropine.parsed


def _parsed(isotopes=(), stereo_types=(), stereo_tokens=()):
    return NameParse(True, tuple(isotopes), tuple(stereo_types), tuple(stereo_tokens))


@pytest.mark.parametrize(
    "name, parse, label, stereo",
    [
        # OPSIN decides: its tokens, not the spelling
        ("L-Leucine-15N", _parsed(["-15N"], ["dlStereochemistry"]), "15N1", "explicit"),
        ("[2H9]-caffeine", _parsed(["2H9"]), "D9", "none"),
        ("[13C]urea", _parsed(["13C"]), "13C1", "none"),
        ("2H-pyran", _parsed(), "", "none"),
        ("l-alanine", _parsed([], ["dlStereochemistry"], ["l"]), "", "explicit"),
        ("(-)-menthol", _parsed([], ["opticalRotation"], ["(-)-"]), "", "rotation_only"),
        ("(+/-)-menthol", _parsed([], ["opticalRotation"], ["(+/-)-"]), "", "explicit"),
        ("S-adenosylmethionine", _parsed(), "", "none"),
        # OPSIN could not parse it: the regular expressions decide
        ("d3-atropine", NameParse(False), "D3", "none"),
        ("L-Lysine-13C6,15N2", NameParse(False), "13C6,15N2", "explicit"),
    ],
)
def test_opsin_parse_decides_where_available(name, parse, label, stereo):
    claims = extract_isotope_claims(name, parse)
    assert ",".join(c.display() for c in claims) == label
    assert stereo_descriptor_class(name, parse) == stereo


def test_resolver_reads_names_with_opsin_and_records_it(monkeypatch):
    mr, _ = _name_dependent_resolver(
        monkeypatch, {"svc1": {"[2H9]-caffeine": CAFFEINE_D9}}
    )
    mr.name_parser = "opsin"
    parses = {"[2H9]-caffeine": _parsed(["2H9"]), "caffeine": _parsed()}
    monkeypatch.setattr(
        mr,
        "get_OPSIN_name_parses",
        lambda names: {n: parses.get(n, NameParse(False)) for n in names},
    )
    result = mr.find_single_molecule(["[2H9]-caffeine"], ["name"])
    assert result.name_interpretation == {
        "[2H9]-caffeine": {"parsed_by": "opsin", "label": "D9", "stereo": "none"}
    }

    mr.name_parser = "regex"
    result = mr.find_single_molecule(["[2H9]-caffeine"], ["name"])
    assert result.name_interpretation["[2H9]-caffeine"]["parsed_by"] == "regex"


def test_built_label_keeps_the_evidence_return_type(monkeypatch):
    from moleculeresolver.resolution import ResolutionResult

    mr, _ = _name_dependent_resolver(monkeypatch, {"svc1": {}})
    evidence = ResolutionResult(
        best_molecule=Molecule(LYSINE, ["L-Lysine"], [], "", "name", "svc1"),
        ranked_candidates=[],
        grouped_by_structure={},
        selected_smiles=LYSINE,
        selection_reason="consensus",
    )

    def search(identifiers, modes, **kwargs):
        return evidence if identifiers == ["L-Lysine"] else None

    result = mr._with_label_notation_retry(search, ["L-Lysine-13C6,15N2"], ["name"], {})
    assert isinstance(result, ResolutionResult)
    assert _same(result.best_molecule.SMILES, LYSINE_13C6_15N2)
    assert "result_built_from_parent" in result.best_molecule.name_flags


# --- ring form of free monosaccharides --------------------------------------

GLUCOSE_OPEN = "O=C[C@H](O)[C@@H](O)[C@H](O)[C@H](O)CO"
GLUCOSE_PYRANOSE = "C([C@@H]1[C@H]([C@@H]([C@H](C(O1)O)O)O)O)O"
ALPHA_GLUCOSE = "OC[C@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@@H]1O"
RIBOFURANOSE = "OC[C@H]1OC(O)[C@H](O)[C@@H]1O"
FRUCTOSE_OPEN = "OC[C@@H](O)[C@@H](O)[C@H](O)C(=O)CO"
LACTOSE = "OC[C@H]1O[C@@H](O[C@H]2[C@H](O)[C@@H](O)C(O)O[C@@H]2CO)[C@H](O)[C@@H](O)[C@H]1O"


@pytest.mark.parametrize(
    "smiles, form, anomer",
    [
        (GLUCOSE_OPEN, "open-chain", None),
        (GLUCOSE_PYRANOSE, "pyranose", False),
        (ALPHA_GLUCOSE, "pyranose", True),
        (RIBOFURANOSE, "furanose", False),
        (FRUCTOSE_OPEN, "open-chain", None),
        ("O=C[CH2][C@@H](O)[C@H](O)[C@H](O)CO", "open-chain", None),  # 2-deoxy sugar
        ("NC1C(O)OC(CO)C(O)C1O", "pyranose", False),  # glucosamine
        ("O=CC(N)C(O)C(O)C(O)CO", "open-chain", None),  # glucosamine, open chain
        ("CC(=O)N[C@@H]1[C@@H](O)[C@H](O)[C@@H](CO)O[C@H]1O", "pyranose", True),  # GlcNAc
        ("CC(=O)NC(C=O)C(O)C(O)C(O)CO", "open-chain", None),  # GlcNAc, open chain
        ("O=C(O)C1OC(O)C(O)C(O)C1O", "pyranose", False),  # glucuronic acid
        ("O=CC(O)C(O)C(O)C(O)C(=O)O", "open-chain", None),  # glucuronic acid, open chain
    ],
)
def test_sugar_ring_form(smiles, form, anomer):
    result = sugar_ring_form(smiles)
    assert result == {"form": form, "anomer_assigned": anomer}


@pytest.mark.parametrize(
    "smiles",
    [
        "OC[C@H](O)C=O",  # glyceraldehyde: too small to cyclise
        "OCC(=O)CO",  # dihydroxyacetone
        "OCCCC=O",  # 4-hydroxybutanal: not a sugar
        "OC[C@H](O)[C@@H](O)[C@H](O)[C@H](O)CO",  # glucitol: no carbonyl
        "CO[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O",  # glycoside
        "OC[C@H]1OC(=O)[C@H](O)[C@@H](O)[C@@H]1O",  # lactone
        "OP(=O)(O)OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O",  # phosphate
        LACTOSE,  # disaccharide
        "O=C(O)[C@H](O)[C@@H](O)[C@H](O)[C@H](O)CO",  # gluconic acid: the C=O is an acid
        "COC(=O)C(O)C(O)C(O)C(O)CO",  # methyl gluconate: ester
        "NC(=O)C(O)C(O)C(O)C(O)CO",  # gluconamide: amide
        "O=C(O)CC(C(=O)O)C(=O)C(=O)O",  # oxalosuccinic acid: acid OH is not an alcohol
        "NC1OC(CO)C(O)C(O)C1O",  # glucosylamine: N-glycoside
        "CNCC(O)C(O)C(O)C(O)CO",  # N-methylglucamine
        "OCC(O)C1OC(=O)C(O)=C1O",  # ascorbic acid
        "OC1C(O)C(O)C(O)C(O)C1O",  # inositol: no ring oxygen
        "C[C@]12CC[C@H]3[C@@H](CCC4=CC(=O)CC[C@@]34C)[C@@H]1CC[C@@H]2O",
        "CCO",
        "",
    ],
)
def test_sugar_ring_form_rejects_non_sugars(smiles):
    assert sugar_ring_form(smiles) is None


@pytest.mark.parametrize(
    "name",
    [
        "D-glucopyranose",
        "D-ribofuranose",
        "aldehydo-D-glucose",
        "alpha-D-glucose",
        "beta-D-glucopyranose",
        "open-chain glucose",
        "keto-D-fructose",
        "a-D-glucose",
        "b-L-fucose",
        "Glcp",
        "beta-D-GlcpNAc",
    ],
)
def test_name_states_ring_form(name):
    assert name_states_ring_form(name)


@pytest.mark.parametrize(
    "name",
    [
        "glucose",
        "D-glucose",
        "L-arabinose",
        "dextrose",
        "Glucose-13C6",
        "glucosamine",
        # a configurational stem does not state the ring form
        "D-arabino-hex-2-ulose",
        "2-deoxy-D-erythro-pentose",
        "hexose",
        # not a sugar abbreviation
        "Deep",
    ],
)
def test_name_does_not_state_ring_form(name):
    assert not name_states_ring_form(name)


def test_audit_ring_form_unspecified_for_bare_sugar_names():
    for smiles in (GLUCOSE_OPEN, GLUCOSE_PYRANOSE):
        assert "ring_form_unspecified" in audit_name_against_structure("glucose", smiles)
    assert "ring_form_unspecified" in audit_name_against_structure("D-fructose", FRUCTOSE_OPEN)


def test_audit_ring_form_flags_labelled_sugar():
    labelled = "O=[13CH][13C@H](O)[13C@@H](O)[13C@H](O)[13C@H](O)[13CH2]O"
    flags = audit_name_against_structure("Glucose-13C6", labelled)
    assert "ring_form_unspecified" in flags


def test_audit_ring_form_not_flagged_when_name_states_it():
    assert "ring_form_unspecified" not in audit_name_against_structure(
        "alpha-D-glucose", ALPHA_GLUCOSE
    )
    assert "ring_form_unspecified" not in audit_name_against_structure(
        "D-ribofuranose", RIBOFURANOSE
    )
    assert "ring_form_unspecified" not in audit_name_against_structure(
        "aldehydo-D-glucose", GLUCOSE_OPEN
    )


def test_audit_ring_form_not_flagged_for_other_molecules():
    assert "ring_form_unspecified" not in audit_name_against_structure("lactose", LACTOSE)
    assert "ring_form_unspecified" not in audit_name_against_structure("caffeine", CAFFEINE)
    assert "ring_form_unspecified" not in audit_name_against_structure(
        "gluconic acid", "O=C(O)[C@H](O)[C@@H](O)[C@H](O)[C@H](O)CO"
    )


def test_audit_ring_form_flags_amino_sugar():
    flags = audit_name_against_structure("D-glucosamine", "NC1C(O)OC(CO)C(O)C1O")
    assert "ring_form_unspecified" in flags


def test_flag_aliases_and_severity():
    import warnings
    from moleculeresolver.chem.flags import (
        DEPRECATED_FLAG_ALIASES, FLAG_SEVERITY, flag_severity)
    from moleculeresolver.molecule import Molecule

    assert set(DEPRECATED_FLAG_ALIASES.values()) <= set(FLAG_SEVERITY)
    assert flag_severity("label_dropped") == "wrong"
    m = Molecule(name_flags=["isotope_label_missing"])
    m.name_flags.append("stereo_rotation_in_name")
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        assert "label_dropped" in m.name_flags
        assert "optical_rotation_in_name" in m.name_flags
        assert "label_built" not in m.name_flags
    assert len(w) == 3 and w[0].category is DeprecationWarning
