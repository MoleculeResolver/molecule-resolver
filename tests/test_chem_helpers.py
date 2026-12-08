"""Offline tests of the chemistry helpers (moleculeresolver/chem).

Several tests guard against helpers changing cached results (formula dictionaries,
RDKit mols), which once made one call change the answer of a later one.
"""

from __future__ import annotations

import pytest
from rdkit import Chem

from moleculeresolver import Molecule, MoleculeResolver


@pytest.fixture(autouse=True)
def skip_java_detection(monkeypatch):
    monkeypatch.setattr(MoleculeResolver, "get_java_path", lambda self: None)


@pytest.fixture
def mr(tmp_path):
    # a fresh instance per test: the helpers cache per instance, and some tests
    # check that one call does not change the result of a later one
    with MoleculeResolver(molecule_cache_db_path=str(tmp_path / "cache.db")) as resolver:
        yield resolver


# --- identifiers -----------------------------------------------------------


@pytest.mark.parametrize(
    "cas, valid",
    [
        ("7732-18-5", True),  # water
        ("64-17-5", True),  # ethanol
        ("50-00-0", True),  # formaldehyde
        ("7732-18-4", False),  # wrong check digit
        ("64-17-6", False),
        ("7732185", False),  # no hyphens
        ("77321-85", False),
        ("1-11-1", False),  # first group too short
        ("", False),
        (None, False),
        (7732185, False),
    ],
)
def test_is_valid_CAS(mr, cas, valid):
    assert mr.is_valid_CAS(cas) is valid


def test_expand_CAS_heuristically_keeps_valid_numbers(mr):
    assert mr.expand_CAS_heuristically("64-17-5") == ["64-17-5"]


def test_expand_CAS_heuristically_fixes_one_typo_on_neighbouring_keys(mr):
    candidates = mr.expand_CAS_heuristically("64-17-6")
    assert "64-17-5" in candidates
    assert all(mr.is_valid_CAS(c) for c in candidates)


def test_expand_CAS_heuristically_accepts_a_list(mr):
    assert mr.expand_CAS_heuristically(["64-17-5", "64-17-6"])[0] == ["64-17-5"]


@pytest.mark.parametrize(
    "smiles, valid",
    [("CCO", True), ("c1ccccc1", True), ("[Na+].[Cl-]", True), ("C1CC", False),
     ("C*C", False), ("", False), (None, False)],
)
def test_is_valid_SMILES(mr, smiles, valid):
    assert mr.is_valid_SMILES(smiles) is valid


def test_is_valid_InChI_and_InChIKey(mr):
    assert mr.is_valid_InChI("InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3")
    assert not mr.is_valid_InChI("InChI=1S/garbage")
    assert not mr.is_valid_InChI("CCO")
    assert mr.is_valid_InChIKey("LFQSCWFLJHTTHZ-UHFFFAOYSA-N")
    assert not mr.is_valid_InChIKey("LFQSCWFLJHTTHZ-UHFFFAOYSA")
    assert not mr.is_valid_InChIKey("lfqscwfljhtthz-uhfffaoysa-n")


# --- formula ---------------------------------------------------------------


@pytest.mark.parametrize(
    "formula, expected",
    [
        ("C6H12O6", {"C": 6, "H": 12, "O": 6}),
        ("CH3CH2OH", {"C": 2, "H": 6, "O": 1}),
        ("Ca(OH)2", {"Ca": 1, "O": 2, "H": 2}),
        ("Fe2(SO4)3", {"Fe": 2, "S": 3, "O": 12}),
        ("C2H5[NH3]Cl", {"C": 2, "H": 8, "N": 1, "Cl": 1}),
        ("NaCl", {"Na": 1, "Cl": 1}),
    ],
)
def test_formula_to_dictionary(mr, formula, expected):
    result = mr.formula_to_dictionary(formula)
    assert result == expected
    assert all(isinstance(v, int) for v in result.values())


def test_formula_to_dictionary_keeps_fractional_counts(mr):
    assert mr.formula_to_dictionary("C1.5H3") == {"C": 1.5, "H": 3.0}


def test_formula_to_dictionary_can_reject_repeated_elements(mr):
    with pytest.raises(ValueError):
        mr.formula_to_dictionary("CH3CH2OH", allow_duplicate_atoms=False)


def test_formula_to_dictionary_counts_all_parts_of_a_hydrate(mr):
    assert mr.formula_to_dictionary("CuSO4*5H2O") == {"Cu": 1, "S": 1, "O": 9, "H": 10}
    assert mr.formula_to_dictionary("CuSO4 * 5 H2O") == {"Cu": 1, "S": 1, "O": 9, "H": 10}
    assert mr.formula_to_dictionary("CaSO4*0.5H2O") == {"Ca": 1, "S": 1, "O": 4.5, "H": 1}


def test_formula_to_dictionary_returns_a_copy(mr):
    mr.formula_to_dictionary("C2H6O")["C"] = 99
    assert mr.formula_to_dictionary("C2H6O") == {"C": 2, "H": 6, "O": 1}


@pytest.mark.parametrize(
    "smiles, hill",
    [("CCO", "C2H6O"), ("O", "H2O"), ("N", "H3N"), ("[Na+].[Cl-]", "ClNa"), ("C", "CH4")],
)
def test_to_hill_formula_from_mol(mr, smiles, hill):
    assert mr.to_hill_formula(Chem.MolFromSmiles(smiles)) == hill


def test_to_hill_formula_from_dictionary(mr):
    assert mr.to_hill_formula({"O": 1, "H": 6, "C": 2}) == "C2H6O"
    assert mr.to_hill_formula({"Cl": 1, "Na": 1}) == "ClNa"


def test_to_hill_formula_does_not_change_the_cached_formula(mr):
    mr.to_hill_formula(mr.formula_to_dictionary("C2H6O"))
    assert mr.formula_to_dictionary("C2H6O") == {"C": 2, "H": 6, "O": 1}


def test_check_formula(mr):
    ethanol = Chem.MolFromSmiles("CCO")
    assert mr.check_formula(ethanol, "C2H6O")
    assert mr.check_formula(ethanol, "CH3CH2OH")
    assert not mr.check_formula(ethanol, "C2H5O")
    assert mr.check_formula(ethanol, None)
    assert mr.check_formula("C2H6O", "C2H6O")


def test_check_formula_deuterium(mr):
    assert not mr.check_formula("C2H6O", "C2D6O")
    assert mr.check_formula("C2H6O", "C2D6O", differentiate_deuterium=False)


def test_check_formula_deuterium_does_not_change_the_cache(mr):
    mr.check_formula("C2H6O", "C2D6O", differentiate_deuterium=False)
    assert mr.formula_to_dictionary("C2D6O") == {"C": 2, "D": 6, "O": 1}
    assert not mr.check_formula("C2H6O", "C2D6O")


@pytest.mark.parametrize(
    "smiles, required, ok",
    [
        ("CCO", 0, True), ("CCO", "zero", True), ("CCO", "non_zero", False),
        ("CC[NH3+]", 1, True), ("CC[NH3+]", "positive", True), ("CC[NH3+]", "negative", False),
        ("CC(=O)[O-]", -1, True), ("CC(=O)[O-]", "negative", True), ("CC(=O)[O-]", "non_zero", True),
        ("CCO", None, True),
    ],
)
def test_check_charge(mr, smiles, required, ok):
    assert mr.check_charge(Chem.MolFromSmiles(smiles), required) is ok


def test_check_charge_rejects_unknown_keywords(mr):
    with pytest.raises(ValueError):
        mr.check_charge(Chem.MolFromSmiles("CCO"), "very")


def test_check_molecular_mass(mr):
    ethanol = Chem.MolFromSmiles("CCO")
    assert mr.check_molecular_mass(ethanol, 46.069)
    assert not mr.check_molecular_mass(ethanol, 46.2)
    assert mr.check_molecular_mass(ethanol, 46.2, percentage_deviation_allowed=0.01)
    with pytest.raises(TypeError):
        mr.check_molecular_mass(ethanol, "46.07")


# --- structure types and checks ---------------------------------------------


@pytest.mark.parametrize(
    "smiles, structure_type",
    [
        ("CCO", "neutral"),
        ("CC.O", "mixture_neutrals"),
        ("CC[NH3+]", "ion"),
        ("[Na+].[Cl-]", "salt"),
        ("CCN1C=C[N+](=C1)C.[Cl-]", "ionic_liquid"),
        ("[Na+].[K+]", "mixture_ions"),
        ("[Na+].[Cl-].O", "mixture_neutrals_salts"),
        ("[Na+].O", "mixture_neutrals_ions"),
        ("C1CC", None),
    ],
)
def test_get_structure_type_from_SMILES(mr, smiles, structure_type):
    assert mr.get_structure_type_from_SMILES(smiles) == structure_type


def test_check_structure_type(mr):
    assert mr.check_structure_type("CCO", None)
    assert mr.check_structure_type("[Na+].[Cl-]", "salt")
    # an ionic liquid is a salt, but a plain salt is no ionic liquid
    assert mr.check_structure_type("CCN1C=C[N+](=C1)C.[Cl-]", "salt")
    assert mr.check_structure_type("CCN1C=C[N+](=C1)C.[Cl-]", "ionic_liquid")
    assert not mr.check_structure_type("[Na+].[Cl-]", "ionic_liquid")
    assert not mr.check_structure_type("CCO", "ion")
    with pytest.raises(ValueError):
        mr.check_structure_type("CCO", "solid")


def test_check_SMILES(mr):
    assert mr.check_SMILES("CCO", "C2H6O", 0, "neutral")
    assert not mr.check_SMILES("CCO", "C2H6O", 1)
    assert not mr.check_SMILES("CCO", "C3H8O")
    assert not mr.check_SMILES("CCO", required_structure_type="salt")
    assert not mr.check_SMILES("CC(", "C2H6O")


# --- comparison --------------------------------------------------------------


L_ALANINE = "C[C@H](N)C(=O)O"
D_ALANINE = "C[C@@H](N)C(=O)O"


def test_are_SMILES_equal_same_molecule_written_differently(mr):
    assert mr.are_SMILES_equal("CCO", "OCC")
    assert mr.are_SMILES_equal("[O-][N+](=O)c1ccccc1", "O=[N+]([O-])c1ccccc1")
    assert not mr.are_SMILES_equal("CCO", "CCC")
    assert not mr.are_SMILES_equal("CC", None)


def test_are_SMILES_equal_isomers(mr):
    assert not mr.are_SMILES_equal(L_ALANINE, D_ALANINE)
    assert mr.are_SMILES_equal(L_ALANINE, D_ALANINE, differentiate_isomers=False)


def test_are_SMILES_equal_tautomers(mr):
    assert not mr.are_SMILES_equal("Oc1ccccn1", "O=c1cccc[nH]1")
    assert mr.are_SMILES_equal("Oc1ccccn1", "O=c1cccc[nH]1", differentiate_tautomers=False)


def test_are_SMILES_equal_isotopes(mr):
    assert not mr.are_SMILES_equal("[13CH3]O", "CO")
    assert mr.are_SMILES_equal("[13CH3]O", "CO", differentiate_isotopes=False)


def test_are_SMILES_equal_resonance_structures(mr):
    assert mr.are_SMILES_equal("C[N+](C)=CC=C[O-]", "CN(C)C=CC=O")


def test_resolver_defaults_are_used_for_comparisons(tmp_path):
    with MoleculeResolver(
        molecule_cache_db_path=str(tmp_path / "c.db"), differentiate_isomers=False
    ) as resolver:
        assert resolver.are_SMILES_equal(L_ALANINE, D_ALANINE)


def test_ignoring_isotopes_once_does_not_change_later_comparisons(mr):
    assert mr.has_isotopes(mr.get_from_SMILES("[13CH3]O"))
    mr.are_SMILES_equal("[13CH3]O", "CO", differentiate_isotopes=False)
    assert mr.has_isotopes(mr.get_from_SMILES("[13CH3]O"))
    assert not mr.are_SMILES_equal("[13CH3]O", "CO")


def test_deuterium_equals_hydrogen_when_isotopes_are_ignored(mr):
    assert mr.are_SMILES_equal("[2H]OC", "OC", differentiate_isotopes=False)


def test_are_InChIs_equal(mr):
    ethanol = "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3"
    assert mr.are_InChIs_equal(ethanol, ethanol)
    assert not mr.are_InChIs_equal(ethanol, "InChI=1S/C3H8/c1-3-2/h3H2,1-2H3")
    assert not mr.are_InChIs_equal(ethanol, "")


def test_intersect_molecule_dictionaries(mr):
    mine = {"a": Molecule("CCO"), "b": Molecule(L_ALANINE)}
    other = {"x": Molecule("OCC"), "y": Molecule("CCC"), "z": Molecule("CC(N)C(=O)O")}
    found = {(k, ok, same_isomer) for k, _, ok, _, same_isomer in
             mr.intersect_molecule_dictionaries(mine, other)}
    # ethanol matches exactly, alanine only when stereo information is ignored
    assert found == {("a", "x", True), ("b", "z", False)}


def test_intersect_molecule_dictionaries_inchi_mode(mr):
    found = list(mr.intersect_molecule_dictionaries(
        {"a": Molecule("CC[C@H](C)O")}, {"x": Molecule("CCC(C)O")}, mode="inchi"))
    assert [(r[0], r[2], r[4]) for r in found] == [("a", "x", False)]


def test_find_duplicates_in_molecule_dictionary(mr):
    molecules = {"a": Molecule("CCO"), "b": Molecule("OCC"), "c": Molecule("CCC")}
    pairs = {frozenset((r[0], r[2])) for r in mr.find_duplicates_in_molecule_dictionary(molecules)}
    assert pairs == {frozenset(("a", "b"))}


# --- standardization and conversion -----------------------------------------


def test_standardize_SMILES(mr):
    assert mr.standardize_SMILES("OCC") == "CCO"
    assert mr.standardize_SMILES("[CH3:1][OH:2]") == "CO"  # atom maps removed
    assert mr.standardize_SMILES("CC(=O)[O-]") == "CC(=O)[O-]"  # charges kept by default
    assert mr.standardize_SMILES("CC(=O)[O-]", uncharge=True) == "CC(=O)O"
    assert mr.standardize_SMILES("not a smiles") is None


def test_has_and_remove_isotopes(mr):
    labelled = Chem.MolFromSmiles("[13CH3]O")
    assert mr.has_isotopes(labelled)
    assert not mr.has_isotopes(Chem.MolFromSmiles("CO"))
    assert Chem.MolToSmiles(mr.remove_isotopes(labelled)) == "CO"
    assert mr.has_isotopes(labelled)  # the input is left unchanged
    assert Chem.MolToSmiles(mr.remove_isotopes(Chem.MolFromSmiles("[2H]OC"))) == "CO"


def test_conversions(mr):
    ethanol_inchi = "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3"
    assert mr.SMILES_to_InChI("CCO") == ethanol_inchi
    assert mr.InChI_to_SMILES(ethanol_inchi) == "CCO"
    assert mr.to_SMILES(mr.get_from_SMILES(L_ALANINE), isomeric=False) == "CC(N)C(=O)O"
    assert mr.get_from_SMILES("CC(") is None
    mixture = mr.get_from_SMILES("CCO.O")
    assert len(Chem.GetMolFrags(mixture)) == 2
