"""Isotopically labelled internal standards against the live services.

The corpus is ``examples/labelled_standards.csv`` of chemresolver by Amar Kumar
(https://github.com/akumar901/chemresolver, MIT licence): 46 labelled names in ten
notations and four unlabelled controls.

The invariant: a label claimed by the name is never lost silently. The result
carries it, or ``name_flags`` says it does not.
"""

from __future__ import annotations

import csv
from pathlib import Path

import pytest

from moleculeresolver import MoleculeResolver
from moleculeresolver.chem.name_claims import (
    extract_isotope_claims,
    structure_carries_claimed_label,
)

CORPUS = Path(__file__).parent / "data" / "labelled_standards.csv"


def _rows():
    with open(CORPUS, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def test_corpus_expected_labels_match_the_parsed_claims():
    for row in _rows():
        assert extract_isotope_claims(row["Compound_Name"]) == extract_isotope_claims(
            row["Expected_Label"]
        ), row["Compound_Name"]


@pytest.fixture(scope="module")
def resolver():
    with MoleculeResolver() as mr:
        yield mr


@pytest.mark.online
@pytest.mark.parametrize("row", _rows(), ids=lambda row: row["Compound_Name"])
def test_label_is_kept_or_flagged(resolver, row):
    name = row["Compound_Name"]
    # Temporarily exclude CompTox: its live dashboard intermittently times out in CI.
    services = sorted(s for s in resolver.supported_modes_by_services if s != "comptox")
    molecule = resolver.find_single_molecule([name], ["name"], services_to_use=services)
    if molecule is None:
        return
    if row["Expected_Label"]:
        assert structure_carries_claimed_label(name, molecule.SMILES) or (
            {"isotope_label_missing", "isotope_count_mismatch"} & set(molecule.name_flags)
        )
    else:
        assert "isotope_label_unexpected" not in molecule.name_flags
