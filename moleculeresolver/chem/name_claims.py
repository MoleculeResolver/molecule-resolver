"""What a chemical name claims, and whether a structure agrees with it.

A name can state an isotopic label (``Caffeine-d9``), a configuration
(``L-alanine``, ``(2S,3R)-``), only an optical rotation (``(-)-menthol``), or
nothing about stereochemistry at all (``alanine``). These helpers read such
claims from the name and compare them with a resolved structure, so that the
choices a source made which the name did not determine can be reported as
flags instead of passing silently.

Flags (see ``docs/name_diagnostics.md``):

- ``isotope_label_missing``: the name claims an isotopic label, the structure has none.
- ``isotope_count_mismatch``: labelled, but not with the counts the name claims.
- ``isotope_position_unverified``: the counts match; the positions are not given by
  the name and come from the source. Not raised when every atom of a labelled
  element is labelled (``Urea-13C``, ``L-Lysine-13C6,15N2``): then there is no
  position to choose.
- ``isotope_label_unexpected``: the structure is labelled, the name claims no label.
- ``isotope_position_ambiguous``: OPSIN reported ``APPEARS_AMBIGUOUS``.
- ``stereo_descriptor_ignored``: OPSIN reported ``STEREOCHEMISTRY_IGNORED``.
- ``stereo_rotation_only``: the name gives only (+)/(-) and the structure has
  unassigned stereo elements.
- ``stereo_rotation_in_name``: the name carries an optical-rotation descriptor
  ((+), (-), d-, l-). It is a measured property and cannot be derived from a
  structure, so the returned structure does not encode it, whether or not other
  descriptors (``(+)-(R)-2-butanol``) fix the configuration. Informational; see
  ``stereo_rotation_only`` for the case where it was load-bearing.
- ``stereo_assumed_by_source``: the name carries no stereo descriptor, but the
  structure is fully specified, so the configuration was supplied by a convention
  of the source rather than by the name.
- ``ring_form_unspecified``: the name states neither a ring form nor an anomer
  (``glucose``, ``D-ribose``) and the structure is a free monosaccharide (including
  amino sugars and uronic acids), in its open-chain or its hemiacetal (pyranose,
  furanose) form. The name does not say which; see ``sugar_ring_form``.
- ``result_built_from_parent``: no source had the labelled compound; the structure was built
  from the unlabelled parent, which is possible only when the label covers every
  atom of its element (see ``apply_uniform_label``).
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from typing import Iterable, Optional
import xml.etree.ElementTree as ElementTree

import regex
from rdkit import Chem

# OPSIN diagnostics that mean "the name does not determine the structure".
NAME_DIAGNOSTIC_CODES = ("APPEARS_AMBIGUOUS", "STEREOCHEMISTRY_IGNORED")
_DIAGNOSTIC_REGEX = regex.compile(r"\b(" + "|".join(NAME_DIAGNOSTIC_CODES) + r")\b")


@dataclass(frozen=True, order=True)
class IsotopeClaim:
    """A number of atoms of one element carrying one isotope."""

    element: str
    mass: int
    count: int

    def display(self) -> str:
        symbol = "D" if (self.element, self.mass) == ("H", 2) else f"{self.mass}{self.element}"
        return f"{symbol}{self.count}"


def _canonical(claims: Iterable[IsotopeClaim]) -> tuple[IsotopeClaim, ...]:
    totals: Counter[tuple[str, int]] = Counter()
    for claim in claims:
        totals[(claim.element, claim.mass)] += claim.count
    return tuple(IsotopeClaim(e, m, c) for (e, m), c in sorted(totals.items()))


# 13C, 15N and 2H tokens, optionally with a count: Urea-13C, [13C6]-glucose,
# (2H3)atropine, L-Lysine-13C6,15N2. A bare "2H" without count or bracket is
# indicated hydrogen (2H-pyran) and is not counted.
_NUCLIDE_TOKEN = regex.compile(
    r"(?:(?<=[\[(])|(?<![A-Za-z0-9]))"
    r"(?P<kind>2H|13C|15N|18O|34S|17O)(?P<count>\d*)"
    r"(?=[\])]|[^A-Za-z0-9]|$)"
)
# Deuterium as d/D with a count, attached by a hyphen or a bracket: Caffeine-d9,
# Caffeine-D9, d3-atropine, [D9]. "Vitamin D3" (space separated) and D-glucose
# (no count) are not labels.
_DEUTERIUM_TOKEN = regex.compile(
    r"(?:(?<=-)|(?<=[\[(,])|^)[dD](?P<count>\d+)(?=$|[-\]),\s])"
)
_ELEMENT_BY_KIND = {
    "2H": ("H", 2),
    "13C": ("C", 13),
    "15N": ("N", 15),
    "17O": ("O", 17),
    "18O": ("O", 18),
    "34S": ("S", 34),
}


# --- OPSIN's parse of a name ------------------------------------------------


@dataclass(frozen=True)
class NameParse:
    """What OPSIN's parse tree says about a name (``java -jar opsin.jar -v``).

    If OPSIN parses the name, its tokens decide which parts are an isotopic label
    (``isotopeSpecification``) and which are stereo descriptors (``stereoChemistry``,
    with OPSIN's type: ``RorS``, ``dlStereochemistry``, ``opticalRotation``, ...).
    It knows that the ``D`` in ``D-glucose`` is a configuration and the ``2H`` in
    ``2H-pyran`` is indicated hydrogen. If it does not parse the name, the regular
    expressions of this module decide instead.
    """

    parsed: bool
    isotope_tokens: tuple[str, ...] = ()
    stereo_types: tuple[str, ...] = ()
    stereo_tokens: tuple[str, ...] = ()


UNPARSED = NameParse(parsed=False)


def name_parse_from_opsin_xml(xml_text: Optional[str]) -> NameParse:
    """Read the first parse tree OPSIN prints for a name with ``-v``.

    The first tree is the one straight after parsing, which still holds every
    token; later stages remove the ones already applied.
    """
    if not xml_text:
        return UNPARSED
    try:
        root = ElementTree.fromstring(xml_text)
    except ElementTree.ParseError:
        return UNPARSED
    isotopes = tuple(
        (element.text or "").strip() for element in root.iter("isotopeSpecification")
    )
    stereo = list(root.iter("stereoChemistry"))
    return NameParse(
        parsed=True,
        isotope_tokens=isotopes,
        stereo_types=tuple(element.get("type", "") for element in stereo),
        stereo_tokens=tuple((element.text or "").strip() for element in stereo),
    )


# (±), (+/-), (+-): OPSIN types these as optical rotation, but they state a racemate
_RACEMIC_ROTATION = regex.compile(r"±|\+\s*/?\s*[-−]")


def _claims_from_isotope_token(token: str) -> list[IsotopeClaim]:
    """``-d9``, ``2H9``, ``-13C6``, ``13C6,15N2`` -> claims. The token is known to be a
    label, so a nuclide without count means one atom."""
    claims = []
    for kind, count in regex.findall(r"(2H|13C|15N|17O|18O|34S|[dD])(\d*)", token):
        element, mass = ("H", 2) if kind in ("d", "D") else _ELEMENT_BY_KIND[kind]
        claims.append(IsotopeClaim(element, mass, int(count or 1)))
    return claims


def extract_isotope_claims(
    name: Optional[str], parse: Optional[NameParse] = None
) -> tuple[IsotopeClaim, ...]:
    """Return the isotopic label a name claims, merged per isotope.

    Args:
        name: A chemical name.
        parse: OPSIN's parse of the name, if available. If OPSIN parsed it, its
            ``isotopeSpecification`` tokens decide; otherwise the name is read with
            regular expressions.

    Returns:
        The claimed labels, e.g. ``(IsotopeClaim("H", 2, 9),)`` for ``Caffeine-d9``;
        empty if the name claims none.
    """
    if not name:
        return ()
    if parse is not None and parse.parsed:
        return _canonical(
            claim
            for token in parse.isotope_tokens
            for claim in _claims_from_isotope_token(token)
        )
    claims = []
    for match in _NUCLIDE_TOKEN.finditer(name):
        kind, count = match.group("kind"), match.group("count")
        bracketed = match.start() > 0 and name[match.start() - 1] in "[("
        if kind == "2H" and not count and not bracketed:
            continue  # indicated hydrogen, e.g. 2H-pyran
        element, mass = _ELEMENT_BY_KIND[kind]
        claims.append(IsotopeClaim(element, mass, int(count or 1)))
    for match in _DEUTERIUM_TOKEN.finditer(name):
        claims.append(IsotopeClaim("H", 2, int(match.group("count"))))
    return _canonical(claims)


def isotope_inventory(mol: Chem.rdchem.Mol) -> tuple[IsotopeClaim, ...]:
    """Return the isotopically labelled atoms of a molecule, merged per isotope.

    Implicit hydrogens never carry an isotope, so deuterium must be explicit, as
    it is in any SMILES written with ``[2H]``.
    """
    return _canonical(
        IsotopeClaim(atom.GetSymbol(), atom.GetIsotope(), 1)
        for atom in mol.GetAtoms()
        if atom.GetIsotope() != 0
    )


# --- stereochemical descriptors --------------------------------------------

# The vocabulary OPSIN understands (R/S, E/Z, cis/trans, alpha/beta, relative
# descriptors, endo/exo, D/L, racemic and meso forms). Matched as whole tokens.
_EXPLICIT_DESCRIPTOR = regex.compile(
    r"""
    \(\s*(?:[\dA-Za-z'",\s]*?\d+'*[RSEZrs]\*?|[RSEZ]|RS|SR|rac|rel|R\*|S\*)
        (?:\s*,\s*(?:\d+'*)?[RSEZrsMP]\*?)*\s*\)        # (2S,3R)- (E)- (R)- (1R*,2S*)-
    | (?<![A-Za-z])(?:cis|trans|syn|anti|endo|exo|erythro|threo|meso|rac|rel)
        (?=[-\s(]|$)
    | (?<![A-Za-z])(?:alpha|beta|α|β)(?=-)                # alpha-D-glucose
    | (?<![A-Za-z])(?:D|L|DL)-(?=[A-Za-z(\[])             # L-alanine, D-glucose
    | (?<![A-Za-z])[EZ]-(?=[a-z\d])                       # Z-but-2-ene
    | (?<![A-Za-z\d])\d+[rct]-                            # 1r,2c relative
    | \b(?:[RS]|[EZ])\)\s*-                               # ...,3R)-
    | ±|\(\+/-\)|\(\+-\)|\(±\)|\bracemic\b
    """,
    regex.VERBOSE,
)
_ROTATION_DESCRIPTOR = regex.compile(r"\(\s*[+\-−]\s*\)|(?<![A-Za-z])[dl]-(?=[A-Za-z])")


def stereo_descriptor_class(name: Optional[str], parse: Optional[NameParse] = None) -> str:
    """Classify what a name says about stereochemistry.

    Returns:
        ``"explicit"`` if the name carries a configurational descriptor (R/S, E/Z,
        cis/trans, D/L, alpha/beta, racemic, ...), ``"rotation_only"`` if it carries
        only an optical rotation ((+), (-), d-, l-), otherwise ``"none"``.

    Notes:
        If OPSIN parsed the name (``parse``), the types of its ``stereoChemistry``
        tokens decide: ``opticalRotation`` alone is rotation only (except a racemic
        ``(±)``, which states the stereochemistry), any other type is explicit.
        OPSIN reads lowercase ``d-``/``l-`` as a D/L configuration where it parses
        the name (``l-alanine``); the regular expressions read them as rotation. Otherwise a regular-expression approximation of OPSIN's descriptor
        vocabulary decides. Either way only the case is decided, not what the
        descriptors mean.
    """
    if not name:
        return "none"
    if parse is not None and parse.parsed:
        types = set(parse.stereo_types)
        if types - {"opticalRotation"}:
            return "explicit"
        if any(_RACEMIC_ROTATION.search(token) for token in parse.stereo_tokens):
            return "explicit"
        return "rotation_only" if types else "none"
    if _EXPLICIT_DESCRIPTOR.search(name):
        return "explicit"
    if _ROTATION_DESCRIPTOR.search(name):
        return "rotation_only"
    return "none"


def name_has_rotation_descriptor(name: Optional[str], parse: Optional[NameParse] = None) -> bool:
    """Whether a name carries an optical-rotation descriptor, alone or with others.

    A racemic ``(+/-)`` or ``(±)`` is not a rotation: it states the stereochemistry.
    """
    if not name:
        return False
    if parse is not None and parse.parsed:
        if "opticalRotation" not in parse.stereo_types:
            return False
        return not all(_RACEMIC_ROTATION.search(t) for t in parse.stereo_tokens)
    return bool(_ROTATION_DESCRIPTOR.search(name)) and not _RACEMIC_ROTATION.search(name)


def stereo_counts(mol: Chem.rdchem.Mol) -> tuple[int, int]:
    """Return (stereo elements, unassigned stereo elements) of a molecule.

    Counts tetrahedral centres and double bonds that can carry stereochemistry,
    using RDKit's ``FindPotentialStereo``.
    """
    mol = Chem.Mol(mol)
    try:
        infos = Chem.FindPotentialStereo(mol)
    except Exception:
        return 0, 0
    total = len(infos)
    unassigned = sum(
        1 for info in infos if info.specified != Chem.StereoSpecified.Specified
    )
    return total, unassigned


def name_diagnostics_from_text(text: Optional[str]) -> list[str]:
    """Return the OPSIN name diagnostics mentioned in a text, in a stable order.

    ``additional_information`` keeps them as ``"WARNINGS: APPEARS_AMBIGUOUS"``;
    merged molecules join several such strings.
    """
    if not text:
        return []
    found = set(_DIAGNOSTIC_REGEX.findall(str(text)))
    return [code for code in NAME_DIAGNOSTIC_CODES if code in found]


def parse_opsin_cli_diagnostics(stderr: str) -> list[str]:
    """Return the name diagnostic codes in the stderr of one OPSIN CLI run."""
    return name_diagnostics_from_text(stderr)


# --- ring form of free monosaccharides --------------------------------------

# A name states a ring form or an anomer: pyranose, furanose, aldehydo-/keto-,
# open-chain, alpha-/beta- (also α/β and the informal a-/b- before D-/L-), and the
# abbreviations Glcp, Galf, GlcpNAc. A bare configurational stem (D-erythro-pentose,
# D-arabino-hex-2-ulose, hexose) does not state the form.
_SUGAR_ABBREVIATION = (
    r"(?:Glc|Gal|Man|Fru|Rib|Ara|Xyl|Lyx|All|Alt|Gul|Ido|Tal|Fuc|Rha|Qui|Tag|Sor|Psi|dRib)"
)
_RING_FORM_STATED = regex.compile(
    r"(?i:pyranos|furanos|septanos|aldehydo|keto-|open[- ]?chain|acyclic)"
    r"|(?i:(?<![A-Za-z])(?:alpha|beta|α|β)[-\s])"
    r"|(?<![A-Za-z0-9])[ab]-(?=[DL]-)"
    rf"|\b{_SUGAR_ABBREVIATION}[pf](?:N|NAc|A)?\b"
)


def name_states_ring_form(name: Optional[str]) -> bool:
    """True if a name states a ring form or an anomer (``D-glucopyranose``,
    ``alpha-D-glucose``, ``aldehydo-D-glucose``, ``Glcp``)."""
    return bool(name) and bool(_RING_FORM_STATED.search(name))


# aldehyde or ketone outside a ring; not the C=O of an acid, ester or amide
_CARBONYL = Chem.MolFromSmarts("[CX3;!R;!$(C(=O)[#8,#7])]=O")
# C=O of an exocyclic carboxylic acid (uronic acids)
_CARBOXYL_CO = Chem.MolFromSmarts("[CX3;!R;$(C[OX2H1])]=O")
_ACETAMIDO = Chem.MolFromSmarts("[NX3;H1;!R]C(=O)[CH3]")


def sugar_ring_form(SMILES: Optional[str]) -> Optional[dict]:
    """Classify a free monosaccharide as open chain, pyranose or furanose.

    A free monosaccharide here is a molecule of C, H, O and, for amino sugars, N,
    with 4 to 7 backbone carbons (so no disaccharides; the carbons of an N-acetyl
    group are not counted), nearly all of them bearing oxygen or nitrogen (at most
    two deoxy positions), at least three alcohol groups, and either

    - one aldehyde or ketone group and an alcohol group that could close a five- or
      six-membered ring (open chain), or
    - one ring of five or six atoms with one oxygen, whose anomeric carbon carries
      a hydroxyl group (hemiacetal; a glycoside or a lactone does not qualify).

    Nitrogen is accepted only as an amino (NH2) or acetamido group on a backbone
    carbon other than the anomeric one (glucosamine, N-acetylglucosamine). A
    carboxylic acid group is accepted (uronic acids), but neither its C=O counts as
    the carbonyl nor its OH as an alcohol group, so aldonic acids such as gluconic
    acid do not qualify.

    Returns:
        ``{"form": "open-chain" | "pyranose" | "furanose", "anomer_assigned":
        bool | None}`` (``None`` for the open chain, which has no anomeric
        centre), or ``None`` if the structure is not a free monosaccharide.
    """
    mol = Chem.MolFromSmiles(SMILES, sanitize=True) if SMILES else None
    if mol is None or len(Chem.GetMolFrags(mol)) != 1:
        return None
    if not {atom.GetSymbol() for atom in mol.GetAtoms()} <= {"C", "H", "O", "N"}:
        return None

    # N-acetyl groups: their carbons and their C=O are not part of the sugar
    acetyl_carbons, acetyl_bonds, acetamido_nitrogens = set(), set(), set()
    for n, c, o, methyl in mol.GetSubstructMatches(_ACETAMIDO):
        acetamido_nitrogens.add(n)
        acetyl_carbons.update((c, methyl))
        acetyl_bonds.add(mol.GetBondBetweenAtoms(c, o).GetIdx())

    backbone = [
        a for a in mol.GetAtoms() if a.GetSymbol() == "C" and a.GetIdx() not in acetyl_carbons
    ]
    backbone_idx = {a.GetIdx() for a in backbone}
    if not 4 <= len(backbone) <= 7:
        return None

    amino_carbons = set()
    for atom in mol.GetAtoms():
        if atom.GetSymbol() != "N":
            continue
        is_amino = atom.GetDegree() == 1 and atom.GetTotalNumHs() == 2
        if not (is_amino or atom.GetIdx() in acetamido_nitrogens):
            return None
        carriers = [n.GetIdx() for n in atom.GetNeighbors() if n.GetIdx() in backbone_idx]
        if len(carriers) != 1:
            return None
        amino_carbons.add(carriers[0])

    with_heteroatom = sum(
        1 for a in backbone
        if any(n.GetSymbol() in ("O", "N") for n in a.GetNeighbors())
    )
    # alcohol groups only: a carboxylic OH can close a lactone, not a hemiacetal
    hydroxyls = {
        a.GetIdx() for a in mol.GetAtoms()
        if a.GetSymbol() == "O" and a.GetTotalNumHs() == 1 and a.GetDegree() == 1
        and not any(
            b.GetBondType() == Chem.BondType.DOUBLE
            and b.GetOtherAtom(a.GetNeighbors()[0]).GetSymbol() == "O"
            for b in a.GetNeighbors()[0].GetBonds()
        )
    }
    if with_heteroatom < len(backbone) - 2 or len(hydroxyls) < 3:
        return None

    rings = mol.GetRingInfo().AtomRings()
    if not rings:
        carbonyls = mol.GetSubstructMatches(_CARBONYL)
        if len(carbonyls) != 1:
            return None
        carbonyl_carbon = carbonyls[0][0]
        distances = Chem.GetDistanceMatrix(mol)
        if not any(distances[carbonyl_carbon][o] in (4, 5) for o in hydroxyls):
            return None
        return {"form": "open-chain", "anomer_assigned": None}
    if len(rings) != 1 or len(rings[0]) not in (5, 6):
        return None
    ring = rings[0]
    ring_oxygens = [i for i in ring if mol.GetAtomWithIdx(i).GetSymbol() == "O"]
    if len(ring_oxygens) != 1:
        return None
    anomeric = [
        i for i in ring
        if mol.GetAtomWithIdx(i).GetSymbol() == "C"
        and any(n.GetIdx() in ring_oxygens for n in mol.GetAtomWithIdx(i).GetNeighbors())
        and any(n.GetIdx() in hydroxyls for n in mol.GetAtomWithIdx(i).GetNeighbors())
    ]
    if len(anomeric) != 1 or anomeric[0] in amino_carbons:
        return None
    # no double bond except the C=O of an N-acetyl group or of an exocyclic
    # carboxylic acid; this excludes lactones and enols
    allowed = set(acetyl_bonds)
    for c, o in mol.GetSubstructMatches(_CARBOXYL_CO):
        allowed.add(mol.GetBondBetweenAtoms(c, o).GetIdx())
    if any(
        b.GetBondType() == Chem.BondType.DOUBLE and b.GetIdx() not in allowed
        for b in mol.GetBonds()
    ):
        return None
    centres = {
        idx for idx, _ in Chem.FindMolChiralCenters(
            mol, includeUnassigned=False, useLegacyImplementation=False
        )
    }
    return {
        "form": "pyranose" if len(ring) == 6 else "furanose",
        "anomer_assigned": anomeric[0] in centres,
    }


def audit_name_against_structure(
    name: Optional[str],
    SMILES: Optional[str],
    diagnostics: Iterable[str] = (),
    parse: Optional[NameParse] = None,
) -> list[str]:
    """Compare a name with the structure resolved for it.

    Args:
        name: The name that was resolved.
        SMILES: The structure returned for it.
        diagnostics: OPSIN name diagnostics reported for it, if any.
        parse: OPSIN's parse of the name, if available (see ``NameParse``).

    Returns:
        The flags described in this module's docstring, in a stable order.
    """
    flags: list[str] = []
    diagnostics = set(diagnostics)
    if "APPEARS_AMBIGUOUS" in diagnostics:
        flags.append("isotope_position_ambiguous")
    if "STEREOCHEMISTRY_IGNORED" in diagnostics:
        flags.append("stereo_descriptor_ignored")

    if name_has_rotation_descriptor(name, parse):
        flags.append("stereo_rotation_in_name")

    mol = Chem.MolFromSmiles(SMILES, sanitize=True) if SMILES else None
    if mol is None or not name:
        return flags

    claimed = extract_isotope_claims(name, parse)
    actual = isotope_inventory(mol)
    if claimed:
        if not actual:
            flags.append("isotope_label_missing")
        elif claimed != actual:
            flags.append("isotope_count_mismatch")
        elif not label_positions_determined(mol, claimed):
            flags.append("isotope_position_unverified")
    elif actual:
        flags.append("isotope_label_unexpected")

    descriptor_class = stereo_descriptor_class(name, parse)
    total, unassigned = stereo_counts(mol)
    if descriptor_class == "rotation_only" and unassigned:
        flags.append("stereo_rotation_only")
    elif descriptor_class == "none" and total and not unassigned:
        flags.append("stereo_assumed_by_source")
    if not name_states_ring_form(name) and sugar_ring_form(SMILES) is not None:
        flags.append("ring_form_unspecified")
    return flags


# --- label notation ----------------------------------------------------------

_LABEL_UNIT = r"(?:[dD]\d+|(?:2H|13C|15N|17O|18O|34S)\d*)"
# [2H9]-caffeine, (2H3)atropine, caffeine-[D9]: a bracket holding only labels
_BRACKETED_LABEL = regex.compile(
    rf"-?[\[(]\s*{_LABEL_UNIT}(?:\s*[,;]\s*{_LABEL_UNIT})*\s*[\])]-?"
)
# d3-atropine
_PREFIX_DEUTERIUM = regex.compile(r"^[dD]\d+-")
# Caffeine-d9, L-Lysine-13C6,15N2
_SUFFIX_LABEL = regex.compile(rf"-{_LABEL_UNIT}(?:\s*[,-]\s*{_LABEL_UNIT})*$")


def label_parent_name(name: Optional[str]) -> Optional[str]:
    """The name without its isotopic label: ``d3-atropine`` -> ``atropine``.

    None if the name claims no label, states locants (``-16,16,17-d3``), or nothing
    usable is left.
    """
    if not extract_isotope_claims(name):
        return None
    parent = _BRACKETED_LABEL.sub("", name, count=1)
    parent = _PREFIX_DEUTERIUM.sub("", parent)
    parent = _SUFFIX_LABEL.sub("", parent).strip(" -,;")
    if (
        not parent
        or not regex.search(r"[A-Za-z]{3,}", parent)
        or parent[-1].isdigit()
        or extract_isotope_claims(parent)
    ):
        return None
    return parent


def _element_counts(mol: Chem.rdchem.Mol) -> Counter:
    return Counter(atom.GetSymbol() for atom in Chem.AddHs(mol).GetAtoms())


def label_positions_determined(
    mol: Chem.rdchem.Mol, claims: Iterable[IsotopeClaim]
) -> bool:
    """True if every claim labels all atoms of its element, so no position is left open."""
    claims = tuple(claims)
    if not claims:
        return False
    counts = _element_counts(mol)
    return all(counts[claim.element] == claim.count for claim in claims)


def apply_uniform_label(
    SMILES: Optional[str], claims: Iterable[IsotopeClaim]
) -> Optional[str]:
    """Label an unlabelled parent with the claimed isotopes, if the claims determine where.

    That is the case only if each claim covers every atom of its element
    (``L-Lysine-13C6,15N2``: lysine has six C and two N). Otherwise, e.g. for
    ``Caffeine-d9`` (ten H), any placement would be a choice, and None is returned.
    """
    claims = tuple(claims)
    mol = Chem.MolFromSmiles(SMILES) if SMILES else None
    if mol is None or not claims or isotope_inventory(mol):
        return None
    if not label_positions_determined(mol, claims):
        return None
    if any(claim.element == "H" for claim in claims):
        mol = Chem.AddHs(mol)
    masses = {claim.element: claim.mass for claim in claims}
    for atom in mol.GetAtoms():
        if atom.GetSymbol() in masses:
            atom.SetIsotope(masses[atom.GetSymbol()])
    if any(claim.element == "H" for claim in claims):
        mol = Chem.RemoveHs(mol)
    built = Chem.MolToSmiles(mol)
    check = Chem.MolFromSmiles(built)
    if check is None or isotope_inventory(check) != _canonical(claims):
        return None
    return built


def _label_token(claim: IsotopeClaim) -> str:
    if (claim.element, claim.mass) == ("H", 2):
        return f"d{claim.count}"
    return f"{claim.mass}{claim.element}{claim.count if claim.count > 1 else ''}"


def label_notation_variants(name: Optional[str]) -> list[str]:
    """Return the name with its isotopic label rewritten in suffix notation.

    Registries list labelled compounds mostly as ``Parent-d3`` or
    ``Parent-13C6,15N2``. A name in another notation (``d3-atropine``,
    ``(2H3)atropine``, ``[2H9]-caffeine``) is often found under that form only.
    The rewrite moves the label, it does not change it: the claimed isotopes and
    counts stay the same, and the positions are still left to the source.

    Returns:
        A list with the rewritten name, or an empty list if the name claims no
        label, is already in this form, or states locants (``-16,16,17-d3``),
        which a rewrite could lose.
    """
    claims = extract_isotope_claims(name)
    parent = label_parent_name(name)
    if not claims or parent is None:
        return []
    variant = f"{parent}-{','.join(_label_token(c) for c in claims)}"
    if variant == name.strip() or extract_isotope_claims(variant) != claims:
        return []
    return [variant]


def claims_label(name: Optional[str], parse: Optional[NameParse] = None) -> bool:
    """True if the name claims an isotopic label."""
    return bool(extract_isotope_claims(name, parse))


def structure_carries_claimed_label(
    name: Optional[str], SMILES: Optional[str], parse: Optional[NameParse] = None
) -> bool:
    """True if the structure carries exactly the label the name claims."""
    claimed = extract_isotope_claims(name, parse)
    mol = Chem.MolFromSmiles(SMILES) if SMILES else None
    if mol is None:
        return False
    return isotope_inventory(mol) == claimed
