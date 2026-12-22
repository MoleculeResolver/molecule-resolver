# Names that do not determine the structure

A name can constrain a structure without determining it:

- `Caffeine-d9` gives the number of deuterium atoms, not their positions. The
  positions belong to the purchased material and are recorded under its CAS number.
- `(-)-menthol` gives only the optical rotation, which cannot be turned into a
  configuration algorithmically.
- `alanine` gives no configuration at all. The L form is supplied by a convention
  that every source shares, so cross-checking cannot notice it.

A source asked for such a name still returns one structure, so it has made a choice
that the name did not make. MoleculeResolver reports these choices instead of passing
them on silently.

## How a name is read

Whether a name claims an isotopic label, and what it says about stereochemistry, is
read from OPSIN's parse tree where OPSIN parses the name (`opsin.jar -v`, one java run
for all names of a call). Its `isotopeSpecification` tokens are the label, and the
types of its `stereoChemistry` tokens (`RorS`, `dlStereochemistry`, `cisOrTrans`,
`opticalRotation`, ...) decide the stereo case. OPSIN knows that the `D` of `D-glucose`
is a configuration, the `2H` of `2H-pyran` indicated hydrogen, and the `S` of
`S-adenosyl` a locant. Where OPSIN cannot parse the name (`d3-atropine`, `Caffeine-D9`,
`L-Lysine-13C6,15N2`), regular expressions decide.

- `Molecule.name_interpretation` records, per given name, which one decided:
  `{"parsed_by": "opsin" | "regex", "label": "D9", "stereo": "explicit" | "rotation_only" | "none"}`.
- `resolver.name_parser = "regex"` turns the OPSIN reading off (no java run).
- A racemic `(±)` / `(+/-)` counts as explicit, although OPSIN types it as an optical
  rotation. Lowercase `d-`/`l-` follow OPSIN where it parses the name: it reads
  `l-alanine` as L-alanine, while the regular expressions read `d-`/`l-` as rotation.
- The verbose output is OPSIN's debug log, not an interface (OPSIN issue
  [#217](https://github.com/dan2097/opsin/issues/217)); if it cannot be read, the
  regular expressions decide.

## `Molecule.name_flags`

`find_single_molecule` and `find_single_molecule_crosschecked` compare the names you
gave (mode `"name"`) with the structure they return. They list what the names did not
determine in `name_flags`. The flags are computed for each call and are not cached.

| Flag | Severity | Meaning |
|---|---|---|
| `isotope_label_missing` | wrong | The name claims an isotopic label; the structure has none. |
| `isotope_count_mismatch` | wrong | The structure is labelled, but not with the counts the name claims. |
| `isotope_position_unverified` | check | The counts match. The positions come from the source, not from the name. Not raised when the label covers every atom of its element (`Urea-13C`, `L-Lysine-13C6,15N2`), since then there is no position to choose. |
| `isotope_label_unexpected` | wrong | The structure is labelled, but the name claims no label. |
| `isotope_position_ambiguous` | check | OPSIN reported `APPEARS_AMBIGUOUS`: it placed the label arbitrarily. |
| `stereo_descriptor_ignored` | info | OPSIN reported `STEREOCHEMISTRY_IGNORED`, e.g. for (+)/(-). |
| `stereo_rotation_in_name` | info | The name carries (+), (-), d- or l-. This is a measured property that cannot be derived from a structure, so the returned structure never encodes it, even when an (R)/(S) fixes the configuration. Informational. Racemic (+/-) does not count. |
| `stereo_rotation_only` | check | The name gives only (+)/(-) and the structure has unassigned stereo elements. |
| `stereo_assumed_by_source` | check | The name has no stereo descriptor, but the structure is fully specified. |
| `ring_form_unspecified` | check | The name states neither a ring form nor an anomer (`glucose`, `D-ribose`), and the structure is a free monosaccharide (open chain, pyranose or furanose). The name does not say which; services differ (OPSIN and CIR return the open chain, PubChem the pyranose), and the InChIKeys differ in the connectivity block. `chem.name_claims.sugar_ring_form(smiles)` tells which form was returned and whether the anomeric centre is assigned. Amino sugars (glucosamine, N-acetylglucosamine) and uronic acids are included. Disaccharides, glycosides, lactones, phosphates and aldonic acids (gluconic acid) are not flagged. A configurational stem such as `D-arabino-hex-2-ulose` does not count as stating the form; `aldehydo-`, `keto-`, `-pyranose`, `-furanose`, `open-chain` and an anomer do. |
| `result_built_from_parent` | info | No source had the labelled compound. The structure was built by labelling the unlabelled parent, which is done only when the label covers every atom of its element. `additional_information` names the parent and the service it came from; `CAS` is empty. |
| `result_name_rewritten` | info | Found only after the label was rewritten in suffix notation (`d3-atropine` as `atropine-d3`). |

Flags are named `<topic>_<what happened>`; topics are `isotope`, `stereo`, `ring` and
`result` (how the structure was obtained). Severity: **wrong** means the structure
contradicts the name; **check** means the name does not fix the answer, so the source or
parser made a choice; **info** is a fact about the name or the route taken. Use
`moleculeresolver.chem.flags.flag_severity(flag)` to look it up.

Up to 1.1.0 the flags had other names (`label_dropped`, `label_position_unverified`, ...).
`flag in molecule.name_flags` still accepts them, with a `DeprecationWarning`, until 1.3;
`chem.flags.DEPRECATED_FLAG_ALIASES` maps old to new.

```python
with MoleculeResolver() as mr:
    m = mr.find_single_molecule(["Caffeine-d9"], ["name"])
    m.name_flags  # e.g. ["isotope_position_unverified"]
```

Labels are read from the name in the usual notations: `-d9`/`-D9`, `d3-`, `[2H9]`,
`(2H3)`, `13C6`, `[13C6]`, `15N2` and combinations such as `13C6,15N2`. These are
not read as labels: `D-glucose` (a configuration), `Vitamin D3` (separated by a space)
and `2H-pyran` (indicated hydrogen). Stereo descriptors are classified as explicit
(R/S, E/Z, cis/trans, D/L, alpha/beta, endo/exo, racemic, ...), rotation only
((+), (-), d-, l-) or none. The helpers are in `moleculeresolver.chem.name_claims`.

## Isotopic labels: the registry before the parser

Where a name claims a label, the label must be in the result, and a registry record
outranks a structure derived from the name:

- **`first_hit`**: a hit without the claimed label is kept only as a fallback, and the
  search continues with the next service. So is an OPSIN result flagged
  `APPEARS_AMBIGUOUS`, which is preferred over an unlabelled fallback. If no service
  returns the label, the fallback is returned, with its flags.
- **`exhaustive`, `all_matches` and `find_single_molecule_crosschecked`**: if any
  structure group carries the claimed label, the choice is made among those groups.
  The other groups stay in `found_molecules` and in the evidence.
- **Label notation**: registries list labelled compounds mostly as `Parent-d3` or
  `Parent-13C6,15N2`. If the result does not carry the claimed label, or OPSIN placed
  it arbitrarily, and a name gives the label in another notation (`d3-atropine`,
  `(2H3)atropine`, `[2H9]-caffeine`), the search is repeated with the label rewritten in
  suffix notation as a further name (`label_notation_variants`). The retry result is
  used only if it honours the label better, and carries `result_name_rewritten`. The rewrite
  moves the label, it never changes it, and names that state locants
  (`Testosterone-16,16,17-d3`) are not rewritten. `expand_name_heuristically` adds the
  same variant, ahead of any variant that drops the label.
- **Built label**: if no structure with the label is found even then, and the label
  covers every atom of its element, so that the name fully determines its positions
  (`L-Lysine-13C6,15N2`: lysine has six C and two N; `Benzene-d6`), the unlabelled
  parent (`L-Lysine`) is resolved with the same services and strategy and labelled
  (`apply_uniform_label`). The result carries `result_built_from_parent`, its
  `additional_information` starts with `label built:` and names the parent and its
  service, and it has no CAS number, since the parent's would be wrong. A label that
  covers only some atoms of an element (`Caffeine-d9`: nine of ten H) is never placed;
  the name does not say where.

## OPSIN diagnostics

OPSIN reports `APPEARS_AMBIGUOUS` and `STEREOCHEMISTRY_IGNORED`. MoleculeResolver now
keeps them on both paths:

- **Web service**: the warnings are kept in `additional_information`
  (`"WARNINGS: APPEARS_AMBIGUOUS"`). With `allow_name_diagnostics=True` (the default),
  `get_molecule_from_OPSIN` returns a result whose only warnings are these
  diagnostics. It returns a `STEREOCHEMISTRY_IGNORED` result only if the structure
  has no unassigned stereo elements, i.e. if the ignored descriptor did not carry the
  stereochemistry (`(+)-(R)-2-butanol` yes, `(-)-menthol` no). Other warnings still
  need `allow_warnings=True`.
- **Local jar** (batch mode, offline fallback): OPSIN writes its diagnostics to stderr
  without the name they belong to. MoleculeResolver puts an unparsable sentinel after
  each name, so the stderr lines between two sentinels belong to the name in between.
  The diagnostics end up in `additional_information` as they do on the web path.

An OPSIN result flagged with one of these diagnostics does not earn the OPSIN bonus
in consensus scoring (see `scoring.md`). In `resolution_mode="strict_isomer"`, only a
name that carries an explicit stereo descriptor can confirm the stereochemistry: OPSIN
turns `alanine` into L-alanine by convention, and that confirms nothing.
