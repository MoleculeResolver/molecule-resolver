# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [1.2.2] - 2026-12-28

### Fixed

- `find_single_molecule_crosschecked` no longer counts services that found nothing. Each of
  them handed back the given SMILES (or the shared PubChem ion search) as its own answer, so
  two misses could satisfy `minimum_number_of_crosschecks=2`. A structure that no service
  found now has `number_of_crosschecks == 0`, also in `find_single_molecule`.
- `search_strategy="all_matches"`: one service matching several identifiers no longer
  satisfies `minimum_number_of_crosschecks` on its own.
- `search_strategy="all_matches"` retains a supplied structure when no service finds it
  or only one service finds a conflicting structure.
- CI skips the live CompTox check when its dashboard is unavailable from the runner.

Also updates documentation development dependencies.

### Changed

- The documentation tools (Sphinx >=9.2, sphinx-autoapi >=3.9, sphinx-autobuild) are only
  installed on Python >=3.13, which Sphinx 9.2 needs. The package still supports
  Python >=3.11.
- `regex` in `poetry.lock` is updated from 2023.12.25 to 2026.12.23, which has a wheel for
  Python 3.13, so `poetry install` no longer needs a compiler on Windows.

### Security

- `docutils` in `poetry.lock` is updated from 0.21.2 to 0.23.2, which fixes CVE-2026-144963
  and CVE-2026-144966.

## [1.2.1] - 2026-12-22

### Fixed

- `ring_form_unspecified` / `chem.name_claims.sugar_ring_form`:
  - aldonic acids (gluconic acid) and their esters are no longer taken for open-chain
    sugars: only an aldehyde or ketone counts as the carbonyl, and only an alcohol OH,
    not a carboxylic OH, as a ring-closing hydroxyl group.
  - amino sugars (glucosamine, N-acetylglucosamine) and uronic acids (glucuronic acid)
    are now recognised in both their open-chain and their hemiacetal form.
  - a configurational stem (`D-arabino-hex-2-ulose`, `2-deoxy-D-erythro-pentose`,
    `hexose`) no longer counts as stating the ring form; only `aldehydo-`, `keto-`,
    `pyranose`, `furanose`, `open-chain` and an anomer do.
  - the informal anomer prefix `a-`/`b-` before `D-`/`L-` (`a-D-glucose`) now counts as
    stating the anomer, and only known abbreviations (`Glcp`, `GlcpNAc`, `Ribf`) count as
    abbreviated ring forms, case-sensitively; before, any four-letter word ending in p or
    f matched.

## [1.2.0] - 2026-12-15

### Changed

- **Flag names are now uniform**: `<topic>_<what happened>` with topics `isotope`, `stereo`,
  `ring` and `result`. Renamed: `label_dropped` → `isotope_label_missing`, `label_count_mismatch` → `isotope_count_mismatch`, `label_unexpected` → `isotope_label_unexpected`, `label_position_unverified` → `isotope_position_unverified`, `label_position_ambiguous` → `isotope_position_ambiguous`, `stereo_from_convention` → `stereo_assumed_by_source`, `rotation_only_unresolved` → `stereo_rotation_only`, `optical_rotation_in_name` → `stereo_rotation_in_name`, `label_built` → `result_built_from_parent`, `name_rewritten` → `result_name_rewritten`.
  The old names still work in `flag in molecule.name_flags`, with a `DeprecationWarning`,
  until 1.3 (`chem.flags.DEPRECATED_FLAG_ALIASES`).
- Flags have a severity (`wrong`, `check`, `info`): `chem.flags.flag_severity`.

### Added

- `name_flags` gains `stereo_rotation_in_name`: the name carries (+), (-), d- or l-, a
  measured property that no structure encodes (informational; `stereo_rotation_only`
  marks the case where it was the only stereo information).
- `name_flags` gains `ring_form_unspecified`: the name states neither a ring form nor an
  anomer (`glucose`, `D-ribose`) and the structure is a free monosaccharide in its open-chain
  or hemiacetal form. `chem.name_claims.sugar_ring_form` classifies the form returned.

## [1.1.0] - 2026-12-15

### Added

- `Molecule.name_flags`: `find_single_molecule` and `find_single_molecule_crosschecked`
  report what the given names did not determine. This covers a dropped or miscounted
  isotopic label, a label position that came from the source, an OPSIN
  `APPEARS_AMBIGUOUS` / `STEREOCHEMISTRY_IGNORED`, and a configuration supplied by
  convention (`alanine`). See `docs/name_diagnostics.md`.
- `moleculeresolver.chem.name_claims`: reads isotopic label claims and the class of
  stereo descriptor from a name, and audits a structure against them.
- `get_molecule_from_OPSIN(..., allow_name_diagnostics=True)`.
- Label notation retry: a name with its isotopic label in prefix or bracket notation
  (`d3-atropine`, `(2H3)atropine`, `[2H9]-caffeine`) that does not resolve to a
  structure with that label is retried with the label in suffix notation
  (`atropine-d3`); such results carry the flag `name_rewritten`.
  `chem.name_claims.label_notation_variants` gives the rewrite.
- Built labels: if no source has a labelled compound and the label covers every atom of
  its element (`L-Lysine-13C6,15N2`, `Benzene-d6`), the unlabelled parent is resolved
  and labelled. Such results carry the flag `label_built`, say so in
  `additional_information`, and have no CAS number. `chem.name_claims.apply_uniform_label`
  and `label_parent_name` do the work.
- `label_position_unverified` is no longer raised when the label covers every atom of
  its element, since the positions are then determined.
- Names are read with OPSIN's parse tree (`opsin.jar -v`) where OPSIN parses them, and
  with regular expressions where it does not; `Molecule.name_interpretation` records
  which, and `name_parser = "regex"` turns it off. New: `get_OPSIN_name_parses`,
  `chem.name_claims.NameParse`, `name_parse_from_opsin_xml`.

### Changed

- When a name claims an isotopic label, the result must carry it. `first_hit` goes on
  past hits without the label (keeping them as a fallback), and the consensus
  strategies choose among the labelled structure groups.
- OPSIN results that report the name as underdetermined are returned with the
  diagnostic, instead of being dropped. A `STEREOCHEMISTRY_IGNORED` result is still
  dropped when the ignored descriptor carried the stereochemistry. Such results do
  not earn the OPSIN bonus.
- `strict_isomer` counts an OPSIN confirmation only from names with an explicit
  stereo descriptor.

### Fixed

- `expand_name_heuristically`: its
  `[2H\d+]` / `(2H\d+)` prefix deletion offered only the unlabelled parent; the
  labelled suffix form now comes first.

- ChEBI name search took the best full-text hit, whatever its name: `Glucose` gave
  glucose 6-monomycolate, `Aspirin` an aspirin ester. A hit is now accepted only if
  the name searched for is one of its names, and otherwise one of the further hits
  with that name is used. Since ChEBI comes early in the service order, this also
  affected `find_single_molecule`.
- ChEBI entries whose SMILES contradicts their standard InChI are read from the
  InChI. The SMILES of caffeine-d9 (CHEBI:177330) has carbon where its deuterium
  atoms should be.
- The local OPSIN jar's stderr was discarded, which lost `APPEARS_AMBIGUOUS` and
  `STEREOCHEMISTRY_IGNORED` in batch mode and in the offline fallback. They are now
  assigned to their names and kept in `additional_information`.

## [1.0.0] - 2026-12-08

### Removed

- The `xmltodict` dependency: CIR responses are parsed with the standard library.

### Dependencies

- Raised the minimum versions of `requests` to 2.32.4 (CVE-2024-47081) and `urllib3`
  to 2.6.0 (CVE-2025-66418, CVE-2025-66471), and of `openpyxl` to 3.1.5.

### Added

- ChEMBL as a service (`chembl`): `get_molecule_from_ChEMBL` resolves names (exact
  match on preferred name and synonyms), SMILES and InChIKeys through the public
  ChEMBL REST API.
- `search_strategy="all_matches"` for `find_single_molecule`,
  `find_single_molecule_crosschecked` and `find_multiple_molecules_parallelized`.
  It keeps every match of every service, groups them by structure once, and picks
  the structure supported by the most services. See `docs/search_strategy.md`.

### Fixed

- PubChem formula search never returned a result: the formula was sent in the query
  string (rejected by PubChem with HTTP 400) and the matches were discarded.
- `formula_to_dictionary` counted only the first part of hydrates such as
  `CuSO4*5H2O` and ignored coefficients like `5H2O`.
- `formula_to_dictionary` handed out its cached dictionary, so `to_hill_formula` and
  `check_formula(..., differentiate_deuterium=False)` changed the result of later calls.
- `remove_isotopes` changed the molecule passed in, which could be the cached one from
  `get_from_SMILES`; comparing with `differentiate_isotopes=False` then made isotope
  labelled molecules equal to unlabelled ones for the rest of the session. It now
  returns a copy without explicit hydrogens, so `[2H]OC` and `OC` compare equal when
  isotopes are ignored.
- `find_duplicates_in_molecule_dictionary` always raised `ValueError`, and
  `intersect_molecule_dictionaries(mode="inchi")` raised `TypeError`.
- `expand_CAS_heuristically` raised `TypeError` for a list of CAS numbers.
- `_resilient_request` raised `AttributeError` instead of returning `None` after
  repeated timeouts, and no longer changes the `kwargs` and headers passed in.
- Several services filtered their results by `required_formula`, `required_charge` or
  `required_structure_type` before caching them (PubChem, OPSIN, NIST, SRS, CAS
  registry), so a lookup with a wrong formula cached "not found" for good. The
  requirements are now applied after the cache. OPSIN results with warnings are
  cached too and dropped afterwards unless `allow_warnings=True`.
- Failed requests (timeouts, HTTP 5xx after all retries) were cached as "not found"
  by every service, so a short outage hid compounds until the cache entry expired.
  They are no longer cached, a warning names the service and query, and the query is
  tried again next time. In batch mode the failed batch gives `None` for its
  identifiers. OPSIN falls back to the offline version (with Java) when the web
  service fails.
- PubChem batch mode looped forever when the download URL was not an `ftp://` URL,
  resubmitted every info request five times, sent identifiers containing `&` or `<`
  as broken XML, and raised `KeyError` in `cid` mode.
- `get_molecule_for_ion_from_partial_pubchem_search` raised `AttributeError` when a
  CID from the search page could not be loaded.
- CIR raised an error when several of its resolvers answered (e.g. `CO` read as
  methanol and as cobalt); such ambiguous answers now give `None`.
- CTS raised `RuntimeError` for identifiers with surrounding whitespace and dropped
  the CAS number of CAS queries.
- SRS raised `IndexError` when two records shared a CAS number, and batch requests
  could exceed the 2000-character URL limit.
- Chemeo, CompTox and NIST raised `TypeError` or `AttributeError` when a request
  failed; NIST now accepts `inchi` as its docstring says. OPSIN raised
  `FileNotFoundError` for names it cannot parse when Java is missing and stored a
  tuple as `additional_information` after the offline fallback.
- ChEBI searched for ethanol whatever SMILES was given.
- Chemeo and CAS registry without an API key cached every query as "not found", so
  results stayed missing after a key was added. The key is now checked before the
  cache.
- Chemistry: `try_disconnect_more_metals` produced wrong charges and disconnected
  metals with unmatched neighbours; `convert_zwitterion_to_sulfynil` converted
  every S=O of a sulfur; `standardize_mol` ignored `fix_rdkit_normalization_exceptions`
  for fragments; `get_resonance_SMILES` crashed on unparsable SMILES; the unsanitized
  fallback of `get_from_SMILES` accepted any broken SMILES; `SMILES_to_InChI` and
  `get_SMILES_from_Mol_format` crashed or returned `""` for empty input.
- Names: `clean_chemical_name` removed HTML-escaped characters before unescaping;
  `filter_and_sort_synonyms` fell back to a whole pipe-joined string;
  `expand_name_heuristically` rejected a dict of replacements; `parse_items_from_html`
  returned nothing when no indices were required.
- Resolution: `group_molecules_by_structure` raised `KeyError`; batch results were
  misaligned when identifiers were skipped; a single mode or formula was not applied
  to every identifier; `minimum_number_of_crosschecks=0` was ignored; the required
  formula was not derived from formula identifiers; exhaustive search dropped the
  synonyms and CAS numbers given; services listed twice were queried twice.
- Cache: connections were not reopened in new threads; `delete_expired` compared
  local times with UTC; `exists` returned `None` instead of `False` for a list;
  identical entries were saved twice; CAS numbers with `|` broke the stored list.
- Names are cached case-insensitively throughout: a batch with `water` and `Water`
  now saves one entry, and a search no longer mixes the results of spellings saved
  separately by older versions (the spelling with a structure wins, then the exact
  spelling, then the first saved). Formulas, SMILES and InChI stay case-sensitive.
  As before, only ASCII letters are folded (SQLite `NOCASE`).

### Changed

- `resolution_mode` defaults to `"consensus"`. `"legacy"` is deprecated: it always
  behaved exactly like `"consensus"` (the weighted scoring ran in both) and now
  raises a `DeprecationWarning` and is treated as `"consensus"`.
- `_resilient_request` tells a failed request from a legitimate "not found": it
  returns `None` only for one of the `rejected_status_codes` (e.g. 404) and raises
  the new `ServiceRequestError` (with `url` and `status_code`) when the retries are
  used up, instead of printing the error and returning `None`. `ServiceRequestError`
  and its base `TransientServiceError` are importable from `moleculeresolver`.
  Calls to the `get_molecules_from_*_batchmode` methods now raise it as well.
- `moleculeresolver.py` is split into modules: helpers into mixins (`http`,
  `cache_lookup`, `validation`, `names`, `chem/*`, `resolution/*`) and one module
  per service in `services/`, holding its functions and its adapter. Supported modes
  and batch support are now declared on the service adapters. The public API of
  `MoleculeResolver` is unchanged; the old `services/*_adapter.py` and
  `services/other_adapters.py` modules still re-export the adapters. See
  `docs/architecture.md`.

## [0.8.0] - 2026-10-28

### Removed

- Support for Python 3.10; molecule-resolver now requires Python 3.11 or newer.
  Python 3.10 reached end of life in October 2026, and Pillow (pulled in through
  RDKit) fixes its open security advisories only in 13.0.0, which no longer supports
  Python 3.10. Keeping 3.10 would have meant locking a Pillow version with known
  critical vulnerabilities. Users on Python 3.10 can keep using 0.7.0.

### Security

- Updated `certifi` to 2026.10.23 (GHSA-6q48-6c7w-9gw2: bundled emSign root CAs with
  compromised intermediate CA keys).
- Updated `pillow` to 13.0.0, fixing about 50 advisories (heap buffer overflows,
  use-after-free and denial-of-service issues in image decoders).
- Updated `rdkit` to 2026.9.1.

## [0.7.0] - 2026-10-21

### Changed

- The `cts` service now uses [CTS-Lite](https://cts-lite.metabolomics.us/), because the
  old CTS REST API is gone (HTTP 410). Supported modes are now `smiles`, `inchi`,
  `inchikey`, `formula` and `cid`; `cas` and `name` are no longer supported.
  CTS-Lite guesses the identifier type itself, so results whose guessed type differs
  from the requested mode are discarded. See `docs/cts.md` for the limitations.

### Added

- Batch mode for `cts` (`get_molecules_from_CTS_batchmode`), 1000 identifiers per
  request by default.
- Integration tests for all services (#4, #34). Benchmark lookups are replayed from
  recorded responses in `tests/responses.json`; set `MOLECULERESOLVER_RECORD_RESPONSES=1`
  to record missing ones. Services known to fail for a benchmark entry are listed in
  its `expected_failures`. Tests marked `online` look up ethanol in every live service;
  for Chemeo and CAS Registry they need `CHEMEO_API_KEY` / `CAS_REGISTRY_API_KEY`,
  which CI takes from the repository secrets of the same name.
- Tested on Python 3.15.

### Fixed

- Bare `raise` statements outside `except` blocks (molblock/url check, PubChem
  download) raised `RuntimeError: No active exception to reraise` instead of a
  `ValueError` with a message.
- The CAS Registry API key was validated with the Chemeo token regex.
- `cas_registry` rejected every API key (HTTP 401): requests now go to the
  `direct-api` endpoint with the `x-origin` header that CAS Common Chemistry requires.
  A rejected key now raises a `ValueError` right away instead of retrying.
- Error messages of failed requests printed the request headers including API keys;
  `X-API-KEY` and `Authorization` headers are now shown as `***`.
- `cas_registry` found no structure for molecules whose detail record has an empty
  `smile` field (e.g. urea); it now falls back to `canonicalSmile`.

## [0.6.0] - 2026-10-21

### Added

- This changelog.

- New structure type `"ionic_liquid"`: a salt whose cations are all organic (contain
  carbon and no metal). Anions are not checked. It can be used as
  `required_structure_type` in all search methods and in `check_structure_type`.

### Changed

- `get_structure_type_from_SMILES` now returns `"ionic_liquid"` instead of `"salt"` for
  salts with only organic cations. Code comparing its result to `"salt"` directly
  should use `check_structure_type(SMILES, "salt")` instead, which matches both
  `"salt"` and `"ionic_liquid"`.
- `"ionic_liquid"` is a stricter type of `"salt"`: searches with
  `required_structure_type="salt"` (including `find_salt_molecule`) still accept
  ionic liquids, and resonance structures are compared for ionic liquids as for salts.
- Bumped dependency `urllib3` from 2.7.0 to 2.8.0.
- Bumped dev dependency `anyio` from 4.9.0 to 4.14.2.

### Fixed

- `get_structure_type_from_SMILES` returns `None` instead of the string `"None"` if a
  part of the SMILES cannot be parsed.

## [0.5.4] - 2026-08-21

### Fixed

- Support for Python 3.14.

## [0.5.3] - 2026-07-26

### Added

- Service adapter layer: a `ServiceAdapter` base class and registry, with adapters for
  OPSIN, PubChem, CIR, ChEBI, CompTox, SRS, Chemeo, CTS, NIST and CAS Registry.
- `search_strategy` API with `"first_hit"` and `"exhaustive"` strategies, query
  expansion and deduplication of results.
- Weighted consensus scoring of candidates with a deterministic tie-break pipeline.
- `resolution_mode` API, including a `"strict_isomer"` mode that rejects stereo
  mismatches using an OPSIN isomer verification step.
- `include_evidence` option returning `CandidateEvidence` and `ResolutionResult`
  objects with service agreement, identifier concordance, synonym overlap and score
  breakdown.
- `differentiate_deuterium` option.

### Changed

- Scoring uses RDKit stereo/chirality metrics instead of SMILES length.
- Resolution and strategy parameters are typed with `Literal`s.
- Lifecycle (context manager) handling of cache, logger and temporary directory was
  extracted into helpers.
- Updated the bundled OPSIN version.
- Bumped dependencies `pillow` to 12.3.0, `idna` to 3.15, `urllib3` to 2.7.0 and
  `requests` to 2.33.0, and dev dependencies `starlette` to 1.3.1, `pygments` to
  2.20.0 and `pytest` to 9.0.3.

## [0.5.2] - 2026-02-24

### Changed

- Improved CompTox results.
- RDKit log output is disabled.
- Dependency version constraints were relaxed to allow other versions.

### Fixed

- Regular expressions use raw strings.

## [0.5.1] - 2026-02-22

### Fixed

- ChEBI and CompTox lookups.

## [0.5.0] - 2026-02-20

### Changed

- Much improved CIR lookups and better name filtering.

## [0.4.4] - 2026-02-18

### Changed

- Faster SMILES retrieval from CIR and faster search for the Java executable.

## [0.4.3] - 2026-02-16

### Fixed

- Issue on macOS (#33).

## [0.4.2] - 2026-02-12

### Added

- Ability to save results.
- Clear error message if Java is not found.

### Changed

- Bumped `pillow` from 11.1.0 to 12.1.1.

## [0.4.1] - 2026-01-23

### Fixed

- Rare CompTox issue.

## [0.4.0] - 2026-01-09

### Changed

- Bumped dependencies `urllib3` to 2.6.3, `requests` to 2.32.4, `starlette` to 0.49.1
  and `h11` to 0.16.0.

## [0.3.9] - 2025-09-12

### Changed

- Improved searching for salts.
- Better name cleaning.

## [0.3.8] - 2025-07-11

### Fixed

- PubChem SMILES retrieval.

## [0.3.7] - 2025-07-07

### Added

- `MoleculeResolver` can be instantiated without a `with` block.

## [0.3.6] - 2025-07-07

### Added

- Proper user agent for web requests.

### Fixed

- Getting salts.

## [0.3.5] - 2025-05-15

### Changed

- New OPSIN URL.
- Sulfinyl groups are normalized using SMARTS.

### Fixed

- Extra normalization issues from RDKit in SMILES normalization.
- Default value in `to_dict`.

## [0.3.4] - 2025-03-28

### Added

- Support for newer Python versions.

### Changed

- Small improvements.

## [0.3.3] - 2025-01-22

### Added

- Documentation website.

### Changed

- Simpler and better algorithm.
- Updated dependencies.

## [0.3.2] - 2024-12-31

### Added

- Bundled offline OPSIN executable.

## [0.3.1] - 2024-12-28

### Added

- GitHub link on PyPI.

## [0.3.0] - 2024-12-28

### Added

- `expand_CAS_heuristically`.

### Changed

- Much improved ChEBI support.
- The SQL molecule cache is consistent with web results.

## [0.2.4] - 2024-11-15

### Changed

- Improved chemical name cleaning.

## [0.2.3] - 2024-11-09

### Fixed

- Argument renaming.

## [0.2.2] - 2024-11-03

### Added

- Published to PyPI.

## [0.2.1] - 2024-10-25

[Unreleased]: https://github.com/MoleculeResolver/molecule-resolver/compare/1.2.2...HEAD
[1.2.2]: https://github.com/MoleculeResolver/molecule-resolver/compare/1.2.1...1.2.2
[1.2.1]: https://github.com/MoleculeResolver/molecule-resolver/compare/1.2.0...1.2.1
[1.2.0]: https://github.com/MoleculeResolver/molecule-resolver/compare/1.1.0...1.2.0
[1.1.0]: https://github.com/MoleculeResolver/molecule-resolver/compare/1.0.0...1.1.0
[1.0.0]: https://github.com/MoleculeResolver/molecule-resolver/compare/0.8.0...1.0.0
[0.8.0]: https://github.com/MoleculeResolver/molecule-resolver/compare/0.7.0...0.8.0
[0.7.0]: https://github.com/MoleculeResolver/molecule-resolver/compare/0.6.0...0.7.0
[0.6.0]: https://github.com/MoleculeResolver/molecule-resolver/compare/0.5.4...0.6.0
[0.5.4]: https://github.com/MoleculeResolver/molecule-resolver/compare/0.5.3...0.5.4
[0.5.3]: https://github.com/MoleculeResolver/molecule-resolver/compare/0.5.2...0.5.3
[0.5.2]: https://github.com/MoleculeResolver/molecule-resolver/compare/0.5.1...0.5.2
[0.5.1]: https://github.com/MoleculeResolver/molecule-resolver/compare/0.5.0...0.5.1
[0.5.0]: https://github.com/MoleculeResolver/molecule-resolver/compare/0.4.4...0.5.0
[0.4.4]: https://github.com/MoleculeResolver/molecule-resolver/compare/0.4.3...0.4.4
[0.4.3]: https://github.com/MoleculeResolver/molecule-resolver/compare/0.4.2...0.4.3
[0.4.2]: https://github.com/MoleculeResolver/molecule-resolver/compare/0.4.1...0.4.2
[0.4.1]: https://github.com/MoleculeResolver/molecule-resolver/compare/0.4.0...0.4.1
[0.4.0]: https://github.com/MoleculeResolver/molecule-resolver/compare/0.3.9...0.4.0
[0.3.9]: https://github.com/MoleculeResolver/molecule-resolver/compare/0.3.8...0.3.9
[0.3.8]: https://github.com/MoleculeResolver/molecule-resolver/compare/0.3.7...0.3.8
[0.3.7]: https://github.com/MoleculeResolver/molecule-resolver/compare/0.3.6...0.3.7
[0.3.6]: https://github.com/MoleculeResolver/molecule-resolver/compare/0.3.5...0.3.6
[0.3.5]: https://github.com/MoleculeResolver/molecule-resolver/compare/0.3.4...0.3.5
[0.3.4]: https://github.com/MoleculeResolver/molecule-resolver/compare/0.3.3...0.3.4
[0.3.3]: https://github.com/MoleculeResolver/molecule-resolver/compare/0.3.2...0.3.3
[0.3.2]: https://github.com/MoleculeResolver/molecule-resolver/compare/0.3.1...0.3.2
[0.3.1]: https://github.com/MoleculeResolver/molecule-resolver/compare/0.3.0...0.3.1
[0.3.0]: https://github.com/MoleculeResolver/molecule-resolver/compare/0.2.4...0.3.0
[0.2.4]: https://github.com/MoleculeResolver/molecule-resolver/compare/0.2.3...0.2.4
[0.2.3]: https://github.com/MoleculeResolver/molecule-resolver/compare/0.2.2...0.2.3
[0.2.2]: https://github.com/MoleculeResolver/molecule-resolver/compare/0.2.1...0.2.2
[0.2.1]: https://github.com/MoleculeResolver/molecule-resolver/releases/tag/0.2.1
