# Search Strategy

`find_single_molecule`, `find_single_molecule_crosschecked`, and
`find_multiple_molecules_parallelized` now support `search_strategy`.

## Options

- `first_hit` (default): preserves the previous behavior and returns as soon as
  the first matching candidate is found in service order.
- `exhaustive`: evaluates all provided identifier/mode combinations across the
  selected services, deduplicates candidates, and chooses the best supported
  structure group.

## Example

```python
from moleculeresolver import MoleculeResolver

with MoleculeResolver() as mr:
    molecule = mr.find_single_molecule(
        identifiers=["ethanol", "ethyl alcohol"],
        modes=["name", "name"],
        search_strategy="exhaustive",
    )
```

## `all_matches`

`first_hit` and `exhaustive` take only one structure from each service. A service
that finds several structures for a name (for example several PubChem records) has
its extra matches discarded, even when another service agrees with one of them.

`all_matches` keeps every match of every service, groups all of them by structure
once, and chooses the structure that the most **services** support.

```python
with MoleculeResolver() as mr:
    molecule = mr.find_single_molecule(
        identifiers=["2-propanol"],
        modes=["name"],
        search_strategy="all_matches",
    )

    # also usable for cross-checking
    molecule = mr.find_single_molecule_crosschecked(
        identifiers=["2-propanol"],
        modes=["name"],
        search_strategy="all_matches",
        minimum_number_of_crosschecks=2,
    )
```

How it behaves:

- **Support is counted in services.** One service listing a structure under two
  identifiers is still one vote.
- **Ties** in `find_single_molecule` are broken by the best rank a service gave
  the structure (its first match beats its fifth), then by service order, then by
  the longer SMILES (more isomeric detail).
- **Cross-checking** reuses the usual machinery after grouping:
  `minimum_number_of_crosschecks`, structure scoring (`try_to_choose_best_structure`)
  and `include_evidence` work as with the other strategies.
- **Cost:** the same requests are made as with `exhaustive`; only the matches that
  were previously dropped are kept. Services that return a single hit (CTS-Lite,
  ChEBI, CAS Common Chemistry) give the same result as before.
- Structures are compared by their standardized SMILES in `find_single_molecule`
  and by the resolver's structure comparison in `find_single_molecule_crosschecked`,
  as in the other strategies of each function.
- Unlike the other strategies, `find_single_molecule_crosschecked` does not call
  `find_single_molecule` per service, so identifiers you pass are not added to the
  synonyms of the result; the synonyms come from the services.
