# Architecture

`MoleculeResolver` is the only public entry point. Its code is split over modules
that it pulls together, so each concern can be read and changed on its own.

```
moleculeresolver/
  moleculeresolver.py   MoleculeResolver: __init__, context manager, find_single_molecule*,
                        consensus/evidence selection; binds the mixins and service functions
  options.py            SearchStrategy, ResolutionMode, _MATCH_COLLECTOR
  errors.py             TransientServiceError, ServiceRequestError
  http.py               HttpMixin: session setup, _resilient_request; CustomHttpAdapter
  cache_lookup.py       MoleculeCacheMixin: query_molecule_cache(_batchmode)
  validation.py         ValidationMixin: _check_parameters and identifier/mode flattening
  names.py              NamesMixin: name cleaning, synonym and CAS filtering, HTML parsing
  chem/
    identifiers.py      IdentifierMixin: is_valid_SMILES/InChI/InChIKey/CAS
    formula.py          FormulaMixin: formula parsing, Hill formula, formula/charge/mass checks
    standardize.py      StandardizationMixin: standardize_SMILES/mol, metals, isotopes, resonance
    convert.py          ConversionMixin: SMILES/InChI/Mol/image conversion
    compare.py          ComparisonMixin: structure type, are_equal, molecule dictionaries
  resolution/
    combine.py          CombineMixin: combine, group and filter molecules
    salts.py            SaltsMixin: salts to ions with stoichiometric coefficients
    batch.py            BatchMixin: batch queries, find_multiple_molecules_parallelized
    interactive.py      InteractiveMixin: find_single_molecule_interactively
    models.py scorer.py selector.py evidence.py   consensus scoring (see scoring.md)
  services/
    base.py             ServiceAdapter, ModeDrivenAdapter, ServiceSearchResult
    registry.py         ServiceAdapterRegistry
    <service>.py        one module per service: its fetch functions and its adapter
```

## Services

Each `services/<service>.py` holds the functions that talk to that service. They
take the resolver as first argument and are bound to `MoleculeResolver` under the
same names (`get_molecule_from_ChEMBL`, `get_molecules_from_CTS_batchmode`, ...),
so they are called and patched as methods.

The module's adapter describes the service:

- `name`: the service name used in `services_to_use`
- `supported_modes`: identifier modes it accepts, in order
- `batch_method_name`: the resolver method answering many identifiers at once, if any
  (`supports_batch()` can make this depend on the environment, as OPSIN does for Java)

`ServiceAdapterRegistry` builds `supported_modes_by_services` and
`_available_services_with_batch_capabilities` from the registered adapters, and batch
queries go through `adapter.fetch_batch`.

### Failed requests and the cache

`_resilient_request` returns `None` only for one of the request's
`rejected_status_codes` (a legitimate "not found", usually 404). When its retries
are used up it raises `ServiceRequestError` (a `TransientServiceError`); connection
errors and `offline_status_codes` still raise `requests.exceptions.ConnectionError`.

Service functions do their requests inside `query_molecule_cache`. A
`TransientServiceError` raised there is swallowed with a warning and nothing is
saved, so the query is repeated next time; an empty result is saved as "not found".
Filter by `required_formula`, `required_charge` and `required_structure_type` only
after the cache (in `filter_and_combine_molecules`), never before saving, or a lookup
with other requirements later will find the cached "not found". In batch mode the
error propagates out of `query_molecule_cache_batchmode` without saving, and
`get_molecules_using_batchmode_from` gives `None` for that batch.

### Adding a service

1. Create `services/<service>.py` with `get_molecule_from_<Service>(resolver, identifier, mode, required_formula=None, required_charge=None, required_structure_type=None)` and an adapter, usually a `ModeDrivenAdapter` with `name`, `supported_modes` and `fetch_method_name`.
2. Export the adapter from `services/__init__.py`.
3. In `moleculeresolver.py`, bind the function on `MoleculeResolver` and add the adapter to `_register_default_service_adapters`.
