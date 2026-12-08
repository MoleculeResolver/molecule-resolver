# CTS (CTS-Lite)

The `cts` service uses [CTS-Lite](https://cts-lite.metabolomics.us/), the
successor to the original Chemical Translation Service. MoleculeResolver
supports `name`, `cas`, `smiles`, `inchi`, `inchikey`, `formula`, and `cid`.
The requested mode is sent explicitly as `query_type` (`cid` maps to
`pubchem_id`), so an ambiguous input such as `CO` can be searched as a formula.

Queries are sent as a JSON array, preserving names containing spaces:

```http
POST https://cts-lite.metabolomics.us/match?first_block_matches=false&top_hit_only=true&query_type=name
Content-Type: application/json

{"queries": ["citric acid", "caffeine"]}
```

CTS-Lite's query type and array support were added in
[PR #42](https://github.com/metabolomics-us/cts-lite/pull/42); they require a
deployment containing those changes. Names and CAS IDs are searched in the
CTS-Lite database and do not fall back to PubChem Live.

Only the top hit is used, even when a query has multiple possible matches.
For formula queries, this does not identify a particular isomer. First-block
InChIKey matches are disabled because they can ignore stereochemistry and
isotopes. CTS-Lite may convert SMILES or InChI inputs to an InChIKey when
looking for a match.

`get_molecules_from_CTS_batchmode` and
`get_molecules_using_batchmode_from(..., service="cts")` support batch queries.
The latter sends 1,000 identifiers per request by default; CTS-Lite's documented
limit is 100,000 per request.
