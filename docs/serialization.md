# Serialization and evidence contract

The typed pipeline serializes its final report as `report/run_card.json` and
its human audit as `report/summary.md`. `RunState` and `RunStatePatch` use
Pydantic JSON-mode serialization; map keys are BGC or MAG identifiers and
records are JSON objects with the schema defined in `src/hyphae/state.py`.

`bgcs` contain coordinates, domain annotations, detector names, optional
observation annotations, and artifact identifiers. They are candidates, not
validated products. `structures` only
contain a SMILES string when it is supplied by an explicitly identified
external reference. `bgc_class_template` records deliberately use `null` for
`smiles` and are serialized in `structures_uninformative`, which does not flow
into the descriptor stage. `docking` is retained for backwards compatibility with the state
schema, but typed-stage records with method `physicochemical_descriptors` are
descriptor metadata, not docking scores or affinities. `docking_uninformative`
lists BGCs excluded because their input would have been a shared template.

Literature records carry a `snippet` that states whether a link is an exact
local cache record or class-level background. Consumers must not count the
latter as BGC-specific evidence. Missing output is represented by an absent
map key or an empty list; it is not interpolated.
