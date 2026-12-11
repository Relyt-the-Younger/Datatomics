# Datatomics 2

A soup of bit-string programs with one designed layer of artificial physics
(conserved bits, an energy gradient, sequence-matched binding). Chemistry and
biology are detected, not built. Design spec: see the project's "Datatomics 2:
substrate design spec" doc.

- `datatomics/physics.py` — the world and its three dials (all off = BFF).
- `datatomics/instruments.py` — replicator assay (v2: two-generation), high-order entropy, dominance.
- `datatomics/run.py` — run one condition/seed; writes `<name>.meta.json` (all parameters,
  seed, git commit), `<name>.jsonl` (time series), snapshots and the final soup.
- `scripts/` — queue runner, re-assay, x-profile along the gradient, M1 summary.

Run tests: `python -m pytest -q`. Example: `python -m datatomics.run --cond D --seed 0 --J 1024 --complement`.
Note: numba caches compiled code; after editing physics.py, delete `__pycache__` folders
before running instruments (the cache does not track cross-module changes).
