# HYPERQC-003-P — reproducibility source and data

**Public source and reproducibility deposit for:** *A Congruence Decomposition for Fermionic T2 Under Fragment Products: Sharp-Number Characterization and a Rational Counterexample* (JMP submission candidate; not yet submitted).

Sole human author: **Zhaolong Sun**, Independent Researcher. ORCID: 0009-0009-3996-1953. Correspondence: muirsunzl@gmail.com.

## Scientific scope

For sharp-number, independent fragment **trial** 1-/2-RDMs satisfying local PQG and one-orbital occupation positivity, a proved invertible congruence decomposes the full product T2 matrix. It yields a product-feasibility iff in terms of local T2' and negative inertia additivity. An exact rational strict-PQGT1T2 local witness yields a negative product-T2 2x2 compression. The local T2 not-implies T2' phenomenon itself predates this work (Nakata 2026, arXiv:2612.00908v1, Proposition 8). The example is a **formal trial RDM point**, not a physically representable many-body state or a numerical energy counterexample.

## Reproduce

Python environment verified with CPython 3.13.5, NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0, mpmath 1.3.0; a separate AI audit used Python 3.12.11.

```sh
python -m pip install -r requirements.txt
python code/check_integrity.py
python code/run_all.py --mode all --output checks/fresh-run
```

**Important:** the eight individual checks include **five exact integer/rational** checks and **three floating-point regression** checks. The 792x792 float eigenvalue test is not an exact 792x792 rational LDL. The mathematical global inertia count follows instead from the analytic congruence plus exact local inertia; see the paper's theorem and rational witness. Floating-point last digits may change across OS/LAPACK versions; exact rational outputs should not.

`data/RATIONAL_WITNESS_CERTIFIED_VALUES.json` summarizes independently checkable quantities, not a substitute for running `code/replay/`. `checks/frozen-v08b/` contains prior reference execution logs. New `checks/fresh-run/` outputs are generated locally and should not be confused with the frozen logs.

## Provenance and limitations

- This repository contains the research-side eight Python checks and source data. Its source was developed with substantial generative-AI assistance, disclosed in the manuscript. AI pre-review reports and third-party reviewer scripts are **not** distributed here, nor represented as journal peer review.
- The proof of the universal product theorem is analytic, not established by the finite tests alone.
- There is no model-created or modified original experimental dataset; exact rational data arise from reproducible computations on the specified mathematical witness.
- The author has authorized public access and granted **MIT** for project-original source code and **CC0 1.0 Universal** for original computation data. See [`LICENSES.md`](LICENSES.md) for exact file scopes and exclusions; third-party works retain their own licenses.

This repository contains the material made available for public inspection and reproducibility. No Zenodo DOI has been assigned. For a fixed version, cite the exact Git commit rather than a moving branch.
