# Spectral-selection review handoff

The payload is deliberately scoped to the spectral-selection notes and their local Lean/Python sources, the four-site fixture, and the registered eight-donor continuation and its inputs/results. It has no wavefunctions, notebooks, or Git history. It is not an update to the earlier weighted-triangle archive or to the frozen excursion manuscript.

## Spectral-selection theorem and four-site fixture

From the archived `hubbard-spectral-moments/` directory:

```sh
shasum -a 256 -c docs/half_filling_spectral_selection_v1.0.sha256
python3 -B checks/half_filling_four_site_control.py --out /path/to/fresh-four-site.json
```

With the pinned Lean toolchain and Mathlib installed, run the commands in [the v1.0 index](hubbard-spectral-moments/docs/half_filling_spectral_selection_v1.0.md), from its `lean/` directory. The original local kernel/axiom audit is not an independent replay.

## Eight-donor continuation

From the archived `structure-to-hamiltonian-validation/` directory:

```sh
python3 -B ambient_cooling/verify_pair_doublon_group_archive.py
```

The verifier checks file integrity and independently traverses the saved dyadic gap records and verifies aggregate normalization. It does not diagonalize the model or certify the endpoint eigenvalues. To replay the unchanged solver on a separate local machine with NumPy, SciPy and threadpoolctl, use a fresh output path:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  python3 -B -m ambient_cooling.run_pair_doublon_group --out /path/to/fresh-continuation.json
```

The registration enforces a 240-second wall limit and one numerical-library thread. Small cross-platform roundoff differences are expected. Do not replace the six unqualified \(U_*\) momentum-block records with inferred zeros or add new interaction values to this registration.
