# Finite-density evidence for Excess-Doublon Spectral Selection

This directory holds the registered eight-donor records behind Sec. IV of Excess-Doublon Spectral Selection, its Supplemental Sections S8–S10, the supplemental tables and the accompanying figures F2–F4. No new calculation was run to create it.

## Provenance

The 64 files listed in [`PROVENANCE.sha256`](PROVENANCE.sha256) were copied byte for byte on 29 November 2026 from the authors' private working repository, at commit `d4e2039d9b142e3e399364a168f48d3b436a026b`. Each file keeps its relative path from that repository's root, so the original manifests, verifiers and runners work unchanged from this directory. Every file was compared with `git show d4e2039:<path>` before the manifest was written: 64 of 64 are identical.

The set was found by following, from the Excess-Doublon Spectral Selection sources, every manifest entry and every Python import:

- registrations, protocols and results notes (`ambient_cooling/*.md`);
- the sealed records (`*.json`, `*.npz`) and their manifests (`*.sha256`);
- the solvers that produced them (`run_*.py`) and their imports, including the three band-downfolding modules and `manuscript/latex/frozen_model.json`;
- the saved-record verifiers and unit tests;
- the reductions behind the supplemental CDFs and tables (`reports/molecular_pair_cumulative_*`);
- the sealed figure script `docs/figures/plot_synthesis.py` with its `source.sha256`.

## Checks

Run from this directory. The records were produced with Python, NumPy 2.3.1 and SciPy 1.18.0 (Matplotlib 3.10.5 for figures). The commands below were run with those versions on 29 November 2026, with these results.

```sh
shasum -a 256 -c PROVENANCE.sha256                     # 64 OK
for m in ambient_cooling/*.sha256; do shasum -a 256 -c "$m"; done
python3 -B -m ambient_cooling.verify_pair_doublon_group_archive
#   PASS: matching seals, 24 saved block decisions (18 qualified), 12 channel records.
python3 -B -m ambient_cooling.verify_pair_half_archive ambient_cooling/pair_spectra_half_20261128
#   Verified 48 half-filled spectral records; no Hamiltonian replay.
python3 -B -m ambient_cooling.verify_eight_donor_spectral_archive ambient_cooling/eight_donor_pair_spectra_20261128
#   Verified 48 stored arm/shape/U/q/operator spectral records; no rerun.
python3 -B -m unittest ambient_cooling.test_finite_density_pair_reference ambient_cooling.test_eight_donor_pair_spectra
#   Ran 7 tests ... OK
for f in F2 F3 F4; do python3 -B docs/figures/plot_synthesis.py --only $f --out /tmp/fresh-figures; done
```

**One expected manifest failure.** `eight_donor_pair_spectra_registration.sha256` reports `run_eight_donor_pair_spectra.py: FAILED`. That setup manifest sealed the solver before the synthetic preflight caught an indentation error, which was fixed before any model solve. `eight_donor_pair_spectra_execution.sha256` seals the corrected solver and passes. The scientific rules and tested arms did not change; see "Provenance" in [`EIGHT_DONOR_PAIR_SPECTRA_RESULTS.md`](ambient_cooling/EIGHT_DONOR_PAIR_SPECTRA_RESULTS.md). Every other manifest passes.

**Figures.** In this directory, `plot_synthesis.py` renders only F2–F4; F1, F5 and F6 need inputs from other projects. Its JSON extracts record source paths relative to the parent of the repository root, so they read `finite_density/ambient_cooling/...` here instead of `<working repository>/ambient_cooling/...`. After that prefix is substituted, the extracts are byte-identical to `papers/excess-doublon-selection/figures/accompanying/F{2,3,4}.json`. With Matplotlib 3.10.5 the PDF and PNG files were identical as well. An earlier independent replay, run in a different rendering environment, reproduced the numerical extracts exactly but not the rendered bytes. The cause of that rendering difference was not isolated.

**Full replay.** `python3 -B -m ambient_cooling.run_pair_doublon_group --out /new/group.json` reruns the registered continuation. It limits numerical threads and wall time and checks source hashes. The other runners reproduce the spectra; they are slower and are not needed for verification.

## Rules

Do not edit these files. If an amendment is needed, put it in a separate file, as the working repository does for sealed records. To check that the copy is still intact, run `shasum -a 256 -c PROVENANCE.sha256`.
