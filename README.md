# Bimodal nuclear propulsion for cislunar transportation: probabilistic mission analysis

Code, results and manuscript for

> L. Sandler, "Architecture Trade-Offs for Reusable Bimodal Nuclear Propulsion in Cislunar Transportation: A Probabilistic Mission Analysis", manuscript prepared for the *Journal of Spacecraft and Rockets*.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25874009.svg)](https://doi.org/10.5281/zenodo.25874009)

- Code and data archive (all versions): https://doi.org/10.5281/zenodo.25874009
- Preprint (all versions): https://doi.org/10.5281/zenodo.25874007

## What the model does

`code/bimodal_ntp_mc.py` is a single-file, vectorised Monte Carlo model of a reusable shuttle between an 800 km low Earth orbit and a 100 km low lunar orbit. It compares three architectures under identical mission requirements:

- a **bimodal NTP/NEP** vehicle (thermal-mode translunar and lunar-orbit-insertion burns, electric-mode spiral return);
- a **thermal-only NTP** vehicle that returns propulsively;
- an all-propulsive **LOX/LH2 chemical** shuttle, used as a controlled baseline.

It includes:

- velocity changes from a patched-conic translunar transfer for a sampled transfer time, and an Edelbaum low-thrust return with a sampled plane change;
- hydrogen boil-off over the full storage exposure (transfer, parking and electric spiral);
- finite-burn durations, thrust-to-weight, reactor turndown and Way–Wigner decay heat;
- core life treated as a qualification requirement (required hot-hydrogen capacity for a target number of round trips and reliability);
- a fleet model for an annual delivery requirement, including core and engine replacement;
- closed-form cross-checks (Hohmann transfer, Edelbaum, delta-method variance propagation) and Spearman sensitivities.

Companion scripts (version 1.1.0):

- `code/architecture_envelope.py` -- paired fleet-level difference (bimodal minus thermal-only transportation mass overhead), its distribution, bootstrap interval and the probability of a saving of at least 5 % / 10 %; selection envelope over converter specific mass, thruster efficiency, boil-off, return cargo, annual demand and maximum return time; maximum-return-time analysis with the electric power fixed at design time and, separately, a perfect-information upper bound (power chosen per sample), both on the elapsed return time (thrusting time x the propagated factor from `lowthrust_check.py`, so run that first); return-time sensitivity; chemical-baseline variants (LH2-only boil-off, aerocapture, lunar oxygen). Writes `out/envelope.json`, `out/fig8_envelope.png`.
- `code/lowthrust_check.py` -- numerically propagated low-thrust return (planar Earth-Moon model, numba RK4) at 0.5, 2 and 5 MWe, compared with the Edelbaum budget and the thrusting time. Writes `out/lowthrust_check.json`, `out/figS1_lowthrust.png`.
- `code/benchmark_nasa_cislunar.py` -- external benchmark against Harnack et al., NETS 2023 (NASA NTRS 20230002758): one-way and round-trip payloads of single-launch NTP and chemical tugs from their published masses and velocity budget, this model's dry-mass relation, and a Monte Carlo rerun with the reference LH2 tank scaling. Writes `out/benchmark_nasa.json`.

**Terminology.** The fleet metric `leo_per_t` is the ten-year *transportation mass overhead*: LEO mass launched to build and operate the fleet per tonne delivered, excluding the cargo itself. `total_per_t = leo_per_t + 1` includes the cargo.

All input distributions are notional conceptual-design priors, listed in `PRIORS` in the script; they are not qualified material or flight data.

## Reproduce

```
pip install -r requirements.txt
python code/bimodal_ntp_mc.py            # N = 200,000, fixed seed; about 25 s
python code/lowthrust_check.py           # about 10 s (numba)
python code/architecture_envelope.py     # about 1 min (reads lowthrust_check.json)
python code/benchmark_nasa_cislunar.py   # about 30 s
python code/bimodal_ntp_mc.py --n 20000  # quick run
```

Outputs are written to `code/out/`. Every number in the manuscript is read from `results.json`, `envelope.json`, `lowthrust_check.json` and `benchmark_nasa.json`.

`code/reference_v1/` holds version 1 of the model (velocity changes sampled rather than derived from trajectories) and its reproduced results, for comparison.

## Layout

```
code/bimodal_ntp_mc.py        model, Monte Carlo, figures 1-7
code/architecture_envelope.py selection envelope, chemical variants (fig 8)
code/lowthrust_check.py       propagated low-thrust return (fig S1)
code/benchmark_nasa_cislunar.py  external benchmark (Harnack et al. 2023)
code/out/                     results.json and figures used in the manuscript
code/reference_v1/            version 1 model and results
manuscript/src/bimodal_jsr_src.md  manuscript source with figure/table placeholders
manuscript/src/bimodal_jsr.md manuscript source, numbered (python manuscript/number_refs.py)
manuscript/*.docx, *.pdf      built manuscript
```

## Changes in 1.1.0

- Fleet metric renamed *transportation mass overhead* (cargo excluded) and reported with the cargo-inclusive total; all version 1.0.0 numbers are unchanged.
- Return time reported as thrusting time (Eq. 8) and elapsed time (with coast arcs, from propagation); the selection envelope uses fixed design powers, with the per-sample best power labelled a perfect-information upper bound.
- New: paired selection envelope, chemical-baseline variants, propagated low-thrust check, external benchmark against Harnack et al. (2023).
- Manuscript: US English (Rubriq edit merged selectively), moderated reactor-engineering wording (conditional qualification targets, assumed 800 km parking orbit subject to nuclear safety assessment), new section on practical implementation and future research.

## Licence

Code: MIT (see `LICENSE`). Manuscript text and figures: CC BY 4.0.

## Citation

See `CITATION.cff`, or cite the Zenodo archive above.
