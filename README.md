# Bimodal nuclear propulsion for cislunar transportation: probabilistic mission analysis

Code, results and manuscript for

> L. Sandler, "Architecture Trade-Offs for Reusable Bimodal Nuclear Propulsion in Cislunar Transportation: A Probabilistic Mission Analysis", manuscript prepared for the *Journal of Spacecraft and Rockets*.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25874010.svg)](https://doi.org/10.5281/zenodo.25874010)

- Code and data archive: https://doi.org/10.5281/zenodo.25874010
- Preprint: https://doi.org/10.5281/zenodo.25874008

## What the model does

`code/bimodal_ntp_mc.py` is a single-file, vectorised Monte Carlo model of a reusable shuttle between an 800 km low Earth orbit and a 100 km low lunar orbit. It compares three architectures under identical mission requirements:

- a **bimodal NTP/NEP** vehicle (thermal-mode translunar and lunar-orbit-insertion burns, electric-mode spiral return);
- a **thermal-only NTP** vehicle that returns propulsively;
- an all-propulsive **LOX/LH2 chemical** shuttle.

It includes:

- velocity changes from a patched-conic translunar transfer for a sampled transfer time, and an Edelbaum low-thrust return with a sampled plane change;
- hydrogen boil-off over the full storage exposure (transfer, parking and electric spiral);
- finite-burn durations, thrust-to-weight, reactor turndown and Way–Wigner decay heat;
- core life treated as a qualification requirement (required hot-hydrogen capacity for a target number of round trips and reliability);
- a fleet model for an annual delivery requirement, including core and engine replacement;
- closed-form cross-checks (Hohmann transfer, Edelbaum, delta-method variance propagation) and Spearman sensitivities.

All input distributions are notional conceptual-design priors, listed in `PRIORS` in the script; they are not qualified material or flight data.

## Reproduce

```
pip install -r requirements.txt
python code/bimodal_ntp_mc.py            # N = 200,000, fixed seed; about 25 s
python code/bimodal_ntp_mc.py --n 20000  # quick run
```

Outputs are written to `code/out/`: `results.json` and figures `fig1`–`fig7`. Every number in the manuscript is read from `results.json`.

`code/reference_v1/` holds version 1 of the model (velocity changes sampled rather than derived from trajectories) and its reproduced results, for comparison.

## Layout

```
code/bimodal_ntp_mc.py        model, Monte Carlo, figures
code/out/                     results.json and figures used in the manuscript
code/reference_v1/            version 1 model and results
manuscript/src/bimodal_jsr.md manuscript source (pandoc Markdown)
manuscript/*.docx, *.pdf      built manuscript
```

## Licence

Code: MIT (see `LICENSE`). Manuscript text and figures: CC BY 4.0.

## Citation

See `CITATION.cff`, or cite the Zenodo archive above.
