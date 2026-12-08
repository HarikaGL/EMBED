# EMBED — Ensemble MATCONT-Based Detection and Classification of Bifurcations

[![Paper](https://img.shields.io/badge/ACS%20Omega-10.1021%2Facsomega.6c05467-blue)](https://doi.org/10.1021/acsomega.6c05467)
![MATLAB](https://img.shields.io/badge/MATLAB-R2024b-orange)
![MATCONT](https://img.shields.io/badge/MATCONT-7p6-green)
![XPPAUT](https://img.shields.io/badge/XPPAUT-8.0-lightgrey)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

Source code, model files and analytical notebooks for the paper

> **Harika, G. L. & Sriram, K.** EMBED: Ensemble MATCONT-Based Detection and Classification of Bifurcations in Dual Phosphorylation–Dephosphorylation Reaction Networks. *ACS Omega* **2026**, 11 (38), 57307–57331. https://doi.org/10.1021/acsomega.6c05467

---

## Overview

Standard numerical continuation (MATCONT, XPPAUT/AUTO) follows **one** parameter set at a time. That shows what a model *can* do, but not how often a behaviour occurs, or how robust it is, across a realistic, high-dimensional kinetic parameter space.

**EMBED** turns MATCONT into an ensemble tool. It:

1. samples kinetic parameter sets by **Latin Hypercube Sampling (LHS)** in log space, optionally with symmetry constraints;
2. finds a steady state for each set by time integration;
3. runs **equilibrium continuation** in the control parameter (`ATOT`) with MATCONT;
4. detects **limit points (LP)** and **branch points (BP)**, and switches onto and continues the extra branches that emanate from each BP;
5. **classifies** each set by its singularities and produces ensemble statistics;
6. exports figures, parameter tables (Excel), a summary file and a `.mat` workspace.

EMBED is applied to a distributive **dual phosphorylation–dephosphorylation (PdP)** cycle (A ⇌ AP ⇌ APP, kinase K and phosphatase P). The main finding is that saddle-node (SN), pitchfork (PF) and saddle-node–transcritical (SNTC) bifurcations do exist in this network, but only in small, finely tuned regions of parameter space. Ultrasensitive, graded and biphasic responses dominate under biologically relevant conditions. This helps explain why idealised bifurcations predicted by models are rarely seen in experiments: the *design–build–test–learn* (DBTL) gap.

<p align="center"><i>LHS ensemble → steady state → MATCONT continuation → LP/BP detection and branch switching → classification → ensemble statistics</i></p>

---

## Repository contents

| Path | Paper SI | Description | Used for |
|---|---|---|---|
| `matlab/Ensemble2D.m` | SI-4 | **Main EMBED script**: LHS sampling, steady state, MATCONT continuation, LP/BP detection, BP branch extension, classification, plots and export. Contains the parameter bounds for every ensemble in the paper. | Figs 7–11 |
| `matlab/MAPK2D.m` | SI-9 | MATCONT system file for the reduced 2D Michaelis–Menten PdP model (right-hand side and derivatives). Required by `Ensemble2D.m`. | Figs 7–11 |
| `matlab/MAPK2DVF.m` | SI-3 | Vector-field (rate-balance) plots of the reduced 1D model, dAPP/dt vs APP, with the steady states marked. Listed as `DualPdPVF.m` in the article. | Figs 3C–D, 4C–D, 5C–D, 6E–F |
| `matlab/Generic1DS1.m` | SI-8 | Generic 1D normal forms for SNTC (LP > BP, LP < BP) and SNPF bifurcations: equilibrium branches, stability and vector fields. | Fig S1 |
| `xppaut/DualPdP2D.txt` | SI-1 | XPPAUT/AUTO `.ode` file for the reduced 2D Michaelis–Menten PdP model. | Figs 3B, 4B, 5B, 6C–D |
| `xppaut/DualPdPFull.txt` | SI-2 | XPPAUT/AUTO `.ode` file for the full mass-action PdP network (9 species, enzyme–substrate complexes). | Figs 3A, 4A, 5A, 6A–B |
| `mathematica/SotomayersConditions.nb` | SI-5 | Sotomayor's theorem conditions to classify saddle-node, transcritical and pitchfork bifurcations in the reduced model. | Analytical classification |
| `mathematica/DualPdPJacobiansigns.nb` | SI-6 | Symbolic Jacobian of the reduced 2D model and its sign structure (all entries negative: an effective double-negative feedback). | Fig 2C |
| `docs/Supplementary.pdf` | SI-7 | Supplementary text: full model, CRNT analysis, QSSA reduction, Sotomayor conditions, SNTC/SNPF normal forms, EMBED workflow, extra tables and figures. | — |
| `docs/SI_README.txt` | SI-10 | Original README submitted with the Supporting Information. | — |

---

## The model

Reduced two-dimensional Michaelis–Menten model (QSSA of the full mass-action network), with conservation `AP = ATOT − A − APP`:

```
dA/dt   = r3 − r1
dAPP/dt = r2 − r4

r1 = (k2·KTOT·A/Km1)            / (1 + A/Km1 + AP/Km3)        A   → AP   (kinase)
r2 = (k4·KTOT·AP/Km3)           / (1 + A/Km1 + AP/Km3)        AP  → APP  (kinase)
r3 = (k8·PTOT·AP/Km7)           / (1 + AP/Km7 + APP/Km5)      AP  → A    (phosphatase)
r4 = (k6·PTOT·APP/Km5)          / (1 + AP/Km7 + APP/Km5)      APP → AP   (phosphatase)
```

| Parameter | Meaning | Base value (`Ensemble2D.m`) |
|---|---|---|
| `ATOT` | total substrate (**continuation / control parameter**) | 0.1 (start of continuation) |
| `KTOT`, `PTOT` | total kinase, total phosphatase | 100, 100 |
| `km1`, `km3` | Michaelis constants, kinase steps | 50.5, 500 |
| `km5`, `km7` | Michaelis constants, phosphatase steps | 50.5, 500 |
| `k2`, `k4` | catalytic constants, kinase steps | 0.01, 0.2 |
| `k6`, `k8` | catalytic constants, phosphatase steps | 0.02, 0.2 |

The parameter order used by MATCONT (`MAPK2D.m`) is
`ATOT, km5, k4, KTOT, PTOT, km1, km3, km7, k2, k6, k8`.

---

## Requirements

| Software | Version used | Needed for |
|---|---|---|
| MATLAB | R2024b Update 6 (24.2.0.2923080) | all `.m` files |
| [MATCONT](https://sourceforge.net/projects/matcont/) | 7p6 | `Ensemble2D.m` |
| Statistics and Machine Learning Toolbox | — | `lhsdesign` in `Ensemble2D.m` |
| Symbolic Math Toolbox | — | `MAPK2DVF.m`, `Generic1DS1.m` (`syms`, `vpasolve`) |
| [XPPAUT](https://sites.pitt.edu/~phase/bard/bardware/xpp/xpp.html) | 8.0 | `xppaut/*.txt` |
| Wolfram Mathematica | — | `mathematica/*.nb` |

---

## Quick start

### 1. Ensemble bifurcation analysis (EMBED)

1. Download and unpack **MATCONT 7p6**.
2. Copy `matlab/Ensemble2D.m` and `matlab/MAPK2D.m` into the MATCONT folder (the folder that holds MATCONT's `init.m`).
3. In MATLAB, make the MATCONT folder the current folder and run:

```matlab
Ensemble2D
```

The script calls MATCONT's `init`, and then runs a **demo** with `numSamples = 5` (plus the base parameter set) for the parameter block that is currently switched on (Figure 9-I, Z-shaped saddle-node).

### 2. Reproducing a figure from the paper

All parameter bounds used in the paper are in **BLOCK I** of `Ensemble2D.m`, one commented block per panel (`%% Figure 7 (I)` … `%% Figure 11 (E)`).

1. Comment out the active block (currently `Figure 9 (I)`) and uncomment the block you want.
2. Set the sampling mode:
   - `type = 1`: each parameter in `vary_list` is sampled independently (log-uniform LHS).
   - `type = 2`: symmetry-constrained sampling, with `PTOT = KTOT`, `km1 = km5`, `km7 = km3`, `k6 = k2` and `k8 = k4` (Figure 11E, PF/SNTC-enriched).
3. Set `numSamples` in **BLOCK II** to the ensemble size used in the paper:

| Figure | Ensemble | `numSamples` |
|---|---|---|
| 7 (I–V) | PF / SNTC perturbations | 500 |
| 8 (I–IV) | S-shaped SN perturbations | 500 |
| 9 (I–V) | Z-shaped SN perturbations | 500 |
| 10 A–B / C–D | common min–max / full variation | 500 |
| 11 A, C, D, E | literature, S-enriched, Z-enriched, PF/SNTC-enriched | 1000 |
| 11 B | wide-range exploration | 5000 |

A parameter whose lower and upper bounds are equal is held fixed. Samples are drawn uniformly in log10 space, which keeps every value positive.

### 3. Output

Results are written to `./check/` inside the current folder:

```
check/
├── figures/
│   ├── bifurcation_curves.png / .fig   # ensemble continuation curves (APP vs ATOT), coloured by class
│   └── statistics.png                  # bar chart of class counts
├── mat_files/
│   └── bifurcation_workspace.mat       # samples, classes, branches, LP/BP points, bounds
├── kinetic_parameters_dynamics.xlsx    # parameters + class for every sample (two sheets)
└── summary.txt                         # class counts
```

The folder name is fixed, so **rename or move `check/` between runs** to keep earlier results.

### 4. Classification

Each parameter set is labelled by the singularities found on its equilibrium curve:

| EMBED label | Interpretation in the paper |
|---|---|
| `LP only` | saddle-node bistability (S-shaped or Z-shaped hysteresis) |
| `BP only` | pitchfork (PF) |
| `LP+BP` | saddle-node–transcritical (SNTC), with LP > BP or LP < BP |
| `No singularities` | nonsingular response: graded, ultrasensitive or biphasic |
| `FAILED (ODE / init / cont)` | integration or continuation did not complete |

The paper's seven classes (S-SN, Z-SN, PF, SNTC LP > BP, SNTC LP < BP, graded/ultrasensitive, biphasic) refine these labels by the shape of each curve. Sotomayor's conditions (`mathematica/SotomayersConditions.nb`) give the analytical basis for telling TC, PF and SNTC apart.

### 5. Single-parameter-set diagrams (XPPAUT)

Open `xppaut/DualPdP2D.txt` (reduced model) or `xppaut/DualPdPFull.txt` (full model) in XPPAUT 8.0. Uncomment the `k4` / `km5` pair for the figure you want (for example SN for Fig 3B, TC + SN for Fig 4B, PF for Fig 5B), integrate to steady state, then open AUTO and continue in `ATOT`.

### 6. Vector fields and normal forms

- `matlab/MAPK2DVF.m`: set `ATOT_vals` and the kinetic constants at the top (the values for each figure are given in the comments), then run it.
- `matlab/Generic1DS1.m`: choose one `f_sym` line in the **USER INPUT** section (SNTC LP > BP, SNTC LP < BP, or SNPF), then run it.

---

## Key results

- Under literature-derived, experimentally constrained kinetic parameters, **every** sampled set gives a graded, ultrasensitive or biphasic response. No SN, PF or SNTC was found.
- With wider or unbiased sampling (Fig 10), saddle-node bistability appears in **< 1 %** of sets (4 of 500 and 2 of 500), and PF and SNTC are not seen at all.
- PF and SNTC appear only under symmetry-constrained, targeted sampling (Fig 7, Fig 11E). They act as organising centres rather than robust regimes.
- The choice of control parameter (`ATOT`, `KTOT` or `PTOT`) limits which dynamics can be reached, which makes it a design axis in its own right.

---

## Citation

If you use EMBED or these files, please cite:

```bibtex
@article{Harika2026EMBED,
  author  = {Harika, Guturu L. and Sriram, Krishnamachari},
  title   = {{EMBED}: Ensemble {MATCONT}-Based Detection and Classification of Bifurcations
             in Dual Phosphorylation--Dephosphorylation Reaction Networks},
  journal = {ACS Omega},
  year    = {2026},
  volume  = {11},
  number  = {38},
  pages   = {57307--57331},
  doi     = {10.1021/acsomega.6c05467}
}
```

Please also cite MATCONT (Dhooge, Govaerts & Kuznetsov, *ACM Trans. Math. Softw.* 2003, 29, 141–164) and XPPAUT (Ermentrout, *Simulating, Analyzing, and Animating Dynamical Systems*, SIAM, 2002) where you use them.

---

## Authors and contact

- **Guturu L. Harika**: Center for Computational Biology, Department of Computational Biology, IIIT-Delhi, New Delhi, India
- **Krishnamachari Sriram** (corresponding author): Department of Computational Biology, Center for Computational Biology and Centre for Artificial Intelligence, IIIT-Delhi, New Delhi, India · sriramk@iiitd.ac.in · ORCID [0000-0002-0362-0956](https://orcid.org/0000-0002-0362-0956)

Questions or problems: please open an [issue](../../issues).

## License

The code in this repository is released under the [MIT License](LICENSE). The article itself is published by the American Chemical Society under CC-BY-NC-ND 4.0.

## Acknowledgements

The authors acknowledge the support of the Center for Computational Biology and the Department of Computational Biology, IIIT-Delhi.
