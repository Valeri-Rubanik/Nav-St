# NavSt — porous-medium viscosity in the generalized Constantin–Lax–Majda equation

Code, small data and the paper for a **numerical study** of the generalized Constantin–Lax–Majda (gCLM, De Gregorio–Okamoto–Sakajo–Wunsch) equation with a regularized porous-medium viscosity.

> Valeri Rubanik, *Porous-medium viscosity arrests blow-up in the generalized Constantin–Lax–Majda equation: plateaus, cusps and a critical case p=1 (numerical study)*. Preprint, Zenodo, concept DOI [10.5281/zenodo.24437331](https://doi.org/10.5281/zenodo.24437331) (all versions). Current version 3 (9 December 2026): [10.5281/zenodo.25022378](https://doi.org/10.5281/zenodo.25022378). Version 2: [10.5281/zenodo.24915446](https://doi.org/10.5281/zenodo.24915446).

The results are numerical and refer to a regularized model; **no proof is claimed**. The paper's own limitations section (§9) applies to everything below.

## The equation

On $x\in[-\pi,\pi)$ with initial data $\omega(x,0)=\sin x$:

$$\omega_t + a\,u\,\omega_x = u_x\,\omega + \partial_x(\nu_{\rm eff}\,\omega_x),\qquad u_x = H(\omega),$$

$$\nu_{\rm eff} = \nu_0 + \alpha\,(|\omega|_\sigma/\mathrm{crit})^p\,\tfrac12\bigl(1+\tanh\tfrac{|\omega|_\sigma-\mathrm{crit}}{\delta}\bigr),$$

with $\nu_0=10^{-3}$, $\delta=2$, $\mathrm{crit}=10$, and $|\omega|_\sigma$ a Gaussian smoothing of width $\sigma$ (default $\sigma=0.03$). $H$ is the Hilbert transform (Fourier symbol $-i\,\mathrm{sign}(k)$). In the limit $\alpha/\mathrm{crit}\to0$, $\nu_0\kappa\to0$ the viscous term reduces to $\kappa\,\partial_x(|\omega|^p\omega_x)$ with $\kappa=\alpha/\mathrm{crit}^p$.

## Key results (quoted from the paper's abstract)

1. **Bounded plateau for $p>1$.** For $p=2$, blow-up from $\sin x$ is replaced by a stationary plateau for every $\alpha$ scanned and for $0.05\le a\le 0.9$. The scaling $M\alpha/\mathrm{crit}^2=\hat c(a;\sigma)$, $M=\max|\omega|$, holds independently of $\alpha$ for $\alpha/\mathrm{crit}\le0.05$; e.g. $\hat c(0.5;0.03)=0.57534404$, and extrapolation gives $\hat c(0.5;\sigma\to0)=0.5844\pm10^{-4}$. For $p=1.5$ (only $a=0.5$, $\sigma=0.03$), $M\alpha^2/\mathrm{crit}^3=0.2149966$ while $M/\mathrm{crit}\gtrsim5$. An independent fourth-order finite-difference/SDIRK2 code reproduces $\hat c(0.5;0.03)$ to $\lesssim2\cdot10^{-10}$ when the maximum is located on a fine grid (it shares the FFT Hilbert transform with the main code).
2. **Cusp.** At the zero of $\omega$ the plateau has a cusp $\omega\sim y^{\beta}$. The $\sigma$-scaling of $\max|\omega_x|/M$ gives $\beta=0.3309,\ 0.3978,\ 0.4981$ for $p=2,\,1.5,\,1$ (all at $a=0.5$), approaching $1/(p+1)$ from below. A heuristic derivation (not a proof) explains this by a constant diffusive flux through the zero.
3. **Stability.** At $a=0.5$ the plateau is linearly stable for $p=2$ and $p=1.5$. For $p=2$ the slowest decay rates (odd/even sector) go from $-497.7/-2213.1$ at $\sigma=0.03$ to $-510.4/-2259.8$ at $\sigma=0.001875$. Stability is local: large initial data can still blow up.
4. **$p=1$ is critical.** Blow-up is suppressed only above a saddle-node threshold $\alpha^*(a)$ ($\alpha^*/\mathrm{crit}\le0.393$, maximal near $a\approx0.85$). The fold curve has two cusp points ($a_{c1}=0.0772$, $a_{c2}=0.0433$) and a vertical tangent at $a_e=1.63786$; beyond it only an isolated closed branch remains. These positions are for $\sigma=0.03$ and depend strongly on $\sigma$. At $a=0.5$: $\alpha^*/\mathrm{crit}=0.3546970682$.

The phenomena are standard (the cusp has the structure of the porous-medium equation; saddle-node and cusp catastrophes are textbook). What the paper claims as new is only their appearance in gCLM with power-law viscosity and the specific constants. Expert review is still needed (paper §9.5).

## Repository layout

```
paper/    version 3 (current): NavSt_paper_full_v3.pdf, .md, refs_v3.bib; figures assets_v2/ (Figs 1–7, 9, 10) and assets_v3/ (Fig 8)
          version 2: paper/v2/ (NavSt_paper_full_v2.pdf, .md, assets_v2/ with refs.bib)
code/     solvers and analysis scripts (Python); code/figures/ = scripts that redraw the figures
          code/v2_numerics/ (incl. T17/), code/NavSt_neural/ = §7.6 check with a smoothed Hilbert symbol; code/p1_independent/, code/sigma_stress_p1/, code/stability_p2_control/ = scripts and results of the November–December 2026 checks
data/     small input data the scripts read (audit/ …, a few .npy at top level)
```

`paper/NavSt_paper_full_v3.pdf` is version 3 of the preprint (current), as published on Zenodo on 9 December 2026 (DOI [10.5281/zenodo.25022378](https://doi.org/10.5281/zenodo.25022378); md5 `87e913688a09b70eaaf70fbed7dc0b55`). `paper/v2/NavSt_paper_full_v2.pdf` is version 2 (DOI [10.5281/zenodo.24915446](https://doi.org/10.5281/zenodo.24915446); md5 `9bdc4efc53ef8052c25483c9d649a5a8`).

## Setup

Python 3.13, `pip install -r requirements.txt` (numpy, scipy, matplotlib). Results quoted below were checked with numpy 2.5.5, scipy 1.18.1, matplotlib 3.11.2.

**The scripts in `code/` and `code/figures/` that use relative paths `audit/…` are run from the `data/` directory**, e.g.

```bash
cd data
python ../code/r9_reproduce.py
```

Scripts that write results overwrite files in `data/audit/` or in their own folder; run them in a copy of the repository if you want to keep the original tables. The scripts in `code/v2_numerics/`, `code/p1_independent/`, `code/sigma_stress_p1/` and `code/stability_p2_control/` find the shared modules (`r3_newton.py`, `r3n3_lin.py`, `sigma_stress_p1/sbr.py`) and the stored inputs in `data/audit/` through paths relative to their own location, so they can be started from any directory. Several of them read and write files relative to the current directory, so start them from their own folder.

## Which script reproduces what

| Script | What it does | Paper |
|---|---|---|
| `code/clm_v6d.py` | Time stepping from $\sin x$: pseudo-spectral, 2/3 dealiasing, IMEX ARS(4,4,3). `python ../code/clm_v6d.py N alpha a dt0 T`; environment variables `P` (default 2), `SIGMA` (0.03), `PAD`, `TAG`, `OUTDIR`. Plateau value $M$, hence $\hat c=M\alpha/\mathrm{crit}^2$ (then Richardson extrapolation in $N$). | §2.4, §3 (Tables 1–3, Figs 1–3), §10.4 |
| `code/r9_reproduce.py` | Recomputes five key numbers from stored initial guesses (not from stored results): $\hat c(0.5)$ for $p=2$, $c_{15}$ for $p=1.5$, $\alpha^*/\mathrm{crit}$ and $\alpha_\infty/\mathrm{crit}$ for $p=1$, and $\beta$ for $p=2$ (from three $\sigma$). Prints a table of recomputed vs. stored values. | §2.5 "Reproducibility" |
| `code/r9_fold.py` | Fold $\alpha^*$ and $\alpha_\infty$ for $p=1$, $\sigma=0.03$ at given $a$: bordered Newton, $N=1024/2048/4096$. | §7.2–7.3, §10.4 |
| `code/r6_fold2.py` | Fold and upper branch at $a=0.5$ ($p=1$) as functions of $\sigma$. | §5.3, §7.5 |
| `code/r8_scan.py` | $\sigma$-scan of the cusp exponent $\beta$ for $p=2$, $p=1.5$ by Newton continuation in $\sigma$. | §5.3 (Fig 4) |
| `code/r10_branch.py` (with `r10_br.py`) | Full stationary branch $\alpha(M)$ for $p=1$, $\sigma=0.03$ at given $a$; all folds. | §7.3 |
| `code/r11_branch.py` | Pseudo-arclength continuation of the branch at fixed $a$; folds. | §7.3 (Fig 9) |
| `code/r13_amin.py`, `r13_q1a.py`, `r13_q1b.py` | Loop minimum $\alpha_{min}$ and the fold near the edge, $a\approx1.635$–1.7. | §7.3 |
| `code/r3alt_core.py`, `r3alt_march.py` | Independent fourth-order finite-difference discretization with SDIRK2 time stepping. `python ../code/r3alt_march.py N dtmax [--tag t] …` | §2.5 |
| `code/r3cl_ainf.py` (with `r3bi_lib.py`) | $\alpha_\infty$ fits on the upper branch at $a=0.5$ and direct Newton tests; draws Fig 7. (Long: tens of CPU-minutes.) | §7.2 (Fig 7) |
| `code/r3_newton.py`, `code/r3n3_lin.py` | Newton solver for stationary profiles and its analytic Jacobian; imported by most scripts above. | §2.4 |
| `code/r3n5_stepper.py` | Time stepper used by the stability control runs. | §6 |
| `code/stability_p2_control/` (`run_ctrl.py`, `run_ctrl2.py`, `fit_s.py`, `fit_v.py`) | Control runs of the $p=2$ stability tests (nonlinear perturbations). | §6.2 |
| `code/p1_independent/` (`fd4_fold.py`, `fd4_loop.py`, `loop_arc.py`, `nturn_fix.py`, …) | Independent fourth-order finite-difference scheme for $p=1$; turning points of $n$. | §7.3, Table 6, abstract item (4) |
| `code/v2_numerics/` (`nturn.py`, `edge.py`, `analyze*.py`) | Turning points of $n$ and the edge $a_e$ by exact conditions. | §7.3, §7.5, Figs 8–10 |
| `code/sigma_stress_p1/` (`sbr.py`, `sfold.py`, `sedge.py`, `nsweep.py`, …) | $\sigma$-stress test of the $p=1$ structures. | §7.5, Table 7 |

Figures (all from `data/`; each reproduces the corresponding file in `paper/assets_*` pixel for pixel in our test):

| Figure | Script | Output |
|---|---|---|
| 1 | `python ../code/figures/r9_chat.py` | `audit/r9_chat.png` |
| 2 | `python ../code/figures/sigma0_fit_plot.py` | `audit/sigma0.png` |
| 3 | `python ../code/figures/plot_W.py` | `W_profiles.png` |
| 4 | `python ../code/figures/r8_an.py` | `audit/r8_beta.png` |
| 5 | `python ../code/figures/r6_an.py` | `audit/r6_beta.png` |
| 6 | `python ../code/figures/r5_an.py` | `audit/r5_bfy.png` |
| 7 | `python ../code/r3cl_ainf.py` | `audit/r3cl_alphaM.png` |
| 8 (version 3) | `python ../code/figures/fig8_bifdiag_layout.py` | `r12_bifdiag_final_v3_en_layout.png` (= `paper/assets_v3/`)
| 8 (version 2) | `python ../code/figures/fig8_bifdiag_v2.py` | `audit/r12_bifdiag_final_v3_en.png` (also writes a PDF) |
| 9 | `python ../code/figures/r11_an.py` | `audit/r11_branches.png` |
| 10 | `python ../code/figures/r10_an.py` | `audit/r10_phase.png` |

`code/figures/fig8_bifdiag_layout.py` is the version-3 Fig. 8 script (paper §7.6: only the positions of three labels and of the inset were changed, no data changes).

### Version 3, §7.6: smoothed Hilbert symbol

The remark in §7.6 of version 3 replaces the Fourier symbol $-i\,\mathrm{sign}(k)$ of $H$ by $-i\,\mathrm{sign}(k)\,e^{-(k\ell)^2}$ and follows the fold at $a=0.5$ and the edge $a_e$ along this homotopy. Two independent implementations are included, with paths relative to the script file (content otherwise unchanged):

| Folder | Scripts | What |
|---|---|---|
| `code/NavSt_neural/kernel/` | `kmodel.py`, `run_fold.py`, `run_edge.py`, `run_edge2.py`, `edge_ck.py`, `first_fold.py`, `sanity0.py`, … and stored results | Fold $\alpha^*(0.5)$ and edge $a_e$ for the Gaussian kernel $\ell$ and the first-mode limit |
| `code/NavSt_neural/sat/` | `satmodel.py`, `seed.py`, `sat_fold.py`, `sat_scan.py`, `sat_dyn.py`, `test_sat.py`, … and stored results | Saturation of the stretching term $u_x\omega\to u_x S\tanh(\omega/S)$ |
| `code/NavSt_neural/` (top) | `sanity_kernel.py`, `kernel_replacement.md`, `saturation.md`, `neural_fields_scan.md` | Checks and notes of these calculations |
| `code/v2_numerics/T17/` | `t17lib.py`, `fold_hom.py`, `edge_hom.py` and stored results | Second implementation of the same homotopy (fold and edge) |

Start profiles: `data/audit/r3ca_fold_*`, `data/audit/r9_b_repro_fold_a0.5_N*_fold.npy`, `code/v2_numerics/b_ed_c03_2048_*.npy`. The neural-fields literature scan in `neural_fields_scan.md` is not part of the paper.

## What is not here

* The fine arc through the fold at $a=1.7$ (Table 6b) was computed with `v2_check_a17/fold_arc.py`, which is not included.
* The linear-stability spectra of §6.1 and some long continuation runs are not included as scripts or data; `data/` holds only what the included scripts need for the figures and the cheap checks. See `data/README.md`.
* The `failed_runs/` subfolders and the review notes in `v2_numerics/` (files `T13_*` … `T21_*`) are not included.

## How this work was done

The study was led by the author in a long conversation with an AI assistant; the computations were done by a second AI assistant (Grok Bot). The external audits mentioned in the paper were also produced by AI systems (DeepSeek, Gemini, Grok AI), not by human referees. All of this is described in §8 of the paper. The author takes responsibility for the published text; there has been no external expert review after 26 September 2026.

## Cite

```bibtex
@misc{Rubanik2026NavSt,
  author    = {Rubanik, Valeri},
  title     = {Porous-medium viscosity arrests blow-up in the generalized Constantin--Lax--Majda equation: plateaus, cusps and a critical case $p=1$ (numerical study)},
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.24437331},
  note      = {Concept DOI (all versions). ORCID 0009-0002-7797-8683}
}
```

Smoke-test results: `TESTING.md`. See also `CITATION.cff`. ORCID: [0009-0002-7797-8683](https://orcid.org/0009-0002-7797-8683).

## Licence

Code: MIT (`LICENSE`). Paper text, figures and data: CC BY 4.0 (`LICENSE-paper`).
