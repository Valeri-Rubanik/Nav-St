# Smoke tests

Each script was run in a fresh copy of the repository (Python 3.13.5, numpy 2.5.5, scipy 1.18.1, matplotlib 3.11.2; one thread, `OMP_NUM_THREADS=1`), from `data/`, on 9 December 2026. "Stored" means the value in the paper or in the stored result files.
Runs on a loaded machine with several threads per process were many times slower (see the note at the end).

| Script | Setting | Result |
|---|---|---|
| all 25 `.py` files | `python -m py_compile` | all compile |
| `figures/r9_chat.py`, `plot_W.py`, `r8_an.py`, `r6_an.py`, `r5_an.py`, `r10_an.py`, `r11_an.py`, `fig8_bifdiag_layout.py`, `sigma0_fit_plot.py` | full run | Figs 1, 2, 3, 4, 5, 6, 8, 9, 10 are **pixel-identical** to the files in `paper/assets_*` |
| `r3cl_ainf.py` | part (a) (fits) + plot, run on its own | Fig 7 pixel-identical; $\alpha^*/\mathrm{crit}=0.3546970682$ and $\alpha_\infty/\mathrm{crit}=0.3547005376$ (Richardson over $N=1024/2048/4096$). Part (b) (direct Newton tests, then a map of solutions above $\alpha_\infty$) was **not run to the end** (stopped after about 25 min under load). |
| `r9_reproduce.py` (calls `r9_fold.py`) | full run, 102 s | all five checks OK: $\hat c(0.5)=0.5753440389$ (stored 0.57534404), $c_{15}=0.2149966457$ (stored 0.2149966), $\alpha^*/\mathrm{crit}=0.3546970682$, $\alpha_\infty/\mathrm{crit}=0.3547005376$ (both equal to the stored values), $\beta(p=2)=0.3301160885$ from three $\sigma$ (stored 0.3318, tolerance 0.005) |
| `clm_v6d.py` | `N=1024, alpha=0.25, a=0.5, dt0=1e-4, T=12`, `P=2 SIGMA=0.03 PAD=4` | $M=230.14687$, $M\alpha/\mathrm{crit}^2=0.5753672$ on the grid (stored $\hat c(0.5;0.03)=0.57534404$ after Richardson in $N$; the $N=2048$ run in the stored files gives $M=230.14119$) |
| `r3alt_march.py` | `N=1024, dtmax=0.02` | $c$(fine grid)$=0.575646804223207$, identical to the stored $N=1024$ run |
| `r6_fold2.py` | `0.03 1024` | fold $\alpha^*=3.5470268842163$ at $N=1024$, equal to the value from `r9_fold.py` |
| `r8_scan.py` | `2 <initial guess> tag`, stopped after 150 s | first four values of $\sigma$ (to $\sigma=0.0075$, $N=8192$) converge; not run to $\sigma=0.00375$ |
| `r10_branch.py` | `tag 1024 0.05` (≈ 60 s) | the three folds at $a=0.05$ ($\alpha=0.7105921899$, 0.7479186773, 0.7477559377) equal the stored values; the sweep to $M\sim3\cdot10^6$ ended earlier than in the stored run (it reports `ok=False`, $M_{end}\approx5\cdot10^5$) |
| `r11_branch.py` | start profile at $a=1.64$, `MAXST=15` | starts at the stored point ($M=12.5$, $\alpha=16.26807926$), 30 points, no errors; the long continuation was **not** run |
| `r13_amin.py` | `a=1.64`, 31 s | $\alpha_{min}=0.0567227693,\ 0.0567377775,\ 0.0567415133$ at $N=1024/2048/4096$; Richardson $0.0567427586$ — equal to the stored values |
| `r13_q1a.py`, `r13_q1b.py` | `N=1024` | run to the end (48 s, 75 s) without errors; results not compared |

## Notes

* **Threads.** The Newton solvers use several FFT/BLAS threads. When five scripts ran at once on 8 cores, `r6_fold2.py` took 5 minutes instead of 3 seconds and `r9_reproduce.py` 8 minutes instead of 102 s. Set `OMP_NUM_THREADS=1` (and, if needed, `NEWTON_WORKERS=1`) when running several jobs at the same time.
* Paper §10.1 states numpy 2.5.4; the tests above used 2.5.5.
* The time of `r9_reproduce.py` (102 s) agrees with "about 95 s" in the paper.

## Added on 9 December 2026 (second staging pass)

Short smoke runs (≤60 s each, one thread) in a fresh copy of the repository, for the scripts added from Грогби's folders. Paths inside these scripts were changed from absolute paths of the working directory to paths relative to the script file; content otherwise unchanged.

| Script | Setting | Result |
|---|---|---|
| `stability_p2_control/run_ctrl.py` | `C 0.1 1024 --CW 0.05 --T 0.05` | ran, 2 s, end status `T_reached_not_below_tol` (short run) |
| `v2_numerics/edge.py` | `smoke 2048 <start> 1.6378 0.7778,0.7770,0.7760` | ran, 20 s; start profile taken from `v2_numerics/b_ed_c03_2048_0.7778.npy`, but the default $\sigma$ of the script is 0.0075, so the value of $a_{fold}$ (≈1.743) is not comparable with the stored 1.6379 — script runs, numbers not checked |
| `v2_numerics/nturn.py` | start `p1_independent/loop_arc_N1024_ds0.005_profiles.npz`, key `d-1_k1`, $\alpha=0.07$ | ran, 1 s, residual 1.6e-13 |
| `p1_independent/nturn_fix.py` | `1024 1024 1` (from its own folder) | ran, 3 s |
| `p1_independent/fd4_fold.py` | `smoke 1024` | ran, 3 s |
| `sigma_stress_p1/validate.py` | default | ran, 12 s; $\alpha^*$ at $N=1024$: 3.5470268842, $N=2048$: 3.5469847291 (stored values) |
| `figures/fig8_bifdiag_v2.py` | full | Fig 8 of version 2 pixel-identical |

## Version 3 update (9 December 2026)

| Script | Setting | Result |
|---|---|---|
| all 79 `.py` files | `python -m py_compile` | all compile |
| `figures/fig8_bifdiag_layout.py` (version-3 Fig. 8) | full run from `data/` | output pixel-identical to `paper/assets_v3/r12_bifdiag_final_v3_en_layout.png` |
| `NavSt_neural/sat/test_sat.py` | default, 2 s | jvp rel. err. 1.4e-10; S=None F diff vs LinModel 0.0 |
| `NavSt_neural/kernel/sanity0.py` | default, 1 s | $N=1024$, $\ell=0$: fold $\alpha^*=3.5470268842$ (audit 3.5470268842); $N=2048$: $a_{fold}$(α=0.7778)=1.6378750102 (stored value) |
| `NavSt_neural/sanity_kernel.py` | default, 2 s | runs; kernel-length table printed |
| `v2_numerics/T17/fold_hom.py` | `smoke 1024 ell 0.0` | $\alpha^*=3.5470268842163066$, conv=True |
| `v2_numerics/T17/edge_hom.py` | `smoke 1024 ell 0.0`, 3 s | $a_e=1.63791627201464$, equal to the stored `edge_ell1024.json` (par 0.0) |

The paths in `code/NavSt_neural/` and `code/v2_numerics/T17/` were changed from absolute `/workspace/...` paths to paths relative to the script file; content otherwise unchanged.
