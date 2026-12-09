# data/

Small input data copied unchanged from the working directory of the study. Total about 5 MB.
Run the scripts from this directory (they use relative paths such as `audit/...`).

| Files | Used by | Content |
|---|---|---|
| `wend5_ca_*_N2048_al{0.25,0.5}_a{0.25,0.5,0.75,0.9}_*.npy` | `code/figures/plot_W.py` (Fig 3) | final profiles of the time-stepping runs, $p=2$, $N=2048$ |
| `wend6_sg*_T12_*_N{2048…16384}_al0.25_a0.5_*.npy`, `audit/sigma0_s*_N*_pad*_dt1e-4_T12.txt` | `code/figures/sigma0_analyze.py`, `sigma0_fit_plot.py` (Fig 2, Table 3) | final profiles and run logs of the $\sigma\to0$ series, $p=2$, $a=0.5$, $\alpha=0.25$ |
| `audit/r3ca_*`, `audit/r3p15_sol_*`, `audit/r3ca_fold_*` | `code/r9_reproduce.py`, `code/r9_fold.py`, `code/r8_scan.py` | stored initial guesses (Fourier coefficients of stationary profiles) for the Newton solver |
| `audit/r3cl_cont_*` | `code/r3cl_ainf.py` (Fig 7) | upper-branch continuations at $a=0.5$, $p=1$, $N=1024/2048/4096$ |
| `audit/r5_*`, `audit/r6_*`, `audit/r8_*`, `audit/r9_*`, `audit/r10_*`, `audit/r11_*` (`.json`, `.csv`, a few `.npy`) | `code/figures/r5_an.py … r11_an.py`, `r9_chat.py`, `fig8_bifdiag_v2.py` (Figs 1, 4, 5, 6, 8, 9, 10) | results of the scans and continuations the figures are drawn from |
| `audit/r9_b_a0.05_*`, `audit/r13_b_*`, `audit/r11_b_r13arc*`, `audit/r10_b_big3_*` | `code/r10_branch.py`, `r11_branch.py`, `r13_*.py` | start profiles for the continuation scripts (examples at $a=0.05$, 1.635–1.7) |
| `audit/r3n3_sol_N*_pad4.npy`, `audit/r6_b_conv03_s0.03_N*_fold.npy`, `audit/r3alt_w_N2048_dt0.02.npy`, `audit/r11_b_r14arc1.7N2_*`, `audit/r10_b_mid_*` | `code/stability_p2_control/`, `code/sigma_stress_p1/`, `code/p1_independent/` | stored fixed points and start profiles used by the November–December 2026 checks |
| `audit/cA_summary.txt`, `audit/r3_summary_v10.csv` | reference | stored summary of the time-stepping runs and the table of reference values quoted in the paper (column headings of the CSV are in Russian) |

Not included (size): the other hundreds of continuation profiles, run logs and intermediate files of the study.

Running the figure scripts rewrites some of these files with identical content (the figure scripts also write their own tables back to `audit/`).
