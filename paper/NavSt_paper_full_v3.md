# Porous-medium viscosity arrests blow-up in the generalized Constantin–Lax–Majda equation: plateaus, cusps and a critical case $p=1$ (numerical study)

Valeri Rubanik  
Independent researcher  
ORCID: [0009-0002-7797-8683](https://orcid.org/0009-0002-7797-8683)  
Version 3, December 2026

## Abstract

We study numerically the generalized Constantin–Lax–Majda (gCLM, De Gregorio–Okamoto–Sakajo–Wunsch) family
$\omega_t + a\,u\,\omega_x = u_x\,\omega + \partial_x(\nu_{\rm eff}\,\omega_x)$, $u_x = H(\omega)$, on $x\in[-\pi,\pi)$ with initial data $\sin x$,
where the viscosity is a regularized porous-medium law
$\nu_{\rm eff} = \nu_0 + \alpha\,(|\omega|_\sigma/\mathrm{crit})^p\,\tfrac12\bigl(1+\tanh\frac{|\omega|_\sigma-\mathrm{crit}}{\delta}\bigr)$
($\nu_0=10^{-3}$, $\delta=2$, $\mathrm{crit}=10$, $|\omega|_\sigma$ a Gaussian smoothing of width $\sigma$, default $\sigma=0.03$).
In the limit $\alpha/\mathrm{crit}\to0$, $\nu_0\kappa\to0$ this reduces to $\kappa\,\partial_x(|\omega|^p\omega_x)$ with $\kappa=\alpha/\mathrm{crit}^p$.

(1) *Bounded plateau for $p>1$.* For $p=2$, blow-up from $\sin x$ is replaced by a stationary plateau for every $\alpha$ scanned and for $0.05\le a\le 0.9$. The scaling $M\alpha/\mathrm{crit}^2=\hat c(a;\sigma)$, $M=\max|\omega|$, which follows from scale invariance, holds independently of $\alpha$ for $\alpha/\mathrm{crit}\le0.05$ (spread over $\alpha$: 0.24% at $a=0.1$, $\le0.02\%$ at $a=0.15,\,0.2,\,0.5$, 1.03% at $a=0.05$; no $\alpha$-series at other $a$; the deviation grows when $M$ is only a few times $\mathrm{crit}$), e.g. $\hat c(0.5;0.03)=0.57534404$; extrapolation gives $\hat c(0.5;\sigma\to0)=0.5844\pm10^{-4}$. For $p=1.5$ (only $a=0.5$, $\sigma=0.03$), $M\alpha^2/\mathrm{crit}^3=0.2149966$ while $M/\mathrm{crit}\gtrsim5$. An independent fourth-order finite-difference/SDIRK2 code reproduces $\hat c(0.5;0.03)$ to $\lesssim2\cdot10^{-10}$ when the maximum is located on a fine grid ($2.7\cdot10^{-8}$ when it is taken on the grid nodes) (it shares the FFT Hilbert transform with the main pseudo-spectral IMEX code).

(2) *Cusp.* At the zero of $\omega$ the plateau has a cusp $\omega\sim y^{\beta}$. The $\sigma$-scaling of $\max|\omega_x|/M$ gives $\beta=0.3309,\ 0.3978,\ 0.4981$ for $p=2,\,1.5,\,1$, approaching $1/(p+1)$ from below. A heuristic derivation (not a proof) explains this by a constant diffusive flux through the zero, not by a local stretching–diffusion balance. It requires a supercritical viscous layer ($|\omega|_\sigma\gg\mathrm{crit}$); on the subcritical $p=1$ branch $\beta\approx0.13$–$0.16$. All $\beta$ were measured at $a=0.5$.

(3) *Stability.* At $a=0.5$ the plateau is linearly stable for $p=2$ and $p=1.5$. For $p=2$ the slowest decay rates (odd/even sector) go from $-497.7/-2213.1$ at $\sigma=0.03$ to $-510.4/-2259.8$ at $\sigma=0.001875$ and level off (extrapolated $-511\pm1$ and $-2262\pm2$). Perturbations up to $\varepsilon=0.1$ (in units of $M$; 5 types $\times$ 3 amplitudes per $p$) return to the plateau up to a grid-pinned shift in all completed cases; for $p=2$ seven of the 15 runs are incomplete (type C at $\varepsilon=0.1$ and types D and E at all three amplitudes; five of them are short, $T\approx0.03$–0.04, and C and D at $\varepsilon=0.1$ reached $T=5$ with the shift not yet pinned to a grid node; §6.2). Stability is local: large initial data can still blow up.

(4) *$p=1$ is critical.* Blow-up is suppressed only above a saddle-node threshold $\alpha^*(a)$ ($\alpha^*/\mathrm{crit}\le0.393$, maximal near $a\approx0.85$), with a bistability window $\alpha_\infty-\alpha^*$ between $6\cdot10^{-7}$ and $10^{-3}$ set by the regularizers. The fold curve has two cusp points ($a_{c1}=0.0772$, $a_{c2}=0.0433$), a smooth minimum of the window near $a\approx0.17$, and a vertical tangent at $a_e=1.63786$; beyond it only an isolated closed branch remains (computed at $a=1.64$ and $1.7$). These positions are for $\sigma=0.03$ and depend strongly on $\sigma$: at $\sigma=0.015$ and $0.0075$ the edge moves to $a_e=1.72284$ and $1.78567$, the loop at $a=1.64$ no longer exists, and the pair of folds at $a=0.06$ annihilates at $\sigma\approx0.010$ (extrapolated), while the smooth minimum of the window persists. A fourth-order finite-difference code confirms the fold at $a=0.5$ ($\alpha^*/\mathrm{crit}=0.3546970682$) and the loop minimum at $a=1.64$ ($\alpha_{min}=0.0567428$) in discretization only. All other $p=1$ results are at $\sigma=0.03$; $a\le0.035$ is unresolved.

The phenomena themselves are standard: the cusp has the structure of the porous-medium equation, and saddle-node and cusp catastrophes are textbook bifurcations. What is new is their appearance in gCLM with power-law viscosity, and the specific constants $\hat c(a;\sigma)$. The results are numerical and refer to a regularized model; no proof is claimed. Predictions for rounds r3–r14 and for the checks of November–December 2026 in four folders (`v2_numerics`, `sigma_stress_p1`, `p1_independent`, `stability_p2_control`) were written to files before each computation (some marked as not blind); all corrections are documented, and there was no external review after 26 September 2026.

## 1. Introduction

### 1.1 One-dimensional models of vortex stretching

Whether the three-dimensional incompressible Euler and Navier–Stokes equations can develop a singularity in finite time from smooth data remains open. One way into the question is through one-dimensional models that keep a single mechanism of the full problem. Constantin, Lax and Majda [-@Constantin1985] proposed the equation $\omega_t = H(\omega)\,\omega$, in which the Hilbert transform $H$ plays the role of the nonlocal Biot–Savart law and the right-hand side mimics vortex stretching. De Gregorio [-@DeGregorio1990; -@DeGregorio1996] added an advection term, and Okamoto, Sakajo and Wunsch [-@Okamoto2008] combined both into the generalized family (gCLM)
$$\omega_t + a\,u\,\omega_x = u_x\,\omega,\qquad u_x = H(\omega),$$
where the parameter $a$ weighs advection against stretching. Depending on $a$ and the data, solutions can blow up or stay global, and this competition has been studied analytically and numerically for many years [@Cordoba2005; @Wunsch2011; @Jia2019; @Elgindi2020; @Chen2021; @ChenARMA2021; @Lushnikov2021; @Huang2024; @HuangTongWang2026]. Hoang and Radosz [-@Hoang2017] showed that a related nonlocal equation can form cusps instead of blowing up.

### 1.2 Dissipation in the gCLM family

The question becomes sharper when dissipation is added: can viscosity stop the singularity, and how strong must it be? For the CLM equation with a generalized (fractional or linear) viscous term this was studied by Schochet [-@Schochet1986] and Sakajo [-@Sakajo2003a; -@Sakajo2003b]. More recent work treats gCLM with dissipation through existence and blow-up criteria [@Chen2020; @Ambrose2024], exact periodic solutions [@Silantyev2025], unimodal steady states [@KimMiyajiOkamoto2018], forced steady states and inviscid limits [@Jeong2020], and turbulent cascades and statistical behavior at large viscosity [@Matsumoto2016; @Fujita2026]. In almost all of these studies the dissipation is linear: its strength does not depend on the solution.

Two further one-dimensional models combine a Hilbert-transform transport with a dissipative term, although not the gCLM stretching term. Castro and Córdoba [-@CastroCordoba2008] study, on the real line, $f_t+(f\,Hf)_x=-\nu\,Hf_x$ with $\nu>0$. For $f_0\in L^2\cap C^{0,\delta}$, vanishing at infinity, with $f_0+\nu>0$ they prove a global solution, analytic for $t>0$, and uniqueness if in addition $f_0\in C^{1,\delta}$. If $f_0\in H^s$ with $s>3/2$, the set $\{f_0<-\nu\}$ has positive measure, and $f_0$ is not $C^\infty$ at a point of this set, the problem is ill-posed: no solution exists in $C((0,T),H^s)\cap C^1((0,T),H^{s-1})$ (Theorems 4.1 and 4.3 of the published version). Granero-Belinchón and Orive [-@GraneroBelinchonOrive2014] study a periodic aggregation equation $\partial_t\rho=\partial_x\big(-\beta(\rho)\,H\rho+\rho\,\partial_x v\big)$, $\partial_x^2 v=\rho-\bar\rho$, with a general nonlinearity $\beta(\rho)>0$ in the nonlocal (critical) diffusion, and compare numerically the effect of different convexities of $\beta$.

In turbulence modeling the opposite choice is common. Leith's diffusion approximation [@Leith1967] uses a transfer coefficient that grows with the local amplitude, so dissipation switches on exactly where the solution becomes large. In one space dimension, an amplitude-dependent diffusion of this kind is a porous-medium-type operator [@Vazquez2006]. Its typical features are finite propagation and solutions that are not smooth near zeros, with a power-law edge. To our knowledge, the interplay between such a nonlinear viscosity and the stretching mechanism of gCLM has not been studied systematically.

### 1.3 This work

We study numerically the gCLM equation with a threshold power-law viscosity,
$$\omega_t + a\,u\,\omega_x = u_x\,\omega + \partial_x\big(\nu_{\rm eff}\,\omega_x\big),\qquad \nu_{\rm eff}=\nu_0+\alpha\Big(\frac{|\omega|_\sigma}{\mathrm{crit}}\Big)^{p}\cdot\tfrac12\Big(1+\tanh\frac{|\omega|_\sigma-\mathrm{crit}}{\delta}\Big),$$
on $[-\pi,\pi)$ with $\omega(x,0)=\sin x$. Here $\alpha$ is the amplitude of the viscosity, $p$ is its power, the factor with $\tanh$ switches it on above the threshold $\mathrm{crit}$, and $|\omega|_\sigma$ is the modulus smoothed over width $\sigma$. In the limit of small $\nu_0$ and $\sigma$ the dissipation becomes $\kappa\,\partial_x(|\omega|^p\omega_x)$ with $\kappa=\alpha/\mathrm{crit}^p$. For $p=2$ this is the porous-medium operator $(\kappa/3)(\omega^3)_{xx}$.

The computations use a pseudo-spectral discretization with an IMEX Runge–Kutta time integrator [@Ascher1995; @Ascher1997]. Steady states are computed directly by Newton's method, and the results are cross-checked against an independent fourth-order finite-difference scheme and a quadrature evaluation of $H$ [@Sidi1988; @Kress2014].

### 1.4 Main findings

The results are summarized in the Abstract. In short: for $p=2$ and $p=1.5$ blow-up from $\sin x$ is replaced by a stationary plateau with a scaling law for its height (§3, §4); the plateau has a power-law cusp at the zero of $\omega$ (§5) and is locally stable (§6); for $p=1$ blow-up is suppressed only above a saddle-node threshold, and the threshold curve has two cusp points, a vertical edge and an isolated closed branch beyond it (§7). All results are numerical, none is a proof, and the limits of the evidence are listed in §9.

### 1.5 Outline

Section 2 describes the model, the numerical methods and their verification. Sections 3–4 present the scaling laws for $p=2$ and $p=1.5$. Section 5 studies the cusp and the exponent $\beta$, and Section 6 studies stability. Section 7 is devoted to the threshold and bifurcation structure for $p=1$. Section 8 summarizes how the study developed, Section 9 lists limitations and open questions, and Section 10 gives the scripts and files needed to reproduce every number.

## 2. Model and Method

### 2.1 The equation

We solve the gCLM equation with a nonlinear viscous term,
$$\omega_t + a\,u\,\omega_x = u_x\,\omega + \partial_x\big(\nu_{\rm eff}\,\omega_x\big),\qquad u_x = H(\omega),\qquad x\in[-\pi,\pi),\qquad \omega(x,0)=\sin x .$$
The Hilbert transform $H$ has the Fourier symbol $-i\,\mathrm{sign}(k)$, so that $\hat u=-\hat\omega/|k|$ for $k\neq0$. The viscous term is written in divergence form. This matters, because the non-divergence form $\nu_{\rm eff}\,\omega_{xx}$ produces spurious suppression of blow-up (see §2.5).

### 2.2 Viscosity and regularizers

The effective viscosity is
$$\nu_{\rm eff}=\nu_0+\alpha\Big(\frac{|\omega|_\sigma}{\mathrm{crit}}\Big)^{p}\cdot\tfrac12\Big(1+\tanh\frac{|\omega|_\sigma-\mathrm{crit}}{\delta}\Big).$$
Here $\alpha$ is the viscosity amplitude, $p$ its power, and $\mathrm{crit}$ the threshold above which it switches on. The model contains three regularizers:

- a constant background viscosity $\nu_0=10^{-3}$;
- a smooth switch of width $\delta=2$ around $\mathrm{crit}=10$;
- a Gaussian smoothing of width $\sigma$ applied to $|\omega|$, giving $|\omega|_\sigma$.

The smoothing is needed because $|\omega|$ has a corner at every zero of $\omega$, where the viscosity falls below threshold. Without it the spectrum develops a defect at that point. Unless stated otherwise, $a=0.5$, $\sigma=0.03$, and $\alpha=0.025$ for $p=2$ and $p=1.5$.

All numbers in this report are obtained in this regularized model. For $p=1$ in particular, the plateau amplitudes and the width of the bistability window are properties of the regularizers, and even the threshold moves with $\sigma$. At $a=0.5$ the fold $\alpha^*$ grows from 3.5470 to 3.6227 (in units of $\alpha$ at $\mathrm{crit}=10$, that is, $\alpha^*/\mathrm{crit}$ from 0.35470 to 0.36227) as $\sigma$ decreases from 0.03 to 0.00375.

### 2.3 Limits and scaling

With $\kappa=\alpha/\mathrm{crit}^p$, the substitution $\omega=\lambda W$, $t=s/\lambda$ with $\lambda=\kappa^{-1/(p-1)}$ ($=1/\kappa$ for $p=2$; $p=1$ is treated separately below) removes $\kappa$ from the pure model. Only the combination $\nu_0\kappa^{1/(p-1)}$ remains ($\nu_0\kappa$ for $p=2$). For $p>1$ this gives
$$\max|\omega|\cdot\alpha^{1/(p-1)}=\mathrm{crit}^{p/(p-1)}\,c_p(a;\sigma),$$
which for $p=2$ is the law $M\alpha/\mathrm{crit}^2=\hat c(a;\sigma)$. The form of this law follows from exact scale invariance and is not a separate discovery. The content of the result is that the plateau exists and that the constants $\hat c$ take the measured values.

In the limit $\nu_0\kappa\to0$, $\alpha/\mathrm{crit}\to0$, $\sigma\to0$ the dissipation becomes $\kappa\,\partial_x(|\omega|^p\omega_x)$. For $p=2$ this is $(\kappa/3)(\omega^3)_{xx}$, a sign-changing porous medium equation with $m=3$ [@Vazquez2006].

For $p=1$, with $\nu_0=0$ and the switch saturated, the equation is homogeneous of degree two. The ratio $\alpha_c/\mathrm{crit}$ is then independent of $\mathrm{crit}$, and blow-up is controlled by amplitude alone. The plateau amplitude is set by the regularizers.

### 2.4 Numerical scheme

We use a pseudo-spectral discretization with $N$ Fourier modes and the 2/3 dealiasing rule, which is applied both to the input and to the output of the right-hand side. $|\omega|$ is evaluated on a finer grid of $NM=\mathrm{PAD}\cdot N$ points and then smoothed with the Gaussian. Time stepping uses the IMEX Runge–Kutta scheme ARS(4,4,3) [@Ascher1997]. The stiff linear part $-C\,\nu\,k^2\omega$, with $\nu=\nu_0+\alpha(\max|\omega|_\sigma/\mathrm{crit})^p$, is treated implicitly and the rest explicitly. The time step is $h=\min(dt_0,\ CW/\max|\omega|)$ with $CW=0.05$.

Steady states are computed directly by Newton's method with an analytic Jacobian. Folds of the steady-state branch for $p=1$ are located by bordered Newton iteration and pseudo-arclength continuation. The scripts evolved from `clm_v5.py` through `clm_v6.py` and `clm_v6x.py` to `clm_v6d.py`, which is used from round 3 on.

### 2.5 Verification

**Early errors.** Three errors in the first rounds (24–25 September 2026) were found and removed before any result reported here:

1. The 2/3 filter was applied only to the input. High harmonics accumulated (99.98% of the energy by $t=10$) and produced a false blow-up.
2. The viscous term was written as $\nu\,\omega_{xx}$. This gave false suppression: at $a=0$, $\alpha=0.02$ a plateau formed, while the divergence form blows up at $t=2.26$.
3. The spectral defect at zeros of $\omega$ was removed by the smoothing $|\omega|_\sigma$.

**Convergence.** At fixed $NM$, convergence in $N$ is spectral: $N=4096$ and $N=2048$ at $NM=16384$ differ by $2\cdot10^{-11}$. Convergence in $NM$ is second order (error ratio 4.000), because of the corner in $|\omega|$ before smoothing. For $p=1$, $a=0.5$, $\alpha=3.548$, the plateau amplitude changes by at most $3\cdot10^{-5}$ under halving of $dt$ twice. A steady state is a fixed point of any consistent Runge–Kutta or IMEX scheme for any $dt$, and Newton's method confirms it independently of time stepping.

**Independent schemes.** A fourth-order finite-difference scheme with SDIRK2 time stepping gives $\hat c(0.5;0.03)=0.575344039\pm5\cdot10^{-10}$ on the fine grid, in agreement with the main code to $\lesssim2\cdot10^{-10}$. If the maximum is taken on the grid nodes instead, the extrapolation uncertainty is $2.7\cdot10^{-8}$; the abstract quotes the fine-grid value. A second alternative scheme (FD4, Newton–Krylov, 8th-order Lagrange interpolation for $|\omega|_\sigma$) agrees with the main code to $1.1$–$1.8\cdot10^{-9}$ for $a=0.25,\,0.5,\,0.75,\,0.9$. Both alternative schemes share the model definition, the $\sigma$-smoothing and the FFT-based Hilbert transform with the main code. They are therefore independent in discretization only. The comparison covers $p=2$ at $\sigma=0.03$ (both schemes) and two numbers for $p=1$ at $\sigma=0.03$. The $p=1$ runs use the first alternative scheme, that is, the FD4 spatial discretization (`r3alt_core.py`), in which $|\omega|_\sigma$ is evaluated from the grid values by a truncated Gaussian sum, without the Lagrange interpolation of the second scheme; steady states are found there by Newton's method. At $a=0.5$ the fold $\alpha^*/\mathrm{crit}$ of FD4 is 0.354787132, 0.354719552, 0.354702687 and 0.354698473 for $N=1024$, 2048, 4096 and 8192. The differences shrink by factors of 4.007 and 4.002 (observed order 2.003 and 2.001), and the extrapolation is $0.3546970682\pm7\cdot10^{-10}$, which differs from the pseudo-spectral value by $-1.7\cdot10^{-10}$ to $+6.5\cdot10^{-10}$. For the loop at $a=1.64$ the minimum $\alpha_{min}$ of FD4 is 0.05616478, 0.05664502, 0.05672168 and 0.05673770 for $N=1024$ to 8192, extrapolating to $0.0567428\pm3\cdot10^{-7}$ against $0.0567427586$ (pseudo-spectral). The observed order of $\alpha_{min}$ is 2.65 and then 2.26, so the model $\alpha_\infty+C_2h^2+C_4h^4$ fits the grids $N=2048$–8192, while $N=1024$ needs higher-order terms (the fit predicts 0.0561372 against 0.05616478 found). The FD4 solution is found by continuation from the pseudo-spectral profile. The FD4 scheme and the main code share the model, the Gaussian $\sigma$-smoothing of $|\omega|$, the FFT Hilbert transform and the leading $O(h^2)$ error from the corner of $|\omega|$ before smoothing, so the agreement checks the discretization of the equation, not the smoothing model.

**Hilbert transform.** A quadrature with alternating nodes [@Sidi1988; @Kress2014] reproduces the FFT Hilbert transform to $\le2.4\cdot10^{-13}$ for $N\le8192$. On a grid both are the same circulant operator, so this checks the implementation. Accuracy against the continuous $H$ was checked separately on an analytic function: $1.2$–$1.3\cdot10^{-15}$.

**Reproducibility.** The script `r9_reproduce.py` recomputes five key numbers in about 95 s from stored initial guesses:

- $\hat c(0.5)=0.57534404\pm10^{-8}$ for $p=2$ at $\sigma=0.03$ (Richardson in $NM$, not the $\sigma\to0$ limit; the reproduction script gives 0.5753440389, a difference of $1.2\cdot10^{-9}$);
- $c_{15}=0.2149966457$ for $p=1.5$ at $\sigma=0.03$ ($N=2048$);
- $\alpha^*/\mathrm{crit}=0.3546970682$ and $\alpha_\infty/\mathrm{crit}=0.3547005376$ for $p=1$.

These four agree with the stored values within tolerance. The fifth number, the exponent $\beta$ for $p=2$, is refitted from only three values $\sigma=0.03,\,0.015,\,0.0075$ and gives 0.3301 against the stored 0.3318 (difference $-1.7\cdot10^{-3}$, within the tolerance $5\cdot10^{-3}$). This is not an error: $\beta$ approaches $1/3$ from below as $\sigma\to0$, and a narrower $\sigma$-range gives a slightly lower fit. A repeat run gave the same numbers to $\le2.4\cdot10^{-15}$.

All checks after 26 September 2026 were internal: the alternative schemes and the reproduction script. No external audit was made of the results from round 3 on.

## 3. Results for $p=2$

For $p=2$ the blow-up from $\sin x$ is replaced by a steady plateau in every run, for all computed $\alpha$ and for $0.05\le a\le0.9$. This section gives the scaling law, its corrections, its dependence on $a$, and the limit $\sigma\to0$.

### 3.1 Scaling law

Table 1 shows nine runs at $a=0.5$, $\sigma=0.03$ with three thresholds and three amplitudes.

| $\mathrm{crit}$ | $\alpha$ | $M=\max\vert\omega\vert$ | $M\alpha/\mathrm{crit}^2$ |
|---|---|---|---|
| 5 | 0.25 / 0.5 / 1.0 | 57.54 / 28.86 / 15.30 | 0.57542 / 0.57719 / 0.61206 |
| 10 | 0.25 / 0.5 / 1.0 | 230.14 / 115.08 / 57.61 | 0.57535 / 0.57542 / 0.57610 |
| 20 | 0.25 / 0.5 / 1.0 | 920.56 / 460.29 / 230.18 | 0.57535 / 0.57536 / 0.57544 |

*Table 1. Plateau maximum for $p=2$, $a=0.5$, $\sigma=0.03$.*

The combination $M\alpha/\mathrm{crit}^2$ is nearly constant. For $\alpha/\mathrm{crit}\le0.05$ its spread over $\alpha$ is $\le0.02\%$ at $a=0.5$ (Table 1). Series in $\alpha$ at other $a$ give 0.24% at $a=0.1$ ($\alpha=0.05$–0.5, $\mathrm{crit}=10$), 0.02% at $a=0.15$ and 0.01% at $a=0.2$; at $a=0.05$ the spread is 1.03% (§3.2). No $\alpha$-series was run at $a=0.25,\,0.75,\,0.9$. Beyond $\alpha/\mathrm{crit}=0.05$ the deviation grows with $\alpha/\mathrm{crit}$. At $\mathrm{crit}=5$, $\alpha=1$ the plateau is only $M/\mathrm{crit}=3.06$ above threshold, the switch is not saturated, and $c$ is 6.4% above the limit. In the regime $M\gg\mathrm{crit}$ the constant is
$$\hat c(0.5;\,0.03)=0.57534404\pm10^{-8},$$
obtained by Newton's method with Richardson extrapolation in $NM$ and confirmed by the FD4 scheme (§2.5).

**Background-viscosity correction.** The finite $\nu_0$ shifts the constant linearly:
$$\hat c=\hat c_\infty+g\,\nu_0\kappa,\qquad g=-5.2175 .$$
This value comes from a linear fit to a dedicated $\nu_0$-series (four points, $-5.21746\pm1.8\cdot10^{-5}$). Other fits give a spread of $-5.05$ to $-5.22$. A fit to all seven points gives $-5.185\pm0.089$. An earlier estimate from three points of the $\alpha$-series, $-4.73\pm0.60$, underestimated $|g|$ by about 9%. A likely reason, found afterwards, is that at $\alpha=0.1$ the threshold still contributes. The coefficient depends on $\sigma$: $g=-5.217,\ -5.366,\ -5.431$ at $\sigma=0.03,\ 0.0075,\ 0.00375$. A two-point estimate $g(\sigma\to0)\approx-5.5$ should be treated with caution, because the dependence is not linear.

**Threshold correction.** After removing $g\nu_0\kappa$, the remainder $D_{\rm thr}=c-c_\infty-g\nu_0\kappa$ depends only on $\alpha/\mathrm{crit}$ and $\delta/\mathrm{crit}$ to better than 0.1% (five pairs, ratios 1.00008–1.00084). At $\alpha/\mathrm{crit}=0.05$ its dependence on $\delta/\mathrm{crit}$ is non-monotonic, with a minimum of about $1.0\cdot10^{-4}$ near $\delta/\mathrm{crit}\approx0.2$. At $\alpha/\mathrm{crit}=0.1$ it grows monotonically. The prediction of monotonic growth was therefore refuted, and the cause of the minimum remains unexplained.

### 3.2 Dependence on $a$

Table 2 gives $\hat c(a)$ at $\sigma=0.03$, computed by Newton's method with accuracy $\le7\cdot10^{-10}$ (Fig. 1).

| $a$ | 0.1 | 0.25 | 0.5 | 0.6 | 0.75 | 0.85 | 0.9 |
|---|---|---|---|---|---|---|---|
| $\hat c$ | 0.25316 | 0.43541 | 0.57534 | 0.60787 | 0.64169 | 0.65617 | 0.66130 |

*Table 2. Scaling constant $\hat c(a;\,0.03)$ for $p=2$.*

![Figure 1. Scaling constant $\hat c(a)$ for $p=2$ at $\sigma=0.03$.](assets_v2/r9_chat.png)

*Figure 1. Scaling constant $\hat c(a)$ for $p=2$ at $\sigma=0.03$.*

No simple closed form fits these values to their accuracy. The best two-parameter form, $c_\infty a/(a+a_0)$ with $c_\infty=0.834$ and $a_0=0.227$, deviates by up to 0.63% and is purely empirical. A power law $a^{0.84}$ at small $a$ is not supported by these data.

At the edges of the range:

- At $a=0.05$ the plateau still forms ($M\alpha=14.0994$ at $\alpha=0.25$), but the spread over $\alpha$ is 1.03%, so the scaling law is less clean.
- At $a=0$ there is no scale-invariant plateau for any computed $\alpha$ (down to 0.05). $\max|\omega|$ stays at 11.6–12.7, just above $\mathrm{crit}$.
- At $a=1$, $\sin x$ is a steady state of the inviscid problem.
- Values $a>0.9$ were not computed for $p=2$.

Lushnikov, Silantyev and Siegel [-@Lushnikov2021] identify a special value $a_c=0.689$ in the inviscid problem. We see no kink there: for $p=2$ the relative jump in slope of $\hat c(a)$ at $a_c$ is below 0.1% in one-sided cubic fits (quadratic fits give up to 0.34%; details below). We interpret this as what one would expect for a dissipative steady state, and it should not be presented as a test of their result. A later continuation of the $p=1$ fold $\alpha^*(a)$ with step $\Delta a=0.001$ on $0.663\le a\le0.715$ ($N=1024$, $\sigma=0.03$, 53 points) shows no kink there either: a polynomial of degree 5 fits all points with a maximum residual of $6.3\cdot10^{-11}$, which is the size of the rounding error of the stored values ($\alpha^*$ is stored to $10^{-10}$), and one-sided polynomials of degree 4 joined at $a=0.689$, $0.6895$ and $0.690$ give relative slope jumps of about $4\cdot10^{-8}$. This is at the noise level of the data: rounding alone gives a standard deviation of about $2\cdot10^{-8}$, so, statistically (about 95%), a kink of relative size above about $10^{-7}$ would have been visible, and the data do not distinguish a smaller one from zero; in the worst case, if the rounding errors of all points conspired, the rounding alone could produce a relative slope jump of up to $2\cdot10^{-7}$. (The relative residual of the Newton solver, $1.5$–$6.8\cdot10^{-11}$, is a residual of the equations, not an error of $\alpha^*$.) For $p=2$ the values of $\hat c(a)$ at $\alpha=0.25$ ($N=2048$, $\sigma=0.03$) were computed at nine nodes, $a=0.60$, 0.65, 0.67, 0.68, 0.69, 0.70, 0.71, 0.73 and 0.75, with $\hat c=0.60787$, 0.620929, 0.625628, 0.627870, 0.630043, 0.632148, 0.634185, 0.638062 and 0.641682. One-sided fits to these nodes (4 or 5 points on each side), joined at $a=0.689$ and $0.69$, give relative slope jumps of $7\cdot10^{-4}$ and $2\cdot10^{-4}$ for cubics and $3.4\cdot10^{-3}$ and $2.2\cdot10^{-3}$ for quadratics. The same fits applied to a smooth global quartic fitted to these nodes (maximum deviation $3\cdot10^{-7}$) give $3.3\cdot10^{-3}$ and $2.1\cdot10^{-3}$ for quadratics and $2\cdot10^{-4}$ and $1\cdot10^{-4}$ (in absolute value) for cubics, so the measured jumps are at the level of the truncation error of the fits, and $\hat c(a)$ is smooth at this resolution.

Hou, Qin and Song [-@HouQinSong2026II, Theorem 1.1] proved that in the inviscid periodic gCLM every smooth odd datum, strictly negative on $(0,\pi)$, with a finite inverse-vorticity moment $\int_0^\pi(-\omega_0)^{-a}\,dx<\infty$, blows up for $0<a<1$; in particular $-\sin x$, which is our $\sin x$ shifted by $\pi$. For one parameter $a_c^{\rm HQS}\in(0.689,0.690)$, they also constructed selected smooth odd periodic data, with a computer-assisted coercivity estimate, whose solution blows up with inverse spatial scale $C_l(t)^2\sim\kappa\log\frac{1}{T-t}$, $\kappa>0$ (Theorem 1.3). This interval contains the value $a_c^{\rm LSS}=0.6890665337007457\ldots$ at which Lushnikov, Silantyev and Siegel [-@Lushnikov2021] found numerically a transition between collapsing and non-collapsing self-similar behavior, and that numerical value guided the critical construction. Here three quantities should be kept apart: the numerical value $a_c^{\rm LSS}$; the parameter $a_*\in(a_{\rm foc},a_{\rm per})=(0.670259908\ldots,\,0.7341675585\ldots)$ of the critical profile of [@HouQinSong2026I, Theorem 6.4], obtained without computer assistance by continuation of a connected set of fixed points (not by analytic continuation in the parameter $a$); and the parameter $a_c^{\rm HQS}$ of Theorem 1.3. $a_c^{\rm HQS}$ lies in the interval $(0.689,0.690)$, of length $10^{-3}$, which contains $a_c^{\rm LSS}$, but it is not proved that $a_c^{\rm HQS}$ equals $a_c^{\rm LSS}$ or $a_*$, nor that a critical parameter is unique. What is proved is that focusing profiles exist for $0<a\le a_{\rm foc}$ and finite-period profiles for $a_{\rm per}\le a<1$; the range between $a_{\rm foc}$ and $a_{\rm per}$ is not classified (a nontrivial odd rescaled profile exists for every $0<a<1$ [@HouQinSong2026I, Theorem 1.2], but its type is not determined there).

In our regularized viscous model we see no kink near this value: for the $p=1$ fold $\alpha^*(a)$, one-sided polynomials of degree 4 on $\Delta a=0.001$ give relative slope jumps of about $4\cdot10^{-8}$, at the noise level of the stored data (see the paragraph above), and $\hat c(a)$ for $p=2$, sampled at nine nodes with spacing 0.01–0.05, has slope jumps below 0.1% in one-sided cubic fits (quadratic fits: up to 0.34%). Such a fit excludes a jump of the slope, but not a weaker non-analyticity, for example a change in a high-order derivative. We conjecture that no kink is to be expected here, because the critical value is defined through the zero spatial rate of the inviscid self-similar singular profile, whereas $\alpha^*$ and $\hat c$ describe bounded steady states; this is an interpretation, not a result, and the sub-threshold dynamics near this value has not been examined.

We also note that the vanishing order $1/a$ of the inviscid steady states of Hou, Qin and Song, $\omega\sim|x|^{1/a}$ [@HouQinSong2026I, Theorem 1.1 and Proposition 2.6; @HouQinSong2026II, Remark 1.5], is the exponent of the local inviscid balance $a\,u\,\omega_y=H(\omega)\,\omega$ at the zero (§5.2). At $a=0.5$ this balance gives $\beta=1/a=2$, whereas our measurements at $a=0.5$ give $\beta$ between 0.13 and 0.50 (Table 4); thus, at $a=0.5$, the data rule out this balance locally at the zero of $\omega$. The comparison is between different objects: the steady states of Hou, Qin and Song are inviscid, while ours carry a nonzero diffusive flux through the zero.

### 3.3 The limit $\sigma\to0$

At $\alpha=0.25$, $\mathrm{crit}=10$ the plateau value $M\alpha$ was computed for four smoothing widths, $\sigma=0.03,\ 0.015,\ 0.0075,\ 0.00375$, and extrapolated to $\sigma\to0$ (Table 3, Fig. 2).

| $a$ | 0.25 | 0.5 | 0.75 | 0.9 |
|---|---|---|---|---|
| $M\alpha$ at $\sigma=0.03$ | 43.544 | 57.535 | 64.168 | 66.129 |
| $P_0=\lim_{\sigma\to0}M\alpha$ | 44.451 | 58.444 | 65.179 | 67.225 |

*Table 3. Plateau value $M\alpha$ for $p=2$, $\alpha=0.25$, $\mathrm{crit}=10$; extrapolation uncertainty $\pm0.004$–$0.005$.*

The approach to the limit is smooth and monotone. At $a=0.5$ the plateau rises from 57.535 to 58.346 between $\sigma=0.03$ and $0.00375$. The corresponding scaling constant is
$$\hat c(0.5;\,\sigma\to0)=0.5844\pm10^{-4}.$$
This is an extrapolation from four values of $\sigma$, and its value depends on the extrapolation model. As $\sigma$ decreases, the maximum slope of $W=\alpha\omega$ grows as $\sigma^{-0.68}$, which reflects the cusp at the zero of $\omega$ studied in §5 (Fig. 3).

![Figure 2. The limit $\sigma\to0$ of the plateau value $M\alpha$ for $p=2$, $\alpha=0.25$, $\mathrm{crit}=10$.](assets_v2/sigma0.png)

*Figure 2. The limit $\sigma\to0$ of the plateau value $M\alpha$ for $p=2$, $\alpha=0.25$, $\mathrm{crit}=10$.*

![Figure 3. Profiles $W=\alpha\omega$ for $p=2$.](assets_v2/W_profiles.png)

*Figure 3. Profiles $W=\alpha\omega$ for $p=2$.*

## 4. Results for $p=1.5$

The case $p=1.5$ was computed only at $a=0.5$, with $\alpha=0.025$, $\mathrm{crit}=10$, $\sigma=0.03$ unless stated otherwise. Its purpose is to test that the scaling law and the cusp exponent change with $p$ as the theory predicts.

### 4.1 Scaling law

Starting from $\sin x$, the maximum grows from 1 to about $3.4\cdot10^5$ and settles on a plateau without overshoot. Scale invariance (§2.3) predicts $M\alpha^2/\mathrm{crit}^3=c_{15}$, and Newton's method gives
$$c_{15}(\sigma=0.03)=0.2149966 .$$
Over 21 runs in the bulk regime ($M/\mathrm{crit}>100$), covering a range of $\alpha$, a range of $\mathrm{crit}$ from 2.5 to 80, and fixed ratios $\alpha/\mathrm{crit}^{1.5}$ and $\alpha/\mathrm{crit}$, the spread of $c_{15}$ is $8.2\cdot10^{-6}$. Pairs with equal $\alpha/\mathrm{crit}^{1.5}$ give the same $M$: for example $(\alpha,\mathrm{crit})=(0.2,10)$ and $(0.025,2.5)$ both give $M=5374.905236$ ($M/\mathrm{crit}=537$ and 2150), both in the bulk regime. Changing $\delta$ from 0.5 to 8 leaves $M$ unchanged to 12 digits, because the switch is fully saturated.

The law fails when the plateau comes close to the threshold. The deviation is +1.2% at $\alpha=2$ ($M/\mathrm{crit}=5.44$), +8.1% at $\alpha=2.5$, and +84% at $\alpha=4.5$. The law therefore holds for $M/\mathrm{crit}\gtrsim5$.

Extrapolation over five values $\sigma=0.03,\dots,0.001875$ gives
$$c_{15}(\sigma\to0)=0.22434\pm4\cdot10^{-5}.$$

### 4.2 Cusp exponent

Near the zero of $\omega$ the steady state forms a cusp $\omega\sim y^\beta$ with $\beta=0.3978$, close to $1/(p+1)=0.4$. The cusp is treated for all three values of $p$ together in §5.

### 4.3 Stability

The linear spectral gap does not close as $\sigma\to0$. It extrapolates to $-42500\pm25$ for odd modes and $-321900\pm100$ for even modes. Nonlinear relaxation was tested in 15 combinations, with perturbations up to 10% of $M$, and in every case the solution returns to the plateau (the incomplete runs belong to $p=2$, §6.2). The time step $CW=0.05$ underestimates the decay rate of the fast mode B by 14%. This affects the measured rate, not the stability conclusion (§6).

### 4.4 Caveats

- Only $a=0.5$ was computed, so the dependence of $c_{15}$ on $a$ is unknown.
- The literal Newton criterion $\|\mathrm{RHS}\|/M<10^{-9}$ was not reached ($5\cdot10^{-8}$ to $3\cdot10^{-6}$). In the natural scaling $\|\mathrm{RHS}\|/M^2\lesssim10^{-11}$, and time integration from the Newton state drifts by only $5.8\cdot10^{-13}$ relative to $M$.
- Steady states near the threshold ($\alpha\ge2$) exist and converge, but their stability was not studied.

## 5. The cusp and the exponent $\beta$

### 5.1 Definition

At the zero of $\omega$ the steady state is not smooth. It forms a cusp
$$\omega\sim A\,y^{\beta},\qquad y=\pi-x$$
(the point $x=\pi$ of $[0,2\pi]$, which is $x=0$ on the code grid $[-\pi,\pi)$). The smoothing $|\omega|_\sigma$ rounds the cusp off on the scale $y\sim\sigma$, where the profile becomes linear and $\max|\omega_x|\sim A\,\sigma^{\beta-1}$. Our main measure is therefore
$$\beta=1+\frac{d\ln(\max|\omega_x|/M)}{d\ln\sigma},$$
evaluated over $\sigma=0.03\dots0.00375$ in steps of $2^{-1/2}$. Fits taken directly from the profile are less reliable, because the intermediate zone between $\sigma$ and the outer scale is short (§5.4).

### 5.2 Mechanism: constant diffusive flux

The following argument is heuristic, not a rigorous proof. Near $y=0$, $\omega$ is odd, so the flux $q=\nu_{\rm eff}\,\omega_x$ is even, and in general $q(0)=q_0\neq0$. Integrating the steady equation from 0 to $y$ gives
$$q(y)-q_0=\int_0^y\big(H(\omega)\,\omega-a\,u\,\omega_x\big)\,dy'=O(M\,\omega\,y),$$
which is small compared with $q_0$ for small $y$. Stretching and advection therefore act as a source far from the zero, and do not enter the local balance. In the zone $\sigma\ll y\ll\ell_{\rm out}$, with saturated switch and negligible $\nu_0$,
$$\alpha\,\mathrm{crit}^{-p}\,|\omega|^{p}\,\omega_y\approx q_0\quad\Longrightarrow\quad\omega\approx A\,y^{1/(p+1)},\qquad A=\Big(\frac{(p+1)\,q_0\,\mathrm{crit}^p}{\alpha}\Big)^{1/(p+1)} .$$
Equivalently, $W=\alpha\omega\sim y^{1/(p+1)}$. One formula covers all three cases studied here: it predicts $\beta=1/3,\ 0.4,\ 1/2$ for $p=2,\ 1.5,\ 1$. The essential input is $q(0)\neq0$, a nonzero diffusive flux through the zero, not the particular value of $p$.

In porous-medium language [@Vazquez2006], for $p=2$ the diffusion is $(\kappa/3)(\omega^3)_{xx}$ with $m=3$. A constant flux of $\omega^3$ through the zero gives $\omega^3\propto y$, so $\beta=1/m$. A zero flux would give the familiar edge exponent $1/(m-1)=1/2$. The Hilbert transform supplies the source of the flux, but the cusp itself comes from the diffusion.

Two alternative balances are ruled out by the data:

- An inviscid balance of advection and stretching at the zero, $a\,u\,\omega_y=H(\omega)\,\omega$, would give $\beta=1/a=2$: since $\omega$ is odd, $u$ is odd and $u\approx H(\omega)(0)\,y$ near the zero, so the balance reduces to $a\,y\,\omega_y=\omega$.
- A local balance of stretching against diffusion, $H(W)W\sim\partial_x(W^2W_x)$, gives $1/2$ (or 2), not $1/3$.

The assumption of constant flux was checked directly. On $y<\sigma$ the flux varies by only 0.2–2.5%.

### 5.3 Measurements

All measurements are at $a=0.5$ (Table 4).

| $p$ | regime | $\vert\omega\vert_\sigma/\mathrm{crit}$ at $y=\sigma$ | $\beta$ (fit) | $\beta$ (last local) | $1/(p+1)$ |
|--|------------------------------|------------|-------|-------|----------|
| 2 | supercritical, plateau | ≥39.8 | 0.3309 | 0.3324 | 0.333 |
| 1.5 | supercritical, plateau | ≥4432 | 0.3978 | 0.3991 | 0.4 |
| 1 | supercritical, upper branch near fold | 11.7–49.7 | 0.4981 | 0.4992 | 0.5 |
| 1 | subcritical, lower branch, $\alpha=4.0$ | 0.75–1.09 | 0.163 | 0.133 | 0.5 |
| 1 | subcritical, lower branch, $\alpha=4.5$ | 0.75–1.09 | 0.134 | 0.123 | 0.5 |
| 1 | subcritical, lower branch, $\alpha=5.0$ | 0.75–1.09 | 0.127 | 0.125 | 0.5 |

*Table 4. Cusp exponent, $a=0.5$, $\sigma=0.03\dots0.00375$. The column $|\omega|_\sigma/\mathrm{crit}$ at $y=\sigma$ gives the minimum over all measured points ("≥") or the range. For $p=1$ (supercritical), 11.7–49.7 is a range over all points: the minimum 11.66 is at the fold with $\sigma=0.00375$, and points on the upper branch at $2M^*$ and $4M^*$ give 23–50 (`audit/r6_summary_ru.txt:42`). For the three rows of the lower branch the range 0.75–1.09 is common to $\alpha=4.0$, 4.5 and 5.0 (`audit/r5_summary_ru.txt`); the fits and last local values are from `audit/r4_beta_p1.csv` and `audit/r4_addendum_ru.txt`.*

Table 4 is the single place where the three exponents are compared. In the supercritical regime, $\beta=1/(p+1)$ holds to within 0.0025 for all three $p$, and the values approach it from below (Fig. 4). For $p=1$ the measurement is on the upper branch near the fold described in §7 (Fig. 5). Extending the range to $\sigma=0.001875$ gives 0.3318 for $p=2$ and 0.3982 for $p=1.5$. The difference comes only from the range of $\sigma$.

The prediction fails exactly where its assumption fails. On the lower branch for $p=1$ the viscous layer lies inside the switch zone ($|\omega|_\sigma\approx\mathrm{crit}$). The viscosity is then set by the $\tanh$ switch rather than by the power law, and $\beta\approx0.13$–$0.16$.

![Figure 4. Cusp exponent $\beta$ versus $\sigma$ for $p=2$ and $p=1.5$, at $a=0.5$.](assets_v2/r8_beta.png)

*Figure 4. Cusp exponent $\beta$ versus $\sigma$ for $p=2$ and $p=1.5$, at $a=0.5$.*

![Figure 5. Cusp exponent $\beta$ for $p=1$, at $a=0.5$.](assets_v2/r6_beta.png)

*Figure 5. Cusp exponent $\beta$ for $p=1$, at $a=0.5$.*

![Figure 6. Local exponent $b(y)$, at $a=0.5$.](assets_v2/r5_bfy.png)

*Figure 6. Local exponent $b(y)$, at $a=0.5$.*

### 5.4 Limits

- Only $a=0.5$ was measured.
- The intermediate regime $2\lesssim|\omega|_\sigma/\mathrm{crit}\lesssim10$ was not tested.
- For $p=1$, $\beta$ was measured on the upper branch near the fold, and the fold $\alpha^*(\sigma)$ itself moves with $\sigma$.
- The intermediate zone $\sigma\ll y\ll\ell_{\rm out}$ is short in the data ($L/\sigma\le6.8$ for $p=2$, $\le9$ for $p=1.5$), which is why fits from the profile depend on the window (for $p=1.5$ they give 0.404–0.420) (Fig. 6).
- The derivation is a scaling argument, not a proof.

## 6. Stability

### 6.1 Linear stability

We linearize the steady equation about the plateau for $p=2$, $a=0.5$, $\alpha=0.025$ and compute the leading eigenvalues in the odd and even sectors (Table 5).

| $\sigma$ | odd gap | even gap |
|---|---|---|
| 0.03 | −497.747 | −2213.142 |
| 0.0075 | −508.216 | −2251.732 |
| 0.00375 | −509.715 | −2257.219 |
| 0.001875 | −510.431 | −2259.822 |
| $\sigma\to0$ (extrapolated) | −511 ± 1 | −2262 ± 2 |

*Table 5. Leading eigenvalues (spectral gap), $p=2$, $a=0.5$.*

All leading eigenvalues are negative, and the magnitude of the gap levels off as $\sigma\to0$. The gap does not close as the cusp sharpens. For $p=1.5$ the same extrapolation gives $-42500\pm25$ (odd) and $-321900\pm100$ (even).

One mode is excluded from the gap. The translation mode in the even sector is neutral in the continuum, but on the grid it becomes a slow mode tied to the lattice, with $\lambda(N)=-C/N^2$, $C=468320\pm1$ at PAD=4. This corresponds to $\lambda\cdot NM^2\to-7.4931\cdot10^6$, and its extrapolated value is $\lambda_\infty=(2.5\pm6.3)\cdot10^{-8}$, consistent with zero.

The prediction for this test was not blind, because coarse values of the gap were already known when it was written.

### 6.2 Nonlinear stability

For $p=2$ we perturbed the plateau with five types of perturbation at three amplitudes, $\varepsilon=10^{-3},\ 10^{-2},\ 0.1$, measured as $\mathrm{rms}(\omega-\omega^*)/M$. In all 15 runs the solution returns to the same steady state up to a small shift along the grid. Eight of them (types A and B at all three amplitudes, type C at $\varepsilon=10^{-3}$ and $10^{-2}$) were integrated to full relaxation; the other seven (type C at $\varepsilon=0.1$, types D and E at all three amplitudes) were not completed (see the caveat below). The shift is a slow mode: it is neutral in the continuum and weakly pinned by the lattice on the grid. In the longest checks it is not yet a whole number of grid steps ($h_{NM}=2\pi/8192$): after $T=5$ it is $-9.33$ steps for type C and $62.75$ steps for type D at $\varepsilon=0.1$, and it moves towards the nearest node ($-9$ and $63$) at about $0.008$ and $0.010$ steps per unit time. The overshoot of $\max|\omega|/M$ during the transient is at most 1.0015. The same 15 tests for $p=1.5$ also all return (for $p=1.5$ only the relaxation rates, not the returns, are marked unreliable). One caveat for $p=2$: in the main runs types D and E were short ($T\approx0.03$–0.04 at all three $\varepsilon$, residual floor $4.5\cdot10^{-7}$–$10^{-5}$; two longer runs at $\varepsilon=10^{-2}$ to $T=15$ reached about $10^{-6}$), so the $10^{-8}$ level was not reached. Type D at $\varepsilon=0.1$ and type C at $\varepsilon=0.1$ were later integrated to $T=5$ in the control runs ($CW=0.005$); type C at $\varepsilon=0.1$ was also run to $T=60$ with $CW=0.05$, where the shift ends at $-9.004$ grid steps. So type D at $\varepsilon=0.1$ appears twice: short in the main runs, $T=5$ in the control runs; D at the other two amplitudes and all of E remain short. For these cases the verdict rests on the approach to the plateau and not on complete relaxation (§9.4).

For $p=1$ at $a=1.7$, $\alpha=1.006$, perturbations of $\pm10\%$ of the steady profile also relax back to the plateau.

The time-stepping parameter $CW=0.05$ resolves the steady state but not the fastest transients. For $p=2$ it underestimates the decay rate of fast modes by a factor of about 2 (mode A: 253 instead of 498) to 17–27 (mode B: 83–127 instead of 2213), and for $p=1.5$ the rate of mode B by 14%. This affects the measured relaxation rates, not the steady state or the conclusion that it is stable.

### 6.3 Scope

The stability shown here is local. The plateau is not a global attractor in general. For $p=1$ at $a=0.05$, $\alpha=0.72$, a start from ten times the plateau amplitude blows up, as expected near a saddle-node with bistability (§7). The linear analysis was done only at $a=0.5$. Steady states close to the threshold ($M/\mathrm{crit}\lesssim5$) were not tested.

## 7. Results for $p=1$: threshold and bifurcations

For $p=1$ the scaling argument of §2.3 breaks down: $M\alpha^{1/(p-1)}$ has no finite form, and there is no plateau for small $\alpha$. Instead, the plateau exists only above a threshold in $\alpha$. This section describes that threshold and how it depends on $a$. Everything here was computed at $\sigma=0.03$, except §7.5. The dependence on $\sigma$ was checked at $a=0.5$, where the fold $\alpha^*$ moves from 3.5470 to 3.6227 ($\alpha^*/\mathrm{crit}$ from 0.35470 to 0.36227) as $\sigma\to0.00375$, and, for the structures that depend most on it (the edge, the loop, the cusp region and the minimum of the window), at $\sigma=0.015$ and $0.0075$ (§7.5). The cusp exponent for $p=1$ is treated with the other two cases in §5.

### 7.1 A threshold exists

Blow-up is not removed for every $\alpha$. Bisection on $\alpha$ with initial data $\sin x$ at $N=1024$ gives the thresholds $\alpha_c/\mathrm{crit}=0.0748$, $0.1412$ and $0.3547$ for $a=0.05$, $0.1$ and $0.5$ (here $\alpha_c$ denotes the bisection threshold, not the $\alpha_c$ of §2.3; it equals $\alpha_\infty$, §7.2). Later rounds showed that this bisection measures $\alpha_\infty$, the limit of the upper branch as $M\to\infty$, rather than the saddle-node itself (§7.2).

The threshold has no critical exponent. The local exponent of the plateau height against $\alpha-\alpha_c$ drifts from 0.48 to 0.07, and the plateau at $\alpha_c$ is finite ($M=453.35$). An early claim that the plateau diverges at the threshold was wrong and was corrected.

### 7.2 Structure near the threshold at $a=0.5$

Continuation in $M$ resolves the threshold into a saddle-node (fold) bifurcation (Fig. 7):

- fold: $\alpha^*/\mathrm{crit}=0.3546970682$;
- limit of the upper branch: $\alpha_\infty/\mathrm{crit}=0.3547005376$;
- window of bistability: $\alpha_\infty-\alpha^*=3.469\cdot10^{-5}$, in absolute units of $\alpha$ at $\mathrm{crit}=10$ (as in Table 6);
- along the upper branch, $\alpha_\infty-\alpha=B/M$ with $B=0.021111$.

Bistability was confirmed by direct time integration. Inside the window, $\sin x$ relaxes to the plateau at all 14 tested points, while a start above the unstable branch grows ($M_u=1137$ at $\alpha=3.547043$). The roles of the two kinds of start turned out to be the reverse of what had been predicted before the runs. The slow manifold $dM/dt=AM(M\delta-B)$ reproduces the fitted transients to within 1.5%. The dynamics around $\alpha_\infty$ itself (starts at 30× and 100× the plateau) were not completed.

Near the fold the decay rate behaves as $|\lambda|\propto(\alpha-\alpha^*)^{1/2}$, the standard saddle-node law. The fitted slope is $0.50\pm0.01$ at $a=0.25$, but 0.53–0.57 and 0.40–0.46 at $a\ge0.5$ because the two sides of the fold are asymmetric.

![Figure 7. $\alpha(M)$ near the fold at $a=0.5$, $p=1$.](assets_v2/r3cl_alphaM.png)

*Figure 7. $\alpha(M)$ near the fold at $a=0.5$, $p=1$.*

### 7.3 The fold curve $\alpha^*(a)$

Table 6 gives the fold and the window, with Richardson extrapolation over $N=1024/2048/4096$.

| $a$ | $\alpha^*$ | window $\alpha_\infty-\alpha^*$ |
|---|---|---|
| 0.05 | 0.7476528 | 1.164e-6 |
| 0.1 | 1.4114297 | 7.64e-7 |
| 0.15 | 1.8966397 | 7.14e-7 |
| 0.25 | 2.5906241 | 7.54e-6 |
| 0.5 | 3.5469707 | 3.469e-5 |
| 0.75 | 3.9071113 | 5.890e-5 |
| 0.85 | 3.9285980 | 6.987e-5 |
| 0.95 | 3.8845468 | 8.285e-5 |
| 1.0 | 3.8376597 | 9.052e-5 |
| 1.5 | 2.2050396 | 4.058e-4 |
| 1.6 | 1.41621 (N=2048, no Richardson) | 9.49e-4 |

*Table 6. Fold curve for $p=1$, $\sigma=0.03$. $\alpha^*$ and the window are in absolute units of $\alpha$ at $\mathrm{crit}=10$; $\alpha^*/\mathrm{crit}$ is the tabulated value divided by 10.*

The fold has a maximum near $a\approx0.85$, where $\alpha^*/\mathrm{crit}=0.39286$. So for every $a$ the threshold stays below $0.393\,\mathrm{crit}$. The saddle-node window of Table 6 ($\alpha_\infty-\alpha^*$) widens by three orders of magnitude, from about $10^{-6}$ at small $a$ (its smallest value, the minimum of the window, is $6.4\cdot10^{-7}$, see below) to about $10^{-3}$ at $a=1.6$ (Fig. 10; windows in units of $\alpha$, as in Table 6). Four features of this curve are worth stating separately.

**Two cusp points.** At small $a$ the branch becomes S-shaped. Two cusp points of the catastrophe type (not to be confused with the profile cusp of §5) bound this region (inset of Fig. 8): at $a_{c1}=0.0772\pm0.0001$ the lower folds $\alpha_L$ and $\alpha_U$ merge, and at $a_{c2}=0.0433\pm0.0005$ the folds $\alpha_U$ and $\alpha^*$ merge. On $[a_{c2},a_{c1}]$ there are three folds and two stable branches: a lower one with $M\sim40$–65 and an upper one with $M\sim10^4$. An older "window of 0.03–0.04 at $a=0.05$" is the static bistability width $\alpha_\infty-\min(\alpha_L,\alpha^*)$, about 0.037, between the lower plateau ($\alpha_L=0.7104$, in units of $\alpha$, $\mathrm{crit}=10$) and blow-up. It is a different quantity from the saddle-node window of Table 6, which is $1.164\cdot10^{-6}$ at $a=0.05$. Both numbers are correct.

**A minimum of the window.** The saddle-node window of Table 6 has a smooth minimum of about $6.4\cdot10^{-7}$ at $a\approx0.17\pm0.01$, on a single branch of folds. Round r10 first called it an artifact of switching between fold families; round r11 withdrew that. The window is therefore not monotone in $a$. Fig. 9 (left) shows $\alpha-\alpha_\infty$ against $M$ at $a=0.175$–0.25, the region of the minimum.

**A vertical edge.** At large $a$ the upper fold drops vertically in $\alpha$. Near the edge we computed the position of the fold in $a$ at fixed $\alpha$ (the fold condition is linear in $a$, so this is regular through the vertical tangent). It has a smooth maximum $a_e$ at $\alpha_e=0.77607\pm3\cdot10^{-5}$, so the curve $\alpha^*(a)$ turns back there with a vertical tangent: $\alpha^*\approx\alpha_e+c\sqrt{a_e-a}$ with a local coefficient $c\approx2.55\pm15\%$. The edge $a_e(N)$ is 1.6378755, 1.6378653 and 1.6378627 for $N=2048$, 4096 and 8192 (differences $1.0\cdot10^{-5}$ and $2.6\cdot10^{-6}$, ratio 3.9), extrapolating to $a_e=1.637862\pm3\cdot10^{-6}$. Convergence is of second order. The earlier estimate $1.63785\pm0.00002$ (from unrefined edges 1.63791, 1.63789 and 1.637865 at $N=1024$, 2048 and 4096, which had suggested first-order convergence) agrees with this value within its error bar. At $N=2048$ the smallest eigenvalue of the Jacobian is $|\lambda_0|\le2\cdot10^{-13}$ at every point of the edge, so each point is a genuine fold. A point with $\alpha\approx0$ at $N=1024$ in the earlier arc is a jump to another branch and is an artifact.

**An isolated loop.** For $a\gtrsim1.638$ there is no branch with $\alpha>0$ that reaches $M\to\infty$. What remains is a closed loop of solutions, with $\alpha_{min}=0.0567428$ at $a=1.64$ and $0.063160$ at $a=1.7$ (Fig. 9, right, shows $\alpha(M)$ at $a=1.635$, 1.64, 1.65 and 1.7). At $a=1.64$ the first turning point of the solution norm $n=\|b\|$ (the norm of the vector of sine-mode coefficients) is at $\alpha=0.75373$ ($N=1024$); this value is not converged in $N$ (an independent finite-difference scheme gives 0.7604 and 0.7551 at $N=1024$ and 2048). At $a=1.7$ the loop has a single $\alpha$-fold, $\alpha_{min}=0.063160$ at $M\approx75.95$. Refined with arc steps of 0.005 or smaller (Table 6b), it is 0.063141, 0.063154, 0.063158 and 0.063159 for $N=1024$, 2048, 4096 and 8192, extrapolating to 0.0631596. An earlier "second fold" $\alpha_{min2}=0.065556$ was an artifact of a coarse arc step: the step jumped over the fold, and a sample on the right branch at $M\approx77.5$ looked like a local minimum. The loop has three turning points of $n$ at $a=1.7$: a lower one at $\alpha=0.092457\pm2\cdot10^{-6}$ ($M\approx72.62$; 0.088611 at $N=1024$ and 0.0924583 at $N=8192$), a middle one at $\alpha=0.18570\pm0.00006$ ($M\approx75.995$) and an upper one at $\alpha=0.450526\pm2\cdot10^{-6}$ ($M\approx88.60$; 0.450667 at $N=1024$ and 0.4505277 at $N=8192$), and the arc closes. The middle part near $M\approx76$ is under-resolved at $N\le2048$ (spectral tail $10^{-6}$–$10^{-5}$), which produces false $\alpha$-folds there (at $\alpha\approx0.187$ for $N=1024$ and at $\alpha=0.2839$ and $0.2774$ for $N=2048$); at $N=4096$ and $8192$ it is a single smooth turning point of $n$, after which $\alpha$ increases monotonically.

| $N$ | $ds$ | points | $\alpha_{min}$ | local minima / maxima of $\alpha(s)$ | $\alpha$ at $M=77.50$ (right branch) |
|--|----|----|--------|----|--------|
| 1024 | 0.005 | 43 | 0.06314145 | 1 / 0 | 0.065465 |
| 1024 | 0.001 | 165 | 0.06314145 | 1 / 0 | 0.065461 |
| 2048 | 0.005 | 42 | 0.06315388 | 1 / 0 | 0.065534 |
| 2048 | 0.001 | 166 | 0.06315388 | 1 / 0 | 0.065529 |
| 2048 | 0.00025 | 641 | 0.06315388 | 1 / 0 | 0.065529 |
| 4096 | 0.005 | 42 | 0.06315815 | 1 / 0 | 0.065552 |
| 4096 | 0.001 | 166 | 0.06315815 | 1 / 0 | 0.065546 |
| 8192 | 0.005 | 42 | 0.06315921 | 1 / 0 | 0.065556 |

*Table 6b. The loop at $a=1.7$ ($p=1$, $\sigma=0.03$): fold $\alpha_{min}$ by $N$ and arc step $ds$ (maximal relative step of the pseudo-arclength continuation through the fold, up to arc length 0.08 on both sides; residuals $\le1.1\cdot10^{-11}$). The table values are read from `v2_check_a17/analyze_output.txt`; the point spacings quoted below are computed from the stored `arc_N*_ds*.json` [V]. $\alpha_{min}$ is the refined fold from which each arc starts, so it does not depend on $ds$ by construction; the arc tests the shape of $\alpha(s)$ around it.*

For every $N$ and $ds$ in Table 6b, $\alpha(s)$ has exactly one local minimum and no maximum, and $\alpha$ grows monotonically on both sides; $\alpha_{min}$ converges in $N$ and no second fold appears at $ds=0.005$, 0.001 or 0.00025 (the spacing of consecutive points in $n$ is at most 1.33, with a median of 0.42, 0.086 and 0.022 for $ds=0.005$, 0.001 and 0.00025 at $N=4096$ and 2048). The value 0.065556 is the value of $\alpha$ on the right branch at $M=77.50$ (0.065556 at $N=8192$, $ds=0.005$, last column), not a minimum. In the earlier r14 arc ($N=4096$, `audit/r11_branch_r14arc1.7N4.json`) the points 65–67 lie at $M=74.46$, 77.50 and 79.05 with $\alpha=0.065701$, 0.065550 and 0.073036, so consecutive points near the fold were 3.5 apart in $n$ (the fine arcs here never exceed 1.33), and the sample at $M=77.50$ appeared as a local minimum [V].

![Figure 8. Bifurcation diagram for $p=1$, $\sigma=0.03$, redrawn from the r10–r14 CSV files and updated with the $n$-turns and the edge of round v2 (the edge $a_e$ and the loops at $a=1.64$ and $1.7$).](assets_v3/r12_bifdiag_final_v3_en_layout.png)

*Figure 8. Bifurcation diagram for $p=1$, $\sigma=0.03$, redrawn from the r10–r14 CSV files and updated with the $n$-turns and the edge of round v2 (the edge $a_e$ and the loops at $a=1.64$ and $1.7$).*

![Figure 9. Left: $\alpha-\alpha_\infty$ against $M$ at $N=1024$ for $a=0.175$–0.25 (the region of the minimum of the window). Right: $\alpha(M)$ at $a=1.635$ (arc) and at $a=1.64$, 1.65, 1.7 (computed up to the turning point of $n$), $\sigma=0.03$.](assets_v2/r11_branches.png){width=100%}

*Figure 9. Left: $\alpha-\alpha_\infty$ against $M$ at $N=1024$ for $a=0.175$–0.25 (the region of the minimum of the window). Right: $\alpha(M)$ at $a=1.635$ (arc) and at $a=1.64$, 1.65, 1.7 (computed up to the turning point of $n$), $\sigma=0.03$.*

![Figure 10. Phase diagram for $p=1$, $\sigma=0.03$.](assets_v2/r10_phase.png)

*Figure 10. Phase diagram for $p=1$, $\sigma=0.03$.*

### 7.4 What happens to $\sin x$

The fold curve describes steady states; whether a given initial condition reaches them is a separate question. At $a=1.7$, $\sin x$ of amplitude 1 simply decays for $\alpha=15$, 1.0 and 0.3 ($M(100)=0.0197$), because the nonlinear viscosity never switches on. The boundary of this decay is $a_{\rm dec}=1.00\pm0.01$ (the symbol $a_d$ is avoided here because it denotes the transition value $0.386487938485\ldots$ between viscous and inviscid self-similar collapse in the linearly viscous gCLM of Lushnikov, Siegel, Silantyev and Ambrose [-@LushnikovSiegel2026]). For a start $A\sin x$ at $a=1.7$, the plateau is reached above $A_c=38.75\pm1.25$ ($\alpha=2$), $70\pm10$ ($\alpha=1.006$) and $A_c\in(80,150)$ ($\alpha=0.5$); at $\alpha=0.15$ no plateau was found up to $A=150$. These basin results were computed only at $N=1024$ and $T=20$.

### 7.5 Dependence on $\sigma$

We repeated the key structures of §7.3 at $\sigma=0.015$ and $0.0075$, with $N$ chosen so that $\sigma/dx\gtrsim10$ ($N=4096$ for $\sigma=0.015$, $N=8192$ for $\sigma=0.0075$; a second grid twice as coarse was used as a check). Table 7 gives the result.

| | $\sigma=0.03$ | $\sigma=0.015$ | $\sigma=0.0075$ |
|---|---|---|---|
| edge $a_e$ | 1.637862 ($\pm3\cdot10^{-6}$) | 1.72284 ($\pm3\cdot10^{-6}$) | 1.78567 ($\pm10^{-5}$) |
| $\alpha$ at the edge, $\alpha_e$ | 0.77607 ($\pm3\cdot10^{-5}$) | 0.48765 ($\pm10^{-5}$) | 0.2854 ($\pm10^{-4}$) |
| loop at $a=1.64$ | yes | no (one fold, $\alpha^*\approx1.4416$) | no ($\alpha^*\approx1.5889$) |
| folds at $a=0.06$ | 3 | 3 | 1 |
| window $\alpha_\infty-\alpha^*$ at $a=0.15$ | $7.14\cdot10^{-7}$ | $7.41\cdot10^{-7}$ | $7.98\cdot10^{-7}$ |
| window at $a=0.17$ | $6.64\cdot10^{-7}$ | $6.75\cdot10^{-7}$ | $7.74\cdot10^{-7}$ |
| window at $a=0.20$ | $2.11\cdot10^{-6}$ | $1.54\cdot10^{-6}$ | $1.19\cdot10^{-6}$ |

*Table 7. Dependence of the structures of §7.3 on $\sigma$ ($p=1$). The edge $a_e$ and its $\alpha_e$ are the maximum of the fold curve $a_{fold}(\alpha)$ (no square-root fit); the limits $N\to\infty$ are extrapolations over three grids, with a ratio of differences of 4.0 (second order). The earlier square-root fit gave $\alpha_e$ too low by $3\cdot10^{-4}$, $4.5\cdot10^{-3}$ and $6.9\cdot10^{-3}$ at $\sigma=0.03$, 0.015 and 0.0075. The values of $\alpha_e$, $\alpha^*$ and the windows are in absolute units of $\alpha$ at $\mathrm{crit}=10$, as in Table 6. The values of $\alpha^*$ at $a=1.64$ for $\sigma=0.015$ and 0.0075 (1.441641 and 1.588899) are the minima of $\alpha$ along the $n$-sweep at $N=4096$ on a logarithmic grid of 80 points in $n$, not refined (`sigma_stress_p1/results_summary.md`, `analyze_out.txt`).*

The topology of the picture survives: the S-shaped region with three folds and two stable branches, the smooth minimum of the window and the vertical edge all exist at every $\sigma$ tested, and the folds of the edge are nondegenerate at the points checked (smallest Jacobian eigenvalue $|\lambda_0|\le2\cdot10^{-13}$ at the edge points at $\sigma=0.03$ ($N=2048$), at seven points at $\sigma=0.015$ ($N=4096$) and at every edge point at $\sigma=0.0075$ ($N=4096$)); the eigenvalue was not tabulated for the other folds. Their positions change strongly. The edge moves to larger $a$ by 0.148 between $\sigma=0.03$ and $0.0075$ (by 0.085 and then by 0.063 per halving of $\sigma$), so no convergence is visible over the tested range of $\sigma$. At $\sigma=0.015$ the edge was computed for $N=2048$, 4096 and 8192 ($a_e=1.7228843$, 1.7228508 and 1.7228424, $\alpha_e=0.487543$, 0.487623 and 0.487643), and the fold curve was followed only for $\alpha\approx0.474$–0.502. The local coefficient $c$ in $\alpha^*\approx\alpha_e+c\sqrt{a_e-a}$ is about 2.55 at $\sigma=0.03$, 1.97 at $\sigma=0.015$ and 1.38 at $\sigma=0.0075$ (each with an uncertainty of about 15%, and dependent on the fitting window). The isolated loop at $a=1.64$ exists only at $\sigma=0.03$: at $\sigma=0.015$ and $0.0075$ the branch is an ordinary saddle-node curve with one fold. At $a=0.06$ the pair of folds $\alpha_L$ and $\alpha_U$ annihilates at $\sigma_c\approx0.0100$ (extrapolated, $0.01003\pm0.00005$), and the interval $[a_{c2},a_{c1}]$ moves below $a=0.06$: at $\sigma=0.0075$ the three folds still exist at $a=0.04$, 0.045 and 0.05, so $a_{c1}$ lies between 0.05 and 0.06 (the cusp points were not computed at $\sigma=0.0075$). The window at $a=0.15$ and 0.17 grows by 12% and 17% between $\sigma=0.03$ and 0.0075, and at $a=0.20$ it falls by 44%. The minimum of the window stays smooth and moves from $a\approx0.175$ to 0.18 and 0.185 (position known to $\pm0.005$), and its depth stays about $6\cdot10^{-7}$. Statements about $a=0.06$ lying in $[a_{c2},a_{c1}]$ and about an isolated loop at $a=1.64$ therefore hold only for $\sigma=0.03$.

### 7.6 Limits

- All of §7 except §7.5 is at $\sigma=0.03$; in $\sigma$ the fold was followed at $a=0.5$, and the edge, the loop at $a=1.64$, the folds at $a=0.06$ and the window at $a=0.15$–0.20 were repeated at $\sigma=0.015$ and $0.0075$ (§7.5). The limit $\sigma\to0$ is not reached: the edge $a_e$ keeps moving. The fold curve at $\sigma=0.015$ was followed only for $\alpha\approx0.474$–0.502 ($0.478$–$0.495$ at $N=8192$), $N=16384$ was not computed, and where the fold curve goes after it turns back (at $\alpha<0.26$ for $\sigma=0.0075$ and $\alpha<0.474$ for $\sigma=0.015$) was not traced.
- The region $a\le0.035$ is not resolved.
- The value at $a=1.6$ has no Richardson extrapolation. The edge $a_e$ converges to second order in $N$ at $\sigma=0.03$ (three grids, $N=2048$–8192).
- The curve $\alpha_{min}(a)$ and the disappearance of the loop for $a>1.7$ are open. The lower turning point of $n$ at $a=1.7$ converges in $N$ with a ratio of differences of only 2.5, the reason is not understood.
- The bifurcation diagram (Fig. 8) was redrawn on 17.11 from the r10–r14 CSV files without new runs (`r12_fig_v3.py`; in version 3 only the positions of three labels and of the inset were changed, `figscripts_v3/r12_fig_v3_layout.py`, no data changes) and updated in version 2 with the edge $a_e$ and the turning points of $n$ at $a=1.64$ and 1.7 from the calculations of version 2. The loops are drawn schematically as vertical segments from $\alpha_{min}$.
- Saddle-node and cusp catastrophes are textbook phenomena. What is new is their appearance in gCLM with power-law viscosity and the specific curve $\alpha^*(a)$.
- *Remark (a smoothed Hilbert symbol).* As a test of robustness, the Fourier symbol $-i\,\mathrm{sign}(k)$ of $H$ was replaced by $-i\,\mathrm{sign}(k)\,e^{-(k\ell)^2}$, consistently in $u_x=H(\omega)$ and in $u$, for $p=1$, $\sigma=0.03$. The fold at $a=0.5$ and the edge $a_e$ persist for every $\ell$ tested up to $\ell=1$ and in the limit in which $H$ acts only on the first mode ($e^{-(k\ell)^2}\to[k=1]$), and the discriminant $AC-B^2$ of the Lyapunov–Schmidt reduction at the edge stays negative (between about $-0.65$ and $-0.17$), so the edge remains a simple bifurcation point rather than an isola center (with $A=\psi\cdot F_{bb}[v,v]$, $B=\psi\cdot(F_{b\alpha}v+F_{bb}[v,w])$, $C=\psi\cdot(2F_{b\alpha}w+F_{bb}[w,w])$, $w=-J^+F_\alpha$, and $v$, $\psi$ the right and left null vectors of the Jacobian). The values move: at $N=2048$ the fold $\alpha^*(0.5)$ changes by $+0.38\%$ at $\ell=0.03$, $+3.6\%$ at $\ell=0.1$, reaches a maximum of $+16.3\%$ near $\ell=0.4$ and falls by $39.9\%$ at $\ell=1$ ($+65.3\%$ in the first-mode limit); the edge $a_e$ moves from $1.637875$ ($\ell=0$) to $1.709086$ ($\ell=0.1$) and $1.824328$ ($\ell=1$), $1.824777$ in the first-mode limit. Two independent implementations agree on the fold and the edge for $\ell=0.1$ and for the first-mode limit, on both grids $N=1024$ and $2048$, to within $4\cdot10^{-7}$. Only stationary branches and their folds were computed; the dynamics from $\sin x$ was not. If the first-mode limit is instead read as a literal one-mode Galerkin projection (the solution restricted to $B\sin x$), there is no fold.

## 8. How the study developed

We record the history because several of our early results were wrong. Showing how they were found and corrected says more about the reliability of the final numbers than the numbers alone. The study was led by the author in a long conversation with an AI assistant; the computations were done by a second AI assistant (Grok Bot). The external audits mentioned below were also produced by AI systems (DeepSeek, Gemini, Grok AI), not by human referees.

### 8.1 Timeline

- **19–20 September 2026.** The idea started from a Burgers equation with a threshold viscosity. On 20.09 it was moved to the De Gregorio / generalized CLM model, following a model proposal from Gemini.
- **Round 1, 24–25.09.** First question: does threshold viscosity stop blow-up? Three early results were annulled within two days (§8.2).
- **Round 2, 26.09.** Time step near the threshold, $\alpha_c(a)$, $N=4096$, small $a$, the exponent $\gamma$. The same day a critical second audit concluded that the work was "not ready for publication" and listed five corrections.
- **Rounds r3–r8, 28.09–14.10.** The main calculations: the law over $\mathrm{crit}$, $\nu_0$ and $\delta$; Newton solutions and the spectrum; nonlinear stability; $p=1.5$; an independent scheme; the fold for $p=1$; the derivation and measurement of $\beta$; the bibliography.
- **Rounds r9–r14, 14.10–22.10.** Bifurcations for $p=1$: Richardson extrapolation of the fold curve, the two cusp points, the minimum of the window, the edge $a_e$, the loop, and the basin of $\sin x$.
- **November 2026.** The report was checked line by line against the files and the saved summaries, and every number in this paper was traced to a file. From 26 November to 2 December 2026 further calculations were made for the second version: a $\sigma$-stress test of the $p=1$ picture, an independent finite-difference scheme for $p=1$, refined turning points and edges at $N$ up to 8192, control runs of the $p=2$ stability test, and a fine-step check of the fold of the loop at $a=1.7$.

From round r3 on, each round began with a written prediction file. There are 25 such files (`*_prediction.txt`, r3–r14). The four folders of the November–December 2026 checks (`v2_numerics`, `sigma_stress_p1`, `p1_independent`, `stability_p2_control`) hold five more prediction files, partly not blind; the fine-step check of the fold at $a=1.7$ (`v2_check_a17`) has none, because it was a check and not a new measurement. Rounds 1 and 2 and the first r3 table have none.

### 8.2 Key corrections

The full list of corrections is kept in the method folder of the archive. The ones that changed the results are these.

1. **The 2/3 filter was applied only to the input.** High harmonics accumulated, holding 99.98% of the energy by $t=10$, and produced a false blow-up. With the filter on both input and output a plateau near $\mathrm{crit}$ appeared (round 1).
2. **The viscous term was written as $\nu\,\omega_{xx}$**, not in divergence form. This gave a false suppression: at $a=0$, $\alpha=0.02$ a plateau near 10.2, whereas the divergence form blows up at $t=2.26$. The claim "$\alpha\ge0.02$ is a physical threshold" was withdrawn (round 1).
3. **"For $p=1$ blow-up is not stopped."** It is stopped above a threshold. The plateau at the threshold is finite (453.35), and the exponent $\gamma$ does not exist (round 2).
4. **The scaling laws were first presented as findings.** Most of them follow directly from the exact scale invariance of the model, which is a dimensional argument, not a discovery (second audit, 26.09). The paper now derives them in §2.
5. **The bisection threshold is not the saddle-node.** It measures $\alpha_\infty$, the limit of the upper branch; the fold $\alpha^*$ lies slightly below (r3, r8).
6. **$\beta$ and the cusp.** An early $\beta\approx0.324$ was computed without normalizing by $M$; the correct value is 0.3318 (fit down to $\sigma=0.001875$; 0.3309 over the range of Table 4 in §5). The prediction $\beta=1/2$ for $p=1$ on the lower branch failed (r4); r5–r6 traced this to the switch zone and found $\beta=0.498$ on the supercritical branch.
7. **The minimum of the window.** In r10 it was declared an artifact of switching between fold families, and a "disappearance of the fold at $a=0.19$" was reported. In r11 both were withdrawn: the minimum is smooth, and the disappearance was a failure of the secant continuation.

A wording correction belongs here too. A literature review called the 1/3 cusp and the saddle-node "apparently new". After the Grok AI audit this was withdrawn: both phenomena are standard, and only their appearance in this model and the constants are new.

### 8.3 Who found the errors

Honesty requires a mixed answer. Corrections 2 and 4 and the novelty wording came from external audits: the non-divergent form from the "report audit" of round 1, the scale invariance from the second audit of 26.09, and the novelty point from the Grok AI audit. Corrections 3 and 5–7 came from later rounds, mostly when a written prediction failed. There was no external audit after 26.09, so everything from r3 to r14 was checked only by our own prediction protocol and by independent internal tests (§2.5).

Several predictions failed outright, which we count as evidence that the protocol worked:

- $g=-4.73$ was predicted, and $-5.2175$ was measured (about 9% off);
- the unstable start was expected near $M\sim10^5$; it is $M_u\approx1137$, and the roles of the two starts were reversed (r3bi);
- the window at $a=0.05$ came out 9 times larger than predicted (r9);
- all three predictions for $\sin x$ at $a=1.7$ missed, because $|\omega|$ stays below $\mathrm{crit}$ (r12).

We made mistakes and corrected them. The corrected values are the ones used throughout this paper; the original wrong values are kept in the archive with their sources.

The full list of 27 open items with sources is in open_questions.

## 9. Limitations and open questions

### 9.1 Scope

- **A one-dimensional model.** gCLM is a 1D model of vortex stretching, not the 3D Navier–Stokes equations. All results are numerical; none is a theorem.
- **A regularized model.** Every computation includes $\nu_0$, the $\tanh$ switch of width $\delta$, and the smoothing $|\omega|_\sigma$. The pure model $\nu=\kappa\,\omega^2$ without these was never computed directly. All $\sigma\to0$ limits (for example $\hat c(0.5;0)=0.5844$) are extrapolations.
- **Ranges.** For $p=2$, $0.05\le a\le0.9$; the independence of $\alpha$ was checked directly at $a=0.05$–0.2 and $a=0.5$ only. For $p=1.5$, only $a=0.5$. The exponent $\beta$ and the linear stability analysis were obtained only at $a=0.5$.
- **No external review after 26.09.** Rounds r3–r14 were checked only by our own prediction files and internal tests (§8.3).

### 9.2 The threshold for $p=1$

- All thresholds for $p=1$ are thresholds of the regularized scheme at $\sigma=0.03$. They depend on $\sigma$: at $a=0.5$ the fold $\alpha^*$ moves from 3.5470 to 3.6227 ($\alpha^*/\mathrm{crit}$ from 0.35470 to 0.36227) as $\sigma\to0.00375$, and the edge $a_e$ moves from 1.637862 to 1.78567 as $\sigma$ goes from 0.03 to 0.0075 (§7.5). The fold curve was followed in $\sigma$ only at these points and at $a=0.06$, 0.15, 0.17, 0.20 and 1.64.
- For $p=1$ an alternative scheme (FD4) was run only for the fold at $a=0.5$ and the loop minimum at $a=1.64$ (§2.5), in discretization only and from a pseudo-spectral starting profile. All other $p=1$ results rest on the pseudo-spectral code alone.
- Open questions:
  - $a\le0.035$ is not resolved. There the inner scale is only 2–5 grid cells, and a "plateau" may be held by grid dissipation.
  - Where the fold curve goes beyond $a_e$.
  - The curve $\alpha_{min}(a)$ and the disappearance of the loop for $a>1.7$.
  - The basin boundary $A_c(\alpha)$, computed on one grid and for one type of initial data.
  - The dynamics around $\alpha_\infty$ (starts at 30× and 100× the plateau): the sign of the drift is confirmed, its rate is not.
  - Whether the saddle-node is simple at $a=0.6$ and $0.85$ was not rechecked after a flag in r4.

### 9.3 The cusp

- There is no proof of $\beta=1/(p+1)$. The derivation in §5 is a heuristic based on a constant flux $q=\nu\,\omega_x\neq0$ through the zero of $\omega$.
- Logarithmic corrections and the contribution of the $\tanh$ switch are not included in that derivation.
- The intermediate regime $2\lesssim|\omega|_\sigma/\mathrm{crit}\lesssim10$ was not tested.

### 9.4 Other open items

- Nonlinear stability for $p=2$ is not complete for perturbation types D, E and C (§6.2): E was run only to $T\approx0.04$; D and C at $\varepsilon=0.1$ were run to $T=5$ and return to the plateau with a residual shape error of $7.8\cdot10^{-6}$ and $9.3\cdot10^{-6}$, but the shift has not yet pinned to a grid node, and full relaxation to $10^{-8}$ would need $T\approx60$–100. The unperturbed plateau was integrated to $T=20$ at $CW=0.05$ and $0.005$ ($N=2048$): the drift of $\max|\omega|/M$ is $-2.6\cdot10^{-10}$ in both runs ($-1.1\cdot10^{-9}$ at $T=60$ for $CW=0.05$), and the zero of $\omega$ slides by $4.1\cdot10^{-9}$ at $T=20$ (the same to 1% for both $CW$). The slide does not saturate: it reaches $1.7\cdot10^{-8}$ at $T=60$, and its speed levels off at $3.4\cdot10^{-10}$ per unit time, with the rate $0.111$ close to the lattice-mode eigenvalue $|\lambda|=0.1117$. The cause is not established. The stationary residual $\max|\mathrm{RHS}|/M$ grows from $9.5\cdot10^{-10}$ to $3.5\cdot10^{-8}$ at $CW=0.05$ (to $4.1\cdot10^{-8}$ at $T=60$), but stays below $1.005\cdot10^{-8}$ at $CW=0.005$ up to $T=20$, so the growth is mostly a time-step effect. (The residual criterion of these control runs was $\le10^{-8}$: at $CW=0.005$ it holds until $t\approx19.3$ and is exceeded by 0.5% only after that, so it is formally missed, but only just; $1.005\cdot10^{-8}$ is the maximum over $T=20$.)
- The cause of the non-monotone dependence of the threshold coefficient $D_{\rm thr}$ on $\delta/\mathrm{crit}$. The data exist; an explanation does not.
- $g(\sigma\to0)\approx-5.5$ is an extrapolation from two values of $\sigma$, without an error estimate.
- The Hilbert transform was checked by quadrature (§2.5), but that check uses the same periodic discretization. A truly independent check (another operator or another code) was not done.
- Around $a_c=0.689$, the $p=1$ fold was continued with $\Delta a=0.001$ on one grid only ($N=1024$); the scan itself was not repeated on another grid. At four values of $a$ (0.65, 0.689, 0.7 and 0.8) the fold was computed in an earlier round (r9) at $N=1024$, 2048 and 4096 with Richardson extrapolation (ratio of successive differences 4.001): the extrapolation shifts $\alpha^*$ (in units with $\mathrm{crit}=10$) by $-6.05$, $-6.19$, $-6.23$ and $-6.65\cdot10^{-5}$ respectively, so the $N$-error at these points is smooth in $a$. Refined $\hat c(a)$ at $a=0.15$ and $0.2$ for $p=2$ is still open.

### 9.5 Novelty

Our search found no analogue of these results, but this is not a confirmation of novelty. The three literature reviews (26.09) were done by AI systems, and the second audit notes that no targeted search was made. The phenomena themselves are standard: the cusp $1/(p+1)$ has the structure of the porous-medium equation [@Vazquez2006], and saddle-node and cusp catastrophes are textbook bifurcations. What we claim as new is only their appearance in gCLM with power-law viscosity, and the specific constants $\hat c(a;\sigma)$ and $\hat c(a;0)$. Expert review is needed to decide even that.

## 10. Reproducibility

### 10.1 Environment

Python 3.13.5, numpy 2.5.4, scipy 1.18.1, matplotlib 3.11.2. The shared virtual environment was lost on 15.10; later runs used `venv_r3s`, and figures were drawn in `venv_plot`. Round r9 added a reproducibility script: `r9_reproduce.py` recomputes five key numbers in about 95 s from stored initial guesses (§2.5).

### 10.2 Scripts

The time-stepping code evolved as `clm_v5.py` → `clm_v6.py` → `clm_v6x.py` (round 2) → `clm_v6d.py` (r3 onwards).

| purpose | scripts |
|---|---|
| time stepping | `clm_v3.py`, `clm_v5.py`, `clm_v6.py`, `clm_v6x.py`, `clm_v6z.py`, `clm_v6d.py` |
| Newton and spectrum | `r3_newton.py`, `r3n3_lin.py` |
| independent scheme | `r3alt_core.py` |
| folds and continuation | `r6_fold2.py`, `r9_fold.py`, `r10_branch.py`, `r11_branch.py`, `r13_*.py` |
| reproduction and figures | `r9_reproduce.py`, `r12_fig_v2.py`, `r12_fig_v3.py` |
| independent FD4 scheme for $p=1$, turning points | `p1_independent/` (`fd4_fold.py`, `fd4_loop.py`, `loop_arc.py`, `nturn_fix.py`) |
| turning points and the edge by exact conditions | `v2_numerics/` (`nturn.py`, `edge.py`) |
| $\sigma$-stress test | `sigma_stress_p1/` (`sbr.py`, `sfold.py`, `sedge.py`, `nsweep.py`) |
| control runs of $p=2$ stability | `stability_p2_control/` |
| fine arc through the fold at $a=1.7$ | `v2_check_a17/fold_arc.py` |

*Table 8. Main scripts.*

All of them are in the working directory of the computing machine. Since 17.11 the archive contains them as well: `export/scripts/` and the method folder of the vault hold the time-stepping codes (`clm_v2`–`clm_v6d`, including `clm_v6n`, `clm_v6x`, `clm_v6y`, `clm_v6z`) and all scripts of rounds r3–r13 (129 files), together with the analysis and plotting scripts of round 2. No separate scripts for round r14 were found on the machine. All scripts named in the first five rows of Table 8 are in `export/scripts/` (checked on 2 December 2026). The scripts of the five rows added in version 2 (the last five rows of Table 8) are only in the working directory, in their own folders; they are not in `export/scripts/` and not in the method folder of the vault.

### 10.3 Data and summaries

- Summaries: `export/01_final_summary.txt`, `export/02_second_audit.txt`, `audit/r3_summary_v10.md` and `.csv`, `audit/r4_…r14_summary_ru.txt`.
- Tables: `audit/csv/` with 100 CSV files (86 exported tables, a copy of `r3_summary_v10.csv`, 13 convergence tables), a README and a manifest.
- Bifurcation data: `audit/r12_bifdiag_final.csv`, `r10_phase.csv`, `r13_results.csv`, `r14_results.csv`.
- Predictions: 25 files `audit/*_prediction.txt` (r3–r14), each written before its round, and five files `prediction*.txt` in `v2_numerics/`, `sigma_stress_p1/`, `p1_independent/` and `stability_p2_control/` for the checks of November–December 2026 (partly not blind).
- Bibliography: `refs.bib`, 35 entries (30 from version 2 and 5 added in version 3), DOIs checked through Crossref, arXiv entries through the arXiv API.
- Figures 2 and 7 are copies of the original output. Figure 8 was redrawn from the CSV files (`r12_fig_v3.py`) and updated in version 2. Figures 1, 3–6, 9 and 10 were redrawn in version 2 from the original data with English labels, with the original plotting scripts (copies with translated text in `NavSt_v2/figscripts/`); no data were recalculated.

### 10.4 What a reader needs to reproduce the main results

- The law $M\alpha/\mathrm{crit}^2=\hat c$ for $p=2$: `clm_v6d.py` with $a$, $\alpha$, $\sigma$, $N$ as in §3, then Richardson extrapolation in $NM$.
- The fold for $p=1$: `r9_fold.py` (bordered Newton) at $\sigma=0.03$, $N=1024/2048/4096$.
- The exponent $\beta$: the slope of $\max|\omega_x|/M$ against $\sigma$ (§5).

All scripts for these three items are in the archive. `r9_reproduce.py` starts from stored initial guesses; whether every data file the scripts read is in the archive has not been checked.
