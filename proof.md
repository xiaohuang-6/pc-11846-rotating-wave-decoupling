# PC-11846 Technical Audit & Numerical Study

## 1. Problem Scope and Relationship to Prior Work

`PC-11846` asks whether, for statistically homogeneous incompressible rotating Navier–Stokes turbulence in $[0, L_h]^2 \times [0, L_z]$ driven only by 3D inertial-wave modes ($k_z \neq 0$) around fixed $k_f$ with mean energy injection rate $\epsilon$, high forcing Reynolds number $\mathrm{Re}_f = \epsilon^{1/3} k_f^{-4/3}/\nu \gg 1$, and large-scale friction preventing a domain-scale condensate, the normalized steady-state nonlinear energy transfer from 3D wave modes into the slow manifold—either the $k_z = 0$ plane or $\lim_{\delta \to 0^+} \lim_{L_h,L_z \to \infty}$ into the wedge $|k_z|/|k| \le \delta$—must vanish as $\mathrm{Ro}_f = \epsilon^{1/3} k_f^{2/3}/\Omega \to 0$ taken *after* $L_h, L_z \to \infty$.

**Accepted prior submission (`#4978`).** Issue [`#4978`](https://github.com/OpenRSI-Foundation/physics-commons/issues/4978) (Qian & Yu, negative result) answered the *necessity* question under the stated quantitative assumptions by constructing exact unsteady wave-only forced random-phase solutions with strictly positive limiting transfer in both definitions; its notes explicitly caution that the bounded forcing may concentrate angularly as $\Omega$ grows and that it does not decide generic turbulence under a prescribed fixed forcing law.

**This work (strictly scoped partial result).** We audit the `PC-11846` benchmark simulation suite (512 runs, fixed isotropic wave-only shell forcing $|k - k_f| \le 0.55$, $k_z \neq 0$, linear drag $\alpha = 0.2$ on $|k| < k_f/2$), identify and fix its numerical integration and diagnostic defects, and execute 64 new production runs (plus 14 parity/ablation runs) spanning DNS-resolved matched-$k_{\max}$ box enlargement ($L/(2\pi) \in \{1.0, 1.5, 2.0\}$) at $\mathrm{Re}_f = 5.20, k_f = 3$ and under-resolved truncated-Galerkin runs at $\mathrm{Re}_f \in \{12.13, 29.47\}$ ($k_f \in \{3, 5\}$) across $\mathrm{Ro}_f$ down to $0.0328$.

**Comparison with closest earlier rotating-turbulence studies.**
- **Bourouiba & Bartello (2007):** Using numerical simulations of *decaying* homogeneous rotating turbulence in two finite periodic domains (testing sampling of near-resonant interactions), they identified large-, intermediate-, and small-$\mathrm{Ro}$ regimes and reported a non-monotonic $\mathrm{Ro}$ dependence (robust across both domain sizes) with positive 3D-to-2D (wave-to-vortex) transfer peaking near $\mathrm{Ro} \approx 0.2$, alongside maximal vertical-vorticity skewness favoring cyclones. Our Suite B runs examine *forced* flow with large-scale drag (noting $\mathrm{Ro}_f$ and decaying $\mathrm{Ro}$ definitions differ) and likewise exhibit a non-monotonic transfer peak (`Ro_f = 0.262` at $\mathrm{Re}_f = 12.13$ and `Ro_f = 0.092` at $\mathrm{Re}_f = 29.47$), whereas DNS-resolved Suite A at lower $\mathrm{Re}_f = 5.20$ decays monotonically with rotation (`Ro_f^{1.7249}` at `box = 1.0`, `Ro_f^{1.6542}` at `box = 1.5`).
- **Bourouiba, Straub & Waite (2012):** Investigating wave-to-vortex transfers in the intermediate-$\mathrm{Ro}$ regime without directly forcing the 2D columnar modes, they computed scale-resolved transfers showing that growth of the steep 2D spectrum is dominated by direct non-local transfer from small-frequency, small-horizontal-scale 3D waves to large-horizontal-scale 2D columnar vortices (robust to resolution and forcing-scale changes). Like their setup, our forcing excludes $k_z = 0$ entirely (and excludes the $\delta = 0.10$ wedge in Suite A), so slow-mode growth arises solely from nonlinear wave-to-vortex transfer. We do not compute scale-by-scale or triad transfer spectra; instead, we provide exact RK3-integrated cumulative subspace budgets (`k_z = 0`, 2D3C $u_h$/$u_z$, and wedges $|k_z|/|k| \le \delta$) and verify a `5x` drag-control test at $\mathrm{Re}_f = 12.13$.
- **Pestana & Hickel (2019; arXiv:1811.01034):** Using DNS of rotating turbulence under 3D isotropic random forcing uncorrelated with the velocity field across large-aspect-ratio domains and a wide range of rotation rates, they showed that the transition between a split and a forward kinetic energy cascade depends jointly on $\mathrm{Ro}$ (control parameter at fixed geometry) and the product of domain size along the rotation axis and forcing wavenumber ($L_z k_f$, controlling the inverse-cascade fraction at fixed $\mathrm{Ro}$). Our simulations cover a much smaller cubic domain range ($L/(2\pi) \in \{1.0, 1.5, 2.0\}$, $L_z k_f/(2\pi) \in \{3, 4.5, 6\}$ in Suite A and $\{5, 7.5\}$ in Suite B) and do not map their transition boundary.

**What this work adds specifically for `PC-11846`:** (i) a complete 512-run archive audit exposing equal-$n$ $k_{\max}$-confounding, under-resolution, non-stationarity, and negative cumulative budget drift; (ii) the verified RK3 + exact Rodrigues Coriolis integrating-factor solver fix (`data/solve_fixed.cpp.gz`), 4-way $n = 48$ error-cancellation ablation, and exact $n = 72$ archive parity; (iii) strictly wave-only ($k_z \neq 0$) forcing with exact RK3-integrated $k_z = 0$ and slow-mode wedge budgets plus explicit $k_{\min}$ condensate/drag-control diagnostics; and (iv) matched-$k_{\max}$ isotropic box-enlargement comparisons separating the archive's $k_{\max}$-confounding artifact from finite-box transfer differences (and quantifying discrete wedge-coverage and transience caveats).

**Shared `fam00` solver lineage.** Original `data/solve.cpp.gz` (uncompressed SHA-256 `098afe8ab631060429218c6ac3f72334049adcb5c4e5c5eba13a129b857e1698`, 14,881 bytes) is byte-identical to the shared `fam00` pseudospectral solver audited in `PC-10640` (`#7319`), `PC-7947` (`#7332`), `PC-12231` (`#7333`), `PC-11217` (`#7342`), and `PC-6740` (`#7347`).

---

## 2. Audit of All 512 Original `PC-11846` Runs

All 4 shards (`orig_results_0..3.json.gz`, 128 runs each, 32 paired realizations per `(case, n)`) completed with `failed = 0`, `reached_target = true`, and `div_max <= 8.90e-15`. In `solve.cpp`, the `pc == 11846` branch fixes $k_f = 5$, $\nu = 0.0025$, $\epsilon = 0.25$ ($\mathrm{Re}_f = 29.47$), linear drag $\alpha = 0.2$ on $|k| < 2.5$, $T = 19$ (28 samples), `box_over_2pi` $\in \{1.0, 1.5\}$, and $f = 2\Omega \in \{2, 5, 10, 20\}$ ($\mathrm{Ro}_f = \epsilon^{1/3}k_f^{2/3}/\Omega \in \{1.842, 0.737, 0.368, 0.184\}$).

Steady-window metrics (samples 14–27, $t \in [9.5, 19.0]$; `vis_rate`, `drag_rate`, `dEk_dt` computed over $[t_{13}, t_{27}]$; $k_\eta = (\text{vis\_rate}/\nu^3)^{1/4}$; $k_{\max} = (\lfloor n/3 \rfloor - 1)/\text{box}$):

| `(case, n)` | box | $2\Omega$ | $\mathrm{Ro}_f$ | $k_{\max}$ | $dt_{\text{avg}}$ | $E_k$ | $E_{k_z=0}/E_k$ | $T_{k_z=0}/\epsilon \pm \text{SE}$ | $\dot{E}_k$ | `budg_err` (`% in`) | neg | $k_{\max}/k_\eta$ | `tail_k2E` | `bin/vis` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| (0, 72) | 1.0 | 2 | 1.842 | 23.00 | 0.01103 | 0.446 | 5.2% | 0.0340±0.0005 | +0.0000 | -0.00092 (-0.019%) | 32/32 | 0.364 | 0.4903 | 0.9937 |
| (0, 96) | 1.0 | 2 | 1.842 | 31.00 | 0.00829 | 0.455 | 5.4% | 0.0361±0.0005 | -0.0002 | -0.00015 (-0.003%) | 32/32 | 0.491 | 0.3245 | 0.9938 |
| (1, 72) | 1.0 | 5 | 0.737 | 23.00 | 0.00971 | 0.500 | 7.0% | 0.0449±0.0010 | +0.0008 | -0.00125 (-0.026%) | 32/32 | 0.365 | 0.4613 | 0.9937 |
| (1, 96) | 1.0 | 5 | 0.737 | 31.00 | 0.00735 | 0.509 | 7.7% | 0.0493±0.0009 | -0.0002 | -0.00047 (-0.010%) | 32/32 | 0.491 | 0.3080 | 0.9930 |
| (2, 72) | 1.0 | 10 | 0.368 | 23.00 | 0.00817 | 0.634 | 22.3% | 0.1414±0.0023 | +0.0080 | -0.00245 (-0.052%) | 32/32 | 0.370 | 0.3892 | 0.9921 |
| (2, 96) | 1.0 | 10 | 0.368 | 31.00 | 0.00622 | 0.651 | 25.2% | 0.1605±0.0022 | +0.0079 | -0.00109 (-0.023%) | 32/32 | 0.501 | 0.2510 | 0.9914 |
| (3, 72) | 1.0 | 20 | 0.184 | 23.00 | 0.00643 | 0.858 | 43.8% | 0.3175±0.0034 | +0.0148 | -0.00859 (-0.180%) | 32/32 | 0.380 | 0.2790 | 0.9896 |
| (3, 96) | 1.0 | 20 | 0.184 | 31.00 | 0.00500 | 0.887 | 47.2% | 0.3436±0.0047 | +0.0165 | -0.00393 (-0.083%) | 32/32 | 0.515 | 0.1632 | 0.9889 |
| (4, 72) | 1.5 | 2 | 1.842 | 15.33 | 0.01507 | 0.459 | 2.9% | 0.0217±0.0002 | +0.0003 | -0.00004 (-0.001%) | 24/32 | 0.243 | 0.6867 | 0.9977 |
| (4, 96) | 1.5 | 2 | 1.842 | 20.67 | 0.01176 | 0.443 | 3.3% | 0.0220±0.0002 | -0.0001 | -0.00071 (-0.015%) | 32/32 | 0.328 | 0.5606 | 0.9973 |
| (5, 72) | 1.5 | 5 | 0.737 | 15.33 | 0.01330 | 0.513 | 3.7% | 0.0266±0.0004 | +0.0000 | -0.00099 (-0.021%) | 32/32 | 0.243 | 0.6483 | 0.9972 |
| (5, 96) | 1.5 | 5 | 0.737 | 20.67 | 0.01035 | 0.497 | 4.6% | 0.0292±0.0003 | -0.0002 | -0.00107 (-0.023%) | 32/32 | 0.328 | 0.5260 | 0.9969 |
| (6, 72) | 1.5 | 10 | 0.368 | 15.33 | 0.01115 | 0.617 | 9.9% | 0.0627±0.0008 | +0.0026 | -0.00423 (-0.089%) | 32/32 | 0.244 | 0.5768 | 0.9960 |
| (6, 96) | 1.5 | 10 | 0.368 | 20.67 | 0.00870 | 0.611 | 14.8% | 0.0901±0.0010 | +0.0044 | -0.00246 (-0.052%) | 32/32 | 0.331 | 0.4562 | 0.9948 |
| (7, 72) | 1.5 | 20 | 0.184 | 15.33 | 0.00881 | 0.791 | 26.5% | 0.1902±0.0015 | +0.0082 | -0.02023 (-0.426%) | 32/32 | 0.249 | 0.4695 | 0.9928 |
| (7, 96) | 1.5 | 20 | 0.184 | 20.67 | 0.00693 | 0.814 | 35.5% | 0.2591±0.0018 | +0.0123 | -0.01016 (-0.214%) | 32/32 | 0.340 | 0.3434 | 0.9924 |

**Four archive defects diagnosed:**
1. **Severe under-resolution (`0/16` groups resolved):** Every group has $k_{\max}/k_\eta \in [0.243, 0.515]$ and `tail_k2E` $\in [16.3\%, 68.7\%]$. Comparing `box = 1.0` and `box = 1.5` at equal `n` cuts physical $k_{\max}$ by $1.5\times$, biasing `T_to_kz0/eps` sharply downward at `box = 1.5` (e.g., `+36.2%` jump in `case 7` from `n = 72 -> 96` alone, `+43.7%` in `case 6`).
2. **Non-stationarity at $2\Omega \ge 10$:** While $2\Omega = 2, 5$ equilibrate by $t \approx 9.5$ ($|\dot{E}_k| \le 0.0008$), $2\Omega = 10$ and $20$ remain in transient growth at $T = 19$ ($\dot{E}_k = +0.0165$, $6.6\%$ of $\epsilon$, in `(3, 96)`; $E_{k_z=0}$ rises $0.2916 \to 0.5050$ over $t \in [9.5, 19.0]$).
3. **Negative energy-budget drift (`504/512` runs):** Cumulative `budget_error` is strictly negative in 32/32 runs across 15/16 groups, reaching `-0.02023` mean (`-0.02080` worst, `-0.439%` of input) in `(7, 72)` — **2.0x** larger than `(7, 96)` (`-0.01016`), matching $(dt_{72}/dt_{96})^3 = (0.00881/0.00693)^3 = 2.05$ from $O(\omega^4 dt^3)$ explicit RK3 wave damping (Section 3).
4. **Missing problem-statement diagnostics:** Original `solve.cpp` omits the slow-mode wedge $|k_z|/|k| \le \delta$, cumulative RK3 subspace budgets (`cum_T_kz0`, `cum_vis_kz0`, `cum_drag_kz0`), 2D3C decomposition (`u_h` vs `u_z` in $k_z = 0$), condensate monitor `E_kz0_kmin`, and exact unbinned Parseval dissipation `eps_nu_k` (note zero lattice modes sit on the `|k| = kf - 0.6 = 4.4` boundary between `trueLow` `<` and `islow` `<=` for `box in {1.0, 1.5}`).

Note on mode geometry at `kf = 5`: `box = 1.0` has 338 wave modes in the forcing shell (`80` modes in drag band, `20` in $k_z = 0$); `box = 1.5` has 1,148 wave modes (`250` in drag band, `44` in $k_z = 0$).

---

## 3. Bugs Fixed and Exact Verification (`data/solve_fixed.cpp.gz`)

1. **Shared `fam00` `O(dt)` forward-Euler dissipation integral:** Original `solve.cpp` updates `vis` and `fric` only at `stage == 0` with forward Euler while stepping the velocity with 3-stage Williamson RK3 (Williamson 1980). `solve_fixed.cpp` integrates global `vis`, `fric` and all subspace budgets (`kz0`, `kz0_h`, `kz0_z`, `wave`, and 7 wedges $\delta \in \{0, 0.05, 0.10, 0.15, 0.20, 0.30, 0.40\}$) with matching 3rd-order Williamson RK3, providing continuous time-averaged transfer $\langle T \rangle = \Delta(\text{cum\_T})/\Delta t$ across every RK step.
2. **Exact Coriolis integrating factor (`--coriolis=if`):** In the solenoidal subspace $\mathbf{k}\cdot\hat{\mathbf{u}}_{\mathbf{k}} = 0$, the projected Coriolis operator satisfies
   $$L\hat{\mathbf{u}}_{\mathbf{k}} = P(-2\boldsymbol{\Omega}\times\hat{\mathbf{u}}_{\mathbf{k}}) = -\omega_{\mathbf{k}}\,(\hat{\mathbf{k}}\times\hat{\mathbf{u}}_{\mathbf{k}}), \qquad \omega_{\mathbf{k}} = \frac{2\Omega k_z}{|\mathbf{k}|}.$$
   Explicit 3-stage RK3 has imaginary-axis amplification factor
   $$|R(i\omega dt)|^2 = \left|1 + i\theta - \frac{\theta^2}{2} - \frac{i\theta^3}{6}\right|^2 = 1 - \frac{\theta^4}{12} + \frac{\theta^6}{36}, \qquad \theta = \omega dt,$$
   draining modal inertial-wave energy at $O(\omega^4 dt^3)$. Replacing explicit Coriolis with the exact Rodrigues rotation
   $$\exp(L\tau)\hat{\mathbf{u}}_{\mathbf{k}} = \cos(\omega_{\mathbf{k}}\tau)\,\hat{\mathbf{u}}_{\mathbf{k}} - \sin(\omega_{\mathbf{k}}\tau)\,(\hat{\mathbf{k}}\times\hat{\mathbf{u}}_{\mathbf{k}})$$
   across Williamson RK3 stage increments $\Delta\tau = (\tfrac{1}{3}, \tfrac{5}{12}, \tfrac{1}{4})\,dt$ preserves reality symmetry, incompressibility, modal energy, and exact linear inertial-wave dispersion to machine precision.
3. **Exact unbinned Parseval dissipation:** `eps_nu_k` $= \nu \sum_{\mathbf{k}} w_{\mathbf{k}} |\mathbf{k}|^2 |\hat{\mathbf{u}}_{\mathbf{k}}|^2$ is cross-checked against real-space $\langle 2\nu S_{ij}S_{ij} \rangle$ (`8.78e-16` in selftest; `< 1e-12` in all 64 production runs).

### Selftest (`data/selftest_output.txt`, `SELFTEST_PASS=1`)
- Ideal Euler `dt -> dt/2`: `ratio = 7.985x` ($O(dt^3)$).
- Linear helical inertial wave (`k = (1, 2, 3), 2*Omega = 20, T = 10`):
  - Exact IF (`dt = 0.05`): `amp_err = 2.18e-14`, `phase_err = 2.02e-14`, `div = 3.85e-16`.
  - Explicit RK3 (`dt = 0.05`): `amp_err = 0.9958571651` == analytic theory `0.9958571651` (destroys 99.59% of wave energy).
  - Explicit RK3 (`dt = 0.025`): `amp_err = 0.5576602930` == analytic theory `0.5576602930`.
- Nonlinear convergence `IF` vs `RK3` state difference (`dt = 0.01 -> 0.005 -> 0.0025`): `ratio(2/4) = 8.047x`.
- `parseval_eps_err = 8.78e-16`, `div_max = 1.98e-16`, `herm_max = 3.20e-18`.

### 4-Way `n = 48` Deterministic Ablation (`2*Omega = 20, nu = 0.015, eps = 0, T = 2.0`)

| Configuration | `budg_err` (`dt = 0.01`) | `budg_err` (`dt = 0.005`) | `|b1|/|b2|` | Scaling / diagnosis |
|---|---:|---:|---:|---|
| `IF + RK3` (fully fixed) | `-1.20001e-05` | `-1.50168e-06` | `7.991x` | Exact $O(dt^3)$ (`kz0_b: -1.10e-6 -> -1.38e-7`) |
| `IF + FE` (pure FE bug) | `+1.06172e-03` | `+5.35032e-04` | `1.984x` | Exact $O(dt)$ (`88.5x` worse than `IF+RK3`) |
| `RK3 + RK3` (pure Coriolis damping) | `-9.79949e-04` | `-1.23414e-04` | `7.940x` | Exact $O(\omega^4 dt^3)$ (`81.7x` worse than `IF+RK3`) |
| `RK3 + FE` (original `solve.cpp`) | `+9.03973e-05` | `+4.13150e-04` | `0.219x` | **Error cancellation**: halving `dt` worsens error `4.57x` |

### Exact Differential Parity Against Published Solver / Archive
- `n = 24, case 3 (box = 1.0, 2*Omega = 20, T = 0.45)`: `steps = 28`, `max|dEk| = 4.50e-10`, `max|dT| = 3.50e-12`, `budget_error: -2.647e-3 -> -4.896e-5` (`54.1x` gain).
- `n = 24, case 7 (box = 1.5, 2*Omega = 20, T = 0.45)`: `steps = 24`, `max|dEk| = 2.60e-10`, `max|dT| = 3.40e-12`, `budget_error: -3.270e-3 -> -2.828e-5` (`115.6x` gain).
- Archived worst-budget run `n = 72, case 7, rep 0 (box = 1.5, 2*Omega = 20, T = 19)`: `steps = 2155`, `max|dEk| = 4.60e-10`, `max|dT| = 4.90e-11`, `budget_error: -1.99426e-2 -> -3.16952e-3` (`6.29x` gain at identical `dt`; residual `-3.17e-3` is pure nonlinear RK3 step error at `nu = 0.0025`). Continuous transfer agrees closely (`T_cum/eps = 0.1846` vs `0.1868`), showing that explicit Coriolis damping does *not* drive the large `T_to_kz0/eps` values or the archive `box = 1.0 -> 1.5` drop.

Note on IF timestep choice: even with exact linear Coriolis rotation, RK3 quadrature of the rapidly oscillating interaction-frame nonlinear term incurs an $O(f^2 dt^3)$ residual when $f\,dt \gtrsim 1$. All Suite A/B runs enforce `maxdt <= 0.0125` and `f * maxdt <= 0.32` (`maxdt = 0.004` at `f = 80`), keeping `max|budg/input| <= 4.8e-5` in Suite A and `<= 7.5e-4` in Suite B.

---

## 4. Suite A: DNS-Resolved, Matched-$k_{\max}$ Box Enlargement & $\mathrm{Ro}_f$ Sweep

Parameters: $k_f = 3$, $\nu = 0.028$, $\epsilon = 0.25$, $\alpha = 0.2$ ($\mathrm{Re}_f = 5.20$), $T = 30$ ($T = 24$ for `n = 96`), steady window $t \in [14, 30]$ ($[12, 24]$ for `n = 96`), 34 total runs. All runs achieve $k_{\max}/k_\eta \in [1.454, 1.508]$ (`tail_k2E = 0.0000`), `div_max < 1e-14`, `herm_max < 1e-15`, `parseval_eps_err < 1e-12`, `max|budg/input| <= 4.8e-5`, and `max|kz0_budg/input| <= 7.8e-6`. Wedge $\delta = 0.10$ is **strictly unforced** (`n_forced_wedge = 0`) for all three boxes (`min_forced_cos_th`: `0.302` at `box = 1.0`, `0.192` at `1.5`, `0.141` at `2.0`).

| Run | box | $n$ | reps | $2\Omega$ | $\mathrm{Ro}_f$ | $k_{\max}$ | $k_{\max}/k_\eta$ | $E_{k_z=0}/E_k$ | $h\%$ | $k_{\min}\%$ | $T_{k_z=0}/\epsilon \pm \text{SE}$ | $T_{w,0.05}/\epsilon$ | $T_{w,0.10}/\epsilon$ | `bin/pars` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `res_b1_f0` | 1.0 | 48 | 4 | 0 | $\infty$ | 15.00 | 1.458 | 7.56% | 51.0% | 7.6% | 0.0710±0.0012 | 0.0710 | 0.0728 | 0.9465 |
| `res_b1_f5` | 1.0 | 48 | 4 | 5 | 0.524 | 15.00 | 1.460 | 4.24% | 48.5% | 5.0% | 0.0461±0.0020 | 0.0461 | 0.0474 | 0.9386 |
| `res_b1_f10` | 1.0 | 48 | 4 | 10 | 0.262 | 15.00 | 1.459 | 2.26% | 64.1% | 5.6% | 0.0231±0.0009 | 0.0231 | 0.0235 | 0.9263 |
| `res_b1_f20` | 1.0 | 48 | 4 | 20 | 0.131 | 15.00 | 1.459 | 0.53% | 53.1% | 9.4% | 0.0061±0.0003 | 0.0061 | 0.0061 | 0.9242 |
| `res_b1_f40` | 1.0 | 48 | 4 | 40 | 0.066 | 15.00 | 1.454 | 0.16% | 55.6% | 12.9% | 0.0019±0.0001 | 0.0019 | 0.0019 | 0.9161 |
| `res_b1_f80` | 1.0 | 48 | 4 | 80 | 0.033 | 15.00 | 1.461 | 0.05% | 59.4% | 17.1% | 0.0006±0.0000 | 0.0006 | 0.0006 | 0.9112 |
| `res_b15_f0` | 1.5 | 72 | 2 | 0 | $\infty$ | 15.33 | 1.489 | 5.49% | 53.2% | 2.2% | 0.0528±0.0009 | 0.0530 | 0.0627 | 0.9928 |
| `res_b15_f10` | 1.5 | 72 | 2 | 10 | 0.262 | 15.33 | 1.490 | 3.08% | 68.1% | 1.3% | 0.0286±0.0058 | 0.0287 | 0.0323 | 0.9993 |
| `res_b15_f20` | 1.5 | 72 | 2 | 20 | 0.131 | 15.33 | 1.483 | 0.92% | 66.4% | 2.9% | 0.0101±0.0001 | 0.0101 | 0.0109 | 1.0076 |
| `res_b15_f40` | 1.5 | 72 | 2 | 40 | 0.066 | 15.33 | 1.477 | 0.24% | 58.5% | 5.1% | 0.0029±0.0001 | 0.0029 | 0.0030 | 1.0033 |
| `res_b2_f10` | 2.0 | 96 | 1 | 10 | 0.262 | 15.50 | 1.508 | 3.06% | 70.1% | 0.5% | 0.0241 | 0.0244 | 0.0344 | 0.9803 |
| `res_b2_f20` | 2.0 | 96 | 1 | 20 | 0.131 | 15.50 | 1.508 | 0.92% | 73.8% | 0.6% | 0.0080 | 0.0081 | 0.0110 | 0.9763 |

**Key results from Suite A ($\mathrm{Re}_f = 5.20, k_f = 3$):**
- **Box-size ratio `box = 1.0 -> 1.5` flips above 1 at $\mathrm{Re}_f = 5.20, k_f = 3$, but falls again from `box = 1.5 -> 2.0`:** In the non-rotating control (`2*Omega = 0`), enlarging `box = 1.0 -> 1.5` decreases $T_{k_z=0}/\epsilon$ by `0.7428x` (`0.0710 -> 0.0528`). Under rotation at $\mathrm{Re}_f = 5.20, k_f = 3$, the `box = 1.5 / 1.0` mean ratio moves above unity: `1.2381x` (`2*Omega = 10`), `1.6667x` (`2*Omega = 20`: `0.0061 -> 0.0101`), and `1.4821x` (`2*Omega = 40`: `0.0019 -> 0.0029`). However:
  1. **Scatter at `2*Omega = 10`:** The `1.2381x` mean ratio (propagated SE `±0.2545`) lies **within the run-to-run scatter**: the two `box = 1.5` realizations give `0.0229` and `0.0344` (`0.0286 ± 0.0058`), overlapping the four `box = 1.0` realizations (`0.0207–0.0246`, `0.0231 ± 0.0009`).
  2. **Fall from `box = 1.5 -> 2.0` (`reps = 1`):** From `box = 1.5` to `box = 2.0` (`n = 96`, single run per point, window $t \in [12, 24]$), $T_{k_z=0}/\epsilon$ **falls again**: from `0.0101` (`0.01015`) to `0.0080` (`0.00805`, `0.7931x` from rounded means / `0.7933x` exact; still `1.3218x` above `box = 1.0`) at `2*Omega = 20`, and from `0.0286` (`0.02865`) to `0.0241` (`0.02407`, `0.8401x`; `1.0401x` above `box = 1.0`) at `2*Omega = 10`. Restricting `box = 1.0` and `1.5` to the same $[12, 24]$ window leaves their means essentially unchanged (`0.0230, 0.0287` at `2*Omega = 10`; `0.0060, 0.0102` at `2*Omega = 20`), though in both single `box = 2.0` runs $E_{k_z=0}$ is still rising over $[12, 24]$ (`0.00927 -> 0.01494` at `2*Omega = 10`; `0.00267 -> 0.00492` at `2*Omega = 20`). Meanwhile $T_{w,0.10}/\epsilon$ changes by `1.0064x` (`0.01095 -> 0.01102`) at `2*Omega = 20` and `1.0628x` (`0.03233 -> 0.03436`) at `2*Omega = 10` from `box = 1.5 -> 2.0`.
  3. **Discrete wedge mode coverage in `Tw10/eps` and `Tw05/eps`:** On the cubic-dealiased lattice (`solve_fixed.cpp`), enlarging `box` adds lower-$|k|$ off-plane modes ($0 < |k_z|/|k| \le \delta$):

     | box | $n$ | $\delta = 0.05$ off-plane | $\min|k|$ ($\delta=0.05$) | $\delta = 0.10$ off-plane | off-plane $\|k\|<10$ | $\min|k|$ ($\delta=0.10$) |
     |---:|---:|---:|---:|---:|---:|---:|
     | 1.0 | 48 | 24 | 20.5426 (`(-15,-14,1)`) | 1,336 | **0** | **10.0499** (`(-10,0,1)`) |
     | 1.5 | 72 | 1,928 | 13.3500 (`(-20,0,1)/1.5`) | 5,832 | 784 | 6.6999 (`(-10,0,1)/1.5`) |
     | 2.0 | 96 | 5,616 | 10.0125 (`(-20,0,1)/2`) | 15,312 | 1,880 | 5.0249 (`(-10,0,1)/2`) |

     At `box = 1.0`, the $\delta = 0.10$ wedge has **no off-plane modes below $|k| \approx 10$** (`min |k| = 10.0499`), whereas `box = 1.5` and `2.0` introduce `784` and `1,880` off-plane modes below $|k| = 10$ (down to `6.70` and `5.02`). Accordingly, the `1.8066x` $T_{w,0.10}/\epsilon$ ratio (`box = 2.0 / 1.0` at `2*Omega = 20`, and `1.7942x` for `1.5 / 1.0`) partly reflects this change in discrete wedge wavenumber coverage rather than purely enhanced physical slow-mode transfer.
- **Strong $\mathrm{Ro}_f$ decay at fixed $\mathrm{Re}_f = 5.20$:** Over $\mathrm{Ro}_f \in [0.033, 0.262]$, $T_{k_z=0}/\epsilon$ scales as $\mathrm{Ro}_f^{1.7249}$ (`box = 1.0`) and $\mathrm{Ro}_f^{1.6542}$ (`box = 1.5`, $2\Omega \in \{10, 20, 40\}$), dropping `118x` from `2*Omega = 0 -> 80` at `box = 1.0`.
- **Integer-shell rounding bias:** `Eu_k` rounded bins undercount exact Parseval dissipation by `5.35%–8.88%` in `box = 1.0` (`bin/pars = 0.9112–0.9465`), vs `0.7%–2.4%` in larger boxes with finer wavenumber spacing.

---

## 5. Suite B: Non-Monotonic Peak, Condensate Control, and Archive-Parameter Matched-$k_{\max}$ Comparison

All Suite B runs (30 total, 2 reps each) are **explicitly under-resolved truncated-Galerkin simulations** ($k_{\max}/k_\eta \approx 0.78$ at $\mathrm{Re}_f = 12.13$; $0.24$–$0.25$ at $\mathrm{Re}_f = 29.47$), run with `IF+RK3` (`max|budg/input| <= 7.5e-4`, `div_max < 1e-14`, `herm_max < 1e-15`).

| Run | box | $n$ | $\mathrm{Re}_f$ | $2\Omega$ | $\mathrm{Ro}_f$ | $k_{\max}/k_\eta$ | $E_{k_z=0}/E_k$ | $h\%$ | $k_{\min}\%$ | $T_{k_z=0}/\epsilon \pm \text{SE}$ | $T_{w,0.05}/\epsilon$ | $T_{w,0.10}/\epsilon$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `n12_b1_f0` | 1.0 | 48 | 12.13 | 0 | $\infty$ | 0.777 | 9.1% | 49.3% | 5.2% | 0.0736±0.0010 | 0.0737 | 0.0866 |
| `n12_b1_f5` | 1.0 | 48 | 12.13 | 5 | 0.524 | 0.780 | 14.7% | 76.1% | 3.1% | 0.1128±0.0002 | 0.1129 | 0.1307 |
| `n12_b1_f10` | 1.0 | 48 | 12.13 | 10 | 0.262 | 0.784 | 26.1% | 94.2% | 5.3% | 0.1929±0.0150 | 0.1930 | 0.2093 |
| `n12_b1_f10_d1` ($\alpha=1$) | 1.0 | 48 | 12.13 | 10 | 0.262 | 0.781 | 30.7% | 96.2% | 0.7% | 0.2073±0.0223 | 0.2073 | 0.2248 |
| `n12_b1_f20` | 1.0 | 48 | 12.13 | 20 | 0.131 | 0.772 | 7.0% | 90.3% | 2.8% | 0.0777±0.0064 | 0.0777 | 0.0818 |
| `n12_b1_f40` | 1.0 | 48 | 12.13 | 40 | 0.066 | 0.778 | 0.5% | 58.9% | 9.6% | 0.0065±0.0013 | 0.0065 | 0.0065 |
| `n12_b1_f80` | 1.0 | 48 | 12.13 | 80 | 0.033 | 0.783 | 0.1% | 60.3% | 11.5% | 0.0019±0.0002 | 0.0019 | 0.0019 |
| `origp_b1_f2` | 1.0 | 48 | 29.47 | 2 | 1.842 | 0.238 | 4.3% | 48.2% | 0.7% | 0.0323±0.0001 | 0.0330 | 0.0740 |
| `origp_b1_f10` | 1.0 | 48 | 29.47 | 10 | 0.368 | 0.240 | 17.4% | 87.3% | 1.4% | 0.0965±0.0004 | 0.0974 | 0.1537 |
| `origp_b1_f20` | 1.0 | 48 | 29.47 | 20 | 0.184 | 0.245 | 39.8% | 97.6% | 1.7% | 0.2408±0.0006 | 0.2419 | 0.3083 |
| `origp_b1_f40` | 1.0 | 48 | 29.47 | 40 | 0.092 | 0.246 | 34.2% | 98.6% | 1.8% | 0.2830±0.0052 | 0.2840 | 0.3527 |
| `origp_b1_f80` | 1.0 | 48 | 29.47 | 80 | 0.046 | 0.237 | 4.2% | 88.9% | 2.2% | 0.0654±0.0267 | 0.0656 | 0.0920 |
| `origp_b15_f20` | 1.5 | 72 | 29.47 | 20 | 0.184 | 0.250 | 38.2% | 97.8% | 0.4% | 0.2170±0.0040 | 0.2455 | 0.3142 |
| `origp_b15_f40` | 1.5 | 72 | 29.47 | 40 | 0.092 | 0.251 | 37.6% | 99.0% | 0.4% | 0.2816±0.0057 | 0.3119 | 0.3853 |
| `origp_b15_f80` | 1.5 | 72 | 29.47 | 80 | 0.046 | 0.246 | 20.7% | 98.3% | 0.3% | 0.2149±0.0143 | 0.2482 | 0.3320 |

- **Non-monotonic dimensional-transition peak and collapse:** At $\mathrm{Re}_f = 12.13$, $T_{k_z=0}/\epsilon$ rises from `0.0736` ($2\Omega = 0$) to a peak of `0.1929` at $\mathrm{Ro}_f = 0.262$ (`94.2%` horizontal 2D vortical; qualitatively paralleling the intermediate-$\mathrm{Ro}$ peak near $\mathrm{Ro} \approx 0.2$ in decaying simulations by Bourouiba & Bartello 2007) before plunging `102x` to `0.0019` at $\mathrm{Ro}_f = 0.033$. Increasing friction `5x` ($\alpha = 0.2 \to 1.0$) reduces domain-scale `k_min` condensate energy `7.09x` (`5.3% -> 0.7%`) while maintaining $T_{k_z=0}/\epsilon = 0.2073$ (`1.074x`).
- **Original-parameter ($\mathrm{Re}_f = 29.47, k_f = 5$) matched-$k_{\max}$ `box = 1.0 -> 1.5` comparison:** Original `PC-11846` stopped at $2\Omega = 20$ ($\mathrm{Ro}_f = 0.184$), just below the peak at $2\Omega = 40$ ($\mathrm{Ro}_f = 0.092$: `0.2830` at `box = 1.0`, `0.2816` at `box = 1.5`). Unlike the `box = 1.5 / 1.0` reversal seen at $\mathrm{Re}_f = 5.20, k_f = 3$, at the archive's $\mathrm{Re}_f = 29.47, k_f = 5$ the matched-$k_{\max}$ (`15.00` vs `15.33`) $T_{k_z=0}/\epsilon$ ratios are **`0.9009` (`0.90`) at $2\Omega = 20$** (`0.2408 -> 0.2170`, vs equal-$n$ archive drops of `0.599x` at $n = 72$ and `0.754x` at $n = 96$) and **`0.9950` (`0.995`) at $2\Omega = 40$** (`0.2830 -> 0.2816`), so the archive drop is **largely removed rather than reversed** (`Tw05` ratios are `1.0148` at $2\Omega = 20$ and `1.0981` at $2\Omega = 40$, noting that $\delta = 0.05$ expands from `24` corner modes at $|k| \ge 20.54$ in `box = 1.0` to `1,928` modes down to $|k| = 13.35$ in `box = 1.5`; $E_{k_z=0}$ also continues growing moderately over the averaging windows in both `f20` and `f40`: `0.296–0.324 -> 0.424–0.426` and `0.227–0.257 -> 0.399–0.411` at `f20`; `0.286–0.316 -> 0.357–0.431` and `0.272–0.311 -> 0.423–0.533` at `f40`).
- **Non-stationary transient ratio at $2\Omega = 80$ ($\mathrm{Ro}_f = 0.046$):** Over $t \in [14, 30]$, `box = 1.0` gives `0.0654 ± 0.0267` (per-rep `0.0920, 0.0387`, `E_kz0` rising `0.0192 -> 0.1907` in `rep 0` and `0.0165 -> 0.0594` in `rep 1`), while matched-$k_{\max}$ `box = 1.5` gives `0.2149 ± 0.0143` (per-rep `0.2292, 0.2006`; `3.2876x` in $T_{k_z=0}/\epsilon$, `3.7865x` in $T_{w,0.05}/\epsilon$, `98.3%` horizontal, `k_min = 0.3%`). **This `3.29x` ratio is not a steady-state value:** in **both** `box = 1.5` runs (`origp_b15_f80`), $E_{k_z=0}$ is still growing strongly over the entire averaging window $t \in [14, 30]$ (`rep 0: 0.0717 -> 0.3588`, $dE_{k_z=0}/dt = 0.0179 = 7.2\%\epsilon$; `rep 1: 0.0441 -> 0.3345`, $dE_{k_z=0}/dt = 0.0181 = 7.3\%\epsilon$; even over the late half $t \in [22, 30]$, $E_{k_z=0}$ climbs `0.2752 -> 0.3588` and `0.2317 -> 0.3345`, with $T_{k_z=0}/\epsilon = 0.2280, 0.2242$ vs `0.1485, 0.0450` in `box = 1.0`). Thus the `f80` comparison establishes only a transient difference over $t \in [14, 30]$, not a converged steady-state factor.

---

## 6. Explicit Limitations and Open Gaps

1. **Double limit unsettled and limited box-size conclusions:** Finite periodic boxes with $L/(2\pi) \le 2.0$ cannot establish $\lim_{\mathrm{Ro}_f \to 0}\lim_{L_h,L_z \to \infty}$. The box-size evidence supports only limited finite-domain statements: (a) at $\mathrm{Re}_f = 5.20, k_f = 3$, matching $k_{\max}$ turns the `box = 1.5 / 1.0` ratio above 1 at $2\Omega = 20$ (`1.6667x`) and $40$ (`1.4821x`), while the `1.2381x` ratio at $2\Omega = 10$ lies within run-to-run scatter, $T_{k_z=0}/\epsilon$ falls again from `box = 1.5 -> 2.0` (`0.0101 -> 0.0080` at $2\Omega = 20$, `0.0286 -> 0.0241` at $2\Omega = 10$, with `reps = 1` at `box = 2.0`), and the `1.8066x` `Tw10` ratio partly reflects that `box = 1.0` lacks off-plane $\delta = 0.10$ modes below $|k| \approx 10$; (b) at the archive's $\mathrm{Re}_f = 29.47, k_f = 5$, matched-$k_{\max}$ `box = 1.5 / 1.0` ratios are `0.9009` ($2\Omega = 20$) and `0.9950` ($2\Omega = 40$), largely removing rather than reversing the archive drop, and the `3.2876x` ratio at $2\Omega = 80$ is a transient value taken while $E_{k_z=0}$ is still growing strongly in both `box = 1.5` runs (and both `box = 1.0` runs). These runs do not establish non-commutativity of the asymptotic double limit.
2. **Resolution vs $\mathrm{Re}_f$ trade-off:** Suite A is DNS-resolved ($k_{\max}/k_\eta = 1.454$–$1.508$) but low $\mathrm{Re}_f = 5.20$, where viscous damping competes with wave interactions. Suite B probes $\mathrm{Re}_f = 12.13$ and $29.47$ but is under-resolved truncated Galerkin ($k_{\max}/k_\eta = 0.24$–$0.78$).
3. **Sample size, transience, and late-time intermittency:** Suite B uses `reps = 2` and Suite A uses `reps = 2` at `box = 1.5` and **`reps = 1` at `box = 2.0`** (`t in [12, 24]`). In `origp_b15_f80`, $E_{k_z=0}$ grows strongly from `0.044–0.072` to `0.334–0.359` over $t \in [14, 30]$; `origp_b1_f80` shows late-time growth/intermittency (`0.0355 -> 0.1485` in `rep 0`), `origp_b1/b15_f20, f40` also have moderately rising $E_{k_z=0}$, and `res_b2_f10, f20` have rising $E_{k_z=0}$ over `[12, 24]`. Late-time burstiness near the finite-box threshold resembles subcritical transitions reported by Alexakis (2015) and van Kan & Alexakis (2020).
4. **No isotropic hypoviscosity sweep and no triad-transfer spectra:** Only the benchmark's linear friction $\alpha$ on $|k| < k_f/2$ was varied (`0.2` and `1.0`), and scale-by-scale / non-local wave-to-vortex transfers (as in Bourouiba, Straub & Waite 2012) were not computed.

---

## 7. Verified References

Every citation below was verified via Crossref or arXiv API before inclusion:

1. E. Deusebio, G. Boffetta, E. Lindborg, and S. Musacchio, "Dimensional transition in rotating turbulence," *Phys. Rev. E* **90**, 023005 (2014), https://doi.org/10.1103/PhysRevE.90.023005, https://arxiv.org/abs/1401.5620.
2. S. Gomé and A. Frishman, "Waves Maintain Large-Scale 2D Flows in Rotating Turbulence and Cause Their Demise," *Phys. Rev. X* **16**, 031013 (2026), https://doi.org/10.1103/rjxp-pcy2, https://arxiv.org/abs/2509.18323.
3. F. Waleffe, "Inertial transfers in the helical decomposition," *Phys. Fluids A* **5**, 677–685 (1993), https://doi.org/10.1063/1.858651.
4. L. M. Smith and F. Waleffe, "Transfer of energy to two-dimensional large scales in forced, rotating three-dimensional turbulence," *Phys. Fluids* **11**, 1608–1622 (1999), https://doi.org/10.1063/1.870022.
5. C. Cambon and L. Jacquin, "Spectral approach to non-isotropic turbulence subjected to rotation," *J. Fluid Mech.* **202**, 295–317 (1989), https://doi.org/10.1017/s0022112089001199.
6. S. Galtier, "Weak inertial-wave turbulence theory," *Phys. Rev. E* **68**, 015301 (2003), https://doi.org/10.1103/physreve.68.015301.
7. A. Babin, A. Mahalov, and B. Nicolaenko, "Regularity and integrability of 3D Euler and Navier–Stokes equations for rotating fluids," *Asymptotic Analysis* **15**, 103–150 (1997), https://doi.org/10.3233/asy-1997-15201.
8. L. Bourouiba, "Model of a truncated fast rotating flow at infinite Reynolds number," *Phys. Fluids* **20**, 075112 (2008), https://doi.org/10.1063/1.2958319.
9. F. S. Godeferd and F. Moisy, "Structure and Dynamics of Rotating Turbulence: A Review of Recent Experimental and Numerical Results," *Appl. Mech. Rev.* **67**, 030802 (2015), https://doi.org/10.1115/1.4029006.
10. A. Alexakis, "Rotating Taylor–Green flow," *J. Fluid Mech.* **769**, 46–78 (2015), https://doi.org/10.1017/jfm.2015.82.
11. M. Buzzicotti, H. Aluie, L. Biferale, and M. Linkmann, "Energy transfer in turbulence under rotation," *Phys. Rev. Fluids* **3**, 034802 (2018), https://doi.org/10.1103/physrevfluids.3.034802.
12. A. Alexakis and L. Biferale, "Cascades and transitions in turbulent flows," *Phys. Rep.* **767–769**, 1–101 (2018), https://doi.org/10.1016/j.physrep.2018.08.001.
13. A. van Kan and A. Alexakis, "Critical transition in fast-rotating turbulence within highly elongated domains," *J. Fluid Mech.* **899**, A33 (2020), https://doi.org/10.1017/jfm.2020.443.
14. J. H. Williamson, "Low-storage Runge-Kutta schemes," *J. Comput. Phys.* **35**, 48–56 (1980), https://doi.org/10.1016/0021-9991(80)90033-9.
15. L. Bourouiba and P. Bartello, "The intermediate Rossby number range and two-dimensional–three-dimensional transfers in rotating decaying homogeneous turbulence," *J. Fluid Mech.* **587**, 139–161 (2007), https://doi.org/10.1017/S0022112007007124.
16. L. Bourouiba, D. N. Straub, and M. L. Waite, "Non-local energy transfers in rotating turbulence at intermediate Rossby number," *J. Fluid Mech.* **690**, 129–147 (2012), https://doi.org/10.1017/jfm.2011.387.
17. T. Pestana and S. Hickel, "Regime transition in the energy cascade of rotating turbulence," *Phys. Rev. E* **99**, 053103 (2019), https://doi.org/10.1103/PhysRevE.99.053103, https://arxiv.org/abs/1811.01034.
