# PC-11846 — Audit, Exact Coriolis Integrating-Factor Fix, and Matched-`k_max` Rotating Turbulence Study

**Problem:** [PC-11846: Do inertial waves decouple from vertically invariant modes when the domain is enlarged first?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11846)  
**Claim:** `partial result` (strictly scoped: solver audit, verified bug fixes, 512-run archive resolution/stationarity audit, DNS-resolved matched-`k_max` box-enlargement and `Ro_f` sweep, and `Re_f`-dependent dimensional-transition cliff study under fixed isotropic wave-only shell forcing; does **not** settle the asymptotic double limit $\lim_{Ro_f \to 0}\lim_{L_h,L_z \to \infty}$ at $Re_f \gg 1$).

## Relationship to Prior Submissions & Shared Solver Lineage

- **Accepted `PC-11846` submission:** Issue [`#4978`](https://github.com/OpenRSI-Foundation/physics-commons/issues/4978) (Qian & Yu, negative result) proved that *necessity* of vanishing slow transfer fails under the stated quantitative hypotheses via specially constructed unsteady ensembles whose bounded force may concentrate angularly as rotation increases; its notes explicitly state that it *"does not decide generic turbulent behavior under a prescribed fixed forcing law."* This submission studies the prescribed fixed isotropic wave-only shell-forcing law of the `PC-11846` benchmark code.
- **Shared `fam00` solver lineage:** The original `data/solve.cpp.gz` (uncompressed SHA-256 `098afe8ab631060429218c6ac3f72334049adcb5c4e5c5eba13a129b857e1698`) is byte-identical to the shared `fam00` pseudospectral turbulence solver audited in [`PC-10640` (`#7319`)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7319), [`PC-7947` (`#7332`)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7332), [`PC-12231` (`#7333`)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7333), [`PC-11217` (`#7342`)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7342), and [`PC-6740` (`#7347`)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7347).

## Key Findings

1. **512-run archive audit (`orig_results_0..3.json.gz`, `failed = 0`, `not_reached = 0`, `div_max = 8.90e-15`):**
   - **0/16** `(case, n)` groups are DNS-resolved (`k_max/k_eta` ranges from `0.243` to `0.515`; `tail_k2E` for `k >= 0.8 k_max` ranges from `16.3%` to `68.7%`).
   - Enlarging `box = 1.0 -> 1.5` at the *same* grid size `n` reduces `k_max = (n/3 - 1)/box` by `1.5x` (`31.00 -> 20.67` at `n = 96`, `23.00 -> 15.33` at `n = 72`), confounding box size with resolution (`T_to_kz0/eps` jumps `+36.2%` at `box = 1.5, 2*Omega = 20` simply from `n = 72 -> 96`).
   - **504/512** runs end with negative cumulative `budget_error` (32/32 in 15/16 groups), peaking at `-0.02023` mean (`-0.02080` worst, `-0.439%` of total energy input) in `(case 7, n = 72)`.
   - Strong-rotation runs (`2*Omega = 10, 20`) are **not stationary** at `T = 19` (`dEk/dt = +0.0165`, `6.6%` of `eps = 0.25`, in `(3, 96)`).
2. **Numerical bugs fixed in `data/solve_fixed.cpp.gz`:**
   - **Shared `fam00` `O(dt)` forward-Euler dissipation bug** replaced with 3rd-order Williamson RK3 integrals (plus RK3 subspace budgets for `k_z = 0`, 2D3C `u_h`/`u_z`, and slow-mode wedges `|k_z|/|k| <= delta`).
   - **`PC-11846` explicit RK3 Coriolis wave-damping bug** (`|R(i*omega*dt)|^2 = 1 - (omega*dt)^4/12 + (omega*dt)^6/36`, destroying `99.59%` of a single inertial wave at `2*Omega = 20, dt = 0.05, T = 10` in exact agreement with theory!) replaced by an **exact Rodrigues Coriolis integrating factor** `exp(-omega_k tau khat x)` (`omega_k = 2*Omega*k_z/|k|`), preserving energy to `2.18e-14` and phase to `2.02e-14`.
   - **4-way `n = 48` deterministic ablation** (`2*Omega = 20, nu = 0.015, eps = 0, T = 2.0`): `IF+RK3` gives `7.991x` (`O(dt^3)`), pure `FE` (`IF+FE`) gives `1.984x` (`O(dt)`), pure explicit Coriolis (`RK3+RK3`) gives `7.940x`, while the original combination (`RK3+FE`) suffers **error cancellation** and worsens `4.57x` (`ratio = 0.219x`) when `dt` is halved.
   - **Exact parity against published solver:** `n = 24` (`54.1x` and `115.6x` budget-error reduction) and archived worst-budget `n = 72, case 7, rep 0` (`2155` steps, `max|dEk| = 4.60e-10`, `max|dT| = 4.90e-11`, `budget_error: -1.994e-2 -> -3.170e-3`, `6.29x` reduction, while confirming `T_cum/eps = 0.1846` vs `0.1868`).
   - **Exact unbinned Parseval `eps_nu_k`** (matching real-space `<2*nu*S:S>` to `<= 8.78e-16` in selftest and `< 1e-12` in all runs) exposes `-5.4%` to `-8.9%` integer-shell `Eu_k` rounding bias at `box = 1.0, n = 48, kf = 3` (`bin_over_parseval = 0.9112–0.9465`).
3. **DNS-resolved (`k_max/k_eta = 1.454–1.508`), matched-`k_max` (`15.00, 15.33, 15.50`) box enlargement (`Suite A`, 34 runs, `Re_f = 5.20`, `max|budg/input| <= 4.8e-5`):**
   - At `2*Omega = 0` (isotropic control), `box = 1.5 / 1.0` **drops** to `0.7428x` (`0.0710 -> 0.0528`).
   - Under rotation, the ratio **flips above 1**: `1.2381x` (`2*Omega = 10`), **`1.6667x`** (`2*Omega = 20`: `0.0061 -> 0.0101`), `1.4821x` (`2*Omega = 40`: `0.0019 -> 0.0029`), and strictly unforced slow-mode wedge `Tw10/eps` at `2*Omega = 20` rises **`1.8066x`** from `box = 1.0` (`0.0061`) to `box = 2.0` (`0.0110`) with condensate fraction `k_min = 0.6%`.
   - At fixed `box = 1.0` (`L = 2*pi`), `T_kz0/eps` decays `118x` from `2*Omega = 0` (`0.0710`) to `80` (`0.0006`), scaling as `Ro_f^{1.7249}` (`Ro_f^{1.6542}` at `box = 1.5`).
4. **Non-monotonic `Ro_f` peak, condensate control, and delayed cliff in `box = 1.5` (`Suite B`, 30 under-resolved truncated-Galerkin runs):**
   - At `Re_f = 12.13` (`k_max/k_eta ~ 0.78`), `T_kz0/eps` peaks at `Ro_f = 0.262` (`0.1929`, `94.2%` horizontal 2D vortical) before collapsing `102x` to `0.0019` at `Ro_f = 0.033`. Increasing drag `5x` (`0.2 -> 1.0`) cuts `k_min` condensate fraction `7.09x` (`5.3% -> 0.7%`) while leaving `T_kz0/eps` slightly higher (`0.2073`, `1.074x`).
   - At original `PC-11846` parameters (`Re_f = 29.47`, `kf = 5`, `nu = 0.0025`, `k_max/k_eta ~ 0.24–0.25`), the original archive stopped at `2*Omega = 20` (`Ro_f = 0.184`) just before the peak at `2*Omega = 40` (`0.2830` at `box = 1.0`, `0.2816` at matched-`k_max` `box = 1.5`). At `2*Omega = 80` (`Ro_f = 0.046`), `box = 1.0` drops to `0.0654 ± 0.0267` (`Ekz0 = 4.2%`), whereas matched-`k_max` **`box = 1.5` sustains `0.2149 ± 0.0143` (`3.288x` higher; `Tw05 = 0.2482`, `3.787x` higher; `Ekz0 = 20.7%`, `98.3%` horizontal, `k_min = 0.3%`)**.

## Quick Verification

Requires only Python 3 standard library (no NumPy/SciPy/FFTW needed to verify archived outputs):

```bash
./verify.sh
```

Produces deterministic output matching `check_output.txt` byte-for-byte, writes `summary.json`, rejects `8/8` fail-closed tamper tests, and prints:

```json
{"claim": "partial result", "fixed_runs": 64, "original_runs": 512, "problem": "PC-11846", "tamper_tests_passed": 8, "verdict": "PASS"}
```

## Files

- `proof.md` — full mathematical audit, equations, complete result tables, caveats, and verified bibliography.
- `log.md` — chronological work log.
- `verify.py` / `verify.sh` — pure Python 3 stdlib verifier with 8 fail-closed tamper tests.
- `check_output.txt` — byte-identical verification output (x2 runs).
- `summary.json` — compact deterministic summary generated by `verify.py`.
- `data/` — original `solve.cpp.gz`, fixed `solve_fixed.cpp.gz`, `selftest_output.txt`, all 4 original 128-run shards, parity/ablation JSONs, all 64 Suite A/B runs, and `data/manifest.json`.
- `manifest.json` — top-level repository file manifest.
