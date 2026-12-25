# PC-008465: Deep Audit, Relativistic/Diagnostic Solver Fixes, and Region-Resolved Energy Partition in 2D Spectral-Maxwell PIC

**Problem:** `PC-008465` (*Electron and ion energy partition across the solar flare reconnection system*)  
**Claim:** `partial result` (complete 512-run archive audit, patched/diagnostic solver with exact relativistic Maxwell-Jüttner + Zenitani initialization and exact 5-region Boris work budget, 54 controlled verification runs, and quantitative assessment of why the archived `dKe/dK` partition flips across `ppc` and tracks the pre-existing Harris-sheet `Ti/Te` rather than realistic 3D macroscale solar-flare reconnection; the full 3D flare energy-partition problem remains open).

---

## 1. Shared Solver Lineage Disclosure

The archived solver `data/solve.cpp.gz` (`10,803` bytes raw, `md5 = 09cf10e29988011193c770e57b33f8a9`, `sha256 = f43656dbda721baee2961cadf6a0d6cb3a0f2510bede960bf29fa8dc17764c24`) is byte-identical to the multi-problem spectral-Maxwell PIC codebase (`fam03`) used in sibling Physics Commons submissions:
- `PC-8963` (`#7317`, `!wave` 3D reconnection branch),
- `PC-755` (`#7336`, balanced `wave=true` Alfvénic branch),
- `PC-4227` (`#7345`, imbalanced `wave=true` Alfvénic branch),
- `PC-3172` (`#7366`, `!wave` low-`beta` `Lx`-scaling branch), and
- `PC-4850` (`#7368`, `!wave` guide-field/`beta` scan branch).

`PC-008465` exercises line 108 of the `!wave` branch (`nx = 128`, `ny = 64`, `nz = 1`, `dx = 0.125`, `dt = 0.04`, `B0 = 0.12`, `ratio = m_i/m_e = 25`, `delta = 0.65`, `ns = 2`, `pert = 0.08`, `beta = 0.05`, `guide in {0, 0.25, 0.75, 1.50}`, `tau = T_i/T_e in {0.2, 5.0}`). Because `wave = false`, the `wave = true` initialization defects patched in `PC-755`/`PC-4227` (missing `J = curl(delta B)` on transverse Alfvén modes and `div E = 0` stripping `E_y = -v_z B0`) do not fire here. Instead, this audit documents **all `!wave` defects that govern `PC-8465`**, reuses the `!wave` fixes from `PC-3172`/`PC-4850`, and adds **`PC-8465`-specific relativistic equilibrium fixes** (exact Gamma-mixture 3D Maxwell-Jüttner + rejection-free Zenitani 2015 drifting boost), a **5-region fixed-rectangle mutually exclusive and exhaustive exact Boris work decomposition** (+ inner EDR subset; Section 5), and **lobe-origin vs sheet-origin particle tagging**.

---

## 2. Governing Equations, Units, and Archive Integrity

Units set `c = epsilon_0 = mu_0 = m_i = |q| = n_upstream = 1`, so `d_i = 1`, `d_e = 0.2`, `m_e = 0.04`, `omega_pe,up = 5.0`, `omega_pe,sh = 8.660` (`n_sheet = 3`), `omega_pe,up * dt = 0.200`, `omega_pe,sh * dt = 0.346`, `c * dt / dx = 0.320`, `sigma_i,cold = B0^2 = 0.0144`, `sigma_e,cold = B0^2 * 25 = 0.3600`, and relativistic upstream Alfvén speed `V_A = B0 / sqrt(1 + B0^2) = 0.119145`. The domain is strictly 2D periodic (`nz = 1`) with `Lx = 16.0 d_i`, `Ly = 8.0 d_i`, `dx = 0.125 = 0.625 d_e`, and fixed horizon `t_end = min(210, Lx/B0) = 133.32 omega_pi^-1` (`B0 * t_end = 16.00`, `1.0 Lx/B0`).

| Parameter | `g = 0.00` | `g = 0.25` | `g = 0.75` | `g = 1.50` |
|---|---:|---:|---:|---:|
| `B_tot` | 0.12000 | 0.12369 | 0.15000 | 0.21633 |
| `omega_ce * dt` | 0.1200 | 0.1237 | 0.1500 | 0.2163 |
| `omega_ci * t_end` | 16.00 | 16.49 | 20.00 | 28.84 |
| Analytic `Eb(0)` | 0.004651104892 | 0.005101104892 | 0.008701104892 | 0.020851104892 |

For `beta = 0.05` (`B0^2/2 = 0.0072`):
- **`tau = 0.2` (`T_e = 5 T_i`):** `T_e,up = 3.0e-4`, `T_i,up = 6.0e-5`, `v_te,up = 0.08660`, `v_ti,up = 0.00775`, `lambda_De,up = 0.01732` (**`dx/lambda_De,up = 7.22`**), sheet center (`n=3`) `T_e,sh = 2.1e-3` (`T_e,sh/m_e = 0.05250`, `dx/lambda_De,sh = 4.72`, `rho_i,sh = 0.1708`, `delta/rho_i,sh = 3.81`).
- **`tau = 5.0` (`T_i = 5 T_e`):** `T_e,up = 6.0e-5`, `T_i,up = 3.0e-4`, `v_te,up = 0.03873`, `v_ti,up = 0.01732`, `lambda_De,up = 0.00775` (**`dx/lambda_De,up = 16.14`**), sheet center (`n=3`) `T_i,sh = 2.1e-3`, `T_e,sh = 4.2e-4` (`T_e,sh/m_e = 0.01050`, `dx/lambda_De,sh = 10.56`, `rho_i,sh = 0.3819`, `delta/rho_i,sh = 1.70`).

### Archive Verification (`verify.py`)
All 4 shards (`results_0.json.gz`–`results_3.json.gz`) pass strict fail-closed verification:
- **512/512 complete**, `failed = 0`, 8 cases × 64 realizations (32 at `ppc = 16`, 32 at `ppc = 32`), 33 snapshots each (**16,896 snapshots**), **zero `NaN`/`Inf`**.
- `max_gauss = 1.371419e-18`, `max_divB = 4.089098e-18`.
- `max |Etot - (Eb + Ee + Ek_i + Ek_e)| = 1.019000e-10`.
- `max |random - (kinetic - bulk)| = 1.000000e-11`.
- `max |P(t) - P(0)| = 1.624329e-05`.
- `max |Eb(0) - Eb0_analytic| = 7.656393e-12` across all 512 runs.
- Spectrum weighted density sum lies in `[1.728870, 1.729486]` vs exact continuous `<n> = 1.729186419` (`<a_sheet> = 0.364593209`, so `42.1693%` excess Harris-sheet particles and **`87.94%`** of initial thermal energy reside in the Harris sheets).

---

## 3. Defects and Caveats Identified in `solve.cpp` (`!wave` Branch)

### 3.1 Defect 1 — Overlapping Harris sheets inflate lobe `beta` by `2.74×` (`lines 63, 76, 79`)
With `Ly = 8.0`, `k_y = pi/4`, and `delta = 0.65`, `1/(k_y delta) = 1.958830`. Even at the lobe midplane (`y = 0`), `B_x(0)/B0 = tanh(1.958830) = 0.961000`, `a(0) = sech^2(1.958830) = 0.076478`, `n(0) = 1.152956`, and the actual lobe plasma beta is **`beta(B_x0) = 0.136952`** (`2.74×` the nominal `0.05`; `beta_e = 0.11413, beta_i = 0.02283` at `tau = 0.2`, reversed at `tau = 5.0`). Increasing `Ly` to `16.0` gives `1/(k_y delta) = 3.9177`, `sech^2 = 0.00158`, and true lobe `beta ≈ 0.053`.

### 3.2 Defect 2 — Accidental `e = 1.15` 2D boost, `pert*(k_y/k_x)`, and missing `J_z,pert` (`lines 62–63, 78`)
In 2D (`z = 0`), `e = 1 + 0.15 cos(0) = 1.15` silently boosts `pert` from `0.08` to `0.092`, and `pert*(k_y/k_x)` sets `B_pert,x / B0 = 0.184` (vs `B_pert,y / B0 = 0.092`), inflating perturbation magnetic energy from `5.760e-5` (`e = 1.0`) to `7.618e-5` (`e = 1.15`, `+32.2%`). Omitting `J_z,pert = (curl B_pert)_z` omits electron kinetic energy `0.5 m_e <(curl B_pert)^2> = 2.349e-6`. In paired `rep = 1` Case 0 ablations, fixing `e = 1.0` reduces `|dEb|` by **`17.1%`** (`-4.84e-4 -> -4.01e-4`); adding `fix_jpert` shifts it slightly further to `-3.96e-4`.

### 3.3 Defect 3 — Asymmetric relativistic Gaussian-`u` pressure deficit and drift-current dilution (`lines 80–83`)
Drawing Gaussian 4-velocity `u ~ N(0, T/m)` rather than a relativistic Maxwell-Jüttner distribution yields a sheet-center (`a = 1, n = 3`) pressure deficit and Lorentz-boost drift-current dilution that are strongly asymmetric between `tau = 0.2` and `tau = 5.0` (verified by 200k-pair antithetic Monte Carlo and `solve_fixed` diagnostics):

| Case (`a=1, n=3`) | `theta = T/m` | `v_d` | `<p_yy>/(nT)` | `<v_z>/v_d` | Box `<dp_yy>` (`solve_fixed`) |
|---|---:|---:|---:|---:|---:|
| `tau = 0.2`, ions | 0.00042 | +0.01026 | 1.000474 | 0.999581 | `-3.42e-6` |
| `tau = 0.2`, **electrons** | **0.05250** | **-0.05128** | **0.896672 (-10.33%)** | **0.958106 (-4.19%)** | **`-1.880e-4`** |
| `tau = 5.0`, ions | 0.00210 | +0.05128 | 0.999451 | 0.997927 | `-2.69e-5` |
| `tau = 5.0`, electrons | 0.01050 | -0.01026 | 0.973282 (-2.67%) | 0.989970 (-1.00%) | `-4.64e-6` |

Total box-averaged pressure deficit at `tau = 0.2` is **`-1.915e-4`** (`6.08×` larger than `tau = 5.0`'s `-3.15e-5`, and `40.3%` of `|dEb(ppc=32)|`!). In our `pert = 0` Harris control (`h0_t02_gauss_p32` vs `h0_t02_fix_p32`), replacing Gaussian-`u` with exact Gamma-mixture Maxwell-Jüttner + rejection-free Zenitani (2015) drift weighting cuts `dpyy_deficit_init` for electrons by **`12.7×`** (`-1.880e-4 -> -1.475e-5`), slashes `t = 16.7` sheet-collapse `|dEb|` by **`9.0×`** (`-5.4e-5 -> -6.0e-6`), and reduces `c0` `|dEb|` by a further **`14.1%`** (`-3.96e-4 -> -3.40e-4`, vs only `0.8%` on `c4`: `-3.57e-4 -> -3.60e-4`).

### 3.4 Defect 4 — `O(1/ppc)` self-heating, inter-species numerical equilibration, and `jet_max` shot noise (`lines 140–158, 196`)
Under-resolved Debye lengths (`dx/lambda_De,up = 7.22` at `tau = 0.2`, `16.14` at `tau = 5.0`) combined with non-charge-conserving CIC/Gauss projection produce secular, strictly linear (`R^2 = 0.99904–0.99984`) self-heating `dEtot` with `dEtot(16)/dEtot(32) = 1.938–2.041` across all 8 cases — reaching **`65.6%`** (`c=3, ppc=16`) and **`62.3%`** (`c=7, ppc=16`) of `|dEb|`. Simultaneously, **inter-species numerical collisions** exchange energy strictly linearly in `t/ppc` from hot to cold species:
- At `tau = 0.2` (`T_e > T_i`): `d(dKi_16 - dKi_32)/dt = +4.150e-7` (`R^2 = 0.9982`, `c=0`) and `+3.317e-7` (`R^2 = 0.9961`, `c=3`).
- At `tau = 5.0` (`T_i > T_e`): `d(dKi_16 - dKi_32)/dt = -3.513e-7` (`R^2 = 0.9975`, `c=4`) and `-4.363e-7` (`R^2 = 0.9908`, `c=7`), with `d(dKe_16 - dKe_32)/dt = +7.286e-7` (`R^2 = 0.9996`, `c=4`) and `+6.806e-7` (`R^2 = 0.9997`, `c=7`).

In strong-guide-field cases, this rate **exceeds reconnection heating**, driving spurious cooling (`dRb_e = -9.6e-5` in `c=3, ppc=16`; `dKi = -3.9e-5` and unphysical `dKe/dK = 1.2213` in `c=7, ppc=16`). Opposite-velocity pairing cancels `bulk(0)` identically, producing a step-1 noise jump matching `(2/3) <n T_s> / ppc`, and single-cell `jet_max` scales as `1/sqrt(ppc)` (`jet_e(16)/jet_e(32) = 1.291–1.400` vs `sqrt(2) = 1.414`).

### 3.5 Defect 5 — Legacy staggered `JdotE`, pre-rotation `v_-` bias, and `flux_range` / `Ez_sheet_mean` (`lines 178–194`)
Trapezoidal integration of legacy staggered `JdotE_e` has the **wrong sign in all 16/16 archive strata** (`-1.48×` to **`-1,241.22×`** of true `dKe`; e.g., `c=3, ppc=16`: `-0.002879` vs `+0.000002`; `c=3, ppc=32`: `-0.001537` vs `+0.000048`). In `data/solve_fixed.cpp.gz`, we enforce the exact midpoint Boris work identity:
```
dE = m*(gamma_1 - gamma_0) = (q*dt/2)*E . [(u_0 + u_-)/(gamma_0 + gamma_-) + (u_+ + u_1)/(gamma_+ + gamma_1)]
```
achieving `max_work_err <= 7.488e-21`, `max_dgamma_split_err <= 7.488e-21`, and `max_reg_sum_err <= 5.584e-18` across all 54 controls (vs an `O(dt)` `+8.8e-5` to `+8.9e-5` bias in pre-rotation `v_-` electron `work_eperp` in `compat_c0/c4`). Additionally, `Ez_sheet_mean` averages over X- and O-points (so `<Ez>/(B0 v_A) = 0.0039–0.0053`, vs peak reconnection rate `R_max = d(flux_range)/dt/(B0 v_A) = 0.0089–0.0207`, well below fast collisionless reconnection `R ~ 0.1`, Birn et al. 2001), `y = ny/4` ignores the second sheet at `3 ny/4`, and `flux_range` misses higher-order plasmoid harmonics (`By_m[2..4]`, reaching `m = 2` amplitudes of `40–50%` of `m = 1` in `Ly = 16` and `32–36%` in `g = 1.5`).

### 3.6 Defect 6 — Hardcoded species-asymmetric `tail_frame` threshold (`lines 203–205`)
`tail_frame` uses an NGP velocity lookup and threshold `max(6 T_s,up, B0^2/2) = 0.0072`. At sheet center (`T_hot,sh = 0.00210`, `T_cold,sh = 0.00042`), `0.0072 = 3.429 T_hot,sh = 17.143 T_cold,sh`. Analytic integration of a pure 3D nonrelativistic Maxwellian at `t = 0` yields `tail(0) = 0.000506` for the hotter species and `0.000000` for the colder species — matching archive `tau = 5.0` ions (`0.000500–0.000506`, **`10.7%` of `Ki(0)`** already flagged as "tail" at `t = 0`!), while `tau = 0.2` electrons sit `29.6%` lower (`0.000356`) because the Gaussian-`u` relativistic cutoff suppresses their high-energy tail.

### 3.7 Defect 7 — Early horizon, tiny 2D box, no spatial budget, and non-flare parameters (`line 215`)
`t_end = 133.32` (`16 Omega_ci^-1`) truncates active reconnection (`dFlux` at `t = 210` is `2.21×`–`2.50×` larger than at `t = 133.32`). `m_i/m_e = 25` is `73.4×` below real protons (`1836`), `v_A/c = 0.119` is `4–40×` above typical coronal flare values (`~0.003–0.03`), `Lx = 16 d_i` is `~10^5–10^6×` smaller than solar flare current sheets (`~10^6–10^7 d_i`), and `nz = 1` omits 3D flux-rope kink instability and turbulence (Zhang et al. 2021; Dahlin et al. 2017; Li et al. 2019). The archived `report()` provides no spatial/region decomposition, radiation, escape, or gamma-ray transport.

---

## 4. Full 16-Stratum Archive Results and `1/ppc -> 0` Extrapolation

Each stratum averages 32 complete realizations (`t_end = 133.32`).

| `c` | `g` | `tau` | `ppc` | `dEb` | `dKi` | `dKe` | `dEtot` (`%|dEb|`) | `dKe/dK` | `dFlux` | `int(JdotE_e)` (`×dKe`) | `jet_e` | `dTail_i` / `dTail_e` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.00 | 0.2 | 16 | -0.000508 | +0.000245 | +0.000300 | +0.000070 (13.7%) | 0.5503 | +0.02183 | -0.001618 (-5.40×) | 0.1478 | +0.000000 / +0.000216 |
| 0 | 0.00 | 0.2 | 32 | -0.000475 | +0.000190 | +0.000303 | +0.000034 (7.2%) | 0.6144 | +0.02076 | -0.000729 (-2.41×) | 0.1088 | +0.000000 / +0.000217 |
| 1 | 0.25 | 0.2 | 16 | -0.000521 | +0.000264 | +0.000293 | +0.000070 (13.4%) | 0.5262 | +0.02301 | -0.001628 (-5.55×) | 0.1532 | +0.000000 / +0.000203 |
| 1 | 0.25 | 0.2 | 32 | -0.000501 | +0.000212 | +0.000307 | +0.000034 (6.9%) | 0.5914 | +0.02105 | -0.000697 (-2.27×) | 0.1095 | +0.000000 / +0.000210 |
| 2 | 0.75 | 0.2 | 16 | -0.000243 | +0.000181 | +0.000086 | +0.000067 (27.5%) | 0.3234 | +0.01597 | -0.002464 (-28.53×) | 0.1452 | +0.000000 / +0.000051 |
| 2 | 0.75 | 0.2 | 32 | -0.000244 | +0.000136 | +0.000119 | +0.000033 (13.4%) | 0.4655 | +0.01402 | -0.001191 (-10.05×) | 0.1061 | +0.000000 / +0.000062 |
| 3 | 1.50 | 0.2 | 16 | -0.000117 | +0.000141 | +0.000002 | +0.000077 (65.6%) | **0.0162** | +0.01077 | -0.002879 (-1241.22×) | 0.1436 | +0.000000 / -0.000007 |
| 3 | 1.50 | 0.2 | 32 | -0.000130 | +0.000095 | +0.000048 | +0.000038 (29.6%) | **0.3350** | +0.00909 | -0.001537 (-32.14×) | 0.1035 | +0.000000 / +0.000016 |
| 4 | 0.00 | 5.0 | 16 | -0.000415 | +0.000236 | +0.000277 | +0.000122 (29.4%) | **0.5405** | +0.00998 | -0.001176 (-4.24×) | 0.0998 | +0.000005 / +0.000002 |
| 4 | 0.00 | 5.0 | 32 | -0.000416 | +0.000284 | +0.000182 | +0.000063 (15.1%) | **0.3910** | +0.00988 | -0.000604 (-3.31×) | 0.0773 | +0.000041 / +0.000001 |
| 5 | 0.25 | 5.0 | 16 | -0.000405 | +0.000230 | +0.000269 | +0.000114 (28.2%) | 0.5388 | +0.01103 | -0.000955 (-3.55×) | 0.0957 | +0.000014 / +0.000000 |
| 5 | 0.25 | 5.0 | 32 | -0.000408 | +0.000280 | +0.000175 | +0.000059 (14.4%) | 0.3848 | +0.01136 | -0.000504 (-2.87×) | 0.0740 | +0.000055 / +0.000000 |
| 6 | 0.75 | 5.0 | 16 | -0.000232 | +0.000058 | +0.000249 | +0.000091 (39.1%) | **0.8109** | +0.00788 | -0.000540 (-2.16×) | 0.0886 | -0.000032 / +0.000000 |
| 6 | 0.75 | 5.0 | 32 | -0.000232 | +0.000116 | +0.000153 | +0.000045 (19.5%) | **0.5689** | +0.00758 | -0.000227 (-1.48×) | 0.0680 | +0.000012 / +0.000000 |
| 7 | 1.50 | 5.0 | 16 | -0.000122 | -0.000039 | +0.000217 | +0.000076 (62.3%) | **1.2213** | +0.00631 | -0.000670 (-3.08×) | 0.0889 | -0.000055 / +0.000000 |
| 7 | 1.50 | 5.0 | 32 | -0.000125 | +0.000024 | +0.000128 | +0.000038 (30.0%) | **0.8427** | +0.00567 | -0.000351 (-2.74×) | 0.0653 | -0.000011 / +0.000000 |

### Archive `1/ppc -> 0` Linear Extrapolation at Fixed `dx = 0.125` (`2*X_32 - X_16`)
These are linear `1/ppc -> 0` extrapolations at fixed grid spacing `dx = 0.125` (`dt = 0.04`), not grid-and-`ppc`-converged values (see Section 5 for the `dx = 0.0625` comparison).
- `tau = 0.2`: `dKe/dK_inf` = **`0.6936`** (`g=0`), **`0.6670`** (`g=0.25`), **`0.6221`** (`g=0.75`), **`0.6549`** (`g=1.50`); `dEtot_inf in [-1e-6, 0]`; `dEtot(16/32) = 1.994–2.041`; `jet_e(16/32) = 1.359–1.400`.
- `tau = 5.0`: `dKe/dK_inf` = **`0.2080`** (`g=0`), **`0.1983`** (`g=0.25`), **`0.2467`** (`g=0.75`), **`0.3086`** (`g=1.50`); `dEtot_inf in [-1e-6, +4e-6]`; `dEtot(16/32) = 1.938–2.026`; `jet_e(16/32) = 1.291–1.362`.

### Terminal Spectral Fits (`E >= 0.006`, `h >= 1e-6`)
- All 16 strata of the **hotter** species (`tau = 0.2` electrons, `tau = 5.0` ions) are purely thermal **Maxwell-Boltzmann** distributions (`MB R^2 = 0.998424–0.999973` vs power-law `PL R^2 = 0.931149–0.961144`, `E_max = 0.0205–0.0365`).
- The sole exception is **`c=4` (`g=0, tau=5.0`) cold electrons**, which fit `PL R^2 = 0.993979` (`p = 5.20`, `ppc=16`) / `0.995196` (`p = 4.83`, `ppc=32`) vs `MB R^2 = 0.984924 / 0.978984` across bins 38–42 (`E >= 0.006, h >= 1e-6`). **Correction (Revision 2):** We retract our earlier claim that this tail shrinks monotonically with `ppc`, vanishes at `ppc = 128`, and is thereby proven to be an `O(1/ppc)` artifact. In `solve.cpp`/`solve_fixed.cpp`, each macroparticle adds `density(y_0) / (m * ppc)` to its log-energy bin (`m = 128 * 64 = 8192`), with `density ∈ [1.152956, 3.000000]` globally at `Ly = 8` (and `[1.183767, 3.000000]` for sheet-origin `sh0` particles; `spectrum_up0 == 0` in bins 40–43 for all controls tabulated below). Bin edges are `[10^(b/8 - 7), 10^((b+1)/8 - 7))`: bin 40 `[0.01000, 0.01334)` (center `0.01155`), bin 41 `[0.01334, 0.01778)` (`0.01540`), bin 42 `[0.01778, 0.02371)` (`0.02054`), bin 43 `[0.02371, 0.03162)` (`0.02738`).

| Dataset | `ppc` | Bin 40 (`0.01155`) | Bin 41 (`0.01540`) | Bin 42 (`0.02054`) | Bin 43 (`0.02738`) |
|---|---:|---:|---:|---:|---:|
| `c4_fix_p16` (1 seed) | 16 | `2.27e-5` (`1–2` `sh0`) | `3.53e-5` (`2–3` `sh0`; `2–4` global) | `1.72e-5` (`1` `sh0`) | `0` (`0`) |
| `c4_fix` (1 seed) | 32 | `3.97e-5` (`4–8` `sh0`; `4–9` global) | `0` (`0`) | `1.14e-5` (`1–2` `sh0`) | `0` (`0`) |
| `c4_fix_p64` (1 seed) | 64 | `1.59e-5` (`3–7` `sh0`) | `5.71e-6` (`1–2` `sh0`) | `0` (`0`) | `0` (`0`) |
| `c4_fix_p128` (1 seed) | 128 | `2.67e-6` (`1–2` `sh0`) | `0` (`0`) | `0` (`0`) | `0` (`0`) |
| `h0_t50_fix_p32` (`pert=0`) | 32 | `0` (`0`) | `2.22e-5` (`2–4` `sh0`; `2–5` global) | `1.13e-5` (`1–2` `sh0`) | `1.00e-5` (`1–2` `sh0`) |
| `h0_t50_fix_p64` (`pert=0`) | 64 | `1.09e-5` (`2–4` `sh0`) | `9.53e-6` (`2–4` `sh0`) | `5.72e-6` (`1–2` `sh0`) | `0` (`0`) |
| Archive `c=4` (32 seeds) | 16 | `4.48e-5 ± 5.49e-6` (`28/32`, `72–149` tot.) | `1.04e-5 ± 3.24e-6` (`11/32`, `17–32` tot.) | `2.53e-6 ± 1.21e-6` (`4/32`, `4–8` tot.) | `0` (`0/32`, `0`) |
| Archive `c=4` (32 seeds) | 32 | `2.59e-5 ± 3.02e-6` (`29/32`, `80–173` tot.) | `9.70e-6 ± 1.82e-6` (`18/32`, `29–63` tot.) | `2.26e-6 ± 7.72e-7` (`7/32`, `7–13` tot.) | `3.57e-7 ± 3.57e-7` (`1/32`, `1–2` tot.) |

In the single-seed `c4_fix` scan (`ppc = 16, 32, 64, 128`), neither bin 40 (`2.27e-5, 3.97e-5, 1.59e-5, 2.67e-6`) nor bin 41 (`3.53e-5, 0, 5.71e-6, 0`) decreases monotonically, and bins 41 and 42 hold only zero to about four macroparticles (`0–3` `sh0`, up to `4` under the global `Ly = 8` lower density bound `1.153`). In the 32-seed `c=4` archive (mean ± SEM; macroparticle counts are summed per-seed integer bounds `[Σ ceil(w_s/3.0), Σ floor(w_s/1.153)]` since archive JSON does not store `spectrum_up0`), bin 40 drops from `4.48e-5` to `2.59e-5` (`+1.89e-5 ± 6.27e-6`, `+3.02σ`), whereas **bins 41 and 42 are unchanged within errors** between `ppc = 16` and `ppc = 32`: bin 41 reads `1.04e-5` vs `9.70e-6` (`+7.09e-7 ± 3.72e-6`, `+0.19σ`), and bin 42 reads `2.53e-6` vs `2.26e-6` (`+2.75e-7 ± 1.44e-6`, `+0.19σ`). Accordingly, the **`ppc` dependence of this high-`E` tail is unresolved by counting statistics** (resolving it would require multi-seed ensembles at `ppc = 64` and `128`). We retain the `pert = 0` no-reconnection controls (`h0_t50_fix_p32`, which reaches bin 43 with `1–2` macroparticles, and `h0_t50_fix_p64`, which populates bins 40–42 up to `E = 0.02054`) as evidence that this tail **does not require reconnection**.

---

## 5. Patched Solver Verification and 54 Controlled Runs (`data/controls.json.gz`)

### Unit Tests (`solve_fixed --mode unit`)
- `UNIT_BORIS`: 2nd-order convergence ratios `3.9937`, `3.9984`; `max |dgamma|/gamma = 2.12e-16`.
- `UNIT_EXB_OK`: target `0.05`, measured `0.0500395`.
- `UNIT_WORK`: `err_ex = 2.71e-18`, `err_split = 2.71e-18`, pre-rotation `v_-` `err_pre = 6.55e-6`.
- `UNIT_MAXWELL`: vacuum dispersion error `1.08e-14`.
- `UNIT_JUTTNER` (`theta = 0.0525`): exact Gamma-mixture `p/(nT) = 0.9991`, `E/(nT) = 1.5923` vs legacy Gaussian-`u` `p/(nT) = 0.8936`, `E/(nT) = 1.4144`.
- `UNIT_ZENITANI` (`v_d = -0.05128`): exact drifting boost `<v_z>/v_d = 1.0019` vs legacy naive boost `0.9710`.

### Archive Compatibility (`flags = 0`, `rep = 1`, `ppc = 32`)
- `compat_c3` (`g=1.5, tau=0.2`) and `compat_c7` (`g=1.5, tau=5.0`): **`0.00e+00`** difference at `snap = 0, 1, 10, AND 32`.
- `compat_c0` (`g=0.0, tau=0.2`) and `compat_c4` (`g=0.0, tau=5.0`): **`0.00e+00`** at `snap = 0, 1, 10`, with tiny late-time chaotic Lyapunov drift at `snap = 32` (`|dEb| = 1.46e-6` and `1.05e-7`, `|dKi| = 8.79e-7` and `1.20e-7`).
- Across **all 54 runs**: `max_work_err = 7.488e-21`, `max_dgamma_split_err = 7.488e-21`, `max_reg_sum_err = 5.584e-18`.

### `ppc = 16 -> 32 -> 64 -> 128` Scan and Fixed-`dx = 0.125` Extrapolation (`all fix = 1`)

All `-> ∞` rows below are **linear `1/ppc -> 0` extrapolations at fixed grid spacing `dx = 0.125` (`dt = 0.04`)**, not grid-and-`ppc`-converged values, because no `ppc` scan was executed at `dx = 0.0625`.

| Run | `ppc` | `dEb` | `dKi` | `dKe` | `dEtot` (`%|dEb|`) | `dKe/dK` | `work_epar_i` | `work_epar_e` | `dFlux` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `c0_fix_p16` | 16 | -0.000383 | +0.000201 | +0.000213 | +0.000068 (17.8%) | 0.5147 | +0.000069 | -0.000068 | +0.02444 |
| `c0_fix` | 32 | -0.000339 | +0.000140 | +0.000216 | +0.000034 (10.1%) | 0.6073 | +0.000046 | -0.000044 | +0.01881 |
| `c0_fix_p64` | 64 | -0.000326 | +0.000114 | +0.000219 | +0.000016 (4.9%) | 0.6580 | +0.000036 | -0.000022 | +0.01785 |
| `c0_fix_p128` | 128 | -0.000305 | +0.000095 | +0.000213 | +0.000008 (2.6%) | **0.6917** | +0.000028 | -0.000012 | +0.01553 |
| **`c0_fix -> ∞` (`dx=0.125`)** | ∞ | **-0.000299** | **+0.000082** | **+0.000217** | **-0.000001** | **0.7266** | +0.000023 | -0.000007 | — |
| `c4_fix_p16` | 16 | -0.000349 | +0.000184 | +0.000261 | +0.000119 (34.1%) | 0.5862 | -0.000033 | +0.000098 | +0.01008 |
| `c4_fix` | 32 | -0.000352 | +0.000231 | +0.000170 | +0.000060 (17.1%) | 0.4250 | -0.000013 | +0.000053 | +0.00966 |
| `c4_fix_p64` | 64 | -0.000345 | +0.000252 | +0.000118 | +0.000032 (9.2%) | 0.3181 | -0.000003 | +0.000026 | +0.00947 |
| `c4_fix_p128` | 128 | -0.000356 | +0.000273 | +0.000096 | +0.000016 (4.4%) | **0.2593** | +0.000004 | +0.000013 | +0.00990 |
| **`c4_fix -> ∞` (`dx=0.125`)** | ∞ | **-0.000352** | **+0.000281** | **+0.000072** | **+0.000002** | **0.2041** | +0.000008 | +0.000002 | — |
| `c3_fix` | 32 | -0.000091 | +0.000093 | +0.000006 | +0.000037 (40.5%) | **0.0600** | +0.000014 | -0.000043 | +0.01152 |
| `c3_fix_p64` | 64 | -0.000096 | +0.000064 | +0.000035 | +0.000018 (19.0%) | **0.3539** | +0.000012 | -0.000017 | +0.00897 |
| **`c3_fix -> ∞` (`dx=0.125`)** | ∞ | **-0.000100** | **+0.000035** | **+0.000064** | **-0.000000** | **0.6463** | +0.000010 | +0.000010 | — |
| `c7_fix` | 32 | -0.000103 | +0.000011 | +0.000120 | +0.000038 (36.7%) | **0.9185** | -0.000004 | +0.000085 | +0.00636 |
| `c7_fix_p64` | 64 | -0.000104 | +0.000043 | +0.000073 | +0.000018 (17.3%) | **0.6299** | -0.000001 | +0.000050 | +0.00663 |
| **`c7_fix -> ∞` (`dx=0.125`)** | ∞ | **-0.000105** | **+0.000075** | **+0.000026** | **-0.000002** | **0.2592** | +0.000001 | +0.000016 | — |

Notice that at fixed `dx = 0.125`, the `c0_fix -> ∞` (`0.7266`) and `c4_fix -> ∞` (`0.2041`) extrapolations agree tightly with both the 512-run archive `dx = 0.125` `1/ppc -> 0` extrapolations (`0.6936` and `0.2080`) **and** the paired `pert = 0` Harris subtraction (`c0_fix - h0_t02_fix_p32`: `0.6949`; `c4_fix - h0_t50_fix_p32`: `0.1969`). At fixed `dx = 0.125`, **virtually all apparent `work_epar_e` at `g = 0` is `O(1/ppc)` noise** (`-6.8e-5 -> -4.4e-5 -> -2.2e-5 -> -1.2e-5` in `c0_fix`; `+9.8e-5 -> +5.3e-5 -> +2.6e-5 -> +1.3e-5` in `c4_fix`).

### Key Physical & Resolution Controls (`all fix = 1`)

| Run | Setup | `dEb` | `dKi` | `dKe` | `dEtot` (`%|dEb|`) | `dKe/dK` | `dFlux` |
|---|---|---:|---:|---:|---:|---:|---:|
| `eq_g00_p32` | `Ly=8, g=0, tau=1.0` | -0.000336 | +0.000190 | +0.000176 | +0.000043 (12.7%) | 0.4819 | +0.01538 |
| `eq_g15_p32` | `Ly=8, g=1.5, tau=1.0` | -0.000095 | +0.000055 | +0.000061 | +0.000039 (41.4%) | 0.5262 | +0.00575 |
| `ly16_g00_t02_p64` | `Ly=16, g=0, tau=0.2, t=200` | -0.000548 | +0.000203 | +0.000352 | +0.000014 (2.6%) | **0.6338** | +0.08223 |
| `ly16_g00_t50_p64` | `Ly=16, g=0, tau=5.0, t=200` | -0.000345 | +0.000252 | +0.000115 | +0.000027 (7.9%) | **0.3133** | +0.04271 |
| `ly16_g00_t10_p32` | `Ly=16, g=0, tau=1.0, t=200` | -0.000483 | +0.000278 | +0.000231 | +0.000036 (7.4%) | 0.4545 | +0.05992 |
| `ly16_g15_t02_p32` | `Ly=16, g=1.5, tau=0.2, t=200` | -0.000135 | +0.000089 | +0.000059 | +0.000034 (25.3%) | 0.3993 | +0.03732 |
| `ly16_g15_t50_p32` | `Ly=16, g=1.5, tau=5.0, t=200` | -0.000124 | +0.000031 | +0.000119 | +0.000034 (27.2%) | 0.7954 | +0.03546 |
| `t210_t02_p32` | `Ly=8, g=0, tau=0.2, t=210` | -0.000435 | +0.000188 | +0.000278 | +0.000053 (12.3%) | 0.5961 | +0.04151 |
| `t210_t50_p32` | `Ly=8, g=0, tau=5.0, t=210` | -0.000353 | +0.000202 | +0.000235 | +0.000099 (27.9%) | 0.5375 | +0.02417 |
| `mi100_t02_p32` | `m_i/m_e=100, dt=0.02, tau=0.2` | -0.000399 | +0.000167 | +0.000249 | +0.000054 (13.6%) | 0.5988 | +0.02323 |
| `mi100_t50_p32` | `m_i/m_e=100, dt=0.02, tau=5.0` | -0.000359 | +0.000262 | +0.000172 | +0.000089 (24.7%) | 0.3970 | +0.01246 |
| `lx32_t02_p32` | `Lx=32, pert_mode=1, tau=0.2` | -0.000104 | +0.000074 | +0.000045 | +0.000033 (32.1%) | 0.3794 | +0.00844 |
| `lx32_t50_p32` | `Lx=32, pert_mode=1, tau=5.0` | -0.000112 | +0.000041 | +0.000122 | +0.000064 (57.1%) | 0.7502 | +0.00299 |
| `dx0625_t02_p16` | `dx=0.0625, dt=0.02, ppc=16, t=100` | -0.000312 | +0.000157 | +0.000148 | +0.000010 (**3.1%**) | 0.4851 | +0.00961 |
| `dx0625_t50_p16` | `dx=0.0625, dt=0.02, ppc=16, t=100` | -0.000335 | +0.000191 | +0.000161 | +0.000023 (**6.9%**) | 0.4572 | +0.00382 |

### Same-End-Time (`t = 100.00`) Finer-Grid (`dx = 0.0625`) Comparison

Exact snapshot comparison at `t = 100.00` (`snap[24]` for `dx = 0.125, dt = 0.04`; `snap[32]` for `dx = 0.0625, dt = 0.02`; zero interpolation). Note that `dx = 0.0625, ppc = 16` uses `N/A = ppc/dx^2 = 4096` particles per unit area — **identical to `dx = 0.125, ppc = 64`**, not `ppc = 16` (`N/A = 1024`) — while still leaving `dx/lambda_De,up = 3.61` (`tau = 0.2`) and `8.07` (`tau = 5.0`), both `> 1`.

| Run | `dx` | `dt` | `ppc` | `N/A` | `dx/lamDe,up` | `dEb` | `dEtot` (`%|dEb|`) | `dKe/dK` | `work_epar (i, e)` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `c0_fix_p16` | 0.1250 | 0.04 | 16 | 1024 | 7.22 | -0.000313 | +0.0000511 (16.34%) | 0.4874 | (+6.1e-5, -5.6e-5) |
| `c0_fix_p64` | 0.1250 | 0.04 | 64 | 4096 | 7.22 | -0.000280 | +0.0000124 (4.43%) | **0.6331** | (+3.6e-5, -2.3e-5) |
| `dx0625_t02_p16` | 0.0625 | 0.02 | 16 | 4096 | 3.61 | -0.000312 | +0.0000097 (**3.10%**) | **0.4851** | (+5.6e-5, -6.5e-5) |
| `c4_fix_p16` | 0.1250 | 0.04 | 16 | 1024 | 16.14 | -0.000316 | +0.0000885 (28.02%) | 0.5232 | (-2.3e-5, +7.3e-5) |
| `c4_fix_p64` | 0.1250 | 0.04 | 64 | 4096 | 16.14 | -0.000321 | +0.0000228 (7.10%) | **0.2877** | (-0.1e-5, +1.7e-5) |
| `dx0625_t50_p16` | 0.0625 | 0.02 | 16 | 4096 | 8.07 | -0.000335 | +0.0000232 (**6.93%**) | **0.4572** | (-3.2e-5, +4.8e-5) |

Key takeaways (replacing our earlier mismatched-time `4.9×–5.7×` comparison, which had compared `dx = 0.125` at `t = 133.32` with `dx = 0.0625` at `t = 100.00`):
1. **Energy drift at the same end time `t = 100.00`:** Relative to `dx = 0.125, ppc = 16` (`N/A = 1024`), `dx = 0.0625, ppc = 16` (`N/A = 4096`) lowers `dEtot` by **`5.29×`** at `tau = 0.2` (`+5.11e-5 -> +9.66e-6`, `16.34% -> 3.10%` of `|dEb|`, **`5.28×`** in fraction) and by **`3.81×`** at `tau = 5.0` (`+8.85e-5 -> +2.32e-5`, `28.02% -> 6.93%`, **`4.04×`** in fraction). However, relative to **`dx = 0.125, ppc = 64` at the same particle density per unit area (`N/A = 4096`)**, `dEtot` drops only **`1.28×`** at `tau = 0.2` (`+1.24e-5 -> +9.66e-6`, `4.43% -> 3.10%`, `1.43×` in fraction) and is virtually **unchanged** at `tau = 5.0` (`+2.28e-5 -> +2.32e-5`, **`0.98×`**; `7.10% -> 6.93%`, `1.02×` in fraction). Thus, most of the drift reduction relative to `dx = 0.125, ppc = 16` comes from the `4×` higher particle count per unit area rather than resolving Debye aliasing alone (especially at `tau = 5.0`, where `dx/lambda_De,up = 8.07` remains strongly under-resolved; Langdon 1970).
2. **Electron share `dKe/dK` at `dx = 0.0625, ppc = 16` is *not* close to the same-`N/A` `dx = 0.125, ppc = 64` values:** At `t = 100.00`, `dx0625_t02_p16` gives **`0.4851`** vs **`0.6331`** (`c0_fix_p64`, difference `-0.1480`) and `dx0625_t50_p16` gives **`0.4572`** vs **`0.2877`** (`c4_fix_p64`, difference `+0.1695`). Instead, both finer-grid `ppc = 16` shares sit close to the coarse-grid **`ppc = 16`** values at `t = 100.00` (`0.4874` in `c0_fix_p16`, `0.5232` in `c4_fix_p16`) and exhibit similarly elevated hot-to-cold `work_epar` (`+5.6e-5, -6.5e-5` vs `+6.1e-5, -5.6e-5` at `tau = 0.2`; `-3.2e-5, +4.8e-5` vs `-2.3e-5, +7.3e-5` at `tau = 5.0`). A multi-`ppc` scan at `dx = 0.0625` (and finer `dx` resolving `lambda_De,up`) would be required before treating any `1/ppc -> 0` extrapolation as grid-and-`ppc`-converged.
3. In `Ly = 16` (`beta_lobe ≈ 0.053`, `t_end = 200`), linear `1/ppc -> 0` extrapolation at fixed `dx = 0.125` yields `dKe/dK_inf =` **`0.6606`** (`tau=0.2`) and **`0.2137`** (`tau=5.0`), with `tau = 1.0` (`ppc=32`) near `0.4545` — still far from a universal `~1:4` cold-inflow exhaust heating ratio (`Delta T_e ≈ 0.017 m_i V_Ar^2` observed, Phan et al. 2013; `Delta T_e ≈ 0.033 m_i c_Ar^2` simulated, Shay et al. 2014; `Delta T_i ≈ 0.13 m_i V_AL,asym^2`, Phan et al. 2014; Haggerty et al. 2015; Yin et al. 2024, 2025). Combined lobe-origin share `dK_up0/dK` across the 5 `Ly = 16, g = 0` runs spans **`-0.53%` (`ly16_g00_t50_p64`) to `+2.36%` (`ly16_g00_t02_p32`)** (not uniformly `< 2%`), while across all 29 `g = 0` reconnection controls it reaches **`+12.68%` (`mi100_t02_p32`)** and **`+10.85%` (`lx32_t02_p32`)** (details below).
4. **Exact 5-region fixed-rectangle Boris work budget** (`max_reg_sum_err <= 5.58e-18`): Function `classify_region` in `data/solve_fixed.cpp.gz` (lines 168–181) partitions the box into **five fixed axis-aligned rectangles** — *not* contours of the magnetic flux function `psi(x, y, t)` — using periodic distances `dy = min(pdist(y, 0.25 Ly, Ly), pdist(y, 0.75 Ly, Ly))`, `dxX = pdist(x, 0.5 Lx, Lx)`, and `dxO = pdist(x, 0.0, Lx)` from both Harris sheets:
   - `diff_X` (index 0): `dxX <= min(1.5, Lx/6)` and `dy <= 0.75` (inner `EDR` subset: `dxX <= 0.5, dy <= 0.4`);
   - `island_O` (index 1): `dxO <= min(2.5, Lx/5)` and `dy <= 1.25` (excluding `diff_X`);
   - `exhaust` (index 2): `dy <= 1.0` (excluding `diff_X`, `island_O`);
   - **`outer_strip`** (index 3, formerly mislabeled `'sep'` in the immutable `data/solve_fixed.cpp.gz` line 179 comment): `1.0 < dy <= 1.6` for `dxO > min(2.5, Lx/5)` and `1.25 < dy <= 1.6` for `dxO <= min(2.5, Lx/5)`. Direct integration of the initial-field flux function `psi(x, y)` (verified to `|dpsi/dy - B_x| = 1.57e-12`, `|-dpsi/dx - B_y| = 1.97e-13`) shows the separatrix passing through the X-point reaches a maximum height at the O-point of only **`0.830 d_i`** (`Lx=16, Ly=8, e=1.15, pert_mode=0`), **`0.770 d_i`** (`Lx=16, Ly=8, e=1.00, pert_mode=0`), **`0.796 d_i`** (`Lx=16, Ly=16, e=1.00, pert_mode=0`), and **`0.532 d_i`** (`Lx=32, Ly=8, e=1.00, pert_mode=1`). Because the initial separatrix lies **entirely outside** the `1.0 < dy <= 1.6 d_i` strip, index 3 is renamed `outer_strip` here and in `README.md`, `log.md`, `summary.json`, and the issue, and all interpretation of it as a separatrix contribution is dropped. (`data/solve_fixed.cpp.gz` is kept unmodified for SHA-256 continuity, and `data/controls.json.gz` stores only numeric `work_reg[0..4]`.)
   - `upstream` (index 4): `dy > y_up_cut = 1.6 d_i` (also the `t = 0` boundary between `up0` and `sh0` particles).

| Run | Species | `work_exact` | `diff_X` (%) | `island_O` (%) | `exhaust` (%) | `outer_strip` (%) | `upstream` (%) | Inner `EDR` |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `c0_fix_p128` | ions | +0.000095 | +2.4e-5 (25.5%) | +1.5e-5 (16.3%) | +5.0e-5 (52.4%) | +5e-6 (5.0%) | +1e-6 (0.9%) | +6e-6 |
| `c0_fix_p128` | electrons | +0.000213 | +6.8e-5 (32.1%) | +2.3e-5 (10.8%) | +1.01e-4 (47.3%) | +1.7e-5 (7.9%) | +4e-6 (1.9%) | +2.1e-5 |
| `c4_fix_p128` | ions | +0.000273 | +5.4e-5 (19.8%) | +4.0e-5 (14.5%) | +1.71e-4 (62.7%) | +8e-6 (2.8%) | +0e-6 (0.2%) | +1.2e-5 |
| `c4_fix_p128` | electrons | +0.000096 | +2.2e-5 (22.6%) | +1.8e-5 (18.5%) | +4.7e-5 (49.1%) | +7e-6 (7.1%) | +3e-6 (2.7%) | +7e-6 |
| `ly16_g00_t02_p64` | ions | +0.000203 | +8.0e-5 (39.5%) | +9e-6 (4.6%) | +1.01e-4 (49.7%) | +8e-6 (4.1%) | +4e-6 (2.1%) | +2.1e-5 |
| `ly16_g00_t02_p64` | electrons | +0.000352 | +1.70e-4 (48.3%) | -3.1e-5 (-8.8%) | +1.85e-4 (52.6%) | +1.9e-5 (5.4%) | +9e-6 (2.5%) | +5.5e-5 |
| `ly16_g00_t50_p64` | ions | +0.000252 | +9.6e-5 (38.3%) | +1.2e-5 (4.7%) | +1.29e-4 (51.2%) | +1.0e-5 (4.1%) | +4e-6 (1.7%) | +2.4e-5 |
| `ly16_g00_t50_p64` | electrons | +0.000115 | +4.3e-5 (37.1%) | +1.6e-5 (14.0%) | +3.9e-5 (34.3%) | +8e-6 (6.8%) | +9e-6 (7.8%) | +1.5e-5 |

Exact **`g = 0` reconnection-control ranges** (replacing the earlier erroneous "`71–92%`" and "`< 2%`" headlines). There are **29 `g = 0` reconnection controls** (`guide = 0, pert > 0, uniform = 0`: `c0_e1`, `c0_e1_jp`, `c0_e1_jp_mj`, `c0_fix`, `c0_fix_p16`, `c0_fix_p64`, `c0_fix_p128`, `c4_e1_jp`, `c4_e1_jp_mj`, `c4_fix`, `c4_fix_p16`, `c4_fix_p64`, `c4_fix_p128`, `compat_c0`, `compat_c4`, `dx0625_t02_p16`, `dx0625_t50_p16`, `eq_g00_p32`, `lx32_t02_p32`, `lx32_t50_p32`, `ly16_g00_t02_p32`, `ly16_g00_t02_p64`, `ly16_g00_t10_p32`, `ly16_g00_t50_p32`, `ly16_g00_t50_p64`, `mi100_t02_p32`, `mi100_t50_p32`, `t210_t02_p32`, `t210_t50_p32`; the other 12 `g = 0` runs are 6 `pert = 0` Harris baselines and 6 `uniform = 1` runs, and 13 runs have `g > 0`):
- **`exhaust + diff_X` (fixed rectangles):**
  - *4 table runs* (`c0_fix_p128`, `c4_fix_p128`, `ly16_g00_t02_p64`, `ly16_g00_t50_p64`): per-species **`71.4%` (`ly16_g00_t50_p64` e) to `100.9%` (`ly16_g00_t02_p64` e)** (exceeding 100% because `island_O` is `-8.8%`); combined (`i+e`) **`78.9%` (`c0_fix_p128`) to `96.6%` (`ly16_g00_t02_p64`)**.
  - *All 29 `g = 0` reconnection controls*: per-species **`17.0%` (`lx32_t02_p32` e) to `116.8%` (`lx32_t50_p32` i)** (ions `69.4%` [`dx0625_t02_p16`] to `116.8%` [`lx32_t50_p32`]; electrons `17.0%` [`lx32_t02_p32`] to `100.9%` [`ly16_g00_t02_p64`]); combined (`i+e`) **`54.7%` (`lx32_t02_p32`) to `96.6%` (`ly16_g00_t02_p64`)**. (16 baseline-geometry runs `Lx=16, Ly=8, m_i/m_e=25, t_end=133.32`: per-species `53.7%` [`c4_fix_p16` e] to `99.3%` [`c4_fix_p16` i]; combined `72.6%` [`c4_fix_p16`] to `79.7%` [`c4_fix_p128`].)
- **Inner `EDR` subset:** `4.5%` (`c4_fix_p128` i) to `15.7%` (`ly16_g00_t02_p64` e) in the 4 table runs (combined `5.1%–13.7%`); **`0.7%` (`lx32_t50_p32` e) to `15.7%` (`ly16_g00_t02_p64` e)** across all 29 `g = 0` reconnection controls (combined `0.8%–13.7%`).
- **`tau = 5.0` electron `exhaust + diff_X` rises monotonically with `ppc` (not plateaued):** **`53.7%` (`c4_fix_p16`) -> `58.5%` (`c4_fix`, `ppc=32`) -> `64.7%` (`c4_fix_p64`) -> `71.7%` (`c4_fix_p128`)** (while `island_O`, `outer_strip`, and `upstream` shrink from `25.4% -> 18.5%`, `13.9% -> 7.1%`, and `7.0% -> 2.7%`, and ion `exhaust + diff_X` decreases from `99.3% -> 89.5% -> 83.9% -> 82.5%`). Likewise, `ly16_g00_t50` electrons rise from `63.8%` (`ppc=32`) to `71.4%` (`ppc=64`).
- **Lobe-origin share `dK_up0 / dK` (`== work_up0 / work_exact`):**
  - *All 29 `g = 0` reconnection controls*: combined (`i+e`) spans **`-4.46%` (`c4_fix_p128`) to `+12.68%` (`mi100_t02_p32`)** (with **`lx32_t02_p32` at `+10.85%`**, `c0_fix_p16` `+6.36%`, `t210_t02_p32` `+4.08%`, `c0_fix` `+2.91%`, `c0_e1_jp_mj` `+2.42%`, `ly16_g00_t02_p32` `+2.36%`); per-species spans **`-30.34%` (`lx32_t50_p32` i) to `+24.04%` (`lx32_t02_p32` e)** (`mi100_t02_p32` e: `+20.90%`).
  - *5 `Ly = 16, g = 0` runs*: combined `-0.53%` (`ly16_g00_t50_p64`) to `+2.36%` (`ly16_g00_t02_p32`). *4 high-`ppc` table runs*: combined `-4.46%` (`c4_fix_p128`) to `+0.02%` (`ly16_g00_t02_p64`).
- **Strong guide field (`g = 1.50`):** The hotter species experiences persistent negative work (cooling) inside the dense `n = 3` O-point rectangle (`O_e = -7.7e-5` in `c3_fix_p64` and `-1.02e-4` in `ly16_g15_t02_p32`; `O_i = -6.8e-5` in `c7_fix_p64` and `-7.4e-5` in `ly16_g15_t50_p32`), compounding the `O(1/ppc)` inversion.

---

## 6. Explicit Scope Limits (What Is *Not* Solved)

This submission is strictly a **partial result** (audit, solver fixes, and 2D reduced-parameter characterization):
- **Not solar-flare realistic:** `m_i/m_e = 25` (`100` in one control) vs proton `1836`; `v_A/c = 0.119` vs coronal `~0.003–0.03`; `Lx = 16–32 d_i` vs macroscale `~10^6–10^7 d_i`; strictly 2D (`nz = 1`), lacking 3D kink/turbulence transport (Dahlin et al. 2017; Li et al. 2019; Zhang et al. 2021).
- **No nonthermal flare power-law budget (and unresolved `c=4` electron tail):** No extended nonthermal electron or proton power-law spectrum forms; all hot-species spectra are Maxwell-Boltzmann. The sparse high-`E` `c=4` cold-electron tail (bins 41–42) holds only zero to about four macroparticles per single-seed run (`0–3` `sh0`, `0–4` global) and is unchanged within errors between `ppc = 16` and `32` in the 32-seed archive, so its `ppc` dependence is **unresolved by counting statistics** (not proven to vanish as an `O(1/ppc)` artifact); its appearance in the `pert = 0` no-reconnection controls (`h0_t50_fix_p32`, `h0_t50_fix_p64`) shows it does not require reconnection.
- **No flux-surface-tracked region budget or `dx = 0.0625` `ppc` scan:** The `classify_region` budget uses five fixed axis-aligned rectangles (not contours of `psi(x, y, t)`), and no `ppc` scan was run at `dx = 0.0625` (where `dx/lambda_De,up = 3.61` and `8.07` remain `> 1`), so `1/ppc -> 0` values are fixed-`dx = 0.125` extrapolations rather than grid-and-`ppc`-converged results.
- **No radiation, escape, Coulomb collisions, X-ray, gamma-ray, or coronal spectroscopy modeling** (cf. Emslie et al. 2012; Russell et al. 2025; To & Russell 2026; Allred et al. 2026).

---

## 7. Verified References

1. A. J. B. Russell et al. (2025), *UK White Paper on Magnetic Reconnection*, [arXiv:2512.11631](https://arxiv.org/abs/2512.11631).
2. Q. Zhang, F. Guo, W. Daughton, X. Li, et al. (2021), *Efficient Nonthermal Ion and Electron Acceleration Enabled by the Flux-Rope Kink Instability in 3D Nonrelativistic Magnetic Reconnection*, Phys. Rev. Lett. **127**, 185101, [arXiv:2105.04521](https://arxiv.org/abs/2105.04521), DOI: `10.1103/PhysRevLett.127.185101`.
3. Z. Yin, J. F. Drake, M. Swisdak (2025), *Probing Proton versus Electron Heating and Energization during Magnetic Reconnection*, ApJ **995**(2), 159, [arXiv:2508.00119](https://arxiv.org/abs/2508.00119), DOI: `10.3847/1538-4357/ae18cd`.
4. H. Da, J. F. Drake, M. Swisdak (2026), *Plasma Heating and Energization in Hot-Onset Flare Precursor Events*, ApJL **1009**, L20, [arXiv:2609.12215](https://arxiv.org/abs/2609.12215), DOI: `10.3847/2041-8213/aea4ad`.
5. A. J. B. Russell, V. Polito, P. Testa, B. De Pontieu, S. A. Belov (2025), *Solar Flare Ion Temperatures*, ApJL **990**, L39, DOI: `10.3847/2041-8213/adf74a`.
6. J. C. Allred, G. S. Kerr, S. E. Guidoni, J. T. Dahlin, et al. (2026), *A New Framework for Modeling Solar Flares from MHD to Kinetic Processes*, [arXiv:2610.02149](https://arxiv.org/abs/2610.02149).
7. Z. Ren, X. Cheng, Y. Wang, M. Ding (2026), *Electron acceleration by turbulent reconnection in solar flares*, [arXiv:2609.02151](https://arxiv.org/abs/2609.02151).
8. A. S. H. To, A. J. B. Russell (2026), *Nonthermal line broadening at solar flare footpoints is primarily field-aligned*, [arXiv:2606.06577](https://arxiv.org/abs/2606.06577).
9. T. D. Phan et al. (2013), *Electron bulk heating in magnetic reconnection at Earth's magnetopause: Dependence on the inflow Alfvén speed and magnetic shear angle*, Geophys. Res. Lett. **40**(17), 4475–4480, DOI: `10.1002/grl.50917`.
10. T. D. Phan et al. (2014), *Ion bulk heating in magnetic reconnection exhausts at Earth's magnetopause: Dependence on the inflow Alfvén speed and magnetic shear angle*, Geophys. Res. Lett. **41**(20), 7002–7010, DOI: `10.1002/2014GL061547`.
11. M. A. Shay, C. C. Haggerty, T. D. Phan, et al. (2014), *Electron Heating During Magnetic Reconnection: A Simulation Scaling Study*, Phys. Plasmas, [arXiv:1410.1206](https://arxiv.org/abs/1410.1206), DOI: `10.1063/1.4904203`.
12. C. C. Haggerty, M. A. Shay, J. F. Drake, T. D. Phan, C. T. McHugh (2015), *The competition of electron and ion heating during magnetic reconnection*, Geophys. Res. Lett. **42**(22), 9657–9665, DOI: `10.1002/2015GL065961`.
13. J. T. Dahlin, J. F. Drake, M. Swisdak (2014), *The Mechanisms of Electron Heating and Acceleration during Magnetic Reconnection*, Phys. Plasmas, [arXiv:1406.0831](https://arxiv.org/abs/1406.0831), DOI: `10.1063/1.4894484`.
14. J. T. Dahlin, J. F. Drake, M. Swisdak (2017), *The role of three-dimensional transport in driving enhanced electron acceleration during magnetic reconnection*, Phys. Plasmas, [arXiv:1706.00481](https://arxiv.org/abs/1706.00481), DOI: `10.1063/1.4986211`.
15. X. Li, F. Guo, H. Li, et al. (2019), *Formation of Power-law Electron Energy Spectra in Three-dimensional Low-beta Magnetic Reconnection*, ApJ, [arXiv:1909.01911](https://arxiv.org/abs/1909.01911), DOI: `10.3847/1538-4357/ab4268`.
16. H. Arnold, J. F. Drake, M. Swisdak, et al. (2021), *Electron Acceleration during Macroscale Magnetic Reconnection*, Phys. Rev. Lett. **126**, 135101, [arXiv:2011.01147](https://arxiv.org/abs/2011.01147), DOI: `10.1103/PhysRevLett.126.135101`.
17. M. E. Rowan, L. Sironi, R. Narayan (2019), *Electron and Proton Heating in Transrelativistic Guide Field Reconnection*, ApJ **873**, 2, [arXiv:1901.05438](https://arxiv.org/abs/1901.05438), DOI: `10.3847/1538-4357/ab03d7`.
18. G. R. Werner, D. A. Uzdensky, M. C. Begelman, et al. (2018), *Non-thermal particle acceleration in collisionless relativistic electron-proton reconnection*, MNRAS **473**(4), 4840–4861, [arXiv:1612.04493](https://arxiv.org/abs/1612.04493), DOI: `10.1093/mnras/stx2530`.
19. Z. Yin, J. F. Drake, M. Swisdak (2024), *Simultaneous Proton and Electron Energization during Macroscale Magnetic Reconnection*, ApJ **974**, 74, [arXiv:2407.10933](https://arxiv.org/abs/2407.10933), DOI: `10.3847/1538-4357/ad7131`.
20. A. G. Emslie, B. R. Dennis, A. Y. Shih, et al. (2012), *Global Energetics of Thirty-Eight Large Solar Eruptive Events*, ApJ **759**, 71, [arXiv:1209.2654](https://arxiv.org/abs/1209.2654), DOI: `10.1088/0004-637X/759/1/71`.
21. J. Birn et al. (2001), *Geospace Environmental Modeling (GEM) magnetic reconnection challenge*, J. Geophys. Res. **106**(A3), 3715–3719, DOI: `10.1029/1999JA900449`.
22. A. B. Langdon (1970), *Effects of the spatial grid in simulation plasmas*, J. Comput. Phys. **6**(2), 247–267, DOI: `10.1016/0021-9991(70)90024-0`.
23. S. Zenitani (2015), *Loading Relativistic Maxwell Distributions in Particle Simulations*, Phys. Plasmas **22**, 042116, [arXiv:1504.03910](https://arxiv.org/abs/1504.03910), DOI: `10.1063/1.4919383`.
