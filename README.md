# PC-008465: Solar-Flare Reconnection PIC Audit, Solver Fixes, and Region-Resolved Energy Partition

Partial, machine-verified audit, patched/diagnostic solver verification, and 54-run controlled convergence study for Physics Commons problem **`PC-008465`** (*Electron and ion energy partition across the solar flare reconnection system*).

## Headline Findings

1. **Shared solver lineage disclosed:** `data/solve.cpp.gz` (`10,803` bytes raw, `md5 = 09cf10e29988011193c770e57b33f8a9`) is byte-identical to sibling `fam03` submissions `PC-8963` (`#7317`), `PC-755` (`#7336`), `PC-4227` (`#7345`), `PC-3172` (`#7366`), and `PC-4850` (`#7368`).
2. **Complete 512-run archive verified:** 4 shards, **512/512 complete**, `failed = 0`, **16,896 snapshots**, zero `NaN`/`Inf`, `max_gauss = 1.371419e-18`, `max_divB = 4.089098e-18`, `max_etot_resid = 1.019000e-10`, `max_random_resid = 1.000000e-11`, `max_dP = 1.624329e-05`, `max_eb0_analytic_err = 7.656393e-12`, spectrum density sums in `[1.728870, 1.729486]`.
3. **Asymmetric relativistic & geometry defects identified and patched (`data/solve_fixed.cpp.gz`):** Lobe `beta(B_x0) = 0.136952` (`2.74×` nominal `0.05`), `dx/lambda_De,up = 7.22` (`tau=0.2`) and `16.14` (`tau=5.0`), accidental `e = 1.15` 2D boost + missing `J_z,pert`, and an asymmetric sheet-center Gaussian-`u` electron pressure deficit (**`10.33%`**, `<dp_yy> = -1.880e-4`, plus **`4.19%`** drift-current dilution at `tau = 0.2`, vs `2.67%` / `1.00%` at `tau = 5.0`). Implementing exact Gamma-mixture 3D Maxwell-Jüttner (`p/nT = 0.9991`) and rejection-free Zenitani (2015) drift weighting (`<v_z>/v_d = 1.0019`) slashes `t = 16.7` `pert = 0` sheet-collapse `|dEb|` by **`9.0×`**.
4. **`O(1/ppc)` self-heating & inter-species equilibration flip `dKe/dK` across `ppc` (fixed-`dx = 0.125` extrapolations):** Secular `dEtot` hits `65.6%` (`c=3, ppc=16`) and `62.3%` (`c=7, ppc=16`) of `|dEb|`. Across 4-point `ppc = 16 -> 32 -> 64 -> 128` (`c0_fix`, `c4_fix`) and 2-point `ppc = 32 -> 64` (`c3_fix`, `c7_fix`), linear **`1/ppc -> 0` extrapolations at fixed grid `dx = 0.125` (`dt = 0.04`)** yield **`dKe/dK_inf = 0.7266` (`g=0, tau=0.2`), `0.2041` (`g=0, tau=5.0`), `0.6463` (`g=1.5, tau=0.2`), `0.2592` (`g=1.5, tau=5.0`)** with `dEtot_inf ≈ 0` — matching the 512-run archive fixed-`dx = 0.125` extrapolations (`0.6936, 0.2080, 0.6549, 0.3086`) and paired `pert = 0` subtraction (`0.6949, 0.1969`), whereas finite-`ppc` strong-guide-field runs invert the ordering (`0.0162` vs `1.2213` at `ppc=16`; `0.0600` vs `0.9185` in fixed `ppc=32`). Because no `ppc` scan was run at `dx = 0.0625`, these are fixed-grid extrapolations rather than grid-and-`ppc`-converged values. At the **same end time `t = 100.00`**, `dx = 0.0625, dt = 0.02, ppc = 16` (`4096` particles/unit area, still `dx/lambda_De,up = 3.61` and `8.07`) gives **`dKe/dK = 0.4851` (`tau=0.2`) and `0.4572` (`tau=5.0`)** — far from the same-density `dx = 0.125, ppc = 64` values (`0.6331` and `0.2877`) and close to `dx = 0.125, ppc = 16` (`0.4874` and `0.5232`). At `t = 100.00`, `dEtot` drops `5.29×` (`16.34% -> 3.10%` of `|dEb|`, `5.28×` in fraction) and `3.81×` (`28.02% -> 6.93%`, `4.04×` in fraction) vs `dx = 0.125, ppc = 16`, but only `1.28×` (`4.43% -> 3.10%`) and `0.98×` (`7.10% -> 6.93%`) vs `dx = 0.125, ppc = 64`.
5. **Exact Boris work & fixed-rectangle 5-region budget, legacy diagnostic failures, and vanishing tail:** Legacy `int(JdotE_e)` has the **wrong sign in 16/16 strata** (`-1.48×` to **`-1,241.22×`**), `tail_frame` slices through the thermal sheet body at `3.429 T_hot,sheet = 17.143 T_cold,sheet` (`tail(0) = 0.000506` analytic vs `0.000500–0.000506` ions, `0.000356` electrons), and the apparent `c=4` electron power-law tail vanishes (`E = 0.0154, 0.0205 -> 0.0`) at `ppc = 128` while appearing even at `pert = 0`. Across all 54 controls, exact midpoint Boris work (`max_work_err = 7.488e-21`, `max_reg_sum_err = 5.584e-18`) is binned into **five fixed axis-aligned rectangles** (`classify_region` in `data/solve_fixed.cpp.gz`, lines 168–181 — not magnetic-flux contours): `diff_X`, `island_O`, `exhaust`, **`outer_strip`** (formerly mislabeled `'sep'` in the immutable source comment at line 179; it spans `1.0 < dy <= 1.6 d_i` outside `island_O` and `1.25 < dy <= 1.6 d_i` above `island_O`, whereas the initial-field separatrix stays within `dy <= 0.830 d_i` unpatched / `0.796 d_i` patched, completely outside that strip, so we drop any separatrix reading), and `upstream` (`dy > 1.6 d_i`). Across the **29 `g = 0` reconnection controls** (`guide = 0, pert > 0, uniform = 0`), per-species `exhaust + diff_X` ranges from **`17.0%` (`lx32_t02_p32` e) to `116.8%` (`lx32_t50_p32` i)** (combined `i+e`: `54.7%–96.6%`; 4 table runs: `71.4%` [`ly16_g00_t50_p64` e] to `100.9%` [`ly16_g00_t02_p64` e]), inner `EDR` spans `0.7%–15.7%` per species (`4.5%–15.7%` in the 4 table runs), and combined lobe-origin share `dK_up0/dK` spans **`-4.46%` (`c4_fix_p128`) to `+12.68%` (`mi100_t02_p32`)** (with `lx32_t02_p32` at `+10.85%`; 5 `Ly = 16, g = 0` runs: `-0.53%` to `+2.36%` [`ly16_g00_t02_p32`]). For `tau = 5.0` (`c4_fix`), electron `exhaust + diff_X` **still rises monotonically with `ppc`**: **`53.7%, 58.5%, 64.7%, 71.7%`** for `ppc = 16, 32, 64, 128` (and `63.8% -> 71.4%` in `ly16_g00_t50_p32 -> p64`).

Full `PC-008465` (3D macroscale realistic-`m_i/m_e`, nonthermal flare acceleration, radiation/escape, and spectroscopic tests) remains open. See [proof.md](proof.md) for full derivations, tables, scope limits, and 23 verified references.

## Reproduction

Pure Python 3 standard library only:

```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
```

Verified byte-identical across two consecutive runs with **17/17 fail-closed tamper tests** rejected.

## Repository Contents

- `proof.md` — complete audit, defects, fixes, 16-stratum & 54-control tables, fixed-rectangle 5-region budget, `t = 100` grid comparison, scope limits, and 23 verified references
- `verify.py` / `verify.sh` — pure-stdlib fail-closed verifier and 17/17 tamper suite
- `check_output.txt` — exact stdout of `PYTHONDONTWRITEBYTECODE=1 sh verify.sh`
- `summary.json` — machine-readable verified summary cross-checked by `verify.py`
- `log.md` — concise work and verification log
- `manifest.json` — SHA-256 and byte sizes of all tracked files
- `data/` — losslessly compressed (`gzip -9 -n`) `problem.json.gz`, `solve.cpp.gz`, `solve_fixed.cpp.gz`, `results_0.json.gz`–`results_3.json.gz`, `controls.json.gz` (54 runs), and `data/manifest.json` (`10,683,538` bytes gz / `33,695,664` bytes raw)
