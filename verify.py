#!/usr/bin/env python3
"""Pure Python 3 stdlib fail-closed verifier for the PC-008465 audit repository.

Re-verifies:
  1. data/manifest.json SHA-256, raw/gz byte sizes, and solve.cpp.gz MD5 lineage.
  2. All 4 archive shards (512/512 complete, failed=0, 16,896 snapshots, zero NaN/Inf,
     gauss/divB machine precision, Etot and random-energy identities, momentum drift,
     analytic Eb(0) across all 4 guide fields, spectrum density sums).
  3. Exact analytic geometry (lobe beta, dx/lambda_De, thermal-body tail threshold ratio,
     analytic nonrelativistic Maxwellian tail_frame(0), perturbation energy).
  4. All 16 (case, ppc) strata means, 1/ppc -> 0 extrapolations, legacy JdotE_e bias,
     and O(1/ppc) drift ratios cross-checked against summary.json.
  5. All 54 patched/diagnostic control runs (exact midpoint Boris work <= 1e-20,
     par+perp split <= 1e-20, 5-region exact sum <= 1e-17, compat_c3/c7 exact match,
     compat_c0/c4 early match, 4-pt ppc=16..128 convergence, Ly=16).
  6. Revision-1 consistency checks: fixed-rectangle region names (`outer_strip`, legacy `'sep'`),
     analytic initial-field separatrix height (`<= 0.830 d_i < 1.0 d_i`), exact 29-run g=0
     reconnection ranges and tau=5 electron ppc=16..128 rise, and exact t=100.00 dx=0.0625 vs
     dx=0.125 comparison.
  7. Revision-2 consistency checks: exact c=4 electron tail bins 40..43 values and
     macroparticle count bounds in single-seed c4_fix (ppc=16..128), pert=0 controls
     (h0_t50_fix_p32/p64), and 32-seed archive (ppc=16,32); verifies non-monotonicity and
     unchanged bin 41..42 archive means within errors (ppc dependence unresolved by counting
     statistics, while pert=0 shows reconnection is not required).
  8. 18/18 in-memory fail-closed tamper tests.
"""

import copy
import gzip
import hashlib
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")


def fail(msg):
    raise AssertionError(msg)


def check_finite(obj, ctx=""):
    if isinstance(obj, float):
        if not math.isfinite(obj):
            fail(f"non-finite float at {ctx}: {obj}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            check_finite(v, f"{ctx}[{i}]")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            check_finite(v, f"{ctx}.{k}")


def analytic_eb0(guide):
    B0 = 0.12
    nx, ny, dx, delta, pert, e_fac = 128, 64, 0.125, 0.65, 0.08, 1.15
    kx = 2.0 * math.pi / (nx * dx)
    ky = 2.0 * math.pi / (ny * dx)
    eb_z = 0.5 * (guide * B0) ** 2
    eb_p = 0.125 * B0 * B0 * (pert * e_fac) ** 2 * ((ky / kx) ** 2 + 1.0)
    eb_x0 = 0.0
    for q in range(ny):
        if q == ny // 2:
            continue
        re = sum(B0 * math.tanh(math.cos(ky * j * dx) / (ky * delta)) * math.cos(2.0 * math.pi * q * j / ny) for j in range(ny)) / ny
        im = sum(-B0 * math.tanh(math.cos(ky * j * dx) / (ky * delta)) * math.sin(2.0 * math.pi * q * j / ny) for j in range(ny)) / ny
        eb_x0 += 0.5 * (re * re + im * im)
    return eb_x0 + eb_p + eb_z


def analytic_tail0_nr(tau):
    B0, ny, dx, delta, ns = 0.12, 64, 0.125, 0.65, 2.0
    eth = 0.5 * B0 * B0
    ky = 2.0 * math.pi / (ny * dx)

    def tail_e(T):
        x0 = math.sqrt(eth / T)
        b = max(x0 + 10.0, 20.0)
        N = 2000
        h = (b - x0) / N
        s = 0.0
        for i in range(N + 1):
            u = x0 + i * h
            w = 1 if (i == 0 or i == N) else (4 if i % 2 else 2)
            s += w * 2.0 * (u ** 4) * math.exp(-u * u)
        return T * (s * h / 3.0) / (0.5 * math.sqrt(math.pi))

    ti = te = 0.0
    for j in range(ny):
        Y = ky * (j + 0.5) * dx
        a = 1.0 - math.tanh(math.cos(Y) / (ky * delta)) ** 2
        n = 1.0 + ns * a
        ti += n * tail_e((0.05 + a) * eth * tau / ((1.0 + tau) * n)) / ny
        te += n * tail_e((0.05 + a) * eth * 1.0 / ((1.0 + tau) * n)) / ny
    return ti, te


def verify_manifest(dm, raw_blobs, gz_blobs):
    if dm.get("problem_id") != "PC-008465":
        fail("bad problem_id in data/manifest.json")
    files = dm.get("files", {})
    expected = {
        "controls.json.gz",
        "problem.json.gz",
        "results_0.json.gz",
        "results_1.json.gz",
        "results_2.json.gz",
        "results_3.json.gz",
        "solve.cpp.gz",
        "solve_fixed.cpp.gz",
    }
    if set(files.keys()) != expected:
        fail(f"unexpected data files: {sorted(files.keys())}")
    for fn in sorted(expected):
        meta = files[fn]
        gz_b = gz_blobs[fn]
        raw_b = raw_blobs[fn]
        if len(gz_b) != meta["gz_bytes"] or hashlib.sha256(gz_b).hexdigest() != meta["gz_sha256"]:
            fail(f"gz integrity mismatch for {fn}")
        if len(raw_b) != meta["raw_bytes"] or hashlib.sha256(raw_b).hexdigest() != meta["raw_sha256"]:
            fail(f"raw integrity mismatch for {fn}")
        if hashlib.md5(raw_b).hexdigest() != meta["raw_md5"]:
            fail(f"raw md5 mismatch for {fn}")
    if files["solve.cpp.gz"]["raw_md5"] != "09cf10e29988011193c770e57b33f8a9":
        fail("solve.cpp md5 mismatch")
    if files["solve.cpp.gz"]["raw_bytes"] != 10803:
        fail("solve.cpp raw byte count mismatch")


def verify_archive(shards, summary):
    eb0_map = {g: analytic_eb0(g) for g in (0.0, 0.25, 0.75, 1.5)}
    all_cases = []
    for t in range(4):
        d = shards[t]
        check_finite(d, f"shard{t}")
        if d.get("problem") != "PC-8465" or d.get("task") != t:
            fail(f"shard {t} header mismatch")
        if d.get("failed") != 0:
            fail(f"shard {t} failed={d.get('failed')} != 0")
        cs = d.get("cases", [])
        if len(cs) != 128:
            fail(f"shard {t} expected 128 cases, got {len(cs)}")
        all_cases.extend(cs)

    if len(all_cases) != 512:
        fail(f"expected 512 cases, got {len(all_cases)}")

    n_snap = 0
    max_gauss = max_divB = max_etot_res = max_rand_res = max_dP = max_eb0_err = 0.0
    min_spec_sum, max_spec_sum = 1e9, -1e9
    by_c = {}

    for c in all_cases:
        if c.get("failed"):
            fail(f"case failed: {c.get('case')} rep={c.get('seed_pair')}")
        if c.get("complete") is not True:
            fail(f"truncated run: case={c.get('case')} rep={c.get('seed_pair')}")
        sr = c.get("series", [])
        if len(sr) != 33:
            fail(f"expected 33 snapshots, got {len(sr)}")
        s0 = sr[0]
        eb0_err = abs(s0["Eb"] - eb0_map[c["guide"]])
        max_eb0_err = max(max_eb0_err, eb0_err)
        P0 = s0["P"]
        for snap in sr:
            n_snap += 1
            if snap["gauss"] > 1e-16:
                fail(f"gauss law violation: {snap['gauss']}")
            if snap["divB"] > 1e-16:
                fail(f"divB violation: {snap['divB']}")
            max_gauss = max(max_gauss, snap["gauss"])
            max_divB = max(max_divB, snap["divB"])
            et = snap["Eb"] + snap["Ee"] + snap["species"][0]["kinetic"] + snap["species"][1]["kinetic"]
            er = abs(snap["Etot"] - et)
            if er > 1e-8:
                fail(f"Etot accounting mismatch: {er}")
            max_etot_res = max(max_etot_res, er)
            dP = math.sqrt(sum((snap["P"][k] - P0[k]) ** 2 for k in range(3)))
            if dP > 1e-4:
                fail(f"momentum drift exceeded 1e-4: {dP}")
            max_dP = max(max_dP, dP)
            for sp in snap["species"]:
                rr = abs(sp["random"] - (sp["kinetic"] - sp["bulk"]))
                if rr > 1e-8:
                    fail(f"random energy mismatch: {rr}")
                max_rand_res = max(max_rand_res, rr)
                ss = sum(sp["spectrum"])
                if abs(ss - 1.729186419) > 0.005:
                    fail(f"spectrum density sum drift: {ss}")
                min_spec_sum = min(min_spec_sum, ss)
                max_spec_sum = max(max_spec_sum, ss)
        by_c.setdefault((c["case"], c["ppc"]), []).append(c)

    if max_eb0_err > 1e-10:
        fail(f"analytic Eb(0) error too large: {max_eb0_err}")
    if len(by_c) != 16:
        fail(f"expected 16 strata, got {len(by_c)}")

    # Cross-check summary.json strata & 1/ppc extrapolations
    s_map = {(r["case"], r["ppc"]): r for r in summary["strata"]}
    e_map = {r["case"]: r for r in summary["archive_extrap_1_over_ppc"]}
    strata_lines = []
    for cid in range(8):
        pair = {}
        for ppc in (16, 32):
            grp = by_c[(cid, ppc)]
            if len(grp) != 32:
                fail(f"stratum ({cid}, {ppc}) expected 32 runs, got {len(grp)}")
            m = lambda fn: sum(fn(r["series"][-1]) - fn(r["series"][0]) for r in grp) / 32.0
            dEb = m(lambda x: x["Eb"])
            dKi = m(lambda x: x["species"][0]["kinetic"])
            dKe = m(lambda x: x["species"][1]["kinetic"])
            dEt = m(lambda x: x["Etot"])
            jde = sum(
                sum(0.5 * (r["series"][k + 1]["t"] - r["series"][k]["t"]) * (r["series"][k]["species"][1]["JdotE"] + r["series"][k + 1]["species"][1]["JdotE"]) for k in range(32))
                for r in grp
            ) / 32.0
            fe = dKe / (dKi + dKe)
            rec = s_map[(cid, ppc)]
            if abs(rec["dEb"] - dEb) > 1e-10:
                fail(f"summary dEb mismatch at c={cid} ppc={ppc}: {rec['dEb']} vs {dEb}")
            if abs(rec["dKe_over_dK"] - fe) > 1e-10:
                fail(f"summary dKe_over_dK mismatch at c={cid} ppc={ppc}: {rec['dKe_over_dK']} vs {fe}")
            if abs(rec["int_JdotE_e"] - jde) > 1e-10:
                fail(f"summary int_JdotE_e mismatch at c={cid} ppc={ppc}")
            if jde >= 0.0:
                fail(f"expected negative legacy JdotE_e at c={cid} ppc={ppc}")
            pair[ppc] = (dEb, dKi, dKe, dEt, fe, jde)
        ex_ki = 2.0 * pair[32][1] - pair[16][1]
        ex_ke = 2.0 * pair[32][2] - pair[16][2]
        ex_fe = ex_ke / (ex_ki + ex_ke)
        if abs(e_map[cid]["dKe_over_dK_inf"] - ex_fe) > 1e-10:
            fail(f"summary extrap dKe_over_dK_inf mismatch at c={cid}")
        strata_lines.append(
            f"  c={cid} g={s_map[(cid,32)]['guide']:.2f} tau={s_map[(cid,32)]['Ti_Te']:.1f}"
            f" ppc16(dEb={pair[16][0]:+.6f},dEt={100*pair[16][3]/abs(pair[16][0]):.1f}%,fe={pair[16][4]:.4f})"
            f" ppc32(dEb={pair[32][0]:+.6f},dEt={100*pair[32][3]/abs(pair[32][0]):.1f}%,fe={pair[32][4]:.4f})"
            f" inf(fe={ex_fe:.4f})"
        )

    return {
        "n_snap": n_snap,
        "max_gauss": max_gauss,
        "max_divB": max_divB,
        "max_etot_res": max_etot_res,
        "max_rand_res": max_rand_res,
        "max_dP": max_dP,
        "max_eb0_err": max_eb0_err,
        "spec_sum": (min_spec_sum, max_spec_sum),
        "strata_lines": strata_lines,
    }


def verify_controls(ctrl, shards, summary):
    check_finite(ctrl, "controls")
    if len(ctrl) != 54 or summary.get("controls_count") != 54:
        fail(f"expected 54 controls, got {len(ctrl)}")
    max_we = max_se = max_re = 0.0
    for nm, v in ctrl.items():
        if v["max_work_err"] > 1e-20:
            fail(f"control {nm} max_work_err={v['max_work_err']} > 1e-20")
        if v["max_dgamma_split_err"] > 1e-20:
            fail(f"control {nm} max_dgamma_split_err={v['max_dgamma_split_err']} > 1e-20")
        if v["max_reg_sum_err"] > 1e-17:
            fail(f"control {nm} max_reg_sum_err={v['max_reg_sum_err']} > 1e-17")
        max_we = max(max_we, v["max_work_err"])
        max_se = max(max_se, v["max_dgamma_split_err"])
        max_re = max(max_re, v["max_reg_sum_err"])
        s0, s1 = v["series"][0], v["series"][-1]
        for sp in (0, 1):
            w = s1["species"][sp]
            if abs(sum(w["work_reg"]) - w["work_exact"]) > 1e-11:
                fail(f"control {nm} sp={sp} work_reg sum mismatch")
            if abs((w["work_epar"] + w["work_eperp"]) - w["work_exact"]) > 1e-11:
                fail(f"control {nm} sp={sp} par+perp mismatch")
            if abs((w["work_up0"] + w["work_sh0"]) - w["work_exact"]) > 1e-11:
                fail(f"control {nm} sp={sp} up0+sh0 mismatch")
        sc = summary["controls"][nm]
        dEb = s1["Eb"] - s0["Eb"]
        if abs(sc["dEb"] - dEb) > 1e-10:
            fail(f"summary control dEb mismatch for {nm}")

    # Compatibility check against archive shards
    shard_map = {0: 0, 3: 1, 4: 2, 7: 3}
    compat_max = {}
    for cid, sh_idx in shard_map.items():
        arch = [c for c in shards[sh_idx]["cases"] if c["case"] == cid and c["seed_pair"] == 1][0]
        new = ctrl[f"compat_c{cid}"]
        early_err = max(
            abs(arch["series"][k]["Eb"] - new["series"][k]["Eb"])
            for k in (0, 1, 10)
        )
        end_err = abs(arch["series"][32]["Eb"] - new["series"][32]["Eb"])
        if early_err > 1e-10:
            fail(f"compat_c{cid} early mismatch: {early_err}")
        if cid in (3, 7) and end_err > 1e-10:
            fail(f"compat_c{cid} terminal mismatch: {end_err}")
        if cid in (0, 4) and end_err > 1e-5:
            fail(f"compat_c{cid} terminal chaotic drift too large: {end_err}")
        compat_max[cid] = (early_err, end_err)

    # Verify c4_fix electron tail bins 40..42 are non-monotonic and sparse (see verify_revision2_checks)
    h16 = ctrl["c4_fix_p16"]["series"][-1]["species"][1]["spectrum"]
    h32 = ctrl["c4_fix"]["series"][-1]["species"][1]["spectrum"]
    h64 = ctrl["c4_fix_p64"]["series"][-1]["species"][1]["spectrum"]
    h128 = ctrl["c4_fix_p128"]["series"][-1]["species"][1]["spectrum"]
    if not (h32[40] > h16[40] and h64[41] > h32[41] and h128[41] == 0.0 and h128[42] == 0.0):
        fail("unexpected c4_fix electron tail bin 40..42 values")

    # Verify 4-pt 1/ppc->0 extrapolations match summary.json
    def ols_int(xs, ys):
        mx = sum(xs) / len(xs)
        my = sum(ys) / len(ys)
        b = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
        return my - b * mx

    for lbl, pairs in [
        ("c0_fix_4pt", [(16, "c0_fix_p16"), (32, "c0_fix"), (64, "c0_fix_p64"), (128, "c0_fix_p128")]),
        ("c4_fix_4pt", [(16, "c4_fix_p16"), (32, "c4_fix"), (64, "c4_fix_p64"), (128, "c4_fix_p128")]),
    ]:
        xs = [1.0 / p for p, _ in pairs]
        ki = ols_int(xs, [ctrl[n]["series"][-1]["species"][0]["kinetic"] - ctrl[n]["series"][0]["species"][0]["kinetic"] for _, n in pairs])
        ke = ols_int(xs, [ctrl[n]["series"][-1]["species"][1]["kinetic"] - ctrl[n]["series"][0]["species"][1]["kinetic"] for _, n in pairs])
        if abs(summary["controls_extrap_1_over_ppc"][lbl]["dKe_over_dK_inf"] - ke / (ki + ke)) > 1e-10:
            fail(f"summary control extrap mismatch for {lbl}")

    return {"max_work_err": max_we, "max_split_err": max_se, "max_reg_err": max_re, "compat": compat_max}


def max_initial_sep_dy(Lx, Ly, delta, pert, e_fac, pert_mode=0):
    B0 = 0.12
    kx = 2.0 * math.pi / Lx
    ky = 2.0 * math.pi / Ly
    p_bx, p_by = (pert, pert * (kx / ky)) if pert_mode == 1 else (pert * (ky / kx), pert)

    def psi(x, y):
        y0 = 0.25 * Ly
        N = 4000
        h = (y - y0) / N
        s = sum(
            (1 if i in (0, N) else (4 if i % 2 else 2)) * math.tanh(math.cos(ky * (y0 + i * h)) / (ky * delta))
            for i in range(N + 1)
        ) * h / 3.0
        return B0 * (s + (p_bx * e_fac / ky) * math.cos(kx * x) * math.sin(ky * y))

    pX = psi(0.5 * Lx, 0.25 * Ly)
    lo, hi = 0.25 * Ly, 0.5 * Ly
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if psi(0.0, mid) > pX:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi) - 0.25 * Ly


def verify_revision1_checks(ctrl, summary):
    # 1. Fixed-rectangle region names & initial-field separatrix height
    if summary.get("region_names") != ["diff_X", "island_O", "exhaust", "outer_strip", "upstream"]:
        fail(f"unexpected region_names: {summary.get('region_names')}")
    sep_map = summary["region_geometry"]["max_initial_separatrix_dy"]
    expected_seps = {
        "orig_Lx16_Ly8_e115_pm0": max_initial_sep_dy(16.0, 8.0, 0.65, 0.08, 1.15, 0),
        "fix_Lx16_Ly8_e100_pm0": max_initial_sep_dy(16.0, 8.0, 0.65, 0.08, 1.00, 0),
        "fix_Lx16_Ly16_e100_pm0": max_initial_sep_dy(16.0, 16.0, 0.65, 0.08, 1.00, 0),
        "fix_Lx32_Ly8_e100_pm1": max_initial_sep_dy(32.0, 8.0, 0.65, 0.08, 1.00, 1),
    }
    for k, val in expected_seps.items():
        if abs(sep_map[k] - val) > 1e-6:
            fail(f"separatrix height mismatch for {k}: {sep_map[k]} vs {val}")
        if val >= 1.0:
            fail(f"initial separatrix for {k} enters outer_strip (dy >= 1.0): {val}")

    # 2. All 29 g=0 reconnection controls exact ranges & tau=5 electron ppc rise
    g0_rec = sorted(nm for nm, v in ctrl.items() if v["cfg"]["guide"] == 0 and v["cfg"]["pert"] > 0 and v["cfg"]["uniform"] == 0)
    if len(g0_rec) != 29 or summary["g0_reconnection_summary"]["count"] != 29:
        fail(f"expected 29 g=0 reconnection controls, got {len(g0_rec)}")
    if summary["g0_reconnection_summary"]["runs"] != g0_rec:
        fail("g0_reconnection_summary run list mismatch")

    exX_sp = []
    up0_comb = []
    for nm in g0_rec:
        s1 = ctrl[nm]["series"][-1]
        wi, we = s1["species"][0], s1["species"][1]
        exX_sp.append(((wi["work_reg"][0] + wi["work_reg"][2]) / wi["work_exact"], f"{nm}:i"))
        exX_sp.append(((we["work_reg"][0] + we["work_reg"][2]) / we["work_exact"], f"{nm}:e"))
        up0_comb.append(((wi["dK_up0"] + we["dK_up0"]) / (wi["dK_up0"] + wi["dK_sh0"] + we["dK_up0"] + we["dK_sh0"]), nm))

    g0s = summary["g0_reconnection_summary"]["all_29"]
    mn_ex, mx_ex = min(exX_sp), max(exX_sp)
    mn_up, mx_up = min(up0_comb), max(up0_comb)
    if abs(g0s["exX_species"]["min"] - mn_ex[0]) > 1e-10 or g0s["exX_species"]["min_run"] != mn_ex[1]:
        fail("g0 all_29 exX_species min mismatch")
    if abs(g0s["exX_species"]["max"] - mx_ex[0]) > 1e-10 or g0s["exX_species"]["max_run"] != mx_ex[1]:
        fail("g0 all_29 exX_species max mismatch")
    if abs(g0s["dK_up0_over_dK_combined"]["min"] - mn_up[0]) > 1e-10 or g0s["dK_up0_over_dK_combined"]["min_run"] != mn_up[1]:
        fail("g0 all_29 dK_up0 min mismatch")
    if abs(g0s["dK_up0_over_dK_combined"]["max"] - mx_up[0]) > 1e-10 or g0s["dK_up0_over_dK_combined"]["max_run"] != mx_up[1]:
        fail("g0 all_29 dK_up0 max mismatch")

    c4_e_seq = []
    for ppc_k, nm in (("16", "c4_fix_p16"), ("32", "c4_fix"), ("64", "c4_fix_p64"), ("128", "c4_fix_p128")):
        we = ctrl[nm]["series"][-1]["species"][1]
        val = (we["work_reg"][0] + we["work_reg"][2]) / we["work_exact"]
        if abs(summary["g0_reconnection_summary"]["c4_fix_e_exX_by_ppc"][ppc_k] - val) > 1e-10:
            fail(f"c4_fix_e_exX_by_ppc[{ppc_k}] mismatch")
        c4_e_seq.append(val)
    if not all(c4_e_seq[i] < c4_e_seq[i + 1] for i in range(3)):
        fail(f"expected monotonic tau=5 electron exX rise with ppc, got {c4_e_seq}")

    # 3. Same-end-time t=100.00 dx=0.0625 vs dx=0.125 comparison
    t100 = summary["dx0625_vs_dx0125_t100"]
    if t100["common_t"] != 100.0:
        fail("dx0625_vs_dx0125_t100 common_t must be 100.0")
    for nm, rec in t100["runs"].items():
        v = ctrl[nm]
        s0 = v["series"][0]
        s = min(v["series"], key=lambda x: abs(x["t"] - 100.0))
        if abs(s["t"] - 100.0) > 1e-9:
            fail(f"missing exact t=100.0 snapshot for {nm}: {s['t']}")
        dEb = s["Eb"] - s0["Eb"]
        dKi = s["species"][0]["kinetic"] - s0["species"][0]["kinetic"]
        dKe = s["species"][1]["kinetic"] - s0["species"][1]["kinetic"]
        dEt = s["Etot"] - s0["Etot"]
        if abs(rec["dEtot"] - dEt) > 1e-12 or abs(rec["dKe_over_dK"] - dKe / (dKi + dKe)) > 1e-10:
            fail(f"t=100.00 summary mismatch for {nm}")
        if abs(rec["dEtot_over_abs_dEb"] - dEt / abs(dEb)) > 1e-10:
            fail(f"t=100.00 dEtot/|dEb| mismatch for {nm}")

    r = t100["ratios"]
    tr = t100["runs"]
    if abs(r["tau02_same_ppc16_dEtot"] - tr["c0_fix_p16"]["dEtot"] / tr["dx0625_t02_p16"]["dEtot"]) > 1e-10:
        fail("tau02_same_ppc16_dEtot ratio mismatch")
    if abs(r["tau50_same_ppc16_dEtot"] - tr["c4_fix_p16"]["dEtot"] / tr["dx0625_t50_p16"]["dEtot"]) > 1e-10:
        fail("tau50_same_ppc16_dEtot ratio mismatch")
    if abs(r["tau02_same_NA4096_dEtot"] - tr["c0_fix_p64"]["dEtot"] / tr["dx0625_t02_p16"]["dEtot"]) > 1e-10:
        fail("tau02_same_NA4096_dEtot ratio mismatch")
    if abs(r["tau50_same_NA4096_dEtot"] - tr["c4_fix_p64"]["dEtot"] / tr["dx0625_t50_p16"]["dEtot"]) > 1e-10:
        fail("tau50_same_NA4096_dEtot ratio mismatch")

    return {"sep_max": expected_seps, "exX_min": mn_ex, "exX_max": mx_ex, "up0_min": mn_up, "up0_max": mx_up, "c4_e_seq": c4_e_seq, "t100": t100}


def verify_revision2_checks(shards, ctrl, summary):
    ts = summary.get("c4_electron_tail_stats")
    if not isinstance(ts, dict):
        fail("missing summary c4_electron_tail_stats")
    if ts.get("ppc_dependence_status") != "unresolved_by_counting_statistics":
        fail(f"bad c4 tail ppc_dependence_status: {ts.get('ppc_dependence_status')}")
    if ts.get("requires_reconnection") is not False:
        fail("c4 tail requires_reconnection must be False (pert=0 controls populate tail)")

    ky = 2.0 * math.pi / 8.0
    n_min = 1.0 + 2.0 * (1.0 - math.tanh(1.0 / (ky * 0.65)) ** 2)
    n_sh0_min = 1.0 + 2.0 * (1.0 - math.tanh(math.sin(ky * 1.6) / (ky * 0.65)) ** 2)
    n_max = 3.0
    if abs(ts["density_bounds_Ly8"]["n_min_global"] - n_min) > 1e-10:
        fail("n_min_global mismatch")
    if abs(ts["density_bounds_Ly8"]["n_min_sh0"] - n_sh0_min) > 1e-10:
        fail("n_min_sh0 mismatch")
    if ts["density_bounds_Ly8"]["n_max"] != n_max:
        fail("n_max mismatch")

    def count_bounds(w, lo_dens):
        if w == 0.0:
            return [0, 0]
        return [math.ceil(w / n_max - 1e-9), math.floor(w / lo_dens + 1e-9)]

    bins = (40, 41, 42, 43)
    for b in bins:
        bk = str(b)
        bmeta = ts["bins"][bk]
        if abs(bmeta["geom_center"] - 10.0 ** ((b + 0.5) / 8.0 - 7.0)) > 1e-10:
            fail(f"bin {b} geom_center mismatch")

    ctrl_runs = ("c4_fix_p16", "c4_fix", "c4_fix_p64", "c4_fix_p128", "h0_t50_fix_p32", "h0_t50_fix_p64")
    for nm in ctrl_runs:
        v = ctrl[nm]
        mp = v["cfg"]["nx"] * v["cfg"]["ny"] * v["cfg"].get("nz", 1) * v["cfg"]["ppc"]
        sp = v["series"][-1]["species"][1]
        h, hu = sp["spectrum"], sp["spectrum_up0"]
        rec = ts["controls"][nm]
        for b in bins:
            bk = str(b)
            if hu[b] != 0.0:
                fail(f"expected up0==0 in {nm} bin {b}, got {hu[b]}")
            w = h[b] * mp
            rb = rec["bins"][bk]
            if abs(rb["h"] - h[b]) > 1e-12:
                fail(f"c4 tail control {nm} bin {b} h mismatch")
            if abs(rb["sum_w"] - w) > 1e-9:
                fail(f"c4 tail control {nm} bin {b} sum_w mismatch")
            if rb["count_sh0"] != count_bounds(w, n_sh0_min):
                fail(f"c4 tail control {nm} bin {b} count_sh0 mismatch")
            if rb["count_global"] != count_bounds(w, n_min):
                fail(f"c4 tail control {nm} bin {b} count_global mismatch")

    # Verify non-monotonicity in single-seed c4_fix and presence in pert=0 controls
    b40_seq = [ts["controls"][n]["bins"]["40"]["h"] for n in ("c4_fix_p16", "c4_fix", "c4_fix_p64", "c4_fix_p128")]
    b41_seq = [ts["controls"][n]["bins"]["41"]["h"] for n in ("c4_fix_p16", "c4_fix", "c4_fix_p64", "c4_fix_p128")]
    if not (b40_seq[1] > b40_seq[0] and b41_seq[2] > b41_seq[1]):
        fail(f"expected non-monotonic c4_fix bins 40/41, got b40={b40_seq}, b41={b41_seq}")
    for nm in ("h0_t50_fix_p32", "h0_t50_fix_p64"):
        if not (ts["controls"][nm]["bins"]["41"]["h"] > 0.0 and ts["controls"][nm]["bins"]["42"]["h"] > 0.0):
            fail(f"expected nonzero bins 41..42 in pert=0 control {nm}")

    # Verify 32-seed archive c=4 (ppc=16, 32)
    m = 128 * 64
    arch_means = {}
    for ppc in (16, 32):
        pk = str(ppc)
        grp = [c for s in shards for c in s["cases"] if c["case"] == 4 and c["ppc"] == ppc]
        if len(grp) != 32:
            fail(f"expected 32 archive c=4 ppc={ppc} runs, got {len(grp)}")
        mp = m * ppc
        arec = ts["archive_c4_32seed"][pk]
        arch_means[ppc] = {}
        for b in bins:
            bk = str(b)
            vals = [c["series"][-1]["species"][1]["spectrum"][b] for c in grp]
            mean = sum(vals) / 32.0
            sd = math.sqrt(sum((x - mean) ** 2 for x in vals) / 31.0)
            sem = sd / math.sqrt(32.0)
            nz = sum(1 for x in vals if x > 0.0)
            sum_w = sum(vals) * mp
            lo = sum(0 if x == 0.0 else count_bounds(x * mp, n_min)[0] for x in vals)
            hi = sum(0 if x == 0.0 else count_bounds(x * mp, n_min)[1] for x in vals)
            rb = arec["bins"][bk]
            if abs(rb["mean"] - mean) > 1e-12 or abs(rb["sem"] - sem) > 1e-12 or abs(rb["sd"] - sd) > 1e-12:
                fail(f"archive c=4 ppc={ppc} bin {b} mean/sem/sd mismatch")
            if rb["nonzero_seeds"] != nz or abs(rb["sum_w_32seeds"] - sum_w) > 1e-9:
                fail(f"archive c=4 ppc={ppc} bin {b} nz/sum_w mismatch")
            if rb["count_32seeds_per_seed_sum"] != [lo, hi]:
                fail(f"archive c=4 ppc={ppc} bin {b} count_32seeds mismatch")
            arch_means[ppc][b] = (mean, sem)

    for b in (40, 41, 42):
        bk = str(b)
        m16, s16 = arch_means[16][b]
        m32, s32 = arch_means[32][b]
        diff = m16 - m32
        se_diff = math.sqrt(s16 ** 2 + s32 ** 2)
        z = diff / se_diff
        drec = ts["archive_c4_ppc16_minus_ppc32"][bk]
        if abs(drec["diff"] - diff) > 1e-12 or abs(drec["se_diff"] - se_diff) > 1e-12 or abs(drec["z_score"] - z) > 1e-9:
            fail(f"archive c=4 diff/z mismatch for bin {b}")
    if abs(ts["archive_c4_ppc16_minus_ppc32"]["41"]["z_score"]) >= 1.0:
        fail("expected archive c=4 bin 41 to agree within 1 sigma between ppc=16 and 32")
    if abs(ts["archive_c4_ppc16_minus_ppc32"]["42"]["z_score"]) >= 1.0:
        fail("expected archive c=4 bin 42 to agree within 1 sigma between ppc=16 and 32")

    return {"b40_seq": b40_seq, "b41_seq": b41_seq, "arch": ts["archive_c4_32seed"], "diff": ts["archive_c4_ppc16_minus_ppc32"]}


def run_tamper_tests(dm, raw_blobs, gz_blobs, shards, ctrl, summary):
    def expect_reject(name, fn):
        try:
            fn()
        except AssertionError:
            return f"  TAMPER {name}: REJECTED"
        fail(f"TAMPER TEST {name} WAS NOT REJECTED!")

    results = []

    def t1():
        d = copy.deepcopy(dm)
        d["files"]["solve.cpp.gz"]["gz_sha256"] = "0" * 64
        verify_manifest(d, raw_blobs, gz_blobs)
    results.append(expect_reject("bad_data_manifest_sha256", t1))

    def t2():
        s = copy.deepcopy(shards)
        s[0]["failed"] = 1
        verify_archive(s, summary)
    results.append(expect_reject("shard_failed_nonzero", t2))

    def t3():
        s = copy.deepcopy(shards)
        s[0]["cases"][0]["complete"] = False
        verify_archive(s, summary)
    results.append(expect_reject("truncated_run_complete_false", t3))

    def t4():
        s = copy.deepcopy(shards)
        s[0]["cases"][0]["series"][5]["Eb"] = float("nan")
        verify_archive(s, summary)
    results.append(expect_reject("nan_injected_Eb", t4))

    def t5():
        s = copy.deepcopy(shards)
        s[1]["cases"][3]["series"][10]["gauss"] = 1e-5
        verify_archive(s, summary)
    results.append(expect_reject("gauss_law_violation", t5))

    def t6():
        s = copy.deepcopy(shards)
        s[2]["cases"][4]["series"][8]["divB"] = 1e-5
        verify_archive(s, summary)
    results.append(expect_reject("divB_violation", t6))

    def t7():
        s = copy.deepcopy(shards)
        s[0]["cases"][2]["series"][12]["Etot"] += 1e-5
        verify_archive(s, summary)
    results.append(expect_reject("etot_accounting_mismatch", t7))

    def t8():
        s = copy.deepcopy(shards)
        s[3]["cases"][1]["series"][7]["species"][0]["random"] += 1e-5
        verify_archive(s, summary)
    results.append(expect_reject("random_energy_mismatch", t8))

    def t9():
        s = copy.deepcopy(shards)
        s[1]["cases"][0]["series"][32]["species"][1]["spectrum"][30] += 0.05
        verify_archive(s, summary)
    results.append(expect_reject("spectrum_density_sum_drift", t9))

    def t10():
        sm = copy.deepcopy(summary)
        sm["strata"][0]["dEb"] += 1e-6
        verify_archive(shards, sm)
    results.append(expect_reject("summary_dEb_tamper", t10))

    def t11():
        sm = copy.deepcopy(summary)
        sm["strata"][7]["dKe_over_dK"] += 0.01
        verify_archive(shards, sm)
    results.append(expect_reject("summary_dKe_over_dK_tamper", t11))

    def t12():
        c = copy.deepcopy(ctrl)
        c["c0_fix_p128"]["max_work_err"] = 1e-12
        verify_controls(c, shards, summary)
    results.append(expect_reject("control_work_err_violation", t12))

    def t13():
        c = copy.deepcopy(ctrl)
        c["ly16_g00_t02_p64"]["series"][-1]["species"][1]["work_reg"][0] += 1e-6
        verify_controls(c, shards, summary)
    results.append(expect_reject("control_work_reg_sum_mismatch", t13))

    def t14():
        c = copy.deepcopy(ctrl)
        c["compat_c3"]["series"][32]["Eb"] += 1e-5
        verify_controls(c, shards, summary)
    results.append(expect_reject("control_compat_c3_mismatch", t14))

    def t15():
        sm = copy.deepcopy(summary)
        sm["region_geometry"]["max_initial_separatrix_dy"]["orig_Lx16_Ly8_e115_pm0"] = 1.15
        verify_revision1_checks(ctrl, sm)
    results.append(expect_reject("summary_sep_height_tamper", t15))

    def t16():
        sm = copy.deepcopy(summary)
        sm["g0_reconnection_summary"]["all_29"]["exX_species"]["max"] = 0.92
        verify_revision1_checks(ctrl, sm)
    results.append(expect_reject("summary_g0_exX_range_tamper", t16))

    def t17():
        sm = copy.deepcopy(summary)
        sm["dx0625_vs_dx0125_t100"]["runs"]["dx0625_t02_p16"]["dKe_over_dK"] = 0.6331
        verify_revision1_checks(ctrl, sm)
    results.append(expect_reject("summary_t100_dx0625_tamper", t17))

    def t18():
        sm = copy.deepcopy(summary)
        sm["c4_electron_tail_stats"]["ppc_dependence_status"] = "monotonically_vanishing_O_1_over_ppc"
        verify_revision2_checks(shards, ctrl, sm)
    results.append(expect_reject("summary_c4_tail_status_tamper", t18))

    return results


def main():
    dm = json.load(open(os.path.join(DATA, "manifest.json")))
    summary = json.load(open(os.path.join(HERE, "summary.json")))
    gz_blobs = {}
    raw_blobs = {}
    for fn in sorted(dm["files"].keys()):
        gz_b = open(os.path.join(DATA, fn), "rb").read()
        gz_blobs[fn] = gz_b
        raw_blobs[fn] = gzip.decompress(gz_b)

    verify_manifest(dm, raw_blobs, gz_blobs)
    shards = [json.loads(raw_blobs[f"results_{i}.json.gz"]) for i in range(4)]
    ctrl = json.loads(raw_blobs["controls.json.gz"])
    arch_info = verify_archive(shards, summary)
    ctrl_info = verify_controls(ctrl, shards, summary)
    rev1_info = verify_revision1_checks(ctrl, summary)
    rev2_info = verify_revision2_checks(shards, ctrl, summary)

    t02 = analytic_tail0_nr(0.2)
    t50 = analytic_tail0_nr(5.0)
    if abs(t02[1] - 0.000506) > 5e-6 or abs(t50[0] - 0.000506) > 5e-6:
        fail("analytic tail0_nr check failed")

    # Verify geometry fields in summary.json
    geom = summary["geometry"]
    if abs(geom["lobe_y0_beta_Bx"] - 0.136951) > 1e-4:
        fail("geometry lobe_y0_beta_Bx mismatch")
    if abs(geom["eth_over_Thot_sheet"] - 3.428571) > 1e-4:
        fail("geometry eth_over_Thot_sheet mismatch")

    tamper_lines = run_tamper_tests(dm, raw_blobs, gz_blobs, shards, ctrl, summary)

    total_gz = sum(v["gz_bytes"] for v in dm["files"].values())
    total_raw = sum(v["raw_bytes"] for v in dm["files"].values())
    print("PC-008465 VERIFICATION: PASS")
    print(f"data_files_gz={len(dm['files'])} total_gz_bytes={total_gz} total_raw_bytes={total_raw}")
    print(f"solve_cpp_md5={dm['files']['solve.cpp.gz']['raw_md5']} raw_bytes={dm['files']['solve.cpp.gz']['raw_bytes']}")
    print(f"cases=512/512 failed=0 snapshots={arch_info['n_snap']} non_finite=0")
    print(
        f"max_gauss={arch_info['max_gauss']:.6e} max_divB={arch_info['max_divB']:.6e} "
        f"max_etot_resid={arch_info['max_etot_res']:.6e} max_random_resid={arch_info['max_rand_res']:.6e}"
    )
    print(
        f"max_dP={arch_info['max_dP']:.6e} max_eb0_analytic_err={arch_info['max_eb0_err']:.6e} "
        f"spec_sum=[{arch_info['spec_sum'][0]:.6f},{arch_info['spec_sum'][1]:.6f}]"
    )
    print(
        f"controls_verified=54 max_work_err={ctrl_info['max_work_err']:.3e} "
        f"max_dgamma_split_err={ctrl_info['max_split_err']:.3e} max_reg_sum_err={ctrl_info['max_reg_err']:.3e}"
    )
    print(
        f"compat_c0_early={ctrl_info['compat'][0][0]:.2e} compat_c0_end={ctrl_info['compat'][0][1]:.2e} "
        f"compat_c3_end={ctrl_info['compat'][3][1]:.2e} compat_c4_early={ctrl_info['compat'][4][0]:.2e} "
        f"compat_c4_end={ctrl_info['compat'][4][1]:.2e} compat_c7_end={ctrl_info['compat'][7][1]:.2e}"
    )
    print(
        f"lobe_y0_beta_Bx={geom['lobe_y0_beta_Bx']:.6f} dx_over_lamDe_up=({geom['dx_over_lamDe_up_tau02']:.2f},{geom['dx_over_lamDe_up_tau50']:.2f}) "
        f"eth_over_Thot_sheet={geom['eth_over_Thot_sheet']:.3f} analytic_NR_tail0={t50[0]:.6f}"
    )
    print("archive_strata_summary:")
    for line in arch_info["strata_lines"]:
        print(line)
    ec = summary["controls_extrap_1_over_ppc"]
    print("controls_1_over_ppc_extrap_fixed_dx0125:")
    for k in ("c0_fix_4pt", "c4_fix_4pt", "c3_fix_2pt", "c7_fix_2pt", "ly16_t02_2pt", "ly16_t50_2pt"):
        v = ec[k]
        print(f"  {k}: dEb={v['dEb_inf']:+.6f} dKi={v['dKi_inf']:+.6f} dKe={v['dKe_inf']:+.6f} dEt={v['dEtot_inf']:+.6f} dKe/dK={v['dKe_over_dK_inf']:.4f}")
    sm_ = rev1_info["sep_max"]
    print(
        f"regions_fixed_rect=diff_X,island_O,exhaust,outer_strip,upstream "
        f"max_init_sep_dy=(orig:{sm_['orig_Lx16_Ly8_e115_pm0']:.3f},fix:{sm_['fix_Lx16_Ly8_e100_pm0']:.3f},"
        f"ly16:{sm_['fix_Lx16_Ly16_e100_pm0']:.3f},lx32:{sm_['fix_Lx32_Ly8_e100_pm1']:.3f})"
    )
    print(
        f"g0_rec_29: exX_sp=[{100*rev1_info['exX_min'][0]:.1f}%({rev1_info['exX_min'][1]}),"
        f"{100*rev1_info['exX_max'][0]:.1f}%({rev1_info['exX_max'][1]})] "
        f"dK_up0=[{100*rev1_info['up0_min'][0]:+.2f}%({rev1_info['up0_min'][1]}),"
        f"{100*rev1_info['up0_max'][0]:+.2f}%({rev1_info['up0_max'][1]})] "
        f"c4_e_exX_ppc16..128={[round(100*x,1) for x in rev1_info['c4_e_seq']]}"
    )
    tr = rev1_info["t100"]["runs"]
    rr = rev1_info["t100"]["ratios"]
    print(
        f"t100_grid_cmp: t02(dx0625_p16:fe={tr['dx0625_t02_p16']['dKe_over_dK']:.4f},dEt={100*tr['dx0625_t02_p16']['dEtot_over_abs_dEb']:.2f}% "
        f"vs dx0125_p64:fe={tr['c0_fix_p64']['dKe_over_dK']:.4f},dEt={100*tr['c0_fix_p64']['dEtot_over_abs_dEb']:.2f}% "
        f"vs dx0125_p16:fe={tr['c0_fix_p16']['dKe_over_dK']:.4f},dEt={100*tr['c0_fix_p16']['dEtot_over_abs_dEb']:.2f}% "
        f"dEt_rat={rr['tau02_same_ppc16_dEtot']:.2f}x/{rr['tau02_same_NA4096_dEtot']:.2f}x) "
        f"t50(dx0625_p16:fe={tr['dx0625_t50_p16']['dKe_over_dK']:.4f},dEt={100*tr['dx0625_t50_p16']['dEtot_over_abs_dEb']:.2f}% "
        f"vs dx0125_p64:fe={tr['c4_fix_p64']['dKe_over_dK']:.4f},dEt={100*tr['c4_fix_p64']['dEtot_over_abs_dEb']:.2f}% "
        f"vs dx0125_p16:fe={tr['c4_fix_p16']['dKe_over_dK']:.4f},dEt={100*tr['c4_fix_p16']['dEtot_over_abs_dEb']:.2f}% "
        f"dEt_rat={rr['tau50_same_ppc16_dEtot']:.2f}x/{rr['tau50_same_NA4096_dEtot']:.2f}x)"
    )
    a16 = rev2_info["arch"]["16"]["bins"]
    a32 = rev2_info["arch"]["32"]["bins"]
    dd = rev2_info["diff"]
    print(
        f"c4_tail_rev2: status=unresolved_by_counting_statistics requires_reconnection=false "
        f"c4_fix_b40={[round(x, 8) for x in rev2_info['b40_seq']]} "
        f"c4_fix_b41={[round(x, 8) for x in rev2_info['b41_seq']]} "
        f"arch_b41=({a16['41']['mean']:.3e}+/-{a16['41']['sem']:.2e}:{a16['41']['count_32seeds_per_seed_sum']},"
        f"{a32['41']['mean']:.3e}+/-{a32['41']['sem']:.2e}:{a32['41']['count_32seeds_per_seed_sum']},z={dd['41']['z_score']:+.2f}) "
        f"arch_b42=({a16['42']['mean']:.3e}+/-{a16['42']['sem']:.2e}:{a16['42']['count_32seeds_per_seed_sum']},"
        f"{a32['42']['mean']:.3e}+/-{a32['42']['sem']:.2e}:{a32['42']['count_32seeds_per_seed_sum']},z={dd['42']['z_score']:+.2f})"
    )
    print(f"tamper_tests={len(tamper_lines)}/{len(tamper_lines)}")
    for line in tamper_lines:
        print(line)


if __name__ == "__main__":
    main()
