#!/usr/bin/env python3
"""Pure Python 3 stdlib verification suite for PC-11846.

Audits all 512 original PC-11846 runs, verifies SHA-256 integrity of data/,
validates selftest_output.txt, n=24 and n=72 differential parity against the
published solver, n=48 4-way dt -> dt/2 ablation, DNS-resolved matched-k_max
box=1.0/1.5/2.0 Ro_f sweep (Suite A), Re_f turnover/cliff sweep + drag control
(Suite B), and origp matched-k_max box=1.0/1.5 comparisons, then runs 8
fail-closed tamper tests on in-memory copies.
"""

import copy
import gzip
import hashlib
import json
import math
import os
import re
import sys
from collections import defaultdict

ROOT = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(ROOT, "data")
EXPECTED_ORIG_SOLVE_SHA256 = (
    "098afe8ab631060429218c6ac3f72334049adcb5c4e5c5eba13a129b857e1698"
)


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def load_bytes(path):
    with open(path, "rb") as f:
        return f.read()


def load_gz_json(name):
    with gzip.open(os.path.join(DATA, name), "rt", encoding="utf-8") as f:
        return json.load(f)


def mean(xs):
    return sum(xs) / len(xs)


def sem(xs):
    if len(xs) < 2:
        return 0.0
    m = mean(xs)
    return math.sqrt(sum((x - m) ** 2 for x in xs) / (len(xs) * (len(xs) - 1)))


def verify_manifest(manifest, data_dir):
    files = manifest.get("files", {})
    if not files:
        raise ValueError("empty data manifest")
    for fname, meta in sorted(files.items()):
        p = os.path.join(data_dir, fname)
        if not os.path.isfile(p):
            raise ValueError(f"missing file: {fname}")
        raw = load_bytes(p)
        if len(raw) != meta["bytes"]:
            raise ValueError(f"size mismatch for {fname}: {len(raw)} != {meta['bytes']}")
        digest = sha256_bytes(raw)
        if digest != meta["sha256"]:
            raise ValueError(f"sha256 mismatch for {fname}")
    # Verify original solve.cpp uncompressed SHA-256
    with gzip.open(os.path.join(data_dir, "solve.cpp.gz"), "rb") as f:
        orig_cpp_sha = sha256_bytes(f.read())
    if orig_cpp_sha != EXPECTED_ORIG_SOLVE_SHA256:
        raise ValueError(f"solve.cpp sha256 mismatch: {orig_cpp_sha}")
    return orig_cpp_sha


def verify_selftest(txt):
    if "SELFTEST_PASS=1" not in txt:
        raise ValueError("SELFTEST_PASS=1 missing")

    def grab(pat):
        m = re.search(pat, txt)
        if not m:
            raise ValueError(f"missing selftest pattern: {pat}")
        return float(m.group(1))

    euler_ratio = grab(r"ideal_euler_dt1=.*ratio=([0-9.eE+-]+)")
    if_amp = grab(r"wave_IF_dt0\.05 amp_err=([0-9.eE+-]+)")
    if_ph = grab(r"wave_IF_dt0\.05 .*phase_err=([0-9.eE+-]+)")
    if_div = grab(r"wave_IF_dt0\.05 .*div=([0-9.eE+-]+)")
    rk_amp = grab(r"wave_RK3_dt0\.05 amp_err=([0-9.eE+-]+)")
    rk_th = grab(r"wave_RK3_dt0\.05 .*theory=([0-9.eE+-]+)")
    rk_amp2 = grab(r"wave_RK3_dt0\.025 amp_err=([0-9.eE+-]+)")
    rk_th2 = grab(r"wave_RK3_dt0\.025 .*theory=([0-9.eE+-]+)")
    nl_if_ratio = grab(r"nl_IF_RK3 .*ratio=([0-9.eE+-]+)")
    nl_if_kz0_ratio = grab(r"nl_IF_RK3 .*kz0_ratio=([0-9.eE+-]+)")
    nl_fe_ratio = grab(r"nl_IF_FE .*ratio=([0-9.eE+-]+)")
    nl_fe_gain = grab(r"nl_IF_FE .*FE/RK3=([0-9.eE+-]+)")
    nl_rk_ratio = grab(r"nl_RK3_RK3 .*ratio=([0-9.eE+-]+)")
    nl_rk_gain = grab(r"nl_RK3_RK3 .*RK3cor/IF=([0-9.eE+-]+)")
    diff_ratio = grab(r"nl_IF_vs_RK3 .*ratio\(2/4\)=([0-9.eE+-]+)")
    pars = grab(r"parseval_eps_err=([0-9.eE+-]+)")
    dmax = grab(r"div_max=([0-9.eE+-]+)")
    hmax = grab(r"herm_max=([0-9.eE+-]+)")

    assert 7.5 < euler_ratio < 8.5, f"euler_ratio={euler_ratio}"
    assert if_amp < 1e-13 and if_ph < 1e-12 and if_div < 1e-14
    assert abs(rk_amp - rk_th) / rk_th < 1e-9
    assert abs(rk_amp2 - rk_th2) / rk_th2 < 1e-9
    assert 7.5 < nl_if_ratio < 8.5 and 7.5 < nl_if_kz0_ratio < 8.5
    assert 1.9 < nl_fe_ratio < 2.15 and nl_fe_gain > 50.0
    assert 7.0 < nl_rk_ratio < 9.5 and nl_rk_gain > 50.0
    assert 7.0 < diff_ratio < 9.5
    assert pars < 1e-13 and dmax < 1e-14 and hmax < 1e-15

    return {
        "euler_ratio": euler_ratio,
        "wave_if_amp_err": if_amp,
        "wave_if_phase_err": if_ph,
        "wave_if_div": if_div,
        "wave_rk3_dt005_amp_err": rk_amp,
        "wave_rk3_dt0025_amp_err": rk_amp2,
        "nl_if_rk3_ratio": nl_if_ratio,
        "nl_if_rk3_kz0_ratio": nl_if_kz0_ratio,
        "nl_if_fe_ratio": nl_fe_ratio,
        "nl_if_fe_over_rk3": nl_fe_gain,
        "nl_rk3_rk3_ratio": nl_rk_ratio,
        "nl_rk3_rk3_over_if": nl_rk_gain,
        "nl_if_vs_rk3_ratio": diff_ratio,
        "parseval_eps_err": pars,
        "div_max": dmax,
        "herm_max": hmax,
    }


def audit_orig(orig_shards):
    groups = defaultdict(list)
    total = 0
    failed = 0
    not_reached = 0
    max_div = 0.0
    n_neg_final = 0
    worst_budg = 0.0
    worst_budg_rel = 0.0

    for d in orig_shards:
        if d["failed"] != 0:
            raise ValueError(f"original shard task {d['task']} has failed={d['failed']}")
        failed += d["failed"]
        for c in d["cases"]:
            total += 1
            if c.get("failed"):
                raise ValueError("failed case in original shard")
            if not c["reached_target"]:
                not_reached += 1
            for s in c["samples"]:
                max_div = max(max_div, s["div_max"])
            b_last = c["samples"][-1]["budget_error"]
            in_last = c["samples"][-1]["input"]
            if b_last < 0.0:
                n_neg_final += 1
            worst_budg = max(worst_budg, abs(b_last))
            worst_budg_rel = max(worst_budg_rel, abs(b_last) / in_last)
            groups[(c["case"], c["n"])].append(c)

    if total != 512:
        raise ValueError(f"expected 512 original runs, got {total}")
    if not_reached != 0:
        raise ValueError(f"expected 0 truncated runs, got {not_reached}")
    if max_div >= 1e-14:
        raise ValueError(f"original div_max exceeded threshold: {max_div}")

    rows = []
    n_resolved_15 = 0
    n_resolved_10 = 0
    for (ci, n) in sorted(groups):
        cs = groups[(ci, n)]
        if len(cs) != 32:
            raise ValueError(f"expected 32 reps for ({ci},{n}), got {len(cs)}")
        c0 = cs[0]
        box = c0["box_over_2pi"]
        f = c0["2Omega"]
        nu = c0["nu"]
        eps = c0["epsilon"]
        kf = c0["kf"]
        omega = 0.5 * f
        ro_f = (eps ** (1.0 / 3.0)) * (kf ** (2.0 / 3.0)) / omega
        re_f = (eps ** (1.0 / 3.0)) * (kf ** (-4.0 / 3.0)) / nu
        kmax = (n // 3 - 1) / box

        ek_l, ekz_l, tkz_l, vr_l, dr_l, dek_l, bd_l, bdr_l, kke_l, tail_l, dt_l, br_l = (
            [] for _ in range(12)
        )
        n_neg_g = 0
        for c in cs:
            sams = c["samples"]
            s0, s1 = sams[13], sams[-1]
            dtt = s1["t"] - s0["t"]
            dt_l.append(s1["t"] / c["steps"])
            vr = (s1["viscous"] - s0["viscous"]) / dtt
            dr = (s1["drag"] - s0["drag"]) / dtt
            dek = (s1["Ek"] - s0["Ek"]) / dtt
            vr_l.append(vr)
            dr_l.append(dr)
            dek_l.append(dek)
            ke = (vr / (nu ** 3)) ** 0.25
            kke_l.append(kmax / ke)
            bd = s1["budget_error"]
            bd_l.append(bd)
            bdr_l.append(bd / s1["input"])
            if bd < 0.0:
                n_neg_g += 1
            win = sams[14:]
            ek_l.append(mean([s["Ek"] for s in win]))
            ekz_l.append(mean([s["E_kz0"] for s in win]))
            tkz_l.append(mean([s["T_to_kz0"] for s in win]) / eps)
            eb_avg = mean(
                [2.0 * nu * sum(((j / box) ** 2) * e for j, e in enumerate(s["Eu_k"])) for s in win]
            )
            br_l.append(eb_avg / vr)
            euk = s1["Eu_k"]
            k2e = [((j / box) ** 2) * e for j, e in enumerate(euk)]
            tot = sum(k2e)
            tail_l.append(sum(v for j, v in enumerate(k2e) if j / box >= 0.8 * kmax) / tot)

        mkke = mean(kke_l)
        if mkke >= 1.5:
            n_resolved_15 += 1
        if mkke >= 1.0:
            n_resolved_10 += 1
        rows.append(
            {
                "case": ci,
                "n": n,
                "box": box,
                "two_omega": f,
                "Ro_f": round(ro_f, 4),
                "Re_f": round(re_f, 4),
                "kmax": round(kmax, 4),
                "dt_avg": round(mean(dt_l), 6),
                "Ek": round(mean(ek_l), 5),
                "E_kz0": round(mean(ekz_l), 5),
                "E_kz0_frac": round(mean(ekz_l) / mean(ek_l), 5),
                "T_kz0_over_eps": round(mean(tkz_l), 5),
                "T_kz0_over_eps_se": round(sem(tkz_l), 5),
                "vis_rate": round(mean(vr_l), 5),
                "drag_rate": round(mean(dr_l), 5),
                "dEk_dt": round(mean(dek_l), 5),
                "budget_error_mean": round(mean(bd_l), 6),
                "budget_error_rel_mean": round(mean(bdr_l), 6),
                "n_neg_budget": n_neg_g,
                "kmax_over_keta": round(mkke, 4),
                "tail_k2E": round(mean(tail_l), 5),
                "bin_over_vis_rate": round(mean(br_l), 5),
            }
        )

    return {
        "total_runs": total,
        "failed": failed,
        "not_reached": not_reached,
        "max_div": max_div,
        "n_neg_budget_final": n_neg_final,
        "worst_abs_budget_error": worst_budg,
        "worst_rel_budget_error": worst_budg_rel,
        "resolved_groups_15": n_resolved_15,
        "resolved_groups_10": n_resolved_10,
        "groups": rows,
    }


def audit_dth():
    out = {}
    for tag in ["if_rk3", "if_fe", "rk3_rk3", "rk3_fe"]:
        c1 = load_gz_json(f"dth_{tag}_dt1.json.gz")["cases"][0]["samples"][-1]
        c2 = load_gz_json(f"dth_{tag}_dt2.json.gz")["cases"][0]["samples"][-1]
        b1, b2 = c1["budget_error"], c2["budget_error"]
        ratio = abs(b1) / abs(b2)
        out[tag] = {
            "budg_dt1": b1,
            "budg_dt2": b2,
            "kz0_budg_dt1": c1["kz0_budget_error"],
            "kz0_budg_dt2": c2["kz0_budget_error"],
            "ratio": ratio,
        }
    assert 7.5 < out["if_rk3"]["ratio"] < 8.5
    assert 1.9 < out["if_fe"]["ratio"] < 2.15
    assert 7.5 < out["rk3_rk3"]["ratio"] < 8.5
    assert out["rk3_fe"]["ratio"] < 0.5  # error cancellation worsens upon dt halving
    return out


def audit_parity(orig_shards):
    # n=24 parity
    res = {}
    for orig_fn, orig_idx, fo_fn, fi_fn, key in [
        ("orig_t1.json.gz", 1, "fix_c3_orig.json.gz", "fix_c3_if.json.gz", "n24_c3_box1"),
        ("orig_t3.json.gz", 1, "fix_c7_orig.json.gz", "fix_c7_if.json.gz", "n24_c7_box15"),
    ]:
        o = load_gz_json(orig_fn)["cases"][orig_idx]
        fo = load_gz_json(fo_fn)["cases"][0]
        fi = load_gz_json(fi_fn)["cases"][0]
        assert o["steps"] == fo["steps"] == fi["steps"]
        dek = max(abs(a["Ek"] - b["Ek"]) for a, b in zip(o["samples"], fo["samples"]))
        dtk = max(abs(a["T_to_kz0"] - b["T_to_kz0"]) for a, b in zip(o["samples"], fo["samples"]))
        dbd = max(abs(a["budget_error"] - b["budget_error"]) for a, b in zip(o["samples"], fo["samples"]))
        assert dek < 1e-8 and dtk < 1e-10 and dbd < 1e-10
        b_o = o["samples"][-1]["budget_error"]
        b_i = fi["samples"][-1]["budget_error"]
        res[key] = {
            "steps": o["steps"],
            "max_dEk": dek,
            "max_dT": dtk,
            "max_dbudg": dbd,
            "budg_orig": b_o,
            "budg_if": b_i,
            "gain": abs(b_o) / abs(b_i),
        }

    # n=72 exact parity on archived results_3.json case=7, n=72, rep=0
    arch = [c for c in orig_shards[3]["cases"] if c["case"] == 7 and c["n"] == 72][0]
    fo = load_gz_json("orig_n72_c7_rep0.json.gz")["cases"][0]
    fi = load_gz_json("fix_n72_c7_rep0.json.gz")["cases"][0]
    assert arch["steps"] == fo["steps"] == fi["steps"]
    dek = max(abs(a["Ek"] - b["Ek"]) for a, b in zip(arch["samples"], fo["samples"]))
    dtk = max(abs(a["T_to_kz0"] - b["T_to_kz0"]) for a, b in zip(arch["samples"], fo["samples"]))
    assert dek < 1e-8 and dtk < 1e-9
    b_o = arch["samples"][-1]["budget_error"]
    b_i = fi["samples"][-1]["budget_error"]
    s0o, s1o = fo["samples"][13], fo["samples"][-1]
    s0i, s1i = fi["samples"][13], fi["samples"][-1]
    t_cum_o = (s1o["cum_T_kz0"] - s0o["cum_T_kz0"]) / (s1o["t"] - s0o["t"]) / fo["epsilon"]
    t_cum_i = (s1i["cum_T_kz0"] - s0i["cum_T_kz0"]) / (s1i["t"] - s0i["t"]) / fi["epsilon"]
    res["n72_c7_box15_rep0"] = {
        "steps": arch["steps"],
        "max_dEk": dek,
        "max_dT": dtk,
        "budg_arch": b_o,
        "budg_if": b_i,
        "gain": abs(b_o) / abs(b_i),
        "T_cum_orig_over_eps": t_cum_o,
        "T_cum_if_over_eps": t_cum_i,
    }
    return res


def summarize_ensemble(data, i0, max_budg_rel=1e-3, max_kz0_budg_rel=2e-4):
    if data["failed"] != 0:
        raise ValueError(f"{data['label']} has failed={data['failed']}")
    cs = data["cases"]
    c0 = cs[0]
    trs, tw05s, tw10s, tw15s, eks, ekzs, hs, kms, kkes, brs, vrs, drs = (
        [] for _ in range(12)
    )
    max_div = 0.0
    max_herm = 0.0
    max_pars = 0.0
    max_b_rel = 0.0
    max_kb_rel = 0.0
    per_rep = []

    for c in cs:
        if not c["reached_target"]:
            raise ValueError(f"{data['label']} truncated run")
        max_div = max(max_div, c["max_div_err"])
        max_herm = max(max_herm, c["max_herm_err"])
        max_pars = max(max_pars, c["max_parseval_eps_err"])
        s0, s1 = c["samples"][i0], c["samples"][-1]
        dtt = s1["t"] - s0["t"]
        eps = c["epsilon"]
        nu = c["nu"]
        tr = (s1["cum_T_kz0"] - s0["cum_T_kz0"]) / dtt / eps
        tw05 = (s1["cum_T_wedge"][1] - s0["cum_T_wedge"][1]) / dtt / eps
        tw10 = (s1["cum_T_wedge"][2] - s0["cum_T_wedge"][2]) / dtt / eps
        tw15 = (s1["cum_T_wedge"][3] - s0["cum_T_wedge"][3]) / dtt / eps
        vr = (s1["viscous"] - s0["viscous"]) / dtt
        dr = (s1["drag"] - s0["drag"]) / dtt
        ke = (vr / (nu ** 3)) ** 0.25
        trs.append(tr)
        tw05s.append(tw05)
        tw10s.append(tw10)
        tw15s.append(tw15)
        vrs.append(vr)
        drs.append(dr)
        kkes.append(c["kmax"] / ke)
        win = c["samples"][i0 + 1 :]
        ek = mean([s["Ek"] for s in win])
        ekz = mean([s["E_kz0"] for s in win])
        eh = mean([s["E_kz0_h"] for s in win])
        km = mean([s["E_kz0_kmin"] for s in win])
        br = mean([s["eps_bin"] / s["eps_nu_k"] for s in win])
        eks.append(ek)
        ekzs.append(ekz)
        hs.append(eh / max(ekz, 1e-30))
        kms.append(km / max(ekz, 1e-30))
        brs.append(br)
        brel = abs(s1["budget_error"]) / s1["input"]
        kbrel = abs(s1["kz0_budget_error"]) / s1["input"]
        max_b_rel = max(max_b_rel, brel)
        max_kb_rel = max(max_kb_rel, kbrel)
        per_rep.append(
            {
                "T_kz0_over_eps": round(tr, 5),
                "Tw05_over_eps": round(tw05, 5),
                "E_kz0_start": round(s0["E_kz0"], 5),
                "E_kz0_end": round(s1["E_kz0"], 5),
                "dE_kz0_dt_over_eps": round((s1["E_kz0"] - s0["E_kz0"]) / dtt / eps, 5),
                "t_start": s0["t"],
                "t_end": s1["t"],
            }
        )

    if max_div >= 1e-14:
        raise ValueError(f"{data['label']} div_max={max_div}")
    if max_herm >= 1e-15:
        raise ValueError(f"{data['label']} herm_max={max_herm}")
    if max_pars >= 1e-12:
        raise ValueError(f"{data['label']} parseval_eps_err={max_pars}")
    if max_b_rel >= max_budg_rel:
        raise ValueError(f"{data['label']} budget_error/input={max_b_rel}")
    if max_kb_rel >= max_kz0_budg_rel:
        raise ValueError(f"{data['label']} kz0_budget_error/input={max_kb_rel}")

    return {
        "label": data["label"],
        "reps": len(cs),
        "n": c0["n"],
        "box": c0["box_over_2pi"],
        "kf": c0["kf"],
        "nu": c0["nu"],
        "drag": c0["drag"],
        "two_omega": c0["2Omega"],
        "Ro_f": None if c0["2Omega"] == 0 else round(c0["Ro_f"], 4),
        "Re_f": round(c0["Re_f"], 4),
        "kmax": round(c0["kmax"], 4),
        "kmax_over_keta": round(mean(kkes), 4),
        "n_forced_wedge": c0["n_forced_wedge"],
        "min_forced_cos_th": round(c0["min_forced_cos_th"], 4),
        "Ek": round(mean(eks), 5),
        "E_kz0": round(mean(ekzs), 5),
        "E_kz0_frac": round(mean(ekzs) / mean(eks), 5),
        "E_kz0_h_frac": round(mean(hs), 5),
        "E_kz0_kmin_frac": round(mean(kms), 5),
        "T_kz0_over_eps": round(mean(trs), 5),
        "T_kz0_over_eps_se": round(sem(trs), 5),
        "Tw05_over_eps": round(mean(tw05s), 5),
        "Tw10_over_eps": round(mean(tw10s), 5),
        "Tw15_over_eps": round(mean(tw15s), 5),
        "vis_rate": round(mean(vrs), 5),
        "drag_rate": round(mean(drs), 5),
        "bin_over_parseval": round(mean(brs), 5),
        "max_div_err": max_div,
        "max_herm_err": max_herm,
        "max_parseval_eps_err": max_pars,
        "max_budg_rel": max_b_rel,
        "max_kz0_budg_rel": max_kb_rel,
        "per_rep": per_rep,
    }


def ols_slope(xs, ys):
    mx = mean(xs)
    my = mean(ys)
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)


def audit_wedge_geometry(fixed_datasets):
    """Exact cubic-dealiased off-plane mode counts and min |k| matching solve_fixed.cpp."""
    specs = [("res_b1_f20", 1.0, 48), ("res_b15_f20", 1.5, 72), ("res_b2_f20", 2.0, 96)]
    out = {}
    for lbl, box, n in specs:
        mmax = n // 3 - 1
        c0 = fixed_datasets[lbl]["cases"][0]
        if c0["n"] != n or c0["box_over_2pi"] != box:
            raise ValueError(f"wedge geometry mismatch for {lbl}")
        entry = {}
        for idx, delta in [(1, 0.05), (2, 0.10)]:
            cnt_kz0 = 0
            cnt_off = 0
            cnt_lt10 = 0
            min_k = None
            for i in range(-mmax, mmax + 1):
                for j in range(-mmax, mmax + 1):
                    for l in range(0, mmax + 1):
                        if not i and not j and not l:
                            continue
                        r = math.sqrt(i * i + j * j + l * l)
                        if l / r <= delta + 1e-12:
                            w = 2 if l > 0 else 1
                            if l == 0:
                                cnt_kz0 += w
                            else:
                                cnt_off += w
                                k = r / box
                                if min_k is None or k < min_k:
                                    min_k = k
                                if k < 10.0:
                                    cnt_lt10 += w
            if cnt_kz0 + cnt_off != c0["n_modes_wedge"][idx]:
                raise ValueError(
                    f"wedge mode count mismatch for {lbl} delta={delta}: "
                    f"{cnt_kz0 + cnt_off} != {c0['n_modes_wedge'][idx]}"
                )
            entry[f"delta_{delta:.2f}"] = {
                "kz0_modes": cnt_kz0,
                "offplane_modes": cnt_off,
                "offplane_k_lt_10": cnt_lt10,
                "min_offplane_k": round(min_k, 4),
            }
        out[f"box_{box}"] = entry
    assert out["box_1.0"]["delta_0.10"]["offplane_k_lt_10"] == 0
    assert out["box_1.0"]["delta_0.10"]["min_offplane_k"] > 10.0
    assert out["box_1.5"]["delta_0.10"]["offplane_k_lt_10"] > 0
    assert out["box_2.0"]["delta_0.10"]["offplane_k_lt_10"] > out["box_1.5"]["delta_0.10"]["offplane_k_lt_10"]
    return out


def run_all(manifest, selftest_txt, orig_shards, fixed_datasets, data_dir=DATA):
    orig_sha = verify_manifest(manifest, data_dir)
    st = verify_selftest(selftest_txt)
    orig = audit_orig(orig_shards)
    dth = audit_dth()
    parity = audit_parity(orig_shards)

    suite_a_specs = [
        ("res_b1_f0", 6), ("res_b1_f5", 6), ("res_b1_f10", 6),
        ("res_b1_f20", 6), ("res_b1_f40", 6), ("res_b1_f80", 6),
        ("res_b15_f0", 6), ("res_b15_f10", 6), ("res_b15_f20", 6), ("res_b15_f40", 6),
        ("res_b2_f10", 5), ("res_b2_f20", 5),
    ]
    suite_b_specs = [
        ("n12_b1_f0", 6), ("n12_b1_f5", 6), ("n12_b1_f10", 6), ("n12_b1_f10_d1", 6),
        ("n12_b1_f20", 6), ("n12_b1_f40", 6), ("n12_b1_f80", 6),
        ("origp_b1_f2", 6), ("origp_b1_f10", 6), ("origp_b1_f20", 9),
        ("origp_b1_f40", 6), ("origp_b1_f80", 6),
        ("origp_b15_f20", 9), ("origp_b15_f40", 6), ("origp_b15_f80", 6),
    ]

    suite_a = {}
    for lbl, i0 in suite_a_specs:
        row = summarize_ensemble(fixed_datasets[lbl], i0, max_budg_rel=1e-4, max_kz0_budg_rel=2e-5)
        if row["kmax_over_keta"] < 1.44:
            raise ValueError(f"Suite A {lbl} below DNS resolution: {row['kmax_over_keta']}")
        suite_a[lbl] = row

    suite_b = {}
    for lbl, i0 in suite_b_specs:
        suite_b[lbl] = summarize_ensemble(fixed_datasets[lbl], i0, max_budg_rel=1e-3, max_kz0_budg_rel=2e-4)

    # Physics cross-checks
    ro_pts_b1 = [
        (math.log(suite_a[k]["Ro_f"]), math.log(suite_a[k]["T_kz0_over_eps"]))
        for k in ["res_b1_f10", "res_b1_f20", "res_b1_f40", "res_b1_f80"]
    ]
    slope_b1 = ols_slope([p[0] for p in ro_pts_b1], [p[1] for p in ro_pts_b1])
    ro_pts_b15 = [
        (math.log(suite_a[k]["Ro_f"]), math.log(suite_a[k]["T_kz0_over_eps"]))
        for k in ["res_b15_f10", "res_b15_f20", "res_b15_f40"]
    ]
    slope_b15 = ols_slope([p[0] for p in ro_pts_b15], [p[1] for p in ro_pts_b15])

    box_ratios_a = {
        "f0_15_over_10": suite_a["res_b15_f0"]["T_kz0_over_eps"] / suite_a["res_b1_f0"]["T_kz0_over_eps"],
        "f10_15_over_10": suite_a["res_b15_f10"]["T_kz0_over_eps"] / suite_a["res_b1_f10"]["T_kz0_over_eps"],
        "f10_20_over_15": suite_a["res_b2_f10"]["T_kz0_over_eps"] / suite_a["res_b15_f10"]["T_kz0_over_eps"],
        "f10_Tw10_20_over_15": suite_a["res_b2_f10"]["Tw10_over_eps"] / suite_a["res_b15_f10"]["Tw10_over_eps"],
        "f20_15_over_10": suite_a["res_b15_f20"]["T_kz0_over_eps"] / suite_a["res_b1_f20"]["T_kz0_over_eps"],
        "f20_20_over_10": suite_a["res_b2_f20"]["T_kz0_over_eps"] / suite_a["res_b1_f20"]["T_kz0_over_eps"],
        "f20_20_over_15": suite_a["res_b2_f20"]["T_kz0_over_eps"] / suite_a["res_b15_f20"]["T_kz0_over_eps"],
        "f20_Tw10_20_over_10": suite_a["res_b2_f20"]["Tw10_over_eps"] / suite_a["res_b1_f20"]["Tw10_over_eps"],
        "f20_Tw10_20_over_15": suite_a["res_b2_f20"]["Tw10_over_eps"] / suite_a["res_b15_f20"]["Tw10_over_eps"],
        "f40_15_over_10": suite_a["res_b15_f40"]["T_kz0_over_eps"] / suite_a["res_b1_f40"]["T_kz0_over_eps"],
    }
    assert box_ratios_a["f0_15_over_10"] < 0.85
    assert box_ratios_a["f20_15_over_10"] > 1.5
    assert box_ratios_a["f40_15_over_10"] > 1.3
    assert box_ratios_a["f20_Tw10_20_over_10"] > 1.6
    assert box_ratios_a["f10_20_over_15"] < 1.0
    assert box_ratios_a["f20_20_over_15"] < 1.0

    # Propagated SE for f10 box=1.5/1.0 ratio (scatter check)
    m1_10, se1_10 = suite_a["res_b1_f10"]["T_kz0_over_eps"], suite_a["res_b1_f10"]["T_kz0_over_eps_se"]
    m15_10, se15_10 = suite_a["res_b15_f10"]["T_kz0_over_eps"], suite_a["res_b15_f10"]["T_kz0_over_eps_se"]
    f10_ratio_se = box_ratios_a["f10_15_over_10"] * math.sqrt((se1_10 / m1_10) ** 2 + (se15_10 / m15_10) ** 2)

    wedge_geom = audit_wedge_geometry(fixed_datasets)

    # Confirm strong transient E_kz0 growth in origp_b15_f80 over t in [14, 30]
    origp_f80_growth = {
        lbl: {
            "E_kz0_start": [r["E_kz0_start"] for r in suite_b[lbl]["per_rep"]],
            "E_kz0_end": [r["E_kz0_end"] for r in suite_b[lbl]["per_rep"]],
            "dE_kz0_dt_over_eps": [r["dE_kz0_dt_over_eps"] for r in suite_b[lbl]["per_rep"]],
        }
        for lbl in ["origp_b1_f80", "origp_b15_f80"]
    }
    assert all(e1 > 4.0 * e0 for e0, e1 in zip(origp_f80_growth["origp_b15_f80"]["E_kz0_start"], origp_f80_growth["origp_b15_f80"]["E_kz0_end"]))

    drag_ctrl = {
        "T_ratio_d1_over_d02": suite_b["n12_b1_f10_d1"]["T_kz0_over_eps"] / suite_b["n12_b1_f10"]["T_kz0_over_eps"],
        "kmin_ratio_d02_over_d1": suite_b["n12_b1_f10"]["E_kz0_kmin_frac"] / suite_b["n12_b1_f10_d1"]["E_kz0_kmin_frac"],
    }
    assert drag_ctrl["kmin_ratio_d02_over_d1"] > 5.0

    origp_ratios = {
        "f20_T_15_over_10": suite_b["origp_b15_f20"]["T_kz0_over_eps"] / suite_b["origp_b1_f20"]["T_kz0_over_eps"],
        "f20_Tw05_15_over_10": suite_b["origp_b15_f20"]["Tw05_over_eps"] / suite_b["origp_b1_f20"]["Tw05_over_eps"],
        "f40_T_15_over_10": suite_b["origp_b15_f40"]["T_kz0_over_eps"] / suite_b["origp_b1_f40"]["T_kz0_over_eps"],
        "f80_T_15_over_10": suite_b["origp_b15_f80"]["T_kz0_over_eps"] / suite_b["origp_b1_f80"]["T_kz0_over_eps"],
        "f80_Tw05_15_over_10": suite_b["origp_b15_f80"]["Tw05_over_eps"] / suite_b["origp_b1_f80"]["Tw05_over_eps"],
    }
    assert origp_ratios["f80_T_15_over_10"] > 2.5

    return {
        "orig_solve_sha256": orig_sha,
        "selftest": st,
        "orig_audit": orig,
        "dth_ablation": dth,
        "parity": parity,
        "suite_a": suite_a,
        "suite_b": suite_b,
        "ro_slope_b1_f10_80": round(slope_b1, 4),
        "ro_slope_b15_f10_40": round(slope_b15, 4),
        "box_ratios_a": {k: round(v, 4) for k, v in box_ratios_a.items()},
        "f10_15_over_10_ratio_se": round(f10_ratio_se, 4),
        "wedge_geometry": wedge_geom,
        "origp_f80_growth": origp_f80_growth,
        "drag_control": {k: round(v, 4) for k, v in drag_ctrl.items()},
        "origp_ratios": {k: round(v, 4) for k, v in origp_ratios.items()},
        "fixed_runs_total": sum(r["reps"] for r in suite_a.values()) + sum(r["reps"] for r in suite_b.values()),
    }


def run_tamper_tests(manifest, selftest_txt, orig_shards, fixed_datasets):
    cases = []

    def expect_fail(name, fn):
        try:
            fn()
        except Exception:
            cases.append((name, True))
            return
        cases.append((name, False))

    # 1. Manifest sha256 corruption
    m1 = copy.deepcopy(manifest)
    m1["files"]["solve.cpp.gz"]["sha256"] = "0" * 64
    expect_fail("manifest_sha256", lambda: run_all(m1, selftest_txt, orig_shards, fixed_datasets))

    # 2. Dropped original case
    o2 = copy.deepcopy(orig_shards)
    o2[0]["cases"].pop()
    expect_fail("dropped_orig_case", lambda: run_all(manifest, selftest_txt, o2, fixed_datasets))

    # 3. Selftest failure flag
    st3 = selftest_txt.replace("SELFTEST_PASS=1", "SELFTEST_PASS=0")
    expect_fail("selftest_fail_flag", lambda: run_all(manifest, st3, orig_shards, fixed_datasets))

    # 4. Budget error spike in Suite A
    f4 = copy.deepcopy(fixed_datasets)
    f4["res_b1_f20"]["cases"][0]["samples"][-1]["budget_error"] = 0.05
    expect_fail("suite_a_budget_spike", lambda: run_all(manifest, selftest_txt, orig_shards, f4))

    # 5. Divergence blow-up in original shard
    o5 = copy.deepcopy(orig_shards)
    o5[1]["cases"][0]["samples"][0]["div_max"] = 1e-6
    expect_fail("orig_div_spike", lambda: run_all(manifest, selftest_txt, o5, fixed_datasets))

    # 6. Truncated run (reached_target=False)
    f6 = copy.deepcopy(fixed_datasets)
    f6["res_b15_f20"]["cases"][0]["reached_target"] = False
    expect_fail("truncated_run", lambda: run_all(manifest, selftest_txt, orig_shards, f6))

    # 7. Subspace kz0_budget_error mismatch
    f7 = copy.deepcopy(fixed_datasets)
    f7["res_b1_f10"]["cases"][0]["samples"][-1]["kz0_budget_error"] = 0.01
    expect_fail("kz0_budget_mismatch", lambda: run_all(manifest, selftest_txt, orig_shards, f7))

    # 8. Parseval eps error spike
    f8 = copy.deepcopy(fixed_datasets)
    f8["res_b2_f20"]["cases"][0]["max_parseval_eps_err"] = 1e-6
    expect_fail("parseval_eps_spike", lambda: run_all(manifest, selftest_txt, orig_shards, f8))

    passed = sum(1 for _, ok in cases if ok)
    if passed != len(cases):
        bad = [n for n, ok in cases if not ok]
        raise RuntimeError(f"tamper tests failed to reject: {bad}")
    return passed, len(cases), cases


def main():
    with open(os.path.join(DATA, "manifest.json"), "r", encoding="utf-8") as f:
        manifest = json.load(f)
    with open(os.path.join(DATA, "selftest_output.txt"), "r", encoding="utf-8") as f:
        selftest_txt = f.read()
    orig_shards = [load_gz_json(f"orig_results_{i}.json.gz") for i in range(4)]

    labels = [
        "res_b1_f0", "res_b1_f5", "res_b1_f10", "res_b1_f20", "res_b1_f40", "res_b1_f80",
        "res_b15_f0", "res_b15_f10", "res_b15_f20", "res_b15_f40",
        "res_b2_f10", "res_b2_f20",
        "n12_b1_f0", "n12_b1_f5", "n12_b1_f10", "n12_b1_f10_d1",
        "n12_b1_f20", "n12_b1_f40", "n12_b1_f80",
        "origp_b1_f2", "origp_b1_f10", "origp_b1_f20", "origp_b1_f40", "origp_b1_f80",
        "origp_b15_f20", "origp_b15_f40", "origp_b15_f80",
    ]
    fixed_datasets = {lbl: load_gz_json(f"{lbl}.json.gz") for lbl in labels}

    summary = run_all(manifest, selftest_txt, orig_shards, fixed_datasets)
    n_pass, n_tot, tcases = run_tamper_tests(manifest, selftest_txt, orig_shards, fixed_datasets)
    summary["tamper_tests_passed"] = n_pass
    summary["tamper_tests_total"] = n_tot

    # Write compact summary.json deterministically
    with open(os.path.join(ROOT, "summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, sort_keys=True)
        f.write("\n")

    print("PC-11846 Verification Report")
    print(f"orig_solve_sha256={summary['orig_solve_sha256']}")
    print(f"original_runs={summary['orig_audit']['total_runs']} failed={summary['orig_audit']['failed']} not_reached={summary['orig_audit']['not_reached']} div_max={summary['orig_audit']['max_div']:.2e}")
    print(f"original_resolved_kmax_keta>=1.5={summary['orig_audit']['resolved_groups_15']}/16 >=1.0={summary['orig_audit']['resolved_groups_10']}/16")
    print(f"original_neg_budget_final={summary['orig_audit']['n_neg_budget_final']}/512 worst_abs={summary['orig_audit']['worst_abs_budget_error']:.5f} worst_rel={summary['orig_audit']['worst_rel_budget_error']:.5f}")
    st = summary["selftest"]
    print(f"selftest: euler={st['euler_ratio']:.3f}x wave_IF_amp={st['wave_if_amp_err']:.2e} wave_IF_ph={st['wave_if_phase_err']:.2e} nl_IF_RK3={st['nl_if_rk3_ratio']:.3f}x nl_IF_FE={st['nl_if_fe_ratio']:.3f}x({st['nl_if_fe_over_rk3']:.1f}x) nl_RK3_RK3={st['nl_rk3_rk3_ratio']:.3f}x({st['nl_rk3_rk3_over_if']:.1f}x) parseval={st['parseval_eps_err']:.2e}")
    p72 = summary["parity"]["n72_c7_box15_rep0"]
    print(f"parity_n72: steps={p72['steps']} max_dEk={p72['max_dEk']:.2e} max_dT={p72['max_dT']:.2e} budg_arch={p72['budg_arch']:+.5e} budg_IF={p72['budg_if']:+.5e} gain={p72['gain']:.2f}x")
    d = summary["dth_ablation"]
    print(f"dth_n48: if_rk3={d['if_rk3']['ratio']:.3f}x if_fe={d['if_fe']['ratio']:.3f}x rk3_rk3={d['rk3_rk3']['ratio']:.3f}x rk3_fe={d['rk3_fe']['ratio']:.3f}x")
    print(f"suite_a_runs={sum(r['reps'] for r in summary['suite_a'].values())} suite_b_runs={sum(r['reps'] for r in summary['suite_b'].values())} total_fixed_runs={summary['fixed_runs_total']}")
    print(f"ro_slope_b1_f10_80={summary['ro_slope_b1_f10_80']:.4f} ro_slope_b15_f10_40={summary['ro_slope_b15_f10_40']:.4f}")
    print(f"box_ratios_a={json.dumps(summary['box_ratios_a'], sort_keys=True)}")
    print(f"f10_15_over_10_se={summary['f10_15_over_10_ratio_se']:.4f}")
    wg = summary["wedge_geometry"]
    print(
        f"wedge_d010: b1_mink={wg['box_1.0']['delta_0.10']['min_offplane_k']:.4f}(lt10={wg['box_1.0']['delta_0.10']['offplane_k_lt_10']}) "
        f"b15_mink={wg['box_1.5']['delta_0.10']['min_offplane_k']:.4f}(lt10={wg['box_1.5']['delta_0.10']['offplane_k_lt_10']}) "
        f"b2_mink={wg['box_2.0']['delta_0.10']['min_offplane_k']:.4f}(lt10={wg['box_2.0']['delta_0.10']['offplane_k_lt_10']})"
    )
    g15 = summary["origp_f80_growth"]["origp_b15_f80"]
    print(f"origp_b15_f80_Ekz0={g15['E_kz0_start']}->{g15['E_kz0_end']} dE_dt_over_eps={g15['dE_kz0_dt_over_eps']}")
    print(f"drag_control={json.dumps(summary['drag_control'], sort_keys=True)}")
    print(f"origp_ratios={json.dumps(summary['origp_ratios'], sort_keys=True)}")
    for name, ok in tcases:
        print(f"tamper[{name}]={'REJECTED' if ok else 'ESCAPED'}")
    verdict = {
        "claim": "partial result",
        "fixed_runs": summary["fixed_runs_total"],
        "original_runs": summary["orig_audit"]["total_runs"],
        "problem": "PC-11846",
        "tamper_tests_passed": n_pass,
        "verdict": "PASS",
    }
    print(json.dumps(verdict, sort_keys=True))


if __name__ == "__main__":
    main()
