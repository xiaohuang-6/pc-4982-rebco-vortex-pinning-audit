#!/usr/bin/env python3
"""Pure Python 3 stdlib independent verification program for PC-4982 audit & physics package."""
import gzip
import hashlib
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.environ.get("PC4982_DATA_DIR", os.path.join(HERE, "data"))
ARCHIVE_DIR = os.environ.get("PC4982_ARCHIVE_DIR", os.path.join(HERE, "archive"))
CODE_PATH = os.environ.get("PC4982_CODE_PATH", os.path.join(HERE, "vortex_fixed.cpp"))
HASH_PATH = os.environ.get("PC4982_HASH_PATH", os.path.join(DATA_DIR, "sha256_manifest.json"))


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def bessel_k(nu, x, n_steps=400):
    tmax = math.acosh(40.0 / x + 1.0)
    h = tmax / n_steps
    s = 0.0
    for k in range(n_steps + 1):
        t = k * h
        w = 1.0 if (k == 0 or k == n_steps) else (4.0 if k % 2 == 1 else 2.0)
        ch = math.cosh(t)
        s += w * math.exp(-x * ch) * (1.0 if nu == 0 else ch)
    return s * h / 3.0


def fit_pow(xs, ys):
    lx = [math.log(x) for x in xs]
    ly = [math.log(y) for y in ys]
    mx = sum(lx) / len(lx)
    my = sum(ly) / len(ly)
    denom = sum((x - mx) ** 2 for x in lx)
    b = sum((x - mx) * (y - my) for x, y in zip(lx, ly)) / denom
    a = my - b * mx
    ss_tot = sum((y - my) ** 2 for y in ly)
    ss_res = sum((y - (a + b * x)) ** 2 for x, y in zip(lx, ly))
    return b, math.exp(a), 1.0 - ss_res / ss_tot


def mean(vals):
    return sum(vals) / len(vals)


def quad_ratio(jL, sL, jS, sS, jM, sM):
    q = math.hypot(jL, jS)
    sq = math.hypot(jL * sL, jS * sS) / q
    rq = jM / q
    srq = rq * math.hypot(sM / jM, sq / q)
    z = (rq - 1.0) / srq
    return q, rq, srq, z, jM / (jL + jS)


def quad_grid_stats(runs, key):
    jL = runs["g2_L200_only"]["summary"][key]["mean"]
    sL = runs["g2_L200_only"]["summary"][key]["se"]
    rows = []
    for A in [15, 23, 31, 45]:
        for ns in [100, 200, 300, 500, 800]:
            jS = runs[f"g2_Sonly_ns{ns}_A{A}"]["summary"][key]["mean"]
            sS = runs[f"g2_Sonly_ns{ns}_A{A}"]["summary"][key]["se"]
            jM = runs[f"g2_mix_ns{ns}_A{A}"]["summary"][key]["mean"]
            sM = runs[f"g2_mix_ns{ns}_A{A}"]["summary"][key]["se"]
            rows.append((A, ns) + quad_ratio(jL, sL, jS, sS, jM, sM))
    rqs = [r[3] for r in rows]
    zs = [r[5] for r in rows]
    rls = [r[6] for r in rows]
    m_rq = mean(rqs)
    sd_rq = math.sqrt(sum((x - m_rq) ** 2 for x in rqs) / (len(rqs) - 1))
    se_rq = sd_rq / math.sqrt(len(rqs))
    return {
        "rows": rows,
        "min_rq": min(rqs),
        "max_rq": max(rqs),
        "mean_rq": m_rq,
        "sd_rq": sd_rq,
        "se_rq": se_rq,
        "n_gt2": sum(1 for z in zs if z > 2.0),
        "n_ltm2": sum(1 for z in zs if z < -2.0),
        "chi2": sum(z * z for z in zs),
        "mean_rl": mean(rls),
        "max_rl": max(rls),
    }


def main():
    checks = []

    def check(name, cond, detail):
        checks.append((name, bool(cond), detail))
        if not cond:
            print(f"[FAIL] {name}: {detail}")
        else:
            print(f"[PASS] {name}: {detail}")

    # 1. File integrity (SHA-256 manifest)
    manifest = json.load(open(HASH_PATH))
    code_sha = sha256_file(CODE_PATH)
    gz_path = os.path.join(DATA_DIR, "campaign_summary.json.gz")
    arch_path = os.path.join(DATA_DIR, "archive_summary.json")
    gz_sha = sha256_file(gz_path)
    arch_sha = sha256_file(arch_path)
    check("sha256_vortex_fixed_cpp", code_sha == manifest["vortex_fixed.cpp"], f"{code_sha[:16]}...")
    check("sha256_campaign_summary_gz", gz_sha == manifest["campaign_summary.json.gz"], f"{gz_sha[:16]}...")
    check("sha256_archive_summary_json", arch_sha == manifest["archive_summary.json"], f"{arch_sha[:16]}...")
    arch_cpp_path = os.path.join(ARCHIVE_DIR, "solve.cpp")
    arch_cpp_sha = sha256_file(arch_cpp_path)
    check("sha256_archive_solve_cpp", arch_cpp_sha == manifest["archive/solve.cpp"], f"{arch_cpp_sha[:16]}...")
    raw_arch_shas = {}
    for sh in range(4):
        rp = os.path.join(ARCHIVE_DIR, f"results_{sh}.json")
        rsha = sha256_file(rp)
        raw_arch_shas[str(sh)] = rsha
        check(f"sha256_archive_results_{sh}_json", rsha == manifest[f"archive/results_{sh}.json"], f"{rsha[:16]}...")

    # Load datasets
    with gzip.open(gz_path, "rt", encoding="utf-8") as f:
        runs = json.load(f)
    arch = json.load(open(arch_path, encoding="utf-8"))

    # 2. Pure-Python Bessel K1 / K0 vs archive force law
    k1_1 = bessel_k(1, 1.0)
    k1_3 = bessel_k(1, 3.0)
    k1_75 = bessel_k(1, 7.5)
    f_arch_1 = 1.0 * math.exp(-1.0) / (1.0 + 0.001)
    f_arch_3 = 3.0 * math.exp(-3.0) / (9.0 + 0.001)
    check("bessel_k1_ratio_r1", abs(k1_1 / f_arch_1 - 1.6378) < 0.001, f"K1(1)/f_arch(1)={k1_1/f_arch_1:.4f}")
    check("bessel_k1_ratio_r3", abs(k1_3 / f_arch_3 - 2.4200) < 0.001, f"K1(3)/f_arch(3)={k1_3/f_arch_3:.4f}")
    check("bessel_k1_tail_suppression", k1_3 / k1_75 > 150.0, f"K1(3)/K1(7.5)={k1_3/k1_75:.1f}x")

    # 3. Archive summary integrity & 8x40 exact parity
    check("archive_replica_count", arch["n_replicas"] == 512 and arch["unique_seeds"] == 512 and arch["n_shards"] == 4,
          f"n_replicas={arch['n_replicas']} unique_seeds={arch['unique_seeds']}")
    check("archive_onset_consistency", arch["threshold_mismatches"] == 0,
          f"mismatches={arch['threshold_mismatches']} transport_lens={arch['transport_lengths']}")
    max_par = max(c["max_abs_diff"] for c in arch["parity_40pt_8cases"])
    onset_ok = all(c["onset_arch"] == c["onset_repro"] for c in arch["parity_40pt_8cases"])
    check("archive_8x40_parity", len(arch["parity_40pt_8cases"]) == 8 and onset_ok and max_par <= 5.0e-7,
          f"max_abs_diff_320pts={max_par:.3e}")
    check("archive_sh0_vs_sh3_onset",
          abs(arch["by_shard"]["0"]["onset_mean"] - 0.07625) < 1e-6 and abs(arch["by_shard"]["3"]["onset_mean"] - 0.09359375) < 1e-6,
          f"sh0={arch['by_shard']['0']['onset_mean']:.5f} sh3={arch['by_shard']['3']['onset_mean']:.5f}")

    # Direct raw audit of archive/solve.cpp + archive/results_0..3.json
    raw_seeds = set()
    raw_mismatches = 0
    raw_tlens = set()
    raw_min_v = 1e9
    raw_total = 0
    raw_shard_ok = (arch_cpp_sha == arch["solve_cpp_sha256"])
    raw_shards = {}
    for sh in range(4):
        d_sh = json.load(open(os.path.join(ARCHIVE_DIR, f"results_{sh}.json"), encoding="utf-8"))
        reps_sh = d_sh["replicas"]
        raw_shards[sh] = reps_sh
        if d_sh["shard"] != sh or len(reps_sh) != 128:
            raw_shard_ok = False
        onsets_sh = []
        for rep in reps_sh:
            raw_total += 1
            raw_seeds.add(rep["seed"])
            tr = rep["transport"]
            raw_tlens.add(len(tr))
            calc_onset = -1.0
            for dr, vv in tr:
                if vv < raw_min_v:
                    raw_min_v = vv
                if calc_onset < 0.0 and vv > 0.01:
                    calc_onset = dr
            if calc_onset != rep["onset"]:
                raw_mismatches += 1
            onsets_sh.append(rep["onset"])
        if abs(mean(onsets_sh) - arch["by_shard"][str(sh)]["onset_mean"]) > 1e-12:
            raw_shard_ok = False
    raw_parity_ok = all(
        raw_shards[c["sh"]][c["idx"]]["seed"] == c["seed"] and
        raw_shards[c["sh"]][c["idx"]]["onset"] == c["onset_arch"]
        for c in arch["parity_40pt_8cases"]
    )
    check("archive_raw_512_audit",
          raw_shard_ok and raw_parity_ok and raw_total == 512 and len(raw_seeds) == 512
          and raw_mismatches == 0 and sorted(raw_tlens) == [40]
          and abs(raw_min_v - arch["min_velocity"]) < 1e-12,
          f"n={raw_total} unique_seeds={len(raw_seeds)} mismatches={raw_mismatches} min_v={raw_min_v:.8f}")

    # 4. Unit checks (Bessel table, Newton 3rd law, FD force-gradient)
    uc = arch["unit_checks"]
    check("k1_k0_table_accuracy", uc["k1_table_max_rel"] < 1e-9 and uc["k0_table_max_rel"] < 1e-9,
          f"K1_rel={uc['k1_table_max_rel']:.2e} K0_rel={uc['k0_table_max_rel']:.2e}")
    check("newton_3rd_law_exact", uc["newton_3rd_law_err"] < 1e-13, f"err={uc['newton_3rd_law_err']:.2e}")
    check("fd_gradient_force_exact", uc["fd_gradient_err"] < 1e-6, f"err={uc['fd_gradient_err']:.2e}")

    # 5. Global sanity across all 177 datasets / 3,260 replicas
    n_ds = len(runs)
    tot_reps = sum(d["params"]["reps"] for d in runs.values())
    check("campaign_size", n_ds == 177 and tot_reps == 3260, f"n_datasets={n_ds} total_new_replicas={tot_reps}")

    neg_total = 0
    rmin_prod = 1e9
    dmax_violations = 0
    for tag, d in sorted(runs.items()):
        if tag.startswith("g3_clean_k_") or tag.startswith("g1_wb_only_"):
            continue
        s = d["summary"]
        neg_total += s["jc_vc1"]["neg"] + s["jc_vc2"]["neg"] + s["jc_vc3"]["neg"]
        rmin_prod = min(rmin_prod, d["diagnostics"]["r_min_prod"])
        if s["jc_vc1"]["mean"] > 0.95 * d["drives"][-1]:
            dmax_violations += 1
        # Verify summary mean matches per-replica jc_vc1_reps independently!
        reps_vals = [x for x in d["jc_vc1_reps"] if x >= 0]
        if abs(mean(reps_vals) - s["jc_vc1"]["mean"]) > 1e-9:
            check(f"mean_recompute_{tag}", False, "mismatch")
            return 1
    check("zero_unpinned_clipping", neg_total == 0 and dmax_violations == 0, f"neg_total={neg_total} dmax_viol={dmax_violations}")
    check("hard_core_vortex_separation", rmin_prod >= 0.45, f"min_r_min_prod={rmin_prod:.4f}")

    # 6. Pure-washboard collective cancellation control
    wb_arch_err = max(abs(v - dr) for dr, v in zip(runs["g1_wb_only_arch"]["drives"], runs["g1_wb_only_arch"]["mean_v_up"]))
    wb_exact_err = max(abs(v - dr) for dr, v in zip(runs["g1_wb_only_exact"]["drives"], runs["g1_wb_only_exact"]["mean_v_up"]))
    check("washboard_only_free_flow", wb_arch_err < 3e-4 and wb_exact_err < 1e-4,
          f"max|v-d| arch={wb_arch_err:.2e} exact={wb_exact_err:.2e}")

    # Washboard with pins vs zero washboard (sh=0,1,2,3 at A=0.23)
    wb_pairs = [("g2_L200_only", "g1_wb08_sh0"), ("g2_mix_ns100_A23", "g1_wb08_sh1"),
                ("g2_mix_ns200_A23", "g1_wb08_sh2"), ("g2_mix_ns300_A23", "g1_wb08_sh3")]
    wb_max_rel = max(abs(runs[b]["summary"]["jc_vc1"]["mean"] / runs[a]["summary"]["jc_vc1"]["mean"] - 1.0) for a, b in wb_pairs)
    check("washboard_with_pins_negligible", wb_max_rel < 0.025, f"max|wb08/wb0 - 1|={wb_max_rel:.4f}")

    # 7. Interaction law & cutoff ablation (arch_rc3 vs K1 rc3 vs K1 rc5/7.5/9)
    a3_s0 = runs["g1_vv_arch_rc3_wb0_sh0"]["summary"]["jc_vc1"]["mean"]
    k3_s0 = runs["g1_vv_k1_rc3_hard_wb0_sh0"]["summary"]["jc_vc1"]["mean"]
    k5_s0 = runs["g1_vv_k1_rc5_sf_wb0_sh0"]["summary"]["jc_vc1"]["mean"]
    k7_s0 = runs["g1_wb0_conv_st4k_sh0"]["summary"]["jc_vc1"]["mean"]
    k9_s0 = runs["g1_vv_k1_rc9_per_wb0_sh0"]["summary"]["jc_vc1"]["mean"]
    a3_s3 = runs["g1_vv_arch_rc3_wb0_sh3"]["summary"]["jc_vc1"]["mean"]
    k3_s3 = runs["g1_vv_k1_rc3_hard_wb0_sh3"]["summary"]["jc_vc1"]["mean"]
    k5_s3 = runs["g1_vv_k1_rc5_sf_wb0_sh3"]["summary"]["jc_vc1"]["mean"]
    k7_s3 = runs["g1_wb0_conv_st4k_sh3"]["summary"]["jc_vc1"]["mean"]
    k9_s3 = runs["g1_vv_k1_rc9_per_wb0_sh3"]["summary"]["jc_vc1"]["mean"]
    check("vv_arch_vs_k1_bias", (k7_s0 / a3_s0 - 1.0) < -0.05 and (k7_s3 / a3_s3 - 1.0) < -0.07,
          f"sh0={k7_s0/a3_s0-1:+.4f} sh3={k7_s3/a3_s3-1:+.4f}")
    check("vv_k1_rc3_hard_drop", (k3_s0 / a3_s0 - 1.0) < -0.14 and (k3_s3 / a3_s3 - 1.0) < -0.14,
          f"sh0={k3_s0/a3_s0-1:+.4f} sh3={k3_s3/a3_s3-1:+.4f}")
    rc_spread_s0 = (max(k5_s0, k7_s0, k9_s0) - min(k5_s0, k7_s0, k9_s0)) / k7_s0
    rc_spread_s3 = (max(k5_s3, k7_s3, k9_s3) - min(k5_s3, k7_s3, k9_s3)) / k7_s3
    check("vv_k1_cutoff_converged_rc5_75_9", rc_spread_s0 < 0.025 and rc_spread_s3 < 0.025,
          f"spread_sh0={rc_spread_s0:.4f} spread_sh3={rc_spread_s3:.4f}")

    # 8. Transient & integrator convergence
    st1k_v3 = runs["g1_arch_conv_st1000_sh0"]["summary"]["jc_vc3"]["mean"]
    st6k_v3 = runs["g1_arch_conv_st6000_sh0"]["summary"]["jc_vc3"]["mean"]
    check("archive_st1000_low_vc_bias", st6k_v3 / st1k_v3 > 1.80,
          f"jc(0.001) st1k={st1k_v3:.4f} -> st6k={st6k_v3:.4f} ({st6k_v3/st1k_v3:.2f}x)")
    conv_s0 = [runs[f"g1_wb0_conv_{x}_sh0"]["summary"]["jc_vc1"]["mean"] for x in ["st2k", "st4k", "st8k", "rk4_dt01", "eul_dt03", "eul_dt015"]]
    conv_s3 = [runs[f"g1_wb0_conv_{x}_sh3"]["summary"]["jc_vc1"]["mean"] for x in ["st2k", "st4k", "st8k", "rk4_dt01", "eul_dt03", "eul_dt015"]]
    check("wb0_step_integrator_convergence",
          (max(conv_s0) - min(conv_s0)) / mean(conv_s0) < 0.03 and (max(conv_s3) - min(conv_s3)) / mean(conv_s3) < 0.035,
          f"rel_range_sh0={(max(conv_s0)-min(conv_s0))/mean(conv_s0):.4f} sh3={(max(conv_s3)-min(conv_s3))/mean(conv_s3):.4f}")

    # 9. Initial condition & finite-size invariance
    inits_s0 = [runs[t]["summary"]["jc_vc1"]["mean"] for t in ["g1_wb0_conv_st4k_sh0", "g1_init_sq_noann_sh0", "g1_init_rand_ann_sh0", "g1_init_tri_box_sh0"]]
    check("init_condition_invariance", (max(inits_s0) - min(inits_s0)) / mean(inits_s0) < 0.04,
          f"rel_range={(max(inits_s0)-min(inits_s0))/mean(inits_s0):.4f}")
    fs0 = [runs[t]["summary"]["jc_vc1"]["mean"] for t in ["g2_L200_only", "g3_fs_L14_sh0", "g3_fs_L20_sh0"]]
    fs3 = [runs[t]["summary"]["jc_vc1"]["mean"] for t in ["g2_mix_ns300_A23", "g3_fs_L14_sh3", "g3_fs_L20_sh3"]]
    check("finite_size_invariance_L10_14_20",
          (max(fs0) - min(fs0)) / mean(fs0) < 0.025 and (max(fs3) - min(fs3)) / mean(fs3) < 0.025,
          f"sh0_rel={(max(fs0)-min(fs0))/mean(fs0):.4f} sh3_rel={(max(fs3)-min(fs3))/mean(fs3):.4f}")

    # 10. Approximate v_c-dependent quadrature combination (cf. Matsushita & Kiuchi 2018, Eq. 1)
    q1 = quad_grid_stats(runs, "jc_vc1")
    check("quadrature_approx_vc01_20_pairs",
          0.97 <= q1["min_rq"] and q1["max_rq"] <= 1.08 and q1["max_rl"] < 0.85
          and q1["n_gt2"] == 12 and q1["n_ltm2"] == 0,
          f"M/Quad=[{q1['min_rq']:.4f},{q1['max_rq']:.4f}] mean={q1['mean_rq']:.4f}±{q1['se_rq']:.4f} (SD={q1['sd_rq']:.4f}) n_z>2={q1['n_gt2']}/20 chi2={q1['chi2']:.1f}; M/Lin mean={q1['mean_rl']:.4f}")

    q2 = quad_grid_stats(runs, "jc_vc2")
    check("quadrature_approx_vc003_20_pairs",
          1.05 <= q2["min_rq"] and q2["max_rq"] <= 1.18 and q2["mean_rq"] > 1.08
          and q2["n_gt2"] == 20 and q2["n_ltm2"] == 0,
          f"M/Quad=[{q2['min_rq']:.4f},{q2['max_rq']:.4f}] mean={q2['mean_rq']:.4f}±{q2['se_rq']:.4f} (SD={q2['sd_rq']:.4f}) n_z>2={q2['n_gt2']}/20 chi2={q2['chi2']:.1f}; M/Lin mean={q2['mean_rl']:.4f}")

    q3 = quad_grid_stats(runs, "jc_vc3")
    check("quadrature_approx_vc001_20_pairs",
          0.95 <= q3["min_rq"] and q3["max_rq"] <= 1.20 and q3["n_ltm2"] == 0,
          f"M/Quad=[{q3['min_rq']:.4f},{q3['max_rq']:.4f}] mean={q3['mean_rq']:.4f}±{q3['se_rq']:.4f} (SD={q3['sd_rq']:.4f}) n_z>2={q3['n_gt2']}/20 chi2={q3['chi2']:.1f}; M/Lin mean={q3['mean_rl']:.4f}")

    jL = runs["g2_L200_only"]["summary"]["jc_vc1"]["mean"]
    sL = runs["g2_L200_only"]["summary"]["jc_vc1"]["se"]
    rq_u0 = [quad_ratio(jL, sL,
                        runs[f"g2_fixU0_L0_S{ns}"]["summary"]["jc_vc1"]["mean"],
                        runs[f"g2_fixU0_L0_S{ns}"]["summary"]["jc_vc1"]["se"],
                        runs[f"g2_fixU0_L200_S{ns}"]["summary"]["jc_vc1"]["mean"],
                        runs[f"g2_fixU0_L200_S{ns}"]["summary"]["jc_vc1"]["se"])[1] for ns in [100, 300]]
    jLl = runs["g2_lorentz_L200_S0_A23"]["summary"]["jc_vc1"]["mean"]
    sLl = runs["g2_lorentz_L200_S0_A23"]["summary"]["jc_vc1"]["se"]
    rq_lor = [quad_ratio(jLl, sLl,
                         runs[f"g2_lorentz_L0_S300_A{A}"]["summary"]["jc_vc1"]["mean"],
                         runs[f"g2_lorentz_L0_S300_A{A}"]["summary"]["jc_vc1"]["se"],
                         runs[f"g2_lorentz_L200_S300_A{A}"]["summary"]["jc_vc1"]["mean"],
                         runs[f"g2_lorentz_L200_S300_A{A}"]["summary"]["jc_vc1"]["se"])[1] for A in [23, 31]]
    rq_lam = [quad_ratio(runs[f"g3_lam{l}_L200_A31"]["summary"]["jc_vc1"]["mean"],
                         runs[f"g3_lam{l}_L200_A31"]["summary"]["jc_vc1"]["se"],
                         runs[f"g3_lam{l}_S300_A31"]["summary"]["jc_vc1"]["mean"],
                         runs[f"g3_lam{l}_S300_A31"]["summary"]["jc_vc1"]["se"],
                         runs[f"g3_lam{l}_mix_A31"]["summary"]["jc_vc1"]["mean"],
                         runs[f"g3_lam{l}_mix_A31"]["summary"]["jc_vc1"]["se"])[1] for l in [50, 75, 150, 200]]
    check("quadrature_approx_fixU0_lorentz_lambda",
          all(0.98 <= x <= 1.08 for x in rq_u0 + rq_lor + rq_lam),
          f"fixU0={[round(x,4) for x in rq_u0]} lor={[round(x,4) for x in rq_lor]} lam={[round(x,4) for x in rq_lam]}")

    # 11. Power-law scaling fits recomputed directly from raw data
    nls = [50, 100, 200, 300, 400, 500, 700, 1000]
    jls = [(runs["g2_L200_only"] if nl == 200 else runs[f"g2_Lonly_nl{nl}"])["summary"]["jc_vc1"]["mean"] for nl in nls]
    alpha_L, _, r2_alphaL = fit_pow(nls, jls)
    check("scaling_density_large_only", 0.44 < alpha_L < 0.49 and r2_alphaL > 0.998,
          f"alpha={alpha_L:.4f} R2={r2_alphaL:.5f}")

    As = [0.15, 0.23, 0.31, 0.45]
    gammas = [fit_pow(As, [runs[f"g2_Sonly_ns{ns}_A{int(round(a*100))}"]["summary"]["jc_vc1"]["mean"] for a in As]) for ns in [100, 200, 300, 500, 800]]
    check("scaling_strength_small_only",
          all(1.13 < g[0] < 1.25 and g[2] > 0.997 for g in gammas),
          f"gamma={[round(g[0],4) for g in gammas]}")

    # Field sweep
    ns_B = [25, 50, 75, 100, 144, 196, 256]
    Bs = [n / 100.0 for n in ns_B]
    jL_B = [(runs["g2_L200_only"] if n == 100 else runs[f"g3_B_n{n}_L200"])["summary"]["jc_vc1"]["mean"] for n in ns_B]
    jM31_B = [(runs["g2_mix_ns300_A31"] if n == 100 else runs[f"g3_B_n{n}_mix_A31"])["summary"]["jc_vc1"]["mean"] for n in ns_B]
    bL, _, r2_bL = fit_pow(Bs, jL_B)
    bM, _, r2_bM = fit_pow(Bs, jM31_B)
    enh_25 = jM31_B[0] / jL_B[0]
    enh_256 = jM31_B[-1] / jL_B[-1]
    check("field_sweep_scaling_and_boost", 0.50 < -bL < 0.62 and 0.48 < -bM < 0.55 and enh_256 > enh_25,
          f"beta_L={-bL:.4f}(R2={r2_bL:.4f}) beta_mix31={-bM:.4f}(R2={r2_bM:.4f}) enh_B0.25={enh_25:.3f} enh_B2.56={enh_256:.3f}")

    # 12. Fixed-peak-force vs fixed-defect-area inversion
    fp_L = runs["g2_Lonly_nl400"]["summary"]["jc_vc1"]["mean"]
    fp_S = runs["g2_bud_Fp_L0_S400"]["summary"]["jc_vc1"]["mean"]
    fa_L = runs["g2_L200_only"]["summary"]["jc_vc1"]["mean"]
    fa_S_fp = runs["g2_fixArea_Fp_L0_S1128"]["summary"]["jc_vc1"]["mean"]
    fa_M_u0 = runs["g2_fixArea_U0_L50_S846"]["summary"]["jc_vc1"]["mean"]
    check("budget_inversion_Fp_vs_area", fp_L > fp_S * 1.45 and fa_S_fp > fa_L * 1.40 and fa_M_u0 > fa_L * 3.80,
          f"fixFp(L/S)={fp_L/fp_S:.3f} fixArea_Fp(S/L)={fa_S_fp/fa_L:.3f} fixArea_U0(M75/L)={fa_M_u0/fa_L:.3f}")

    # 13. Clean lattice cage stiffness Labusch parameter using exact Gaussian max destabilising slope
    # For U_p(r) = -f0*r_p*exp(-r^2/(2*r_p^2)), max(-U_p''(r)) = 2*exp(-3/2)*f0/r_p at r = sqrt(3)*r_p
    # (the centre slope U_p''(0) = +f0/r_p is stabilising, not destabilising).
    k_n100 = runs["g3_clean_k_n100"]["diagnostics"]["cage_k_mean"]
    k_n100_se = runs["g3_clean_k_n100"]["diagnostics"]["cage_k_se"]
    labusch_fac = 2.0 * math.exp(-1.5)
    kap_L = labusch_fac * (0.25 / 0.19) / k_n100
    kap_S15 = labusch_fac * (0.15 / 0.08) / k_n100
    kap_S23 = labusch_fac * (0.23 / 0.08) / k_n100
    kap_S31 = labusch_fac * (0.31 / 0.08) / k_n100
    kap_S45 = labusch_fac * (0.45 / 0.08) / k_n100
    kap_S_fixU0 = labusch_fac * ((0.0475 / 0.08) / 0.08) / k_n100
    check("labusch_subcritical_archive_at_B1",
          kap_L < kap_S15 < kap_S31 < 1.0 and kap_S45 > 1.0 and kap_S_fixU0 > 1.0
          and abs(kap_S15 - 0.3507) < 0.005 and abs(kap_S31 - 0.7248) < 0.005,
          f"k_eff={k_n100:.4f}±{k_n100_se:.4f} fac={labusch_fac:.5f} kapL={kap_L:.3f} kapS15={kap_S15:.3f} kapS23={kap_S23:.3f} kapS31={kap_S31:.3f} (<1); kapS45={kap_S45:.3f} kapS_fixU0={kap_S_fixU0:.3f} (>1)")

    passed = sum(1 for _, ok, _ in checks if ok)
    total = len(checks)
    verdict = {
        "alpha_large_only": round(alpha_L, 6),
        "archive_solve_cpp_sha256": arch_cpp_sha,
        "beta_field_large": round(-bL, 6),
        "beta_field_mix_A31": round(-bM, 6),
        "campaign_summary_gz_sha256": gz_sha,
        "checks_passed": passed,
        "checks_total": total,
        "enh_B2p56_A31": round(enh_256, 6),
        "fixArea_U0_L50_S846_ratio": round(fa_M_u0 / fa_L, 6),
        "kapL_B1": round(kap_L, 4),
        "kapS15_B1": round(kap_S15, 4),
        "kapS31_B1": round(kap_S31, 4),
        "kapS45_B1": round(kap_S45, 4),
        "m_over_lin_mean_vc01": round(q1["mean_rl"], 6),
        "m_over_quad_max_vc003": round(q2["max_rq"], 6),
        "m_over_quad_mean_vc001": round(q3["mean_rq"], 6),
        "m_over_quad_mean_vc003": round(q2["mean_rq"], 6),
        "m_over_quad_mean_vc01": round(q1["mean_rq"], 6),
        "m_over_quad_se_vc003": round(q2["se_rq"], 6),
        "m_over_quad_se_vc01": round(q1["se_rq"], 6),
        "m_over_quad_vc003_n_gt2se": q2["n_gt2"],
        "m_over_quad_vc01_n_gt2se": q1["n_gt2"],
        "min_r_min_prod": round(rmin_prod, 6),
        "n_datasets": n_ds,
        "problem": "PC-4982",
        "status": "PASS" if passed == total else "FAIL",
        "total_new_replicas": tot_reps,
        "vortex_fixed_cpp_sha256": code_sha,
    }
    print(json.dumps(verdict, sort_keys=True))
    return 0 if passed == total else 1


if __name__ == "__main__":
    sys.exit(main())
