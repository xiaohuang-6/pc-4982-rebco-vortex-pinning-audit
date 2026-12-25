#!/usr/bin/env python3
"""Independent tamper tests for PC-4982 verify.py (pure Python 3 stdlib)."""
import gzip
import json
import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")
ARCHIVE_DIR = os.path.join(HERE, "archive")
CODE_PATH = os.path.join(HERE, "vortex_fixed.cpp")
VERIFY_PY = os.path.join(HERE, "verify.py")


def run_verify(data_dir, archive_dir, code_path):
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["PC4982_DATA_DIR"] = data_dir
    env["PC4982_ARCHIVE_DIR"] = archive_dir
    env["PC4982_CODE_PATH"] = code_path
    env["PC4982_HASH_PATH"] = os.path.join(data_dir, "sha256_manifest.json")
    return subprocess.run([sys.executable, VERIFY_PY], env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)


def update_manifest(data_dir, archive_dir, code_path):
    import hashlib
    def sha(p):
        return hashlib.sha256(open(p, "rb").read()).hexdigest()
    m = {
        "archive/solve.cpp": sha(os.path.join(archive_dir, "solve.cpp")),
        "vortex_fixed.cpp": sha(code_path),
        "campaign_summary.json.gz": sha(os.path.join(data_dir, "campaign_summary.json.gz")),
        "archive_summary.json": sha(os.path.join(data_dir, "archive_summary.json")),
    }
    for sh in range(4):
        m[f"archive/results_{sh}.json"] = sha(os.path.join(archive_dir, f"results_{sh}.json"))
    json.dump(m, open(os.path.join(data_dir, "sha256_manifest.json"), "w"), indent=2, sort_keys=True)


def write_gz(path, obj):
    raw = json.dumps(obj, sort_keys=True, separators=(",", ":")).encode("utf-8")
    with gzip.GzipFile(filename="", mode="wb", fileobj=open(path, "wb"), mtime=0) as gz:
        gz.write(raw)


def main():
    tests = []

    def run_case(name, mutate_fn, rehash=True):
        with tempfile.TemporaryDirectory() as td:
            dcopy = os.path.join(td, "data")
            acopy = os.path.join(td, "archive")
            shutil.copytree(DATA_DIR, dcopy)
            shutil.copytree(ARCHIVE_DIR, acopy)
            ccopy = os.path.join(td, "vortex_fixed.cpp")
            shutil.copy2(CODE_PATH, ccopy)
            mutate_fn(dcopy, acopy, ccopy)
            if rehash:
                update_manifest(dcopy, acopy, ccopy)
            res = run_verify(dcopy, acopy, ccopy)
            ok = (res.returncode != 0)
            tests.append((name, ok, res.returncode))
            print(f"[{'PASS' if ok else 'FAIL'}] tamper:{name} -> rc={res.returncode}")

    # 1. Raw code byte flip without rehashing manifest
    def t1(d, a, c):
        with open(c, "ab") as f:
            f.write(b"\n// tamper\n")
    run_case("code_sha256_mismatch", t1, rehash=False)

    # 2. Archive threshold mismatch
    def t2(d, a, c):
        p = os.path.join(d, "archive_summary.json")
        ar = json.load(open(p)); ar["threshold_mismatches"] = 1
        json.dump(ar, open(p, "w"))
    run_case("archive_threshold_mismatch", t2)

    # 3. Archive 40-pt parity violation
    def t3(d, a, c):
        p = os.path.join(d, "archive_summary.json")
        ar = json.load(open(p)); ar["parity_40pt_8cases"][0]["max_abs_diff"] = 1.0e-5
        json.dump(ar, open(p, "w"))
    run_case("archive_parity_violation", t3)

    # 4. Newton 3rd law violation
    def t4(d, a, c):
        p = os.path.join(d, "archive_summary.json")
        ar = json.load(open(p)); ar["unit_checks"]["newton_3rd_law_err"] = 1.0e-6
        json.dump(ar, open(p, "w"))
    run_case("newton_3rd_law_violation", t4)

    # 5. Unpinned clipping (neg > 0)
    def t5(d, a, c):
        p = os.path.join(d, "campaign_summary.json.gz")
        r = json.load(gzip.open(p, "rt")); r["g2_L200_only"]["summary"]["jc_vc1"]["neg"] = 1
        write_gz(p, r)
    run_case("unpinned_neg_nonzero", t5)

    # 6. Hard-core separation violation (r_min_prod too small)
    def t6(d, a, c):
        p = os.path.join(d, "campaign_summary.json.gz")
        r = json.load(gzip.open(p, "rt")); r["g2_mix_ns300_A31"]["diagnostics"]["r_min_prod"] = 0.20
        write_gz(p, r)
    run_case("r_min_prod_violation", t6)

    # 7. Break approximate quadrature combination at vc=0.01
    def t7(d, a, c):
        p = os.path.join(d, "campaign_summary.json.gz")
        r = json.load(gzip.open(p, "rt"))
        r["g2_mix_ns300_A31"]["summary"]["jc_vc1"]["mean"] = 0.1200
        r["g2_mix_ns300_A31"]["jc_vc1_reps"] = [0.1200] * len(r["g2_mix_ns300_A31"]["jc_vc1_reps"])
        write_gz(p, r)
    run_case("quadrature_approx_broken", t7)

    # 8. Break finite-size invariance
    def t8(d, a, c):
        p = os.path.join(d, "campaign_summary.json.gz")
        r = json.load(gzip.open(p, "rt"))
        r["g3_fs_L20_sh3"]["summary"]["jc_vc1"]["mean"] = 0.0950
        r["g3_fs_L20_sh3"]["jc_vc1_reps"] = [0.0950] * len(r["g3_fs_L20_sh3"]["jc_vc1_reps"])
        write_gz(p, r)
    run_case("finite_size_broken", t8)

    # 9. Break washboard-with-pins cancellation check
    def t9(d, a, c):
        p = os.path.join(d, "campaign_summary.json.gz")
        r = json.load(gzip.open(p, "rt"))
        r["g1_wb08_sh0"]["summary"]["jc_vc1"]["mean"] = 0.0800
        r["g1_wb08_sh0"]["jc_vc1_reps"] = [0.0800] * len(r["g1_wb08_sh0"]["jc_vc1_reps"])
        write_gz(p, r)
    run_case("washboard_cancellation_broken", t9)

    # 10. Tamper archive/solve.cpp without rehashing manifest
    def t10(d, a, c):
        with open(os.path.join(a, "solve.cpp"), "ab") as f:
            f.write(b"\n// archive tamper\n")
    run_case("archive_solve_cpp_tampered", t10, rehash=False)

    # 11. Tamper raw archive/results_0.json onset (even after rehashing)
    def t11(d, a, c):
        p = os.path.join(a, "results_0.json")
        raw = json.load(open(p))
        raw["replicas"][0]["onset"] = 0.12
        json.dump(raw, open(p, "w"))
    run_case("archive_raw_onset_mismatch", t11)

    # 12. Collapse vc=0.003 deviation above quadrature (breaks 20/20 > 2 SE check)
    def t12(d, a, c):
        import math
        p = os.path.join(d, "campaign_summary.json.gz")
        r = json.load(gzip.open(p, "rt"))
        q = math.hypot(r["g2_L200_only"]["summary"]["jc_vc2"]["mean"],
                       r["g2_Sonly_ns300_A31"]["summary"]["jc_vc2"]["mean"])
        r["g2_mix_ns300_A31"]["summary"]["jc_vc2"]["mean"] = q
        write_gz(p, r)
    run_case("quadrature_vc003_zscore_broken", t12)

    # 13. Shift cage_k_mean so archive small pins falsely cross Labusch kappa_L = 1
    def t13(d, a, c):
        p = os.path.join(d, "campaign_summary.json.gz")
        r = json.load(gzip.open(p, "rt"))
        r["g3_clean_k_n100"]["diagnostics"]["cage_k_mean"] = 1.50
        write_gz(p, r)
    run_case("labusch_slope_broken", t13)

    passed = sum(1 for _, ok, _ in tests if ok)
    print(f"TAMPER SUMMARY: {passed}/{len(tests)} rejected as expected")
    return 0 if passed == len(tests) else 1


if __name__ == "__main__":
    sys.exit(main())
