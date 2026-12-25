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
CODE_PATH = os.path.join(HERE, "vortex_fixed.cpp")
VERIFY_PY = os.path.join(HERE, "verify.py")


def run_verify(data_dir, code_path):
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["PC4982_DATA_DIR"] = data_dir
    env["PC4982_CODE_PATH"] = code_path
    env["PC4982_HASH_PATH"] = os.path.join(data_dir, "sha256_manifest.json")
    return subprocess.run([sys.executable, VERIFY_PY], env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)


def update_manifest(data_dir, code_path):
    import hashlib
    def sha(p):
        return hashlib.sha256(open(p, "rb").read()).hexdigest()
    m = {
        "vortex_fixed.cpp": sha(code_path),
        "campaign_summary.json.gz": sha(os.path.join(data_dir, "campaign_summary.json.gz")),
        "archive_summary.json": sha(os.path.join(data_dir, "archive_summary.json")),
    }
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
            shutil.copytree(DATA_DIR, dcopy)
            ccopy = os.path.join(td, "vortex_fixed.cpp")
            shutil.copy2(CODE_PATH, ccopy)
            mutate_fn(dcopy, ccopy)
            if rehash:
                update_manifest(dcopy, ccopy)
            res = run_verify(dcopy, ccopy)
            ok = (res.returncode != 0)
            tests.append((name, ok, res.returncode))
            print(f"[{'PASS' if ok else 'FAIL'}] tamper:{name} -> rc={res.returncode}")

    # 1. Raw code byte flip without rehashing manifest
    def t1(d, c):
        with open(c, "ab") as f:
            f.write(b"\n// tamper\n")
    run_case("code_sha256_mismatch", t1, rehash=False)

    # 2. Archive threshold mismatch
    def t2(d, c):
        p = os.path.join(d, "archive_summary.json")
        a = json.load(open(p)); a["threshold_mismatches"] = 1
        json.dump(a, open(p, "w"))
    run_case("archive_threshold_mismatch", t2)

    # 3. Archive 40-pt parity violation
    def t3(d, c):
        p = os.path.join(d, "archive_summary.json")
        a = json.load(open(p)); a["parity_40pt_8cases"][0]["max_abs_diff"] = 1.0e-5
        json.dump(a, open(p, "w"))
    run_case("archive_parity_violation", t3)

    # 4. Newton 3rd law violation
    def t4(d, c):
        p = os.path.join(d, "archive_summary.json")
        a = json.load(open(p)); a["unit_checks"]["newton_3rd_law_err"] = 1.0e-6
        json.dump(a, open(p, "w"))
    run_case("newton_3rd_law_violation", t4)

    # 5. Unpinned clipping (neg > 0)
    def t5(d, c):
        p = os.path.join(d, "campaign_summary.json.gz")
        r = json.load(gzip.open(p, "rt")); r["g2_L200_only"]["summary"]["jc_vc1"]["neg"] = 1
        write_gz(p, r)
    run_case("unpinned_neg_nonzero", t5)

    # 6. Hard-core separation violation (r_min_prod too small)
    def t6(d, c):
        p = os.path.join(d, "campaign_summary.json.gz")
        r = json.load(gzip.open(p, "rt")); r["g2_mix_ns300_A31"]["diagnostics"]["r_min_prod"] = 0.20
        write_gz(p, r)
    run_case("r_min_prod_violation", t6)

    # 7. Break quadrature-sum law
    def t7(d, c):
        p = os.path.join(d, "campaign_summary.json.gz")
        r = json.load(gzip.open(p, "rt"))
        r["g2_mix_ns300_A31"]["summary"]["jc_vc1"]["mean"] = 0.1200
        r["g2_mix_ns300_A31"]["jc_vc1_reps"] = [0.1200] * len(r["g2_mix_ns300_A31"]["jc_vc1_reps"])
        write_gz(p, r)
    run_case("quadrature_law_broken", t7)

    # 8. Break finite-size invariance
    def t8(d, c):
        p = os.path.join(d, "campaign_summary.json.gz")
        r = json.load(gzip.open(p, "rt"))
        r["g3_fs_L20_sh3"]["summary"]["jc_vc1"]["mean"] = 0.0950
        r["g3_fs_L20_sh3"]["jc_vc1_reps"] = [0.0950] * len(r["g3_fs_L20_sh3"]["jc_vc1_reps"])
        write_gz(p, r)
    run_case("finite_size_broken", t8)

    # 9. Break washboard-with-pins cancellation check
    def t9(d, c):
        p = os.path.join(d, "campaign_summary.json.gz")
        r = json.load(gzip.open(p, "rt"))
        r["g1_wb08_sh0"]["summary"]["jc_vc1"]["mean"] = 0.0800
        r["g1_wb08_sh0"]["jc_vc1_reps"] = [0.0800] * len(r["g1_wb08_sh0"]["jc_vc1_reps"])
        write_gz(p, r)
    run_case("washboard_cancellation_broken", t9)

    passed = sum(1 for _, ok, _ in tests if ok)
    print(f"TAMPER SUMMARY: {passed}/{len(tests)} rejected as expected")
    return 0 if passed == len(tests) else 1


if __name__ == "__main__":
    sys.exit(main())
