"""Comprehensive correctness, differential, SIMD-equivalence, checkpoint, and range test suite."""
import math
import os
import platform
import random
import re
import shutil
import subprocess
import sys
import tempfile
import time

EXT = ".exe" if os.name == "nt" else ""
BUILD_DIR = os.path.abspath("build")
CXX = os.environ.get("CXX", "g++")
def detect_pthread_flags():
    if os.name != "nt":
        return ["-pthread"]
    # MinGW.org GCC uses native Win32 threads without libpthread; MSYS2 supports -pthread
    with tempfile.NamedTemporaryFile(suffix=".exe", delete=True) as tf:
        out_path = tf.name
    res = subprocess.run(
        [CXX, "-pthread", "-x", "c++", "-", "-o", out_path],
        input="int main(){return 0;}\n",
        capture_output=True,
        text=True,
    )
    if os.path.exists(out_path):
        os.remove(out_path)
    return ["-pthread"] if res.returncode == 0 else []


PTHREAD_FLAGS = detect_pthread_flags()


def run_cmd(cmd, check=True):
    res = subprocess.run(cmd, capture_output=True, text=True)
    if check and res.returncode != 0:
        raise AssertionError(
            f"Command failed ({res.returncode}): {' '.join(cmd)}\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
        )
    return res


def parse_goldbach_output(out):
    data = {}
    m = re.search(r"even n in \[(\d+), (\d+)\]", out)
    if m:
        data["lo"] = int(m.group(1))
        data["hi"] = int(m.group(2))
    m = re.search(r"simd\s*:\s*(\w+)", out)
    if m:
        data["simd"] = m.group(1)
    m = re.search(r"largest min p\s*:\s*(\d+)\s+\(n = (\d+)", out)
    if m:
        data["recordP"] = int(m.group(1))
        data["recordN"] = int(m.group(2))
    m = re.search(r"fallback checks\s*:\s*(\d+)", out)
    if m:
        data["fallback"] = int(m.group(1))
    m = re.search(r"pi\(N\)\s*:\s*(\d+)", out)
    if m:
        data["primes"] = int(m.group(1))
    m = re.search(r"primes in range\s*:\s*(\d+)", out)
    if m:
        data["primes"] = int(m.group(1))
    return data


def parse_baseline_output(out):
    m = re.search(r"pi=(\d+), largest min p=(\d+) at n=(\d+)", out)
    assert m, f"Could not parse baseline output:\n{out}"
    return {"primes": int(m.group(1)), "recordP": int(m.group(2)), "recordN": int(m.group(3))}


def py_sieve(limit):
    flags = bytearray(b"\x01") * (limit + 1)
    flags[0:2] = b"\x00\x00"
    for i in range(4, limit + 1, 2):
        flags[i] = 0
    for p in range(3, int(limit ** 0.5) + 1, 2):
        if flags[p]:
            step = 2 * p
            start = p * p
            flags[start : limit + 1 : step] = b"\x00" * (((limit - start) // step) + 1)
    primes = [i for i in range(2, limit + 1) if flags[i]]
    return flags, primes


def py_is_prime_mr(n):
    if n < 2:
        return False
    bases = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for p in bases:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while (d & 1) == 0:
        d >>= 1
        s += 1
    for a in bases:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def py_goldbach_range(flags, primes, lo, hi):
    lo_e = max(4, lo + (lo & 1))
    hi_e = hi - (hi & 1)
    recP, recN = 0, 0
    for n in range(lo_e, hi_e + 1, 2):
        for p in primes:
            if p > n // 2:
                raise AssertionError(f"Python found Goldbach counterexample: {n}")
            if flags[n - p]:
                if p > recP:
                    recP, recN = p, n
                break
    pcnt = sum(1 for x in range(max(2, lo), hi + 1) if flags[x])
    return pcnt, recP, recN


def test_known_values(goldbach_bin):
    print("[1/6] Known-value tests: pi(10^k) for k=1..9 & small Goldbach/Lemoine/Twin exceptions <= 1e5...")
    published_pi = {
        10: 4,
        100: 25,
        1000: 168,
        10000: 1229,
        100000: 9592,
        1000000: 78498,
        10000000: 664579,
        100000000: 5761455,
        1000000000: 50847534,
    }
    for n, expected_pi in published_pi.items():
        d = parse_goldbach_output(run_cmd([goldbach_bin, str(n), "4"]).stdout)
        assert d["primes"] == expected_pi, f"pi({n})={d['primes']} != {expected_pi}"

    # Independent naive Python brute force for Goldbach, Lemoine, Twin-Prime <= 1e5
    LIMIT = 100000
    flags, primes = py_sieve(LIMIT)
    twin_primes = [p for p in primes if (p + 2 <= LIMIT and flags[p + 2]) or (p >= 5 and flags[p - 2])]
    twin_set = set(twin_primes)

    # Goldbach 0 exceptions in [4, 1e5]
    py_goldbach_range(flags, primes, 4, LIMIT)

    # Lemoine 0 exceptions in [7, 1e5]
    for n in range(7, LIMIT + 1, 2):
        ok = False
        for q in primes:
            if 2 * q >= n:
                break
            if flags[n - 2 * q]:
                ok = True
                break
        assert ok, f"Lemoine failed at {n}"

    # Twin-Prime Goldbach exceptions in [4, 1e5] (OEIS A007534 minus n=2 -> 34 exceptions, max 4208)
    twin_exc = []
    for n in range(4, LIMIT + 1, 2):
        ok = False
        for p in twin_primes:
            if p > n // 2:
                break
            if (n - p) in twin_set:
                ok = True
                break
        if not ok:
            twin_exc.append(n)
    assert len(twin_exc) == 34 and max(twin_exc) == 4208, f"Unexpected twin exceptions <= 1e5: {twin_exc}"

    rs_bin = os.path.join(BUILD_DIR, f"research_suite{EXT}")
    if os.path.exists(rs_bin):
        out_l = run_cmd([rs_bin, "lemoine", "100000", "2"]).stdout
        assert "VERIFIED" in out_l and "fallback checks  : 0" in out_l, f"Unexpected Lemoine output:\n{out_l}"
        out_t = run_cmd([rs_bin, "twin", "100000", "2"]).stdout
        assert "total exceptions : 34" in out_t and "largest exception: 4208" in out_t, (
            f"Unexpected Twin output:\n{out_t}"
        )
    print("  OK (pi(10^1..10^9) exact; Goldbach/Lemoine/Twin <= 1e5 verified)")


def test_differential(goldbach_bin, baseline_bin):
    print("[2/6] Differential tests: boundary cases & random slices (goldbach vs baseline vs Python)...")
    MAX_PY = 2100000
    flags, primes = py_sieve(MAX_PY)

    edge_ns = [4, 6, 100, 1048574, 1048576, 1048578, 1048600, 1050126, 2000130]
    for n in edge_ns:
        _, py_rp, py_rn = py_goldbach_range(flags, primes, 4, n)
        py_pi = sum(1 for x in range(2, n + 1) if flags[x])
        gb = parse_goldbach_output(run_cmd([goldbach_bin, str(n), "2"]).stdout)
        bl = parse_baseline_output(run_cmd([baseline_bin, str(n)]).stdout)
        assert gb["primes"] == bl["primes"] == py_pi, f"N={n} pi mismatch: gb={gb} bl={bl} py={py_pi}"
        assert gb["recordP"] == bl["recordP"] == py_rp, f"N={n} recP mismatch: gb={gb} bl={bl} py={py_rp}"
        assert gb["recordN"] == bl["recordN"] == py_rn, f"N={n} recN mismatch: gb={gb} bl={bl} py={py_rn}"

    rng = random.Random(42)
    slices = [
        (1048570, 1050000),
        (1048576, 1049000),
        (1048579, 1200003),  # odd bounds crossing DIRECT_LIMIT / non-64
    ]
    for _ in range(5):
        lo = rng.randint(10, 1500000)
        hi = lo + rng.randint(500, 250000)
        slices.append((lo, hi))

    for lo, hi in slices:
        lo_e = max(4, lo + (lo & 1))
        hi_e = hi - (hi & 1)
        # goldbach --range normalizes [rangeLo, N] to even bounds before counting primes
        py_pi, py_rp, py_rn = py_goldbach_range(flags, primes, lo_e, hi_e)
        gb = parse_goldbach_output(run_cmd([goldbach_bin, "--range", str(lo), str(hi), "2"]).stdout)
        assert gb["primes"] == py_pi, f"range [{lo},{hi}] primes: gb={gb['primes']} py={py_pi}"
        assert gb["recordP"] == py_rp and gb["recordN"] == py_rn, (
            f"range [{lo},{hi}] record mismatch: gb=({gb['recordP']},{gb['recordN']}) py=({py_rp},{py_rn})"
        )
    print(f"  OK ({len(edge_ns)} boundary Ns + {len(slices)} range slices identical)")


def test_simd_equivalence(goldbach_bin):
    print("[3/6] SIMD path equivalence (AVX2 vs SSE2 vs Scalar)...")
    # Runtime --simd overrides on primary binary
    ref = parse_goldbach_output(run_cmd([goldbach_bin, "20000000", "2"]).stdout)
    for mode in ("scalar", "sse2", "avx2"):
        out = run_cmd([goldbach_bin, "--simd", mode, "20000000", "2"]).stdout
        d = parse_goldbach_output(out)
        assert d["primes"] == ref["primes"] and d["recordP"] == ref["recordP"] and d["recordN"] == ref["recordN"], (
            f"Mode {mode} mismatch vs ref: {d} vs {ref}"
        )

    arch = platform.machine().lower()
    if arch in ("amd64", "x86_64", "x86", "i686", "i386"):
        with tempfile.TemporaryDirectory() as td:
            sse_bin = os.path.join(td, f"gb_sse2{EXT}")
            sca_bin = os.path.join(td, f"gb_scalar{EXT}")
            run_cmd([CXX, "-O3", "-mno-avx2", "-DFORCE_SSE2", "-std=c++14", "-Wall", "-Wextra", "-Wpedantic", "-Werror",
                     "-Iinclude", "src/goldbach.cpp", "-o", sse_bin] + PTHREAD_FLAGS)
            run_cmd([CXX, "-O3", "-DFORCE_SCALAR", "-std=c++14", "-Wall", "-Wextra", "-Wpedantic", "-Werror",
                     "-Iinclude", "src/goldbach.cpp", "-o", sca_bin] + PTHREAD_FLAGS)

            for args in (["10000000", "2"], ["50000000", "2"], ["--range", "1048576", "20000000", "2"]):
                d_av = parse_goldbach_output(run_cmd([goldbach_bin] + args).stdout)
                d_ss = parse_goldbach_output(run_cmd([sse_bin] + args).stdout)
                d_sc = parse_goldbach_output(run_cmd([sca_bin] + args).stdout)
                assert d_ss["simd"] == "sse2", f"Expected sse2, got {d_ss}"
                assert d_sc["simd"] == "scalar", f"Expected scalar, got {d_sc}"
                for k in ("primes", "recordP", "recordN", "fallback"):
                    assert d_av[k] == d_ss[k] == d_sc[k], f"SIMD mismatch on {args} field {k}: {d_av}, {d_ss}, {d_sc}"
        print("  OK (compiled AVX2/CPUID, -mno-avx2 -DFORCE_SSE2, and -DFORCE_SCALAR all identical)")
    else:
        assert ref["simd"] == "scalar", f"Expected scalar on non-x86 {arch}, got {ref}"
        print(f"  OK (non-x86 arch {arch} uses scalar cleanly)")


def test_checkpoint_and_corruption(goldbach_bin):
    print("[4/6] Checkpoint/resume and corruption tests...")
    with tempfile.TemporaryDirectory() as td:
        target_n = "1500000000"
        clean_ref = parse_goldbach_output(run_cmd([goldbach_bin, target_n, "2"]).stdout)

        ckpt = os.path.join(td, "test.ckpt")
        proc = subprocess.Popen(
            [goldbach_bin, "--simd", "scalar", target_n, "1", ckpt],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        mid_ok = False
        deadline = time.time() + 45.0
        while time.time() < deadline and proc.poll() is None:
            if os.path.exists(ckpt):
                try:
                    txt = open(ckpt, encoding="utf-8").read().strip().split()
                    if len(txt) == 9 and 0 < int(txt[3]) < 179:
                        mid_ok = True
                        break
                except OSError:
                    pass
            time.sleep(0.01)

        if proc.poll() is None:
            proc.kill()
            proc.wait()
        assert mid_ok, "Did not observe a mid-run checkpoint before process completed"

        resumed_out = run_cmd([goldbach_bin, target_n, "2", ckpt]).stdout
        assert "Resumed from checkpoint" in resumed_out, f"Expected resume message:\n{resumed_out}"
        res = parse_goldbach_output(resumed_out)
        for k in ("primes", "recordP", "recordN", "fallback"):
            assert res[k] == clean_ref[k], f"Resume mismatch on {k}: {res[k]} != {clean_ref[k]}"

        # Truncated checkpoint must fail cleanly with non-zero exit
        trunc_ckpt = os.path.join(td, "trunc.ckpt")
        with open(trunc_ckpt, "w", encoding="utf-8") as fh:
            fh.write(f"GBCKPT1 {target_n} 4\n")
        r_trunc = run_cmd([goldbach_bin, target_n, "2", trunc_ckpt], check=False)
        assert r_trunc.returncode != 0, "Truncated checkpoint unexpectedly succeeded"

        # Corrupted checksum must fail cleanly with non-zero exit
        bad_ckpt = os.path.join(td, "bad.ckpt")
        parts = open(ckpt, encoding="utf-8").read().strip().split()
        parts[-1] = str(int(parts[-1]) ^ 12345)
        with open(bad_ckpt, "w", encoding="utf-8") as fh:
            fh.write(" ".join(parts) + "\n")
        r_bad = run_cmd([goldbach_bin, target_n, "2", bad_ckpt], check=False)
        assert r_bad.returncode != 0, "Corrupted checksum checkpoint unexpectedly succeeded"
    print("  OK (mid-run kill+resume identical; truncated & corrupted checkpoints rejected)")


def test_miller_rabin(goldbach_bin):
    print("[5/6] Deterministic 64-bit Miller-Rabin self-test...")
    res = run_cmd([goldbach_bin, "--self-test-mr"])
    assert "PASSED" in res.stdout
    print("  OK (" + res.stdout.strip() + ")")


def test_high_offset_ranges(goldbach_bin):
    print("[6/6] High-offset --range verification (10^12 and 10^15) vs pure-Python MR...")
    ranges = [
        (1000000000000, 1000000010000),
        (1000000000000000, 1000000000010000),
    ]
    for lo, hi in ranges:
        gb = parse_goldbach_output(run_cmd([goldbach_bin, "--range", str(lo), str(hi), "4"]).stdout)
        # Independent Python MR prime count in [lo, hi] (both even bounds, so check odd integers)
        py_pi = sum(1 for x in range(lo + 1, hi, 2) if py_is_prime_mr(x))
        assert gb["primes"] == py_pi, f"Range [{lo}, {hi}] pi mismatch: gb={gb['primes']} py={py_pi}"
        # Compute exact largest min p over [lo, hi] in pure Python
        small_primes = [p for p in range(3, 5000, 2) if py_is_prime_mr(p)]
        py_recP, py_recN = 0, 0
        for n in range(lo, hi + 1, 2):
            for p in small_primes:
                if py_is_prime_mr(n - p):
                    if p > py_recP:
                        py_recP, py_recN = p, n
                    break
            else:
                raise AssertionError(f"Python MR exceeded small_primes at {n}")
        assert gb["recordP"] == py_recP and gb["recordN"] == py_recN, (
            f"Range [{lo}, {hi}] record mismatch: gb=({gb['recordP']},{gb['recordN']}) py=({py_recP},{py_recN})"
        )
    print("  OK (10^12 and 10^15 slices match independent Python MR exactly)")


def main():
    os.makedirs(BUILD_DIR, exist_ok=True)
    goldbach_bin = os.path.join(BUILD_DIR, f"goldbach{EXT}")
    baseline_bin = os.path.join(BUILD_DIR, f"baseline{EXT}")
    if not os.path.exists(goldbach_bin):
        run_cmd([CXX, "-O3", "-std=c++14", "-Wall", "-Wextra", "-Wpedantic", "-Werror",
                 "-Iinclude", "src/goldbach.cpp", "-o", goldbach_bin] + PTHREAD_FLAGS)
    if not os.path.exists(baseline_bin):
        run_cmd([CXX, "-O3", "-std=c++14", "-Wall", "-Wextra", "-Wpedantic", "-Werror",
                 "-Iinclude", "src/baseline.cpp", "-o", baseline_bin])

    test_known_values(goldbach_bin)
    test_differential(goldbach_bin, baseline_bin)
    test_simd_equivalence(goldbach_bin)
    test_checkpoint_and_corruption(goldbach_bin)
    test_miller_rabin(goldbach_bin)
    test_high_offset_ranges(goldbach_bin)
    print("\n=== ALL PHASE 3 CORRECTNESS TESTS PASSED (6 / 6 GROUPS) ===")


if __name__ == "__main__":
    main()
