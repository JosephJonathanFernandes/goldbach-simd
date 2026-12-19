"""Distributed shard coordinator for `goldbach --range` and `gosper_hunt --range` (Issue #8).

Splits [lo, hi] into disjoint contiguous shards, runs each shard with its own checkpoint,
records SHA-256 hashes of stdout and parsed results into a resumable JSON manifest, and
verifies gap-free merged coverage.

Examples:
  python3 scripts/shard_coordinator.py --mode goldbach --lo 1048576 --hi 4194304 --shard-size 1048576 --threads 4 --manifest shards.json
  python3 scripts/shard_coordinator.py --mode gosper --lo 150000000000 --hi 152000000000 --w 14 --shard-size 1000000000 --threads 12 --manifest a14_shards.json
  python3 scripts/shard_coordinator.py --self-test
"""
import argparse
import datetime
import hashlib
import json
import os
import re
import subprocess
import sys
import tempfile
import time

EXT = ".exe" if os.name == "nt" else ""


def build_shards(lo, hi, shard_size):
    if shard_size <= 0 or hi < lo:
        raise ValueError(f"Invalid range [{lo}, {hi}] or shard_size={shard_size}")
    shards = []
    cur = lo
    idx = 0
    while cur <= hi:
        end = min(hi, cur + shard_size - 1)
        if cur < hi and end < hi:
            # Keep Goldbach even boundaries disjoint without overlap: next shard starts at end + 1
            if (end & 1) == 0:
                end = min(hi, end - 1)
        shards.append({"id": idx, "lo": cur, "hi": end, "status": "pending"})
        cur = end + 1
        idx += 1
    # Verify exact gap-free, overlap-free tiling
    assert shards[0]["lo"] == lo and shards[-1]["hi"] == hi
    for a, b in zip(shards, shards[1:]):
        assert a["hi"] + 1 == b["lo"], f"Gap/overlap between {a} and {b}"
    return shards


def parse_goldbach_shard(out):
    res = {}
    m = re.search(r"primes in range\s*:\s*(\d+)", out)
    if m:
        res["primes"] = int(m.group(1))
    m = re.search(r"largest min p\s*:\s*(\d+)\s+\(n = (\d+)", out)
    if m:
        res["record_p"] = int(m.group(1))
        res["record_n"] = int(m.group(2))
    m = re.search(r"fallback checks\s*:\s*(\d+)", out)
    if m:
        res["fallback"] = int(m.group(1))
    return res


def parse_gosper_shard(out):
    res = {}
    m = re.search(r"NO exception found", out)
    if m:
        res["found_exception"] = False
    m = re.search(r"FOUND[^0-9]*(\d+)", out)
    if m:
        res["found_exception"] = True
        res["candidate_n"] = int(m.group(1))
    return res


def save_manifest(path, manifest):
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(manifest, fh, indent=2)
        fh.write("\n")
    os.replace(tmp, path)


def run_coordinator(mode, lo, hi, shard_size, threads, manifest_path, w=None, bin_path=None):
    if bin_path is None:
        bin_path = os.path.join("build", f"{'goldbach' if mode == 'goldbach' else 'gosper_hunt'}{EXT}")
    if not os.path.exists(bin_path):
        raise FileNotFoundError(f"Binary not found: {bin_path}")

    if os.path.exists(manifest_path):
        with open(manifest_path, encoding="utf-8") as fh:
            manifest = json.load(fh)
        assert manifest["mode"] == mode and manifest["lo"] == lo and manifest["hi"] == hi, (
            "Existing manifest parameters do not match requested run"
        )
    else:
        manifest = {
            "mode": mode,
            "lo": lo,
            "hi": hi,
            "w": w,
            "shard_size": shard_size,
            "created_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
            "shards": build_shards(lo, hi, shard_size),
        }
        save_manifest(manifest_path, manifest)

    for sh in manifest["shards"]:
        if sh["status"] == "completed":
            continue
        if mode == "goldbach":
            cmd = [bin_path, "--range", str(sh["lo"]), str(sh["hi"]), str(threads)]
        else:
            ckpt = f"{manifest_path}.shard{sh['id']}.ckpt"
            cmd = [bin_path, "--range", str(sh["lo"]), str(sh["hi"]), str(w), str(threads), ckpt]
        t0 = time.perf_counter()
        proc = subprocess.run(cmd, capture_output=True, text=True)
        dt = time.perf_counter() - t0
        sh["exit_code"] = proc.returncode
        sh["elapsed_s"] = round(dt, 4)
        sh["stdout_sha256"] = hashlib.sha256(proc.stdout.encode("utf-8")).hexdigest()
        sh["command"] = " ".join(cmd)
        if proc.returncode != 0:
            sh["status"] = "failed"
            save_manifest(manifest_path, manifest)
            raise RuntimeError(f"Shard {sh['id']} failed ({proc.returncode}): {proc.stderr}")
        sh["result"] = parse_goldbach_shard(proc.stdout) if mode == "goldbach" else parse_gosper_shard(proc.stdout)
        sh["status"] = "completed"
        save_manifest(manifest_path, manifest)

    summary = {"completed_shards": len(manifest["shards"]), "total_shards": len(manifest["shards"])}
    if mode == "goldbach":
        summary["total_primes"] = sum(s["result"].get("primes", 0) for s in manifest["shards"])
        best = max(manifest["shards"], key=lambda s: s["result"].get("record_p", 0))
        summary["record_p"] = best["result"].get("record_p", 0)
        summary["record_n"] = best["result"].get("record_n", 0)
        summary["total_fallback"] = sum(s["result"].get("fallback", 0) for s in manifest["shards"])
    else:
        hits = [s["result"] for s in manifest["shards"] if s["result"].get("found_exception")]
        summary["exceptions_found"] = len(hits)
    manifest["summary"] = summary
    save_manifest(manifest_path, manifest)
    return manifest


def self_test():
    gb_bin = os.path.join("build", f"goldbach{EXT}")
    if not os.path.exists(gb_bin):
        raise FileNotFoundError(f"Build {gb_bin} first before running --self-test")
    lo, hi = 1048576, 3145728
    ref_out = subprocess.run([gb_bin, "--range", str(lo), str(hi), "2"], capture_output=True, text=True, check=True).stdout
    ref = parse_goldbach_shard(ref_out)
    with tempfile.TemporaryDirectory() as td:
        mp = os.path.join(td, "selftest.json")
        m = run_coordinator("goldbach", lo, hi, 1048576, 2, mp, bin_path=gb_bin)
        s = m["summary"]
        assert s["total_primes"] == ref["primes"], f"Merged primes mismatch: {s} vs {ref}"
        assert s["record_p"] == ref["record_p"] and s["record_n"] == ref["record_n"], f"Record mismatch: {s} vs {ref}"
        # Re-run to verify idempotent resume
        m2 = run_coordinator("goldbach", lo, hi, 1048576, 2, mp, bin_path=gb_bin)
        assert m2["summary"] == s
    print(f"shard_coordinator self-test PASSED ({s['completed_shards']} shards, primes={s['total_primes']}, record_p={s['record_p']} at {s['record_n']})")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--mode", choices=("goldbach", "gosper"), default="goldbach")
    ap.add_argument("--lo", type=int)
    ap.add_argument("--hi", type=int)
    ap.add_argument("--w", type=int, default=14)
    ap.add_argument("--shard-size", type=int, default=100000000)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--manifest", default="shards.json")
    ap.add_argument("--bin", dest="bin_path", default=None)
    args = ap.parse_args()
    if args.self_test:
        self_test()
        return
    if args.lo is None or args.hi is None:
        ap.error("--lo and --hi are required unless --self-test is given")
    m = run_coordinator(args.mode, args.lo, args.hi, args.shard_size, args.threads, args.manifest, args.w, args.bin_path)
    print(json.dumps(m["summary"], indent=2))


if __name__ == "__main__":
    main()
