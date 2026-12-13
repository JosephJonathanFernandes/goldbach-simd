"""Reproducible benchmark harness for goldbach-simd.

Measures fair 1-thread vs 1-thread and all-thread throughput across N in {10^8, 10^9, 10^10},
cross-checks identical outputs (pi(N), largest min p, recordN), optionally compares against
external `primesieve` if installed, writes docs/benchmarks.json, and with --update-readme
regenerates the README benchmark table directly from that JSON.
"""
import argparse
import datetime
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import time

EXT = ".exe" if os.name == "nt" else ""


def run_cmd(cmd):
    t0 = time.perf_counter()
    res = subprocess.run(cmd, capture_output=True, text=True)
    dt = time.perf_counter() - t0
    if res.returncode != 0:
        raise RuntimeError(f"Command failed ({res.returncode}): {' '.join(cmd)}\n{res.stderr}")
    return res.stdout, dt


def detect_hardware():
    cpu_model = platform.processor() or "unknown"
    cores = os.cpu_count() or 1
    ram_gb = None
    if os.name == "nt":
        try:
            out, _ = run_cmd([
                "powershell", "-NoProfile", "-Command",
                "(Get-CimInstance Win32_Processor | Select-Object -First 1 -ExpandProperty Name); "
                "[math]::Round((Get-CimInstance Win32_ComputerSystem).TotalPhysicalMemory / 1GB, 1)"
            ])
            lines = [ln.strip() for ln in out.splitlines() if ln.strip()]
            if len(lines) >= 2:
                cpu_model = lines[0]
                ram_gb = float(lines[1])
        except Exception:
            pass
    else:
        try:
            with open("/proc/cpuinfo", encoding="utf-8") as fh:
                for ln in fh:
                    if ln.startswith("model name"):
                        cpu_model = ln.split(":", 1)[1].strip()
                        break
        except OSError:
            pass
    compiler, _ = run_cmd(["g++", "--version"])
    compiler_line = compiler.splitlines()[0].strip() if compiler else "g++"
    try:
        commit, _ = run_cmd(["git", "rev-parse", "--short", "HEAD"])
        commit = commit.strip()
    except Exception:
        commit = "unknown"
    return {
        "cpu_model": cpu_model,
        "logical_threads": cores,
        "ram_gb": ram_gb,
        "os": platform.platform(),
        "compiler": compiler_line,
        "git_commit": commit,
    }


def parse_goldbach(out):
    m_rec = re.search(r"largest min p\s*:\s*(\d+)\s+\(n = (\d+)", out)
    m_pi = re.search(r"pi\(N\)\s*:\s*(\d+)", out)
    m_time = re.search(r"time\s*:\s*([0-9.]+)\s*s", out)
    m_simd = re.search(r"simd\s*:\s*(\w+)", out)
    return {
        "wall_s": float(m_time.group(1)) if m_time else None,
        "pi": int(m_pi.group(1)) if m_pi else None,
        "record_p": int(m_rec.group(1)) if m_rec else None,
        "record_n": int(m_rec.group(2)) if m_rec else None,
        "simd": m_simd.group(1) if m_simd else None,
    }


def parse_baseline(out):
    m = re.search(r"in ([0-9.]+) s \(pi=(\d+), largest min p=(\d+) at n=(\d+)\)", out)
    assert m, f"Unexpected baseline output:\n{out}"
    return {
        "wall_s": float(m.group(1)),
        "pi": int(m.group(2)),
        "record_p": int(m.group(3)),
        "record_n": int(m.group(4)),
    }


def build_binaries():
    os.makedirs("build", exist_ok=True)
    cxx = os.environ.get("CXX", "g++")
    std_flag = "-std=c++14"
    pthread = []
    if os.name != "nt":
        std_flag = "-std=c++17"
        pthread = ["-pthread"]
    gb_flags = [cxx, "-O3", std_flag, "-Wall", "-Wextra", "-Wpedantic", "-Werror", "-Iinclude",
                "src/goldbach.cpp", "-o", f"build/goldbach{EXT}"] + pthread
    bl_flags = [cxx, "-O3", std_flag, "-Wall", "-Wextra", "-Wpedantic", "-Werror", "-Iinclude",
                "src/baseline.cpp", "-o", f"build/baseline{EXT}"]
    run_cmd(gb_flags)
    run_cmd(bl_flags)
    return " ".join(gb_flags[1:])


def update_readme_table(data):
    readme_path = "README.md"
    with open(readme_path, encoding="utf-8") as fh:
        txt = fh.read()
    hw = data["hardware"]
    threads = hw["logical_threads"]
    ps_note = "Not installed on host" if not data["primesieve"]["available"] else "Installed (see `docs/benchmarks.json`)"
    lines = [
        "<!-- BENCHMARK_TABLE_START -->",
        f"**Reproduced Hardware & Build Environment** (generated from [`docs/benchmarks.json`](docs/benchmarks.json), commit `{hw['git_commit']}`, `{data['utc_timestamp'][:10]}`):",
        f"- **CPU / Threads:** `{hw['cpu_model']}` ({threads} logical threads)",
        f"- **RAM:** `{hw['ram_gb']} GB`" if hw["ram_gb"] else "- **RAM:** see `docs/benchmarks.json`",
        f"- **OS:** `{hw['os']}`",
        f"- **Compiler & Flags:** `{hw['compiler']}` (`{data['build_flags']}`)",
        f"- **External `primesieve` baseline:** {ps_note}",
        "",
        f"| $N$ | Baseline (`src/baseline.cpp`, 1T) | `src/goldbach.cpp` (1T) | `src/goldbach.cpp` ({threads}T) | Throughput ({threads}T) | Largest min $p$ ($n = p + q$) | $\\pi(N)$ |",
        "|---:|---:|---:|---:|---:|---|---:|",
    ]
    for row in data["results"]:
        n_lbl = row["label"]
        bl = f"{row['baseline_1t_s']:.3f} s" if row.get("baseline_1t_s") is not None else f"*({row['baseline_ram_note']})*"
        g1 = f"{row['goldbach_1t_s']:.3f} s" if row.get("goldbach_1t_s") is not None else "—"
        gt = f"**{row['goldbach_mt_s']:.3f} s**"
        tp = row["throughput_mt"]
        rec = f"`{row['record_p']}` ({row['record_n']:,})"
        pi = f"`{row['pi']:,}`"
        lines.append(f"| {n_lbl} | {bl} | {g1} | {gt} | {tp} | {rec} | {pi} |")
    lines.append("")
    lines.append(
        "> Prior full-scale runs on this same host (recorded prior to benchmark automation; not re-timed on every CI pass): "
        "$10^{11}$ in `13.827 s` (`3.62 B evens/s`, min $p = 2803$ at `35,884,080,836`, $\\pi = 4,118,054,813$), "
        "$10^{12}$ in `200.813 s` (`2.49 B evens/s`, min $p = 3457$ at `599,533,546,358`, $\\pi = 37,607,912,018$)."
    )
    lines.append("<!-- BENCHMARK_TABLE_END -->")
    block = "\n".join(lines)

    pattern = re.compile(r"<!-- BENCHMARK_TABLE_START -->.*?<!-- BENCHMARK_TABLE_END -->", re.DOTALL)
    if pattern.search(txt):
        new_txt = pattern.sub(lambda _: block, txt)
    else:
        # Replace legacy Benchmarks section table up to figure
        legacy = re.compile(r"\*\*Hardware & Build Environment.*?\n\n!\[Benchmark Scaling\]", re.DOTALL)
        assert legacy.search(txt), "Could not locate legacy benchmark block in README.md"
        new_txt = legacy.sub(lambda _: block + "\n\n![Benchmark Scaling]", txt)
    with open(readme_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(new_txt)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--update-readme", action="store_true")
    ap.add_argument("--from-json", action="store_true")
    args = ap.parse_args()

    if args.from_json:
        with open("docs/benchmarks.json", encoding="utf-8") as fh:
            payload = json.load(fh)
        if args.update_readme:
            update_readme_table(payload)
            print("Updated README.md benchmark table from docs/benchmarks.json")
        return

    hw = detect_hardware()
    threads = hw["logical_threads"]
    flags_str = build_binaries()

    gb_bin = f"./build/goldbach{EXT}"
    bl_bin = f"./build/baseline{EXT}"

    scales = [
        {"N": 100_000_000, "label": "$10^8$", "run_baseline": True, "baseline_ram_note": "125 MB RAM"},
        {"N": 1_000_000_000, "label": "$10^9$", "run_baseline": True, "baseline_ram_note": "125 MB RAM"},
        {"N": 10_000_000_000, "label": "$10^{10}$", "run_baseline": False, "baseline_ram_note": "1.25 GB RAM"},
    ]

    # Warmup
    run_cmd([gb_bin, "10000000", str(threads)])

    results = []
    for sc in scales:
        N = sc["N"]
        g1 = parse_goldbach(run_cmd([gb_bin, str(N), "1"])[0])
        gt = parse_goldbach(run_cmd([gb_bin, str(N), str(threads)])[0])
        assert g1["pi"] == gt["pi"] and g1["record_p"] == gt["record_p"] and g1["record_n"] == gt["record_n"]

        bl_s = None
        if sc["run_baseline"]:
            bl = parse_baseline(run_cmd([bl_bin, str(N)])[0])
            assert bl["pi"] == g1["pi"] and bl["record_p"] == g1["record_p"] and bl["record_n"] == g1["record_n"]
            bl_s = bl["wall_s"]

        evens = (N - 4) // 2 + 1
        rate = evens / gt["wall_s"]
        tp_str = f"**{rate / 1e9:.2f} B evens/s**" if rate >= 1e9 else f"{rate / 1e6:.0f} M evens/s"
        results.append({
            "N": N,
            "label": sc["label"],
            "baseline_1t_s": bl_s,
            "baseline_ram_note": sc["baseline_ram_note"],
            "goldbach_1t_s": g1["wall_s"],
            "goldbach_mt_s": gt["wall_s"],
            "goldbach_threads": threads,
            "throughput_mt": tp_str,
            "simd": gt["simd"],
            "pi": gt["pi"],
            "record_p": gt["record_p"],
            "record_n": gt["record_n"],
        })
        print(f"Bench {sc['label']}: baseline_1t={bl_s}, goldbach_1t={g1['wall_s']:.3f}s, "
              f"goldbach_{threads}t={gt['wall_s']:.3f}s ({tp_str}), pi={gt['pi']}")

    ps_path = shutil.which("primesieve")
    if ps_path:
        ps_rows = []
        for sc in scales:
            N = sc["N"]
            _, dt1 = run_cmd([ps_path, str(N), "-t1", "-q"])
            _, dtm = run_cmd([ps_path, str(N), f"-t{threads}", "-q"])
            ps_rows.append({"N": N, "primesieve_1t_s": round(dt1, 4), "primesieve_mt_s": round(dtm, 4)})
        ps_info = {"available": True, "path": ps_path, "results": ps_rows}
    else:
        ps_info = {"available": False, "reason": "primesieve CLI not installed on benchmark host"}

    payload = {
        "utc_timestamp": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "hardware": hw,
        "build_flags": flags_str,
        "results": results,
        "primesieve": ps_info,
    }
    os.makedirs("docs", exist_ok=True)
    with open("docs/benchmarks.json", "w", encoding="utf-8", newline="\n") as fh:
        json.dump(payload, fh, indent=2)
        fh.write("\n")
    print("Wrote docs/benchmarks.json")

    if args.update_readme:
        update_readme_table(payload)
        print("Updated README.md benchmark table from docs/benchmarks.json")


if __name__ == "__main__":
    main()
