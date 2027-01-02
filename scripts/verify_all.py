"""Master zero-hallucination verification suite for goldbach-simd.

Runs all 9 independent pure-Python mathematical verifiers plus the Markdown/LaTeX
consistency audit & arXiv packager, reporting pass/fail counts cleanly.
"""
import subprocess
import sys

VERIFIERS = [
    "scripts/verify_nmin.py",
    "scripts/verify_oeis_programs.py",
    "scripts/verify_theorems_bruteforce.py",
    "scripts/verify_entropy_stats.py",
    "scripts/verify_variants.py",
    "scripts/verify_dual_and_covering.py",
    "scripts/verify_advanced.py",
    "scripts/verify_comet_bt_3class.py",
    "scripts/verify_gauss_graph_rom.py",
    "scripts/verify_flip2_eis_sq.py",
    "scripts/verify_flipk_chen_cubes.py",
    "scripts/verify_safe_baseb_est.py",
    "scripts/verify_const_quat_genlem.py",
    "scripts/verify_topic_batch.py",
    "scripts/verify_topic_batch2.py",
    "scripts/verify_topic_batch3.py",
    "scripts/verify_topic_batch4.py",
    "scripts/verify_topic_batch5.py",
    "scripts/verify_topic_batch6.py",
    "scripts/verify_topic_batch7.py",
    "scripts/verify_topic_batch8.py",
    "scripts/verify_topic_batch9.py",
    "scripts/verify_topic_batch10.py",
    "scripts/verify_topic_batch11.py",
    "scripts/verify_topic_batch12.py",
    "scripts/verify_topic_batch13.py",
    "scripts/verify_topic_batch14.py",
    "scripts/verify_topic_batch15.py",
    "scripts/verify_topic_batch16.py",
    "scripts/verify_topic_batch17.py",
    "scripts/verify_topic_batch18.py",
    "scripts/verify_topic_batch19.py",
    "scripts/verify_topic_batch20.py",
    "scripts/verify_topic_batch21.py",
    "scripts/verify_topic_batch22.py",
    "scripts/verify_topic_batch23.py",
    "scripts/verify_topic_batch24.py",
    "scripts/audit_and_package.py",
]

passed = 0
for script in VERIFIERS:
    print(f"=== Running {script} ===")
    res = subprocess.run([sys.executable, script], capture_output=True, text=True)
    if res.returncode != 0:
        print(f"FAIL: {script} (exit {res.returncode})")
        print(res.stdout)
        print(res.stderr)
        sys.exit(res.returncode)
    # Print compact summary (last 3 non-empty lines)
    lines = [ln for ln in res.stdout.splitlines() if ln.strip()]
    for ln in lines[-3:]:
        print("  " + ln)
    passed += 1

print(f"\n=== MASTER AUDIT PASSED: {passed} / {len(VERIFIERS)} VERIFICATION SUITES OK ===")
