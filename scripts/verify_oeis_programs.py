"""Verify that every Python %o program in OEIS_SUBMISSIONS.md reproduces its listed %S terms."""
import re
import sys
import textwrap
import types


def py_isprime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while (d & 1) == 0:
        d >>= 1
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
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


def install_sympy_shim_if_needed():
    try:
        import sympy  # noqa: F401
    except ImportError:
        mod = types.ModuleType("sympy")
        mod.isprime = py_isprime
        sys.modules["sympy"] = mod


def main():
    install_sympy_shim_if_needed()
    with open("OEIS_SUBMISSIONS.md", encoding="utf-8") as fh:
        md = fh.read()

    # Extract paired %S data blocks and ```python code blocks
    s_blocks = re.findall(r"```text\s*\n(.*?)\n\s*```", md, re.DOTALL)
    py_blocks = [textwrap.dedent(b) for b in re.findall(r"```python\s*\n(.*?)\n\s*```", md, re.DOTALL)]
    assert len(s_blocks) == 3 and len(py_blocks) == 3, (
        f"Expected 3 %S blocks and 3 python blocks, got {len(s_blocks)} / {len(py_blocks)}"
    )

    s1 = [int(x.strip()) for x in s_blocks[0].split(",")]
    s2 = [int(x.strip()) for x in s_blocks[1].split(",")]
    s3 = [int(x.strip()) for x in s_blocks[2].split(",")]

    # Submission 1: verify a(1)..a(8) match %S[0..7] directly using the %o program
    ns1 = {}
    exec(py_blocks[0], ns1)
    got1 = [ns1["a"](w) for w in range(1, 9)]
    assert got1 == s1[:8], f"Submission 1 mismatch: {got1} != {s1[:8]}"
    print(f"OEIS Submission 1 %o reproduces a(1..8) = {got1} -> OK")

    # Submission 2: capture stdout list and verify all 55 listed terms match %S identically
    import io
    from contextlib import redirect_stdout
    buf = io.StringIO()
    with redirect_stdout(buf):
        exec(py_blocks[1], {})
    got2 = eval(buf.getvalue().strip())
    assert got2 == s2, f"Submission 2 mismatch: {got2} != {s2}"
    print(f"OEIS Submission 2 %o reproduces all {len(s2)} terms (6..{s2[-1]}) -> OK")

    # Submission 3: verify b(2)..b(7) match %S[0..5] directly using the %o program
    ns3 = {}
    exec(py_blocks[2], ns3)
    got3 = [ns3["b"](w) for w in range(2, 8)]
    assert got3 == s3[:6], f"Submission 3 mismatch: {got3} != {s3[:6]}"
    print(f"OEIS Submission 3 %o reproduces b(2..7) = {got3} -> OK")


if __name__ == "__main__":
    main()
