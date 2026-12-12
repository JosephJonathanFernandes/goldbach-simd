"""Independent pure-Python verifier for covering_3class.cpp, carry_comet.cpp, and balanced_ternary_carry.cpp."""
import sys


def sieve(lim):
    is_p = bytearray(b"\x01") * (lim + 1)
    is_p[0] = is_p[1] = 0
    for p in range(2, int(lim ** 0.5) + 1):
        if is_p[p]:
            is_p[p * p : lim + 1 : p] = b"\x00" * ((lim - p * p) // p + 1)
    return is_p


IS_P = sieve(1000000)
ok = True

# 1. Exhaustive submask check for sub-64-bit 3-class covering records (w=11, 12, 13)
for w, L, es, ws, primes_used in [
    (11, 12, (0, 1, 2), (3, 4, 4), [3, 5, 7, 13]),
    (12, 12, (0, 1, 11), (4, 3, 5), [3, 5, 7, 13]),
    (13, 12, (0, 1, 2), (5, 5, 3), [3, 5, 7, 13]),
]:
    max_p = max(primes_used)
    exps = []
    for e, cnt in zip(es, ws):
        k = 0
        while (1 << (k * L + e)) <= max_p:
            k += 1
        exps.extend((k + i) * L + e for i in range(cnt))
    M = sum(1 << e for e in exps)
    n = M + 2
    assert M.bit_count() == w
    bad = 0
    for mask in range(1, 1 << (w - 1)):
        s = 0
        for i in range(w):
            if (mask >> i) & 1:
                s |= 1 << exps[i]
        p, q = 1 + s, 1 + (M ^ s)
        p_comp = any(p % l == 0 and p > l for l in primes_used)
        q_comp = any(q % l == 0 and q > l for l in primes_used)
        if not (p_comp or q_comp):
            bad += 1
    st = "OK" if bad == 0 else "FAIL"
    ok &= bad == 0
    print(f"3-class concrete w={w:2d} (L={L} {es} {ws}, {n.bit_length():2d} bits): all {2**(w-1)-1} pairs covered -> {st}")

# 2. Exact Carry-Optimal Goldbach Comet G_0(n) verification
def g0_exact(n):
    M = n - 2
    lo = M ^ (1 << (M.bit_length() - 1))
    s = lo
    cnt = 0
    while s:
        if IS_P[1 | s] and IS_P[1 | (M ^ s)]:
            cnt += 1
        s = (s - 1) & lo
    return cnt


EXPECTED_G0 = [0, 1, 0, 0, 0, 2, 0, 1, 1, 2, 0, 1, 1, 2, 0, 0, 0, 1, 0, 1, 1, 3, 0]
actual_g0 = [g0_exact(n) for n in range(6, 52, 2)]
rec_g0 = g0_exact(983040)
comet_ok = (actual_g0 == EXPECTED_G0) and (rec_g0 == 5763)
ok &= comet_ok
print(f"Comet G_0(6..50) exact={actual_g0 == EXPECTED_G0}, G_0(983040)={rec_g0} (expected 5763) -> {'OK' if comet_ok else 'FAIL'}")

# 3. Balanced Ternary Obstruction Theorem check (zero solutions with p, q > 3 in [6, 5000])
def bt_terms(n):
    terms, rem, pw = [], n, 1
    while rem:
        r = rem % 3
        if r == 1:
            terms.append(pw)
            rem = (rem - 1) // 3
        elif r == 2:
            terms.append(-pw)
            rem = (rem + 1) // 3
        else:
            rem //= 3
        pw *= 3
    return terms


non3_found = 0
for n in range(6, 5002, 2):
    terms = bt_terms(n)
    k = len(terms)
    assert k % 2 == 0
    for mask in range(1, 1 << (k - 1)):
        if mask.bit_count() % 2 == 0:
            continue
        p = sum(terms[i] for i in range(k - 1) if (mask >> i) & 1)
        q = n - p
        if p > 3 and q > 3 and p < len(IS_P) and q < len(IS_P) and IS_P[p] and IS_P[q]:
            non3_found += 1

a_bt_formula = [(3 ** (2 * k - 1) + 1) // 2 for k in range(2, 9)]
bt_ok = (non3_found == 0) and (a_bt_formula == [14, 122, 1094, 9842, 88574, 797162, 7174454])
ok &= bt_ok
print(f"Balanced ternary obstruction (p,q>3 solutions in [6,5000])={non3_found}, a_BT formula match={bt_ok} -> {'OK' if bt_ok else 'FAIL'}")

sys.exit(0 if ok else 1)
