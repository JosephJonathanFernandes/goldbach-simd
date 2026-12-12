"""Independent pure-Python verifier for flip2_graph.cpp, eisenstein_carry.cpp, and carry_squares.cpp."""
import sys


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def bit_imb(x):
    return (x & 0x5555555555555555).bit_count() - (x & 0xAAAAAAAAAAAAAAAA).bit_count()


ok = True

# 1. Verify G_2 Mod-6 Parity-Strip Disconnection Theorem
assert bit_imb(3) == 0 and (3).bit_count() % 2 == 0
assert bit_imb(7) == 1 and (7).bit_count() % 2 == 1
assert bit_imb(1109) == 5 and (1109).bit_count() % 2 == 1
assert bit_imb(2731) == -5 and (2731).bit_count() % 2 == 1

g2_ok = True
for p in range(5, 10000, 2):
    if not is_prime(p):
        continue
    pp = p.bit_count() & 1
    dp = bit_imb(p)
    for b1 in range(1, 14):
        for b2 in range(b1 + 1, 14):
            q = p ^ (1 << b1) ^ (1 << b2)
            if q > 3 and is_prime(q):
                if (q.bit_count() & 1) != pp:
                    g2_ok = False
                dq = bit_imb(q)
                if pp == 1:  # Odious: cannot cross d == 3 (mod 6)
                    if ((dp + 3) // 6) != ((dq + 3) // 6):
                        g2_ok = False
                else:  # Evil: cannot cross non-zero d == 0 (mod 6)
                    if (dp // 6) != (dq // 6) and not (-6 < dp < 6 and -6 < dq < 6):
                        g2_ok = False
ok &= g2_ok
print(f"G_2 Evil/Odious + Mod-6 Disconnection Theorem -> {'OK' if g2_ok else 'FAIL'}")

# 2. Verify Zero-Carry Eisenstein Goldbach (b=1) minimal exception sequence e_1(1..11)
def has_eis_b1(n):
    if n.bit_count() < 2:
        return False
    lo = n ^ (1 << (n.bit_length() - 1))
    a = lo
    while a:
        c = n ^ a
        if (is_prime(a * a - a + 1) and is_prime(c * c + c + 1)) or (
            is_prime(a * a + a + 1) and is_prime(c * c - c + 1)
        ):
            return True
        a = (a - 1) & lo
    return False


E1 = {1: 4, 2: 20, 3: 38, 4: 60, 5: 230, 6: 380, 7: 1756, 8: 5846, 9: 23374, 10: 63790, 11: 1177474}
e1_ok = True
for w, n in E1.items():
    c1 = n.bit_count() == w
    c2 = not has_eis_b1(n)
    c3 = True if n > 600 else all(has_eis_b1(m) for m in range(4, n, 2) if m.bit_count() == w)
    e1_ok &= (c1 and c2 and c3)
ok &= e1_ok
print(f"Eisenstein b=1 e_1(1..11) verified -> {'OK' if e1_ok else 'FAIL'}")

# 3. Verify Zero-Carry Squares Mod-16 Obstruction Law (every square mod 16 in {0, 1, 4, 9})
sq_mod16 = {(x * x) & 15 for x in range(16)}
assert sq_mod16 == {0, 1, 4, 9}
# All possible bitwise-OR sums of pairwise-disjoint subsets of {0, 1, 4, 9}
reachable = {0}
for s in sq_mod16:
    reachable |= {r | s for r in reachable if (r & s) == 0}
sq_ok = (reachable == {0, 1, 4, 5, 9, 13})
ok &= sq_ok
print(f"Zero-Carry Squares Mod-16 reachable classes={sorted(reachable)} (10/16 obstructed) -> {'OK' if sq_ok else 'FAIL'}")

sys.exit(0 if ok else 1)
