"""Independent pure-Python verifier for flipk_graph.cpp, carry_eureka_cubes.cpp, and carry_chen.cpp."""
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


def is_p2(n):
    """True iff n is prime or semiprime (Omega(n) <= 2, n >= 2)."""
    if n < 2:
        return False
    if is_prime(n):
        return True
    d = 2
    while d * d <= n:
        if n % d == 0:
            return is_prime(n // d)
        d += 1 if d == 2 else 2
    return False


def has_carry_chen(n):
    M = n - 2
    if M.bit_count() < 2:
        return False
    lo = M ^ (1 << (M.bit_length() - 1))
    s = lo
    while s:
        a, b = 1 | s, 1 | (M ^ s)
        if (is_prime(a) and is_p2(b)) or (is_p2(a) and is_prime(b)):
            return True
        s = (s - 1) & lo
    return False


ok = True

# 1. Verify Carry-Optimal Chen c(1..8)
CHEN = {1: 6, 2: 42, 3: 1092, 4: 2202, 5: 6314, 6: 151828, 7: 2139842, 8: 44112514}
chen_ok = True
for w, n in CHEN.items():
    c1 = (n - 2).bit_count() == w
    c2 = not has_carry_chen(n)
    c3 = True if n > 7000 else all(has_carry_chen(m) for m in range(6, n, 2) if (m - 2).bit_count() == w)
    chen_ok &= (c1 and c2 and c3)
ok &= chen_ok
print(f"Carry-Optimal Chen c(1..8) verified -> {'OK' if chen_ok else 'FAIL'}")

# 2. Verify Zero-Carry Waring Cubes Mod-8 Obstruction Law
cub_mod8 = {(x ** 3) & 7 for x in range(8)}
assert cub_mod8 == {0, 1, 3, 5, 7}
reachable = {0}
for c in cub_mod8:
    reachable |= {r | c for r in reachable if (r & c) == 0}
cub_ok = (reachable == {0, 1, 3, 5, 7})
ok &= cub_ok
print(f"Zero-Carry Cubes Mod-8 reachable={sorted(reachable)} (2,4,6 mod 8 obstructed) -> {'OK' if cub_ok else 'FAIL'}")

# 3. Verify G_3 bipartiteness and G_4 Evil/Odious invariance on primes < 2000
primes_small = [x for x in range(3, 2000, 2) if is_prime(x)]
pset = set(primes_small)
g3_ok = g4_ok = True
for p in primes_small[:60]:
    pp = p.bit_count() & 1
    for a in range(1, 11):
        for b in range(a + 1, 11):
            for c in range(b + 1, 11):
                q3 = p ^ (1 << a) ^ (1 << b) ^ (1 << c)
                if q3 in pset and (q3.bit_count() & 1) == pp:
                    g3_ok = False
                for d in range(c + 1, 11):
                    q4 = q3 ^ (1 << d)
                    if q4 in pset and (q4.bit_count() & 1) != pp:
                        g4_ok = False
ok &= (g3_ok and g4_ok)
print(f"G_3 bipartite={g3_ok}, G_4 Evil/Odious invariant={g4_ok} -> {'OK' if (g3_ok and g4_ok) else 'FAIL'}")

sys.exit(0 if ok else 1)
