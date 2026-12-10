"""Independent pure-Python cross-check of carry_variants.cpp (ternary + twin sequences)."""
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
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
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


def submasks(m):
    s = m
    while s:
        yield s
        s = (s - 1) & m


def ternary_ok(n):
    """Exists ordered 3-partition of bits of n-3 into non-empty s_i with 1+s_i all prime."""
    M = n - 3
    for s1 in submasks(M):
        if s1 == M or not is_prime(1 + s1):
            continue
        R = M ^ s1
        for s2 in submasks(R):
            if s2 != R and is_prime(1 + s2) and is_prime(1 + (R ^ s2)):
                return True
    return False


def is_twin(p):
    return is_prime(p) and (is_prime(p - 2) or is_prime(p + 2))


def twin_ok(n):
    M = n - 2
    for s in submasks(M):
        if s != M and is_twin(1 | s) and is_twin(1 | (M ^ s)):
            return True
    return False


TERNARY = {1: 11, 2: 9, 3: 17, 4: 109, 5: 319, 6: 955, 7: 7483, 8: 31683, 9: 1365579, 10: 32810115}
TWIN = {1: 6, 2: 12, 3: 40, 4: 56, 5: 96, 6: 368, 7: 976, 8: 1534, 9: 1984, 10: 7164,
        11: 15352, 12: 48096, 13: 65516, 14: 497662, 15: 1570778, 16: 4128116, 17: 24362304}

ok = True
for w, n in TERNARY.items():
    c1 = bin(n - 3).count("1") == w
    c2 = not ternary_ok(n)
    c3 = True
    if n < 40000:
        c3 = all(ternary_ok(m) for m in range(9, n, 2) if bin(m - 3).count("1") == w)
    st = "OK" if c1 and c2 and c3 else "FAIL"
    ok &= st == "OK"
    print(f"ternary t({w:2d})={n:>10d} weight={c1} no-triple={c2} minimal={c3 if n < 40000 else 'n/a'} {st}")

for w, n in TWIN.items():
    c1 = bin(n - 2).count("1") == w
    c2 = not twin_ok(n)
    c3 = True
    if n < 20000:
        c3 = all(twin_ok(m) for m in range(6, n, 2) if bin(m - 2).count("1") == w)
    st = "OK" if c1 and c2 and c3 else "FAIL"
    ok &= st == "OK"
    print(f"twin    a_T({w:2d})={n:>10d} weight={c1} no-pair={c2} minimal={c3 if n < 20000 else 'n/a'} {st}")

sys.exit(0 if ok else 1)
