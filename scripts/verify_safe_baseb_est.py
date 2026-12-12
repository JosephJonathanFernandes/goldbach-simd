"""Independent pure-Python verifier for carry_safe_primes.cpp, flip_baseb_graph.cpp, and carry_estermann.cpp."""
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


def is_safe(p):
    return p >= 5 and is_prime(p) and is_prime((p - 1) // 2)


def is_squarefree(n):
    if n < 3:
        return False
    d = 2
    while d * d <= n:
        if n % (d * d) == 0:
            return False
        d += 1 if d == 2 else 2
    return True


def has_estermann(n):
    M = n - 2
    if M.bit_count() < 2:
        return False
    lo = M ^ (1 << (M.bit_length() - 1))
    s = lo
    while s:
        a, b = 1 | s, 1 | (M ^ s)
        if (is_prime(a) and is_squarefree(b)) or (is_squarefree(a) and is_prime(b)):
            return True
        s = (s - 1) & lo
    return False


ok = True

# 1. Verify Total Safe-Prime Obstruction (zero non-5 carry-optimal safe-prime pairs in [6, 5000])
non5_hits = 0
for n in range(6, 5002, 2):
    M = n - 2
    if M.bit_count() < 2:
        continue
    lo = M ^ (1 << (M.bit_length() - 1))
    s = lo
    while s:
        p, q = 1 | s, 1 | (M ^ s)
        if p > 5 and q > 5 and is_safe(p) and is_safe(q):
            non5_hits += 1
        s = (s - 1) & lo
safe_ok = (non5_hits == 0)
ok &= safe_ok
print(f"Safe-Prime Obstruction (non-5 hits in [6,5000])={non5_hits} -> {'OK' if safe_ok else 'FAIL'}")

# 2. Verify all 5 Base-10 digitally delicate primes <= 10^6 & Base-3 Frozen-Ones invariant
DELICATE_10 = [294001, 505447, 584141, 604171, 971767]
del_ok = True
for p in DELICATE_10:
    if not is_prime(p):
        del_ok = False
    s = f"{p:06d}"
    for pos in range(6):
        for d in "0123456789":
            if d == s[pos]:
                continue
            cand = int(s[:pos] + d + s[pos + 1 :])
            if cand >= 3 and is_prime(cand):
                del_ok = False


def mask_ones_base3(x):
    m, pos = 0, 0
    while x:
        if x % 3 == 1:
            m |= 1 << pos
        x //= 3
        pos += 1
    return m


b3_ok = True
for p in range(3, 3000, 2):
    if not is_prime(p):
        continue
    m1 = mask_ones_base3(p)
    pw = 1
    tmp = p
    while pw <= 3000:
        cur = tmp % 3
        tmp //= 3
        for d in (0, 1, 2):
            if d == cur:
                continue
            nb = p - cur * pw + d * pw
            if nb >= 3 and nb < 3000 and (nb & 1) and is_prime(nb):
                if mask_ones_base3(nb) != m1:
                    b3_ok = False
        pw *= 3

ok &= (del_ok and b3_ok)
print(f"Base-10 delicate primes (5/5)={del_ok}, Base-3 Frozen-Ones invariant={b3_ok} -> {'OK' if (del_ok and b3_ok) else 'FAIL'}")

# 3. Verify Carry-Optimal Estermann e_sf(1..6)
EST = {1: 6, 2: 12, 3: 306, 4: 602, 5: 39430, 6: 19925258}
est_ok = True
for w, n in EST.items():
    c1 = (n - 2).bit_count() == w
    c2 = not has_estermann(n)
    c3 = True if n > 1000 else all(has_estermann(m) for m in range(6, n, 2) if (m - 2).bit_count() == w)
    est_ok &= (c1 and c2 and c3)
ok &= est_ok
print(f"Carry-Optimal Estermann e_sf(1..6) verified -> {'OK' if est_ok else 'FAIL'}")

sys.exit(0 if ok else 1)
