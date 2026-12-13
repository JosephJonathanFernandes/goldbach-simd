"""Independent cross-check of gosper_hunt.cpp and lemoine_carry.cpp results (pure Python, no shared code).

For each claimed a(w) = n_min(w):
  1. popcount(n - 2) == w
  2. NO submask pair (1|s, 1|(M^s)) is a pair of primes  -> Delta_c*(n) > 0
  3. Every smaller even n' >= 6 with popcount(n'-2) == w HAS such a pair (checked for w <= 11).

For each claimed Lemoine b(w):
  1. n % 4 == 3 and popcount(n - 1) == w
  2. NO zero-carry Lemoine pair (p, q) exists
  3. Every smaller n' >= 7 with n' % 4 == 3 and popcount(n'-1) == w HAS such a pair (checked for w <= 10).
"""
import itertools
import sys

def build_sieve(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(4, limit + 1, 2):
        sieve[i] = 0
    r = int(limit ** 0.5)
    for p in range(3, r + 1, 2):
        if sieve[p]:
            step = 2 * p
            start = p * p
            sieve[start : limit + 1 : step] = b"\x00" * (((limit - start) // step) + 1)
    return sieve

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

def has_zero_excess(n):
    M = n - 2
    hi = 1 << (M.bit_length() - 1)
    lo = M ^ hi
    s = lo
    while s:
        if is_prime(1 | s) and is_prime(1 | (M ^ s)):
            return True
        s = (s - 1) & lo
    return False

CLAIMED = {1: 6, 2: 12, 3: 52, 4: 62, 5: 188, 6: 1448, 7: 5342, 8: 14992,
           9: 105274, 10: 689072, 11: 21852554, 12: 743309774, 13: 4706638234}

UPPER_BOUNDS = {14: 27047582238874}

LEMOINE_B = {2: 11, 3: 43, 4: 59, 5: 619, 6: 1147, 7: 1847,
             8: 42551, 9: 112939, 10: 1241231, 11: 28644883}

def has_zero_lemoine(n):
    M = n - 1
    if (M & 4) and is_prime(n - 4):
        return True
    if not (M & 2):
        return False
    R = M & ~2
    s = R
    while s:
        if s != R and is_prime((2 | s) >> 1) and is_prime(1 | (M ^ (2 | s))):
            return True
        s = (s - 1) & R
    return False

def has_base_b_zero_excess(n, b):
    M = n - 2
    digits = []
    tmp = M
    while tmp > 0:
        digits.append(tmp % b)
        tmp //= b
    # Recursive sub-digit enumeration s <=_b M with 0 < s <= M // 2
    def dfs(pos, s, pw):
        if pos == len(digits):
            if s == 0 or s == M:
                return False
            p, q = 1 + s, 1 + (M - s)
            return p <= q and is_prime(p) and is_prime(q)
        for d in range(digits[pos] + 1):
            ns = s + d * pw
            if ns > M // 2:
                break
            if dfs(pos + 1, ns, pw * b):
                return True
        return False
    return dfs(0, 0, 1)

def digit_sum(x, b):
    s = 0
    while x > 0:
        s += x % b
        x //= b
    return s

BASE_B_CLAIMED = {
    3: {2: 6, 4: 98, 6: 304, 8: 556, 10: 6004, 12: 44398, 14: 30412246},
    4: {1: 6, 2: 70, 3: 14, 4: 132, 5: 52, 6: 62, 7: 1332, 8: 628,
        9: 1592, 10: 39684, 11: 12688, 12: 138836, 13: 1983252, 14: 3164368, 15: 20132372},
    10: {1: 12, 2: 1012, 3: 32, 4: 402, 5: 304, 6: 152, 7: 306, 8: 3502,
         9: 128, 10: 1506, 11: 3010, 12: 806, 13: 906, 14: 20806, 15: 2708,
         16: 46008, 17: 6508, 18: 40088, 19: 90606, 20: 8068, 21: 240098,
         22: 909006, 23: 902086, 24: 1908206},
}

def has_zero_excess_sieve(M, sieve):
    hi = 1 << (M.bit_length() - 1)
    lo = M ^ hi
    s = lo
    while s:
        if sieve[1 | s] and sieve[1 | (M ^ s)]:
            return True
        s = (s - 1) & lo
    return False

def has_zero_lemoine_sieve(M, sieve):
    if (M & 4) and sieve[M - 3]:
        return True
    R = M & ~2
    s = R
    while s:
        if s != R and sieve[(2 | s) >> 1] and sieve[1 | (M ^ (2 | s))]:
            return True
        s = (s - 1) & R
    return False

sieve_limit = max(CLAIMED[11], LEMOINE_B[10])
sieve = build_sieve(sieve_limit)

ok = True
for w, n in CLAIMED.items():
    c1 = bin(n - 2).count("1") == w
    c2 = not has_zero_excess(n)
    c3 = True
    if w <= 11:
        limit_M = n - 2
        if w == 1:
            c3 = True
        else:
            for bits in itertools.combinations(range(1, limit_M.bit_length()), w):
                M = 0
                for b in bits:
                    M |= 1 << b
                if M >= limit_M or M < 4:
                    continue
                if not has_zero_excess_sieve(M, sieve):
                    c3 = False
                    break
    status = "OK" if (c1 and c2 and c3) else "FAIL"
    ok &= status == "OK"
    print(f"Goldbach a({w:2d})={n:>12d}  weight={c1}  no-zero-pair={c2}  minimal={c3 if w <= 11 else 'n/a'}  {status}")

for w, n in UPPER_BOUNDS.items():
    c1 = bin(n - 2).count("1") == w
    c2 = not has_zero_excess(n)
    status = "OK" if (c1 and c2) else "FAIL"
    ok &= status == "OK"
    print(f"Goldbach UB({w:2d})={n:>20d} (0x{n:X})  weight={c1}  no-zero-pair={c2}  {status}")

for w, n in LEMOINE_B.items():
    c1 = (n % 4 == 3) and (bin(n - 1).count("1") == w)
    c2 = not has_zero_lemoine(n)
    c3 = True
    if w <= 10:
        limit_M = n - 1
        for bits in itertools.combinations(range(2, limit_M.bit_length()), w - 1):
            M = 2
            for b in bits:
                M |= 1 << b
            if M >= limit_M or M < 6:
                continue
            if not has_zero_lemoine_sieve(M, sieve):
                c3 = False
                break
    status = "OK" if (c1 and c2 and c3) else "FAIL"
    ok &= status == "OK"
    print(f"Lemoine  b({w:2d})={n:>12d}  mod4=3&weight={c1}  no-zero-pair={c2}  minimal={c3 if w <= 10 else 'n/a'}  {status}")

for b, seq in BASE_B_CLAIMED.items():
    for w, n in seq.items():
        c1 = digit_sum(n - 2, b) == w
        c2 = not has_base_b_zero_excess(n, b)
        c3 = True
        if n <= 50000:
            for m in range(6, n, 2):
                if digit_sum(m - 2, b) == w and not has_base_b_zero_excess(m, b):
                    c3 = False
                    break
        status = "OK" if (c1 and c2 and c3) else "FAIL"
        ok &= status == "OK"
        print(f"Base-{b:<2d}  a_{b}({w:2d})={n:>10d}  dsum={c1}  no-zero-pair={c2}  minimal={c3 if n <= 50000 else 'n/a'}  {status}")

sys.exit(0 if ok else 1)
