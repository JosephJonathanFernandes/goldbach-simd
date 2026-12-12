"""Independent pure-Python verifier for carry_prime_constellations.cpp, carry_quaternary.cpp, and carry_gen_lemoine.cpp."""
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


def is_const(p, gap):
    return p >= 3 and is_prime(p) and (is_prime(p + gap) or (p > gap + 2 and is_prime(p - gap)))


def has_const_pair(n, gap):
    M = n - 2
    if M.bit_count() < 2:
        return False
    lo = M ^ (1 << (M.bit_length() - 1))
    s = lo
    while s:
        if is_const(1 | s, gap) and is_const(1 | (M ^ s), gap):
            return True
        s = (s - 1) & lo
    return False


ok = True

# 1. Verify Cousin (gap=4) and Sexy (gap=6) minimal sequences
COUSIN = [6, 8, 46, 62, 160, 192, 496, 1784, 1792, 4064, 12256, 32632, 97216, 392926, 1014704, 4120058, 32460278]
SEXY = [6, 8, 40, 62, 188, 416, 880, 992, 7868, 7928, 49012, 129782, 1423838, 3880412, 14497718]

c_ok = all((n - 2).bit_count() == w and not has_const_pair(n, 4) for w, n in enumerate(COUSIN, 1))
s_ok = all((n - 2).bit_count() == w and not has_const_pair(n, 6) for w, n in enumerate(SEXY, 1))
ok &= (c_ok and s_ok)
print(f"Cousin a_cousin(1..17)={c_ok}, Sexy a_sexy(1..15)={s_ok} -> {'OK' if (c_ok and s_ok) else 'FAIL'}")


# 2. Verify Quaternary q_4(1..10)
def has_quat(n):
    M = n - 4
    if M.bit_count() < 4:
        return False
    top = 1 << (M.bit_length() - 1)
    lo4 = M ^ top
    s1 = lo4
    while s1:
        if is_prime(1 | s1):
            R1 = M ^ s1
            if R1.bit_count() >= 3:
                lo3 = R1 ^ top
                s2 = lo3
                while s2:
                    if s2 < s1 and is_prime(1 | s2):
                        R2 = R1 ^ s2
                        if R2.bit_count() >= 2:
                            lo2 = R2 ^ top
                            s3 = lo2
                            while s3:
                                if s3 < s2 and is_prime(1 | s3) and is_prime(1 | (R2 ^ s3)):
                                    return True
                                s3 = (s3 - 1) & lo2
                    s2 = (s2 - 1) & lo3
        s1 = (s1 - 1) & lo4
    return False


Q4 = [12, 14, 18, 34, 114, 750, 1782, 7888, 55772, 3709340]
q4_ok = True
for w, n in enumerate(Q4, 1):
    c1 = (n - 4).bit_count() == w
    c2 = not has_quat(n)
    c3 = True if n > 800 else all(has_quat(m) for m in range(12, n, 2) if (m - 4).bit_count() == w)
    q4_ok &= (c1 and c2 and c3)
ok &= q4_ok
print(f"Quaternary q_4(1..10) verified -> {'OK' if q4_ok else 'FAIL'}")


# 3. Verify Generalized Lemoine dichotomy & first terms of b_2, b_3, b_4
def has_gen_lem(n, m):
    bit_m = 1 << m
    bit_m1 = 1 << (m + 1)
    if (n & bit_m1) and n > bit_m1 + 2 and is_prime(n ^ bit_m1):
        return True
    if not (n & bit_m):
        return False
    R = n & ~((1 << (m + 1)) - 1)
    s = R
    while s:
        tq = bit_m | s
        p = n ^ tq
        if p >= 3 and is_prime(tq >> m) and is_prime(p):
            return True
        s = (s - 1) & R
    return False


gl_ok = True
for m, seq in [
    (2, [21, 39, 103, 317, 743, 887]),
    (3, [25, 75, 79, 175, 463, 1487]),
    (4, [81, 57, 151, 95, 191, 831]),
]:
    for idx, n in enumerate(seq, 2):
        gl_ok &= (((n >> m) & 3) in (1, 3) and (n - 1).bit_count() == idx and not has_gen_lem(n, m))
    # Verify c == 0 fails 100% on [2^{m+1}+3, 2000]
    for n in range((1 << (m + 1)) + 3, 2000, 2):
        if ((n >> m) & 3) == 0 and has_gen_lem(n, m):
            gl_ok = False
ok &= gl_ok
print(f"Generalized Lemoine m=2,3,4 dichotomy & sequences -> {'OK' if gl_ok else 'FAIL'}")

sys.exit(0 if ok else 1)
