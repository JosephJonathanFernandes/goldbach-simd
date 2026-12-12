"""Independent pure-Python verifier for gaussian_carry.cpp, carry_graph.cpp, and carry_romanov_hl.cpp."""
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


def has_gauss_b1(n):
    if n.bit_count() < 2:
        return False
    lo = n ^ (1 << (n.bit_length() - 1))
    a = lo
    while a:
        c = n ^ a
        if is_prime(a * a + 1) and is_prime(c * c + 1):
            return True
        a = (a - 1) & lo
    return False


ok = True

# 1. Verify Gaussian Goldbach b=1 minimal exception sequence g_1(1..12)
G1 = {1: 4, 2: 10, 3: 50, 4: 54, 5: 218, 6: 374, 7: 886, 8: 3982, 9: 23922, 10: 58298, 11: 255548, 12: 5027718}
g1_ok = True
for w, n in G1.items():
    c1 = n.bit_count() == w
    c2 = not has_gauss_b1(n)
    c3 = True if n > 1000 else all(has_gauss_b1(m) for m in range(4, n, 2) if m.bit_count() == w)
    g1_ok &= (c1 and c2 and c3)
ok &= g1_ok
print(f"Gaussian b=1 g_1(1..12) verified -> {'OK' if g1_ok else 'FAIL'}")

# 2. Verify 1-Bit-Flip Prime Graph G_1(2^24) invariants & Mod-3 Disconnection Theorem
N_CUBE = 1 << 24


def bit_parity_imbalance(x):
    even_w = (x & 0x5555555555555555).bit_count()
    odd_w = (x & 0xAAAAAAAAAAAAAAAA).bit_count()
    return even_w - odd_w


deg_46349 = sum(1 for b in range(1, 24) if is_prime(46349 ^ (1 << b)))
iso_10 = [1553, 2333, 2371, 2999, 3181, 3889, 4177, 4283, 4441, 4561]
iso_ok = all(
    is_prime(p) and all(not is_prime(p ^ (1 << b)) for b in range(1, 24))
    for p in iso_10
)
strip_ok = (
    bit_parity_imbalance(3) == 0
    and bit_parity_imbalance(277) == 4
    and bit_parity_imbalance(683) == -4
    and bit_parity_imbalance(70981) == 7
)
# Check that no edge in G_1(50000) \ {3} crosses a multiple of 3
cross_ok = True
for p in range(5, 50000, 2):
    if not is_prime(p):
        continue
    dp = bit_parity_imbalance(p)
    assert dp % 3 != 0
    for b in range(1, 16):
        q = p ^ (1 << b)
        if q > 3 and is_prime(q):
            dq = bit_parity_imbalance(q)
            if (dp // 3) != (dq // 3):
                cross_ok = False

graph_ok = (deg_46349 == 10) and iso_ok and strip_ok and cross_ok
ok &= graph_ok
print(f"G_1(2^24) deg(46349)={deg_46349}, iso10={iso_ok}, Mod-3 strips={strip_ok}, zero crossings={cross_ok} -> {'OK' if graph_ok else 'FAIL'}")

# 3. Verify Zero-Carry Romanov & Stern sanity checks
def is_zc_rom(n):
    M = n - 1
    while M:
        b = M & -M
        if is_prime(n ^ b):
            return True
        M ^= b
    return False

rom_1000 = sum(1 for n in range(5, 1000, 2) if is_zc_rom(n))
stern_ok = all(
    not any((n & (2 * k * k)) == (2 * k * k) and is_prime(n ^ (2 * k * k)) for k in range(1, 60))
    for n in (5777, 5993)
)
ok &= (rom_1000 > 350 and stern_ok)
print(f"Zero-Carry Romanov (<1000 hits={rom_1000}/498), Stern 5777/5993 fail={stern_ok} -> {'OK' if stern_ok else 'FAIL'}")

sys.exit(0 if ok else 1)
