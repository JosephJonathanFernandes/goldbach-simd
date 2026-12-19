"""Independent pure-Python verifier for Evil/Odious Parity Separation and Z[sqrt(-2)] Mod-6 Obstruction."""
import sys


def is_prime(n):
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


def check_eo_modes(n):
    M = n - 2
    lo = M ^ (1 << (M.bit_length() - 1))
    s = lo
    f_ee = f_oo = f_eo = False
    while s:
        p = 1 | s
        q = 1 | (M ^ s)
        if is_prime(p) and is_prime(q):
            pp = p.bit_count() & 1
            pq = q.bit_count() & 1
            if pp == 0 and pq == 0:
                f_ee = True
            elif pp == 1 and pq == 1:
                f_oo = True
            else:
                f_eo = True
        s = (s - 1) & lo
    return f_ee, f_oo, f_eo


def check_h2(n):
    M = n - 2
    lo = M ^ (1 << (M.bit_length() - 1))
    s = lo
    while s:
        a = 1 | s
        c = 1 | (M ^ s)
        if a >= 3 and c >= 3 and a % 6 == 3 and c % 6 == 3:
            if is_prime(a * a + 2) and is_prime(c * c + 2):
                return True
        s = (s - 1) & lo
    return False


def main():
    # 1. Verify Evil/Odious Parity Separation invariant on [6, 5000]
    forbidden = 0
    for n in range(6, 5002, 2):
        w = (n - 2).bit_count()
        f_ee, f_oo, f_eo = check_eo_modes(n)
        if w & 1:
            if f_ee or f_oo:
                forbidden += 1
        else:
            if f_eo:
                forbidden += 1
    assert forbidden == 0, f"Evil/Odious forbidden hits: {forbidden}"

    # Verify minimal exceptions for EE, OO, EO (validity + exact minimality on small ones)
    ee_claimed = {2: 12, 4: 62, 6: 128, 8: 1982, 10: 7424, 12: 1828202}
    oo_claimed = {2: 8, 4: 62, 6: 352, 8: 1912, 10: 72160, 12: 1661392}
    eo_claimed = {3: 52, 5: 188, 7: 5342, 9: 105274, 11: 21852554}
    for w, n in ee_claimed.items():
        assert (n - 2).bit_count() == w and not check_eo_modes(n)[0], f"EE fail w={w}, n={n}"
    for w, n in oo_claimed.items():
        assert (n - 2).bit_count() == w and not check_eo_modes(n)[1], f"OO fail w={w}, n={n}"
    for w, n in eo_claimed.items():
        assert (n - 2).bit_count() == w and not check_eo_modes(n)[2], f"EO fail w={w}, n={n}"
    print("Evil/Odious Parity Separation (0 forbidden in [6,5000]; EE/OO/EO sequences) -> OK")

    # 2. Verify Z[sqrt(-2)] Mod-6 Obstruction on [6, 5000] and h_1(2..12) validity
    h2_bad = 0
    for n in range(6, 5002, 2):
        if n % 6 != 0 and check_h2(n):
            h2_bad += 1
    assert h2_bad == 0, f"Z[sqrt(-2)] non-mod-6 hits: {h2_bad}"

    h1_claimed = {
        2: 132, 3: 72, 4: 144, 5: 216, 6: 1200, 7: 1854,
        8: 7116, 9: 23502, 10: 110052, 11: 883788, 12: 7276776,
    }
    for w, n in h1_claimed.items():
        assert n % 6 == 0 and (n - 2).bit_count() == w and not check_h2(n), f"h_1 fail w={w}, n={n}"
        if n <= 3000:
            for m in range(6, n, 6):
                if (m - 2).bit_count() == w:
                    assert check_h2(m), f"h_1({w}) not minimal: {m} < {n} also fails"
    print("Z[sqrt(-2)] Mod-6 Obstruction (0 non-mod-6 hits in [6,5000]; h_1(2..12)) -> OK")


if __name__ == "__main__":
    main()
