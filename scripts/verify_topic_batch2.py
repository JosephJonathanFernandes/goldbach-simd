"""Independent pure-Python verifier for prime-power, AP-taxonomy, and Base-4>=Base-2 dominance."""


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


def count_g0_base_b(n, b, min_p=4):
    M = n - 2
    digits = []
    tmp = M
    while tmp > 0:
        digits.append(tmp % b)
        tmp //= b
    cnt = 0

    def dfs(pos, s, pw):
        nonlocal cnt
        if pos == len(digits):
            p, q = 1 + s, 1 + (M - s)
            if p <= q and p > min_p and q > min_p and is_prime(p) and is_prime(q):
                cnt += 1
            return
        for d in range(digits[pos] + 1):
            ns = s + d * pw
            if ns > M // 2:
                break
            dfs(pos + 1, ns, pw * b)

    dfs(0, 0, 1)
    return cnt


def main():
    # 1. Verify prime-power first hits: p + q^2 at n = 12 (3 + 9), p + q^3 at n = 32 (5 + 27)
    def has_pqk(n, k):
        M = n - 2
        q = 3
        while q ** k < n - 2:
            qk = q ** k
            if is_prime(q) and ((qk - 1) & M) == (qk - 1) and is_prime(n - qk):
                return True
            q += 2
        return False

    first2 = next(n for n in range(6, 100, 2) if has_pqk(n, 2))
    first3 = next(n for n in range(6, 100, 2) if has_pqk(n, 3))
    assert first2 == 12 and first3 == 32, f"Unexpected first hits: p+q^2={first2}, p+q^3={first3}"
    print(f"Prime-power first hits verified (p+q^2: {first2}, p+q^3: {first3}) -> OK")

    # 2. Verify AP-restricted mod-4 & mod-8 obstructions on [6, 5000]
    for n in range(6, 5002, 2):
        M = n - 2
        lo = M ^ (1 << (M.bit_length() - 1))
        s = lo
        while s:
            p, q = 1 | s, 1 | (M ^ s)
            if is_prime(p) and is_prime(q):
                assert not (p % 4 == 3 and q % 4 == 3), f"mod 4 (3,3) violation at {n}"
                assert not (p % 8 == q % 8 and p % 8 in (3, 5, 7)), f"mod 8 violation at {n}"
            s = (s - 1) & lo
    print("AP-restricted mod-4 (3,3) & mod-8 (3,3),(5,5),(7,7) obstructions [6,5000] -> OK")

    # 3. Verify Base-4 >= Base-2 carry-optimal count dominance for all even n in [10, 4000]
    viol = 0
    for n in range(10, 4002, 2):
        if count_g0_base_b(n, 4, 4) < count_g0_base_b(n, 2, 4):
            viol += 1
    assert viol == 0, f"Base-4 >= Base-2 violations: {viol}"
    print("Base-4 >= Base-2 dominance G_0^(4)(n) >= G_0^(2)(n) [10,4000] (0 violations) -> OK")


if __name__ == "__main__":
    main()
