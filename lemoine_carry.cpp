// lemoine_carry.cpp - Carry-Optimal Lemoine partitions n = p + 2q (n odd, p odd prime, q prime)
//
// In binary, 2q = q << 1 has bit 0 clear and p is odd, so no carry is forced at bit 0:
//   carries(p, 2q) = pop(p) + pop(q) - pop(n) >= 0, with equality iff p & 2q == 0.
// Zero-carry pairs correspond exactly to submasks t of M = n - 1 with q = t/2 prime and
// p = 1 | (M ^ t) prime.
//
// Structure (proved in RESEARCH.md / paper):
//   * n = 1 (mod 8): every submask t of M is a multiple of 8 -> q even and >= 4 -> NO zero-carry pair.
//   * n = 5 (mod 8): only t = 4 (q = 2) works -> zero-carry iff n - 4 is prime.
//   * n = 3 (mod 4): bit 1 of M is set; t must contain bit 1 (q odd) or be t = 4.
//
// Modes:
//   lemoine_carry census N      exact census over all odd n in [7, N]
//   lemoine_carry theorem       verify the covering construction for every weight w <= 24
//
// Build: g++ -O3 -march=native -std=c++14 -Wall -Wno-format lemoine_carry.cpp -o lemoine_carry

#define __USE_MINGW_ANSI_STDIO 1
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

typedef uint64_t u64;
typedef uint32_t u32;

static inline int pop64(u64 x) { return __builtin_popcountll(x); }
static inline int ctz64(u64 x) { return __builtin_ctzll(x); }

// ---------------- primality ----------------
static u64 mulmodSlow(u64 a, u64 b, u64 m) {
    u64 r = 0; a %= m;
    while (b) {
        if (b & 1) { r += a; if (r >= m || r < a) r -= m; }
        u64 a2 = a + a; if (a2 >= m || a2 < a) a2 -= m; a = a2;
        b >>= 1;
    }
    return r;
}
static inline u64 mulmod(u64 a, u64 b, u64 m) {
#if defined(__SIZEOF_INT128__)
    return (u64)((unsigned __int128)a * b % m);
#else
    if (m < (1ULL << 50)) {
        u64 q = (u64)(((long double)a * (long double)b) / (long double)m);
        int64_t r = (int64_t)(a * b - q * m);
        while (r < 0) r += (int64_t)m;
        while ((u64)r >= m) r -= (int64_t)m;
        return (u64)r;
    }
    return mulmodSlow(a, b, m);
#endif
}
static u64 powmod(u64 a, u64 e, u64 m) {
    u64 r = 1; a %= m;
    while (e) { if (e & 1) r = mulmod(r, a, m); a = mulmod(a, a, m); e >>= 1; }
    return r;
}
static bool isPrimeMR(u64 n) {
    if (n < 2) return false;
    static const u64 sp[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    for (u64 p : sp) if (n % p == 0) return n == p;
    u64 d = n - 1; int s = ctz64(d); d >>= s;
    for (u64 a : sp) {
        u64 x = powmod(a, d, n);
        if (x == 1 || x == n - 1) continue;
        bool comp = true;
        for (int r = 1; r < s; ++r) { x = mulmod(x, x, n); if (x == n - 1) { comp = false; break; } }
        if (comp) return false;
    }
    return true;
}

static std::vector<u64> gOdd;   // bit (x >> 1) set iff odd x is prime
static u64 gLimit = 0;

static void sieveOdd(u64 limit) {
    gLimit = limit;
    const u64 nOdds = limit / 2 + 1;
    gOdd.assign(nOdds / 64 + 2, ~0ULL);
    gOdd[0] &= ~1ULL;
    u64* B = gOdd.data();
    for (u64 p = 3; p * p <= limit; p += 2)
        if ((B[(p >> 1) >> 6] >> ((p >> 1) & 63)) & 1ULL)
            for (u64 m = p * p; m <= limit; m += 2 * p)
                B[(m >> 1) >> 6] &= ~(1ULL << ((m >> 1) & 63));
}
static inline bool isPrime(u64 x) {
    if (x == 2) return true;
    if (x < 2 || !(x & 1)) return false;
    if (x <= gLimit) { u64 i = x >> 1; return (gOdd[i >> 6] >> (i & 63)) & 1ULL; }
    return isPrimeMR(x);
}

// Does odd n >= 7 admit a zero-carry Lemoine partition n = p + 2q ?
static bool zeroCarry(u64 n) {
    const u64 M = n - 1;
    if ((M & 4) && n >= 7 && isPrime(n - 4)) return true;          // q = 2, t = 4
    if (!(M & 2)) return false;                                     // n = 1 (mod 4): only q = 2 possible
    const u64 R = M & ~2ULL;
    for (u64 s = R & (0ULL - R); s != 0; s = (s - R) & R) {         // s = 0 gives q = 1
        if (s == R) continue;                                       // t = M -> p = 1
        const u64 t = 2 | s;
        if (isPrime(t >> 1) && isPrime(1 | (M ^ t))) return true;
    }
    return false;
}

// ---------------- census ----------------
static int census(u64 N) {
    using Clock = std::chrono::steady_clock;
    auto t0 = Clock::now();
    if (!(N & 1)) --N;
    sieveOdd(N + 2);
    double ts = std::chrono::duration<double>(Clock::now() - t0).count();

    u64 tot8[8] = {0}, exc8[8] = {0};
    u64 totW[64] = {0}, excW[64] = {0}, firstW[64] = {0}, lastW[64] = {0};
    for (u64 n = 7; n <= N; n += 2) {
        const bool ok = zeroCarry(n);
        ++tot8[n & 7];
        if (!ok) ++exc8[n & 7];
        if ((n & 3) == 3) {
            const int w = pop64(n - 1);
            ++totW[w];
            if (!ok) {
                ++excW[w];
                if (!firstW[w]) firstW[w] = n;
                lastW[w] = n;
            }
        }
    }
    double tt = std::chrono::duration<double>(Clock::now() - t0).count();
    u64 totAll = 0, excAll = 0;
    for (int r = 0; r < 8; ++r) { totAll += tot8[r]; excAll += exc8[r]; }

    std::printf("=== Carry-Optimal Lemoine census | odd n in [7, %llu] | %.2f s (sieve %.2f s) ===\n",
                (unsigned long long)N, tt, ts);
    std::printf("  odd n analyzed : %llu, without zero-carry partition: %llu (%.4f%%)\n",
                (unsigned long long)totAll, (unsigned long long)excAll, 100.0 * excAll / totAll);
    std::printf("  By n mod 8:\n");
    for (int r = 1; r < 8; r += 2)
        std::printf("    n = %d (mod 8): %12llu / %12llu fail (%.5f%%)\n", r,
                    (unsigned long long)exc8[r], (unsigned long long)tot8[r],
                    100.0 * exc8[r] / tot8[r]);
    std::printf("  n = 3 (mod 4) by binary weight w = popcount(n - 1):\n");
    std::printf("     w |   exceptions |        total |    fail %% | first exception b(w) | last exception <= N\n");
    for (int w = 1; w < 40; ++w) {
        if (!totW[w]) continue;
        std::printf("    %2d | %12llu | %12llu | %9.5f | %20llu | %llu\n", w,
                    (unsigned long long)excW[w], (unsigned long long)totW[w],
                    100.0 * excW[w] / totW[w], (unsigned long long)firstW[w],
                    (unsigned long long)lastW[w]);
    }
    return 0;
}

// ---------------- covering theorem ----------------
static u64 gcd64(u64 a, u64 b) { while (b) { u64 t = a % b; a = b; b = t; } return a; }
static u64 lcm64(u64 a, u64 b) { return a / gcd64(a, b) * b; }
static u32 ord2(u32 l) { u32 x = 2 % l, k = 1; while (x != 1) { x = x * 2 % l; ++k; } return k; }
static bool isSmallPrime(u32 m) { if (m < 2) return false; for (u32 d = 2; d * d <= m; ++d) if (m % d == 0) return false; return true; }
static u32 smallestOddPrimeFactor(u32 m) { for (u32 d = 3; d <= m; d += 2) if (m % d == 0) return d; return 0; }

// Construction for n = 3 (mod 4): M = 2 + sum_{i=1}^{w-1} 2^{k_i L + 1}.
// A zero-carry submask t contains bit 1 plus r - 1 high bits (2 <= r <= w - 1); then
//   q = t/2 = 1 + sum 2^{k_i L} == r (mod l),  p = 1 + (M - t) == 1 + 2(w - r) (mod l)
// for every odd prime l with ord_l(2) | L. Choose S so that every r in [2, w-1] has a prime of S
// dividing r or 2(w - r) + 1.
static int theorem() {
    sieveOdd(1u << 20);
    std::printf("=== Carry-Optimal Lemoine covering theorem (n = 3 mod 4, weight w = popcount(n - 1)) ===\n");
    std::printf("  w | |S| |  max l |        L_w | bits of n | per-weight covering | numeric check\n");
    for (int w = 3; w <= 24; ++w) {
        std::vector<u32> S;
        for (u32 l = 3; l <= (u32)w; l += 2) if (isSmallPrime(l)) S.push_back(l);
        auto covered = [&](int r) {
            for (u32 l : S) if ((u32)r % l == 0 || (u32)(2 * (w - r) + 1) % l == 0) return true;
            return false;
        };
        for (int r = 2; r <= w - 1; ++r)
            if (!covered(r)) S.push_back(smallestOddPrimeFactor((u32)(2 * (w - r) + 1)));
        std::sort(S.begin(), S.end());
        S.erase(std::unique(S.begin(), S.end()), S.end());
        u64 L = 1;
        u32 maxL = 0;
        for (u32 l : S) { L = lcm64(L, ord2(l)); maxL = std::max(maxL, l); }
        bool allCovered = true;
        for (int r = 2; r <= w - 1; ++r) if (!covered(r)) allCovered = false;

        // smallest k1 with k1 * L >= 2 (keeps bit 2 clear, so q = 2 is impossible) and 1 + 2^{k1 L} > max l
        u64 k1 = 1;
        while (k1 * L < 2 || (k1 * L < 40 && (1ULL << (k1 * L)) + 1 <= maxL)) ++k1;
        const u64 topExp = (k1 + (u64)w - 2) * L + 1;
        const char* numeric = "n > 2^62 (algebraic)";
        u64 n = 0;
        if (topExp <= 61) {
            u64 M = 2;
            for (int i = 0; i < w - 1; ++i) M |= 1ULL << ((k1 + (u64)i) * L + 1);
            n = M + 1;
            numeric = zeroCarry(n) ? "FAIL (has zero-carry pair!)" : "PASS (no zero-carry pair)";
        }
        std::printf(" %2d | %3zu | %6u | %10llu | %9llu | %s | %s", w, S.size(), maxL,
                    (unsigned long long)L, (unsigned long long)(topExp + 1),
                    allCovered ? "PASS (all r)      " : "FAIL              ", numeric);
        if (n) std::printf("  n = %llu (0x%llX)", (unsigned long long)n, (unsigned long long)n);
        std::printf("\n");
        if (!allCovered || (n && zeroCarry(n))) return 2;
    }
    return 0;
}

int main(int argc, char** argv) {
    if (argc >= 2 && std::string(argv[1]) == "theorem") return theorem();
    if (argc >= 3 && std::string(argv[1]) == "census")
        return census((u64)std::llround(std::strtod(argv[2], nullptr)));
    std::printf("Usage: lemoine_carry census N | lemoine_carry theorem\n");
    return 1;
}
