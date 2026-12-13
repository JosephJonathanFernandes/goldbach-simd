// covering_improve.cpp - Dual-Residue e0-Optimized Covering Construction for Carry-Optimal Goldbach
//
// In Theorem 2 (single-sided, e0 = 1), every weight-w exception n = 2 + sum_{i=1}^w 2^{k_i L + e0}
// only uses the smaller half r' = min(r, w - r) against 1 + 2r' = 0 (mod l), giving L_w* = lcm{ord_l(2) : l <= w + 1}.
//
// Sharpened Dual-Residue Construction:
//   For any modulus L, let P(L) = { odd primes l : ord_l(2) | L } (i.e., all odd prime divisors of 2^L - 1).
//   For a chosen shift e0 in [0, L - 1] and weight w, EVERY non-empty proper submask s of weight r in [1, w - 1]
//   produces the pair (p, q) with:
//     p = 1 + s       == 1 + 2^{e0} * r       (mod l)
//     q = 1 + (M - s) == 1 + 2^{e0} * (w - r) (mod l)
//   Thus a single prime l in P(L) eliminates TWO residue classes of r (mod l):
//     r == -2^{-e0} (mod l)   AND   r == w + 2^{-e0} (mod l).
//   Searching over e0 in [0, L - 1] and all primes l in P(L) dramatically boosts the maximum weight w_max(L)
//   covered by a given period L (reducing min bit-length w*L by orders of magnitude!).
//
// Build: g++ -O3 -march=native -std=c++14 -Wall -Wno-format covering_improve.cpp -o covering_improve
// Usage: covering_improve

#define __USE_MINGW_ANSI_STDIO 1
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

typedef uint64_t u64;
typedef uint32_t u32;

static u64 gcd64(u64 a, u64 b) { while (b) { u64 t = a % b; a = b; b = t; } return a; }
static u64 lcm64(u64 a, u64 b) { return (a / gcd64(a, b)) * b; }

static u32 powMod32(u32 a, u32 e, u32 m) {
    u64 r = 1, base = a % m;
    while (e) {
        if (e & 1) r = (r * base) % m;
        base = (base * base) % m;
        e >>= 1;
    }
    return (u32)r;
}

static u32 ord2(u32 p) {
    // Compute multiplicative order of 2 mod odd prime p
    u32 d = p - 1;
    u32 ord = d;
    u32 tmp = d;
    for (u32 f = 2; f * f <= tmp; ++f) {
        if (tmp % f == 0) {
            while (tmp % f == 0) tmp /= f;
            while (ord % f == 0 && powMod32(2, ord / f, p) == 1) ord /= f;
        }
    }
    if (tmp > 1) {
        while (ord % tmp == 0 && powMod32(2, ord / tmp, p) == 1) ord /= tmp;
    }
    return ord;
}

// Compute baseline Theorem 2 L_w*
static u64 baselineLw(int w, const std::vector<u32>& primes) {
    int maxOdd = 2 * (w / 2) + 1;
    u64 L = 1;
    for (u32 l : primes) {
        if ((int)l > maxOdd) break;
        L = lcm64(L, ord2(l));
    }
    return L;
}

int main() {
    // Sieve odd primes up to 200,000 and compute ord_l(2) for each
    const u32 PLIM = 200000;
    std::vector<uint8_t> isComp(PLIM + 1, 0);
    std::vector<u32> primes;
    std::vector<u32> orders;
    for (u32 i = 3; i <= PLIM; i += 2) {
        if (!isComp[i]) {
            primes.push_back(i);
            orders.push_back(ord2(i));
            if ((u64)i * i <= PLIM)
                for (u32 j = i * i; j <= PLIM; j += 2 * i) isComp[j] = 1;
        }
    }

    // Candidate periods L (highly composite / smooth periods where 2^L - 1 has many prime factors)
    std::vector<u32> Ls = {2, 4, 6, 8, 10, 12, 18, 20, 24, 30, 36, 40, 48, 60, 72, 84, 90, 120, 180, 240, 360};

    std::printf("=== Dual-Residue e0-Optimized Covering vs. Baseline Theorem 2 ===\n");
    std::printf("    L | #primes | best w | best e0 | baseline L*_w | L speedup | w / ln(L)\n");
    std::printf("------+---------+--------+---------+---------------+-----------+----------\n");

    int globalBestW = 0;
    struct BestForW { u32 L = 0; u32 e0 = 0; };
    std::vector<BestForW> bestByW(200);

    for (u32 L : Ls) {
        // Collect all odd primes l <= PLIM with ord_l(2) | L
        std::vector<u32> pL;
        for (size_t i = 0; i < primes.size(); ++i)
            if (L % orders[i] == 0) pL.push_back(primes[i]);

        // For each e0 in [0, L-1], precompute r0[i] = (-2^{-e0}) mod pL[i]
        // Notice 1 + 2^{e0} * r == 0 (mod l)  <=>  r == -2^{L - e0} (mod l)
        int bestW = 1;
        u32 bestE0 = 0;

        // Precompute powers 2^{L - e0} mod l incrementally
        std::vector<u32> r0(pL.size());
        for (u32 e0 = 0; e0 < L; ++e0) {
            for (size_t i = 0; i < pL.size(); ++i) {
                u32 l = pL[i];
                u32 p2 = powMod32(2, (L - (e0 % L)) % L, l);
                r0[i] = (p2 == 0) ? 0 : (l - p2); // (-2^{-e0}) mod l
            }
            // Test weights w from bestW + 1 (or 2) upward; note coverage is non-monotone in w due to w mod l!
            // Scan all w in [2, 160]
            for (int w = 2; w <= 160; ++w) {
                int half = w / 2;
                bool ok = true;
                for (int r = 1; r <= half; ++r) {
                    bool hit = false;
                    int wr = w - r;
                    for (size_t i = 0; i < pL.size(); ++i) {
                        u32 l = pL[i];
                        u32 target = r0[i];
                        if ((u32)(r % l) == target || (u32)(wr % l) == target) {
                            hit = true;
                            break;
                        }
                    }
                    if (!hit) { ok = false; break; }
                }
                if (ok) {
                    if (w > bestW) { bestW = w; bestE0 = e0; }
                    if (w < (int)bestByW.size() && bestByW[w].L == 0) {
                        bestByW[w] = {L, e0};
                    }
                }
            }
        }

        u64 baseL = baselineLw(bestW, primes);
        if (bestW > globalBestW) globalBestW = bestW;
        std::printf(" %4u | %7zu | %6d | %7u | %13llu | %8.1fx | %9.3f\n",
                    L, pL.size(), bestW, bestE0,
                    (unsigned long long)baseL,
                    (double)baseL / (double)L,
                    (double)bestW / std::log((double)L));
    }

    std::printf("\n=== Minimum Period L_opt(w) vs Baseline L*_w (w = 3..%d) ===\n", std::min(globalBestW, 45));
    std::printf("  w | L_opt(w) | e0 | Baseline L*_w | Reduction | Min bits (w*L_opt+e0+1)\n");
    std::printf("----+----------+----+---------------+-----------+------------------------\n");
    for (int w = 3; w <= std::min(globalBestW, 45); ++w) {
        if (bestByW[w].L == 0) continue;
        u64 baseL = baselineLw(w, primes);
        std::printf(" %2d | %8u | %2u | %13llu | %8.1fx | %23u\n",
                    w, bestByW[w].L, bestByW[w].e0, (unsigned long long)baseL,
                    (double)baseL / (double)bestByW[w].L,
                    w * bestByW[w].L + bestByW[w].e0 + 1);
    }
    return 0;
}
