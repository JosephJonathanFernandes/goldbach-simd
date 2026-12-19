// covering_baseb_improve.cpp - Universal Base-b Dual-Residue Covering Optimization.
//
// Extends covering_improve.cpp (binary) to arbitrary bases b in {3, 4, 5, 6, 10}.
// For period L and shift e_0 in {0, ..., L - 1}, let
//   n = 2 + sum_{i=1}^w b^{k_i L + e_0}   (digit sum s_b(n - 2) = w).
// Every base-b sub-digit vector s <=_b (n - 2) of weight r in {1, ..., w - 1} satisfies
//   1 + s       == 1 + r * b^{e_0}       (mod l)
//   1 + (M - s) == 1 + (w - r) * b^{e_0} (mod l)
// for every odd prime l | (b^L - 1) with l not dividing b.
// Thus each prime l covers TWO residue classes of r (mod l):
//   r == -b^{-e_0} (mod l)  and  r == w + b^{-e_0} (mod l).
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Wno-format -Iinclude research/covering/covering_baseb_improve.cpp -o build/covering_baseb_improve
// Usage: build/covering_baseb_improve

#define __USE_MINGW_ANSI_STDIO 1
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>
#include "sieve.hpp"

typedef uint64_t u64;

static u64 powmod(u64 a, u64 e, u64 m) {
    u64 r = 1 % m;
    a %= m;
    while (e) {
        if (e & 1ULL) r = (r * a) % m;
        a = (a * a) % m;
        e >>= 1;
    }
    return r;
}

static u64 multOrder(u64 b, u64 p) {
    u64 cur = b % p;
    for (u64 k = 1; k <= p; ++k) {
        if (cur == 1) return k;
        cur = (cur * b) % p;
    }
    return 0;
}

static std::vector<u64> gPrimes;

// Find all odd primes l <= maxP with l not dividing b such that b^L == 1 (mod l).
static std::vector<u64> primesDividingBpowLMinus1(u64 b, u64 L, u64 maxP = 20000) {
    std::vector<u64> res;
    for (u64 p : gPrimes) {
        if (p > maxP) break;
        if (b % p == 0) continue;
        if (powmod(b, L, p) == 1) res.push_back(p);
    }
    return res;
}

// Check if (b, L, w, e0) covers every r in [1, w - 1] using primes in `ps`.
static bool isCovered(u64 b, int w, int e0, const std::vector<u64>& ps) {
    std::vector<uint8_t> cov(w, 0);
    for (u64 l : ps) {
        u64 be = powmod(b, (u64)e0, l);
        u64 inv = powmod(be, l - 2, l);  // b^{-e0} mod l
        u64 r1 = (l - inv) % l;
        u64 r2 = ((u64)w + inv) % l;
        for (int r = (int)r1; r < w; r += (int)l) {
            if (r >= 1) cov[r] = 1;
        }
        for (int r = (int)r2; r < w; r += (int)l) {
            if (r >= 1) cov[r] = 1;
        }
    }
    for (int r = 1; r < w; ++r) {
        if (!cov[r]) return false;
    }
    return true;
}

// Baseline Theorem 4 period L_{b,w}^* = lcm{ ord_l(b) : l prime, l not| b, 3 <= l <= b*floor(w/2) + 1 }.
static double log10BaselineL(u64 b, int w) {
    u64 lim = b * (u64)(w / 2) + 1;
    // Compute log10(lcm) via prime-power factorization of orders.
    std::vector<u64> orders;
    for (u64 l : gPrimes) {
        if (l > lim) break;
        if (b % l == 0) continue;
        orders.push_back(multOrder(b, l));
    }
    // Track max power of each prime factor across orders.
    std::vector<u64> maxPow(lim + 5, 1);
    for (u64 ord : orders) {
        u64 x = ord;
        for (u64 f = 2; f * f <= x; ++f) {
            if (x % f == 0) {
                u64 pw = 1;
                while (x % f == 0) { x /= f; pw *= f; }
                if (f < maxPow.size() && pw > maxPow[f]) maxPow[f] = pw;
            }
        }
        if (x > 1 && x < maxPow.size() && x > maxPow[x]) maxPow[x] = x;
    }
    double lg = 0.0;
    for (u64 f = 2; f < maxPow.size(); ++f) {
        if (maxPow[f] > 1) lg += std::log10((double)maxPow[f]);
    }
    return lg;
}

int main() {
    auto t0 = std::chrono::steady_clock::now();
    std::vector<u64> odd;
    gb::build_odd_bitset(25000, odd);
    for (u64 p = 3; p <= 25000; p += 2) {
        if (gb::is_odd_prime(odd.data(), p)) gPrimes.push_back(p);
    }

    u64 bases[] = {2, 3, 4, 5, 6, 10};
    u64 periods[] = {4, 6, 8, 12, 24, 30, 60};

    std::printf("Universal Base-b Dual-Residue Covering Optimization\n\n");
    for (u64 b : bases) {
        std::printf("=== Base b = %llu ===\n", (unsigned long long)b);
        std::printf("   L | #primes | max_w | best_e0 | w / ln(L) | log10(L_base / L)\n");
        for (u64 L : periods) {
            auto ps = primesDividingBpowLMinus1(b, L, 20000);
            int bestW = 0, bestE0 = 0;
            // Search up to w = 300 (for odd base b, M = n - 2 is even so w = s_b(M) must be even).
            int step = (b % 2 == 1) ? 2 : 1;
            int startW = (b % 2 == 1) ? 4 : 3;
            for (int w = startW; w <= 300; w += step) {
                bool found = false;
                for (int e0 = 0; e0 < (int)L; ++e0) {
                    if (isCovered(b, w, e0, ps)) {
                        bestW = w;
                        bestE0 = e0;
                        found = true;
                        break;
                    }
                }
                if (!found && w > bestW + 20) break;
            }
            if (bestW > 0) {
                double gainLog10 = log10BaselineL(b, bestW) - std::log10((double)L);
                std::printf("  %2llu | %7zu | %5d | %7d | %9.2f | %17.2f\n",
                            (unsigned long long)L, ps.size(), bestW, bestE0,
                            (double)bestW / std::log((double)L), gainLog10);
            } else {
                std::printf("  %2llu | %7zu |     - |       - |         - |                 -\n",
                            (unsigned long long)L, ps.size());
            }
        }
        std::printf("\n");
    }

    auto t1 = std::chrono::steady_clock::now();
    std::printf("Done in %.2f s.\n", std::chrono::duration<double>(t1 - t0).count());
    return 0;
}
