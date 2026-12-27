// covering_lemoine_improve.cpp - Dual-Residue Covering Optimization for Zero-Carry Lemoine
//                                (n = p + 2q, n == 3 mod 4) & Concrete 64-bit Exceptions.
//
// For period L, shift e_0 in {0, ..., L - 1}, and weight w >= 3:
//   Let M = 2 + sum_{i=1}^{w-1} 2^{k_i L + e_0} (all k_i L + e_0 >= 3 so bit 2 is clear,
//   preventing q = 2). For every submask t = 2 + s with |s| = r in {1, ..., w - 2}:
//     2q = 2 + s       == 2 + r * 2^{e_0}         (mod l)
//      p = 1 + (M - t) == 1 + (w - 1 - r)*2^{e_0} (mod l)
//   for every odd prime l | (2^L - 1). Thus each prime l covers TWO residue classes of r (mod l):
//     r == -2^{1 - e_0} (mod l)        (forces l | q)
//     r == (w - 1) + 2^{-e_0} (mod l)  (forces l | p)
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/covering/covering_lemoine_improve.cpp -o build/covering_lemoine_improve
// Usage: build/covering_lemoine_improve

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

static u64 multOrder2(u64 p) {
    u64 cur = 2 % p;
    for (u64 k = 1; k <= p; ++k) {
        if (cur == 1) return k;
        cur = (cur * 2) % p;
    }
    return 0;
}

static std::vector<u64> gPrimes;

static std::vector<u64> primesDiv2powLMinus1(u64 L, u64 maxP = 20000) {
    std::vector<u64> res;
    for (u64 p : gPrimes) {
        if (p > maxP) break;
        if (powmod(2, L, p) == 1) res.push_back(p);
    }
    return res;
}

static bool isLemoineCovered(int w, int e0, const std::vector<u64>& ps) {
    int m = w - 1;  // number of high bits
    if (m < 2) return false;
    std::vector<uint8_t> cov(m, 0);
    for (u64 l : ps) {
        u64 be = powmod(2, (u64)e0, l);
        u64 inv = powmod(be, l - 2, l);          // 2^{-e0} mod l
        u64 r1 = (l - ((2ULL * inv) % l)) % l;   // forces l | q
        u64 r2 = ((u64)m + inv) % l;             // forces l | p
        for (int r = (int)r1; r < m; r += (int)l) {
            if (r >= 1) cov[r] = 1;
        }
        for (int r = (int)r2; r < m; r += (int)l) {
            if (r >= 1) cov[r] = 1;
        }
    }
    for (int r = 1; r < m; ++r) {
        if (!cov[r]) return false;
    }
    return true;
}

static double log10BaselineL(int w) {
    u64 lim = (u64)w + 1ULL;
    std::vector<u64> maxPow(lim + 5, 1);
    for (u64 l : gPrimes) {
        if (l > lim) break;
        u64 x = multOrder2(l);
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

static u64 mulmod64(u64 a, u64 b, u64 mod) {
    u64 res = 0;
    a %= mod;
    while (b) {
        if (b & 1ULL) {
            u64 diff = mod - res;
            res = (a >= diff) ? (a - diff) : (res + a);
        }
        u64 diff = mod - a;
        a = (a >= diff) ? (a - diff) : (a + a);
        b >>= 1;
    }
    return res;
}

static u64 powmod64(u64 base, u64 exp, u64 mod) {
    u64 res = 1 % mod;
    base %= mod;
    while (exp) {
        if (exp & 1ULL) res = mulmod64(res, base, mod);
        base = mulmod64(base, base, mod);
        exp >>= 1;
    }
    return res;
}

static bool isPrime64(u64 n) {
    if (n < 2) return false;
    static const u64 small[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    for (u64 p : small) {
        if (n == p) return true;
        if (n % p == 0) return false;
    }
    u64 d = n - 1;
    int s = 0;
    while ((d & 1ULL) == 0) { d >>= 1; ++s; }
    static const u64 bases[] = {2, 325, 9375, 28178, 450775, 9780504, 1795265022};
    for (u64 a : bases) {
        if (a % n == 0) continue;
        u64 x = powmod64(a, d, n);
        if (x == 1 || x == n - 1) continue;
        bool comp = true;
        for (int r = 1; r < s; ++r) {
            x = mulmod64(x, x, n);
            if (x == n - 1) { comp = false; break; }
        }
        if (comp) return false;
    }
    return true;
}

int main() {
    auto t0 = std::chrono::steady_clock::now();
    std::vector<u64> odd;
    gb::build_odd_bitset(25000, odd);
    for (u64 p = 3; p <= 25000; p += 2) {
        if (gb::is_odd_prime(odd.data(), p)) gPrimes.push_back(p);
    }

    u64 periods[] = {4, 6, 8, 12, 24, 30, 60, 120, 180};
    std::printf("Dual-Residue Covering Optimization for Zero-Carry Lemoine (n = p + 2q, 3 mod 4)\n\n");
    std::printf("    L | #primes | max_w | best_e0 | w / ln(L) | log10(L_base / L)\n");
    for (u64 L : periods) {
        auto ps = primesDiv2powLMinus1(L, 20000);
        int bestW = 0, bestE0 = 0;
        for (int w = 4; w <= 300; ++w) {
            bool found = false;
            for (int e0 = 0; e0 < (int)L; ++e0) {
                if (isLemoineCovered(w, e0, ps)) {
                    bestW = w;
                    bestE0 = e0;
                    found = true;
                    break;
                }
            }
            if (!found && w > bestW + 20) break;
        }
        if (bestW > 0) {
            double gainLog10 = log10BaselineL(bestW) - std::log10((double)L);
            std::printf("  %3llu | %7zu | %5d | %7d | %9.2f | %17.2f\n",
                        (unsigned long long)L, ps.size(), bestW, bestE0,
                        (double)bestW / std::log((double)L), gainLog10);
        } else {
            std::printf("  %3llu | %7zu |     - |       - |         - |                 -\n",
                        (unsigned long long)L, ps.size());
        }
    }

    // Construct and verify concrete 64-bit zero-carry Lemoine exceptions for L = 4 and L = 8.
    std::printf("\nConcrete 64-bit Dual-Residue Lemoine Exceptions (verified via 64-bit MR):\n");
    struct Concrete { u64 L; int w; int e0; };
    Concrete cases[] = {
        {4, 8, 3},
        {6, 9, 0},
        {8, 12, 2},
    };
    u64 mrViol = 0;
    for (const auto& c : cases) {
        auto ps = primesDiv2powLMinus1(c.L, 20000);
        int bestE0 = -1;
        for (int e0 = 0; e0 < (int)c.L; ++e0) {
            if (isLemoineCovered(c.w, e0, ps)) { bestE0 = e0; break; }
        }
        if (bestE0 < 0) continue;
        u64 maxL = ps.back();
        int firstExp = bestE0;
        while (firstExp < 4 || (1ULL << (firstExp - 1)) <= maxL) firstExp += (int)c.L;
        int topExp = firstExp + (c.w - 2) * (int)c.L;
        if (topExp >= 63) {
            std::printf("  L=%llu w=%d e0=%d: topExp=%d (>=63, skipped)\n",
                        (unsigned long long)c.L, c.w, bestE0, topExp);
            continue;
        }
        u64 M = 2ULL;
        for (int i = 0; i < c.w - 1; ++i) M |= (1ULL << (firstExp + i * (int)c.L));
        u64 n = M + 1ULL;
        // Verify ALL proper non-empty submasks via deterministic 64-bit MR.
        u64 Mhi = M ^ 2ULL;
        u64 checked = 0, hits = 0;
        for (u64 s = Mhi; s; s = (s - 1ULL) & Mhi) {
            if (s == Mhi) continue;
            ++checked;
            u64 q = 1ULL | (s >> 1);
            u64 p = 1ULL | (Mhi ^ s);
            if (isPrime64(q) && isPrime64(p)) ++hits;
        }
        mrViol += hits;
        std::printf("  L=%llu w=%d e0=%d: n = %llu (0x%llX, %d bits, %llu submasks checked, %llu hits)\n",
                    (unsigned long long)c.L, c.w, bestE0,
                    (unsigned long long)n, (unsigned long long)n, topExp + 1,
                    (unsigned long long)checked, (unsigned long long)hits);
    }

    auto t1 = std::chrono::steady_clock::now();
    std::printf("\nTotal MR hits (must be 0): %llu | Done in %.2f s.\n",
                (unsigned long long)mrViol, std::chrono::duration<double>(t1 - t0).count());
    return (mrViol == 0) ? 0 : 1;
}
