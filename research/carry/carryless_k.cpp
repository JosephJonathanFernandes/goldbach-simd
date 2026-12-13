// carryless_k.cpp - Exact Census of Carryless k-Almost Primes (p_1 * p_2 * ... * p_k = clmul(...))
//
// An odd composite n = p_1 * p_2 * ... * p_k (3 <= p_1 <= ... <= p_k, k >= 2) is "carryless"
// (polynomial-like over F_2[x]) iff binary multiplication generates zero carries at every step:
//   pop(p_1 * p_2 * ... * p_k) == pop(p_1) * pop(p_2) * ... * pop(p_k).
// Since pop(A * B) <= pop(A) * pop(B) always, pruning whenever pop(prod * p) != pop(prod) * pop(p)
// is 100% exact and allows an instantaneous DFS census of all k >= 2 up to N = 10^8 (and k >= 3 to 5*10^8).
//
// Build: g++ -O3 -march=native -std=c++14 -Wall -Wno-format carryless_k.cpp -o carryless_k
// Usage: carryless_k [N=1e8]

#define __USE_MINGW_ANSI_STDIO 1
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

typedef uint64_t u64;
typedef uint32_t u32;

static std::vector<u32> gPrimes;
static std::vector<uint8_t> gPop;

static void sieveOdd(u64 lim) {
    std::vector<u64> odd(lim / 128 + 2, ~0ULL);
    odd[0] &= ~1ULL;
    u64* B = odd.data();
    for (u64 p = 3; p * p <= lim; p += 2)
        if ((B[(p >> 1) >> 6] >> ((p >> 1) & 63)) & 1ULL)
            for (u64 m = p * p; m <= lim; m += 2 * p)
                B[(m >> 1) >> 6] &= ~(1ULL << ((m >> 1) & 63));
    for (u64 x = 3; x <= lim; x += 2) {
        if ((B[(x >> 1) >> 6] >> ((x >> 1) & 63)) & 1ULL) {
            gPrimes.push_back((u32)x);
            gPop.push_back((uint8_t)__builtin_popcountll(x));
        }
    }
}

struct Hit {
    u64 n;
    int k, pop;
    std::vector<u32> fac;
};

static u64 gN;
static u64 gCnt[10] = {0};
static int gMaxPop[10] = {0};
static Hit gBestPop[10];
static std::vector<Hit> gExamples[10];
static std::vector<u32> gCurFac;

static void dfs(size_t startIdx, u64 prod, int prodPop, int k) {
    const size_t nP = gPrimes.size();
    const u32* P = gPrimes.data();
    const uint8_t* PP = gPop.data();
    const u64 maxP = gN / prod;
    if (startIdx >= nP || P[startIdx] > maxP) return;

    // Upper bound index for P[i] <= maxP
    size_t iEnd = std::upper_bound(P + startIdx, P + nP, (u32)std::min<u64>(maxP, 0xFFFFFFFFULL)) - P;
    for (size_t i = startIdx; i < iEnd; ++i) {
        const u64 p = P[i];
        const u64 np = prod * p;
        const int targetPop = prodPop * (int)PP[i];
        if (__builtin_popcountll(np) == targetPop) {
            const int nk = k + 1;
            gCurFac.push_back((u32)p);
            if (nk >= 2 && nk < 10) {
                ++gCnt[nk];
                if (targetPop > gMaxPop[nk] || (targetPop == gMaxPop[nk] && np < gBestPop[nk].n)) {
                    gMaxPop[nk] = targetPop;
                    gBestPop[nk] = {np, nk, targetPop, gCurFac};
                }
                if (nk >= 3) {
                    gExamples[nk].push_back({np, nk, targetPop, gCurFac});
                }
            }
            // Recurse for nk + 1 if np * p <= gN
            if (np <= gN / p) dfs(i, np, targetPop, nk);
            gCurFac.pop_back();
        }
    }
}

int main(int argc, char** argv) {
    using Clock = std::chrono::steady_clock;
    auto t0 = Clock::now();
    gN = argc > 1 ? (u64)std::llround(std::strtod(argv[1], nullptr)) : 100000000ULL;
    sieveOdd(gN / 3 + 2);
    double tSieve = std::chrono::duration<double>(Clock::now() - t0).count();

    // Start DFS at depth 1 (every odd prime p <= sqrt(N))
    const size_t nP = gPrimes.size();
    for (size_t i = 0; i < nP; ++i) {
        u64 p = gPrimes[i];
        if (p * p > gN) break;
        gCurFac.push_back((u32)p);
        dfs(i, p, (int)gPop[i], 1);
        gCurFac.pop_back();
    }
    double secs = std::chrono::duration<double>(Clock::now() - t0).count();

    std::printf("=== Carryless k-Almost Primes (p_1...p_k = clmul) | N = %llu | sieve %.2f s | total %.3f s ===\n",
                (unsigned long long)gN, tSieve, secs);
    for (int k = 2; k < 10; ++k) {
        if (!gCnt[k]) continue;
        std::printf("  k = %d : %8llu hits | max pop = %2d at n = %llu (",
                    k, (unsigned long long)gCnt[k], gMaxPop[k], (unsigned long long)gBestPop[k].n);
        for (size_t j = 0; j < gBestPop[k].fac.size(); ++j)
            std::printf("%s%u", j ? " * " : "", gBestPop[k].fac[j]);
        std::printf(")\n");
        if (k >= 3) {
            std::sort(gExamples[k].begin(), gExamples[k].end(),
                      [](const Hit& a, const Hit& b) { return a.n < b.n; });
            std::printf("    first %zu hits (k=%d):", std::min<size_t>(gExamples[k].size(), 15), k);
            for (size_t j = 0; j < gExamples[k].size() && j < 15; ++j) {
                std::printf(" %llu(", (unsigned long long)gExamples[k][j].n);
                for (size_t m = 0; m < gExamples[k][j].fac.size(); ++m)
                    std::printf("%s%u", m ? "*" : "", gExamples[k][j].fac[m]);
                std::printf(")");
            }
            std::printf("\n");
        }
    }
    return 0;
}
