// carry_binary_palindromes.cpp - Binary-Palindromic Carry-Optimal Goldbach,
//                                Even-Length Obstruction & Mirror-Bit Zero Law.
//
// Proved Theorems:
//   1. Even-Length Obstruction: Every binary palindrome of even bit-length 2k is divisible by 3,
//      so p = 3 (11_2) is the UNIQUE even-bit-length binary palindromic prime.
//   2. Mirror-Bit Zero Law: Every carry-optimal pair (p, q) of binary palindromic primes with
//      p < q satisfies bitlen(p) < bitlen(q) AND bit (bitlen(q) - bitlen(p)) of q is 0.
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/variants/carry_binary_palindromes.cpp -o build/carry_binary_palindromes
// Usage: build/carry_binary_palindromes [N=1e7]

#define __USE_MINGW_ANSI_STDIO 1
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include "sieve.hpp"

typedef uint64_t u64;

static inline int bitLen(u64 x) {
    return (x == 0) ? 0 : (64 - __builtin_clzll(x));
}

static inline bool isBinPal(u64 x) {
    if (x == 0) return true;
    u64 orig = x, rev = 0;
    while (x) {
        rev = (rev << 1) | (x & 1ULL);
        x >>= 1;
    }
    return rev == orig;
}

static int rippleCarries(u64 a, u64 b) {
    int carries = 0;
    u64 c = 0;
    while (a || b || c) {
        u64 s = (a & 1ULL) + (b & 1ULL) + c;
        c = s >> 1;
        if (c) ++carries;
        a >>= 1;
        b >>= 1;
    }
    return carries;
}

int main(int argc, char** argv) {
    u64 N = (argc > 1) ? (u64)std::strtod(argv[1], nullptr) : 10000000ULL;
    N = std::max<u64>(N, 10000ULL);

    auto t0 = std::chrono::steady_clock::now();
    std::vector<u64> oddSieve;
    gb::build_odd_bitset(N, oddSieve);

    std::vector<u64> palPrimes;
    std::vector<u64> allOddPrimes;
    u64 thm1Viol = 0;
    for (u64 p = 3; p <= N; p += 2) {
        if (!gb::is_odd_prime(oddSieve.data(), p)) continue;
        allOddPrimes.push_back(p);
        if (isBinPal(p)) {
            palPrimes.push_back(p);
            int L = bitLen(p);
            if ((L & 1) == 0 && p != 3) ++thm1Viol;
        }
    }
    auto t1 = std::chrono::steady_clock::now();

    // Part A: p_pal + q_pal (both binary palindromic primes <= N, sum <= N).
    size_t halfSz = (size_t)(N >> 1) + 2;
    std::vector<uint8_t> ordPP(halfSz, 0), coPP(halfSz, 0);
    u64 totalPairsPP = 0, coPairsPP = 0, thm2Viol = 0;
    for (size_t i = 0; i < palPrimes.size(); ++i) {
        u64 p = palPrimes[i];
        int lp = bitLen(p);
        for (size_t j = i; j < palPrimes.size(); ++j) {
            u64 q = palPrimes[j];
            u64 s = p + q;
            if (s > N) break;
            ++totalPairsPP;
            ordPP[s >> 1] = 1;
            if (((p - 1ULL) & (q - 1ULL)) == 0) {
                ++coPairsPP;
                coPP[s >> 1] = 1;
                if (p == q) {
                    ++thm2Viol;
                } else {
                    int lq = bitLen(q);
                    if (lp >= lq || ((q >> (lq - lp)) & 1ULL) != 0) ++thm2Viol;
                }
            }
        }
    }
    u64 distinctOrdPP = 0, distinctCoPP = 0;
    std::vector<u64> firstCoPP;
    for (u64 n = 6; n <= N; n += 2) {
        if (ordPP[n >> 1]) ++distinctOrdPP;
        if (coPP[n >> 1]) {
            ++distinctCoPP;
            if (firstCoPP.size() < 15) firstCoPP.push_back(n);
        }
    }

    // Part B: p_pal + q (binary palindromic prime + any odd prime, carry-optimal).
    std::vector<uint8_t> hitPQ(halfSz, 0);
    for (u64 p : palPrimes) {
        u64 mp = p - 1ULL;
        u64 maxQ = N - p;
        for (u64 q : allOddPrimes) {
            if (q > maxQ) break;
            if ((mp & (q - 1ULL)) == 0) {
                hitPQ[(p + q) >> 1] = 1;
            }
        }
    }

    // Built-in brute-force ripple-carry verification on [6, 20000].
    u64 bfLim = std::min<u64>(N, 20000ULL);
    u64 bfMismatch = 0;
    for (u64 n = 6; n <= bfLim; n += 2) {
        int v2 = __builtin_ctzll(n);
        bool bf = false;
        for (u64 p : palPrimes) {
            if (p + 3ULL > n) break;
            u64 q = n - p;
            if (q >= 3 && (q & 1ULL) && gb::is_odd_prime(oddSieve.data(), q)) {
                if (rippleCarries(p, q) == v2) { bf = true; break; }
            }
        }
        if (bf != (hitPQ[n >> 1] != 0)) ++bfMismatch;
    }

    u64 totEvens = 0, okPQ = 0, firstPQ = 0, lastPQ = 0;
    u64 totW[32] = {0}, okW[32] = {0};
    for (u64 n = 6; n <= N; n += 2) {
        int w = __builtin_popcountll(n - 2ULL);
        ++totEvens;
        ++totW[w];
        if (hitPQ[n >> 1]) {
            ++okPQ;
            ++okW[w];
            if (!firstPQ) firstPQ = n;
            lastPQ = n;
        }
    }
    auto t2 = std::chrono::steady_clock::now();

    std::printf("Binary-Palindromic Carry-Optimal Goldbach (N = %llu)\n", (unsigned long long)N);
    std::printf("Sieve+Pal: %.2f s | Census: %.2f s | Thm1 viol: %llu | Thm2 viol: %llu | BF mismatches [6,%llu]: %llu\n\n",
                std::chrono::duration<double>(t1 - t0).count(),
                std::chrono::duration<double>(t2 - t1).count(),
                (unsigned long long)thm1Viol, (unsigned long long)thm2Viol,
                (unsigned long long)bfLim, (unsigned long long)bfMismatch);

    std::printf("Odd binary palindromic primes <= N: %zu (first 12: ", palPrimes.size());
    for (size_t i = 0; i < palPrimes.size() && i < 12; ++i) {
        std::printf("%llu%s", (unsigned long long)palPrimes[i], (i + 1 < 12 && i + 1 < palPrimes.size()) ? ", " : ")\n\n");
    }

    std::printf("Part A: p_pal + q_pal (n <= N):\n");
    std::printf("  Pairs (p <= q) : total = %llu | carry-optimal = %llu (%.5f%%)\n",
                (unsigned long long)totalPairsPP, (unsigned long long)coPairsPP,
                (totalPairsPP > 0) ? (100.0 * (double)coPairsPP / (double)totalPairsPP) : 0.0);
    std::printf("  Distinct evens : ord   = %llu | carry-optimal = %llu (%.5f%%)\n",
                (unsigned long long)distinctOrdPP, (unsigned long long)distinctCoPP,
                (distinctOrdPP > 0) ? (100.0 * (double)distinctCoPP / (double)distinctOrdPP) : 0.0);
    std::printf("  First 15 carry-optimal p_pal+q_pal evens: ");
    for (size_t i = 0; i < firstCoPP.size(); ++i) {
        std::printf("%llu%s", (unsigned long long)firstCoPP[i], (i + 1 < firstCoPP.size()) ? ", " : "\n\n");
    }

    std::printf("Part B: p_pal + q (carry-optimal, even n in [6, N]):\n");
    std::printf("  Hits: %llu / %llu (%.5f%%) | first = %llu | last = %llu\n",
                (unsigned long long)okPQ, (unsigned long long)totEvens,
                100.0 * (double)okPQ / (double)totEvens,
                (unsigned long long)firstPQ, (unsigned long long)lastPQ);
    std::printf("  By weight w = popcount(n - 2):\n");
    std::printf("   w |       total |        hits |   hit rate\n");
    for (int w = 1; w <= 22; ++w) {
        if (!totW[w]) continue;
        std::printf("  %2d | %11llu | %11llu | %9.5f%%\n",
                    w, (unsigned long long)totW[w], (unsigned long long)okW[w],
                    100.0 * (double)okW[w] / (double)totW[w]);
    }
    return (thm1Viol == 0 && thm2Viol == 0 && bfMismatch == 0) ? 0 : 1;
}
