// carry_goldbach_4th_powers.cpp - Carry-Optimal p + q^4 (Mod-32 Bit-4 Locking Theorem)
//                                 & Zero-Carry p + k^4 (odd prime + even 4th power).
//
// Proved Mod-32 Bit-4 Locking Theorem (Part A: n = p + q^4, (p - 1) & (q^4 - 1) == 0):
//   For every odd prime q, q^4 - 1 == 0 (mod 16), and bit 4 of (q^4 - 1) is 1 iff
//   q == 3, 5 (mod 8) and 0 iff q == 1, 7 (mod 8). Hence whenever ((n - 2) & 16) == 0,
//   NO odd prime q == 3, 5 (mod 8) can occur.
//
// Part B (n = p + k^4, odd prime p >= 3, even k >= 2, p & k^4 == 0):
//   k == 2 (mod 4) has bit 4 of k^4 equal to 1, while k == 0 (mod 4) has 256 | k^4.
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/variants/carry_goldbach_4th_powers.cpp -o build/carry_goldbach_4th_powers
// Usage: build/carry_goldbach_4th_powers [N=1e8]

#define __USE_MINGW_ANSI_STDIO 1
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include "sieve.hpp"

typedef uint64_t u64;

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

static inline u64 pow4(u64 x) {
    u64 x2 = x * x;
    return x2 * x2;
}

int main(int argc, char** argv) {
    u64 N = (argc > 1) ? (u64)std::strtod(argv[1], nullptr) : 100000000ULL;
    N = std::max<u64>(N, 50000ULL);
    if (N & 1ULL) --N;

    auto t0 = std::chrono::steady_clock::now();
    std::vector<u64> oddSieve;
    gb::build_odd_bitset(N, oddSieve);
    std::vector<u64> oddPrimes;
    for (u64 p = 3; p <= N; p += 2) {
        if (gb::is_odd_prime(oddSieve.data(), p)) oddPrimes.push_back(p);
    }

    // Collect odd prime q with q^4 <= N - 3, and even k >= 2 with k^4 <= N - 3.
    std::vector<u64> qList, q4List;
    for (u64 q : oddPrimes) {
        if (q > 10000ULL) break;
        u64 q4 = pow4(q);
        if (q4 + 3ULL > N) break;
        qList.push_back(q);
        q4List.push_back(q4);
    }
    std::vector<u64> kList, k4List;
    for (u64 k = 2; k <= 10000ULL; k += 2) {
        u64 k4 = pow4(k);
        if (k4 + 3ULL > N) break;
        kList.push_back(k);
        k4List.push_back(k4);
    }
    auto t1 = std::chrono::steady_clock::now();

    size_t halfSz = (size_t)(N >> 1) + 2;
    std::vector<uint8_t> hitA(halfSz, 0), hitB(halfSz, 0);
    u64 lockViol = 0;

    // Part A: n = p + q^4 (even).
    for (size_t i = 0; i < qList.size(); ++i) {
        u64 q = qList[i], q4 = q4List[i];
        u64 mq = q4 - 1ULL;
        u64 maxP = N - q4;
        u64 q8 = q & 7ULL;
        for (u64 p : oddPrimes) {
            if (p > maxP) break;
            if (((p - 1ULL) & mq) == 0) {
                u64 n = p + q4;
                hitA[n >> 1] = 1;
                if (((n - 2ULL) & 16ULL) == 0 && (q8 == 3 || q8 == 5)) ++lockViol;
            }
        }
    }

    // Part B: n = p + k^4 (odd).
    for (size_t i = 0; i < kList.size(); ++i) {
        u64 k4 = k4List[i];
        u64 maxP = N - k4;
        for (u64 p : oddPrimes) {
            if (p > maxP) break;
            if ((p & k4) == 0) {
                u64 n = p + k4;
                hitB[n >> 1] = 1;
            }
        }
    }

    // Built-in brute-force ripple-carry verification on [6, 50000].
    u64 bfLim = std::min<u64>(N, 50000ULL);
    u64 bfMismatchA = 0, bfMismatchB = 0;
    for (u64 n = 6; n <= bfLim; n += 2) {
        int v2 = __builtin_ctzll(n);
        bool bf = false;
        for (size_t i = 0; i < q4List.size(); ++i) {
            if (q4List[i] + 3ULL > n) break;
            u64 p = n - q4List[i];
            if (p >= 3 && (p & 1ULL) && gb::is_odd_prime(oddSieve.data(), p)) {
                if (rippleCarries(p, q4List[i]) == v2) { bf = true; break; }
            }
        }
        if (bf != (hitA[n >> 1] != 0)) ++bfMismatchA;
    }
    for (u64 n = 19; n <= bfLim; n += 2) {
        bool bf = false;
        for (size_t i = 0; i < k4List.size(); ++i) {
            if (k4List[i] + 3ULL > n) break;
            u64 p = n - k4List[i];
            if (p >= 3 && (p & 1ULL) && gb::is_odd_prime(oddSieve.data(), p)) {
                if (rippleCarries(p, k4List[i]) == 0) { bf = true; break; }
            }
        }
        if (bf != (hitB[n >> 1] != 0)) ++bfMismatchB;
    }

    u64 totA = 0, okA = 0, totA0 = 0, okA0 = 0, totA1 = 0, okA1 = 0;
    std::vector<u64> firstA;
    for (u64 n = 6; n <= N; n += 2) {
        ++totA;
        bool b4 = (((n - 2ULL) & 16ULL) != 0);
        if (b4) ++totA1; else ++totA0;
        if (hitA[n >> 1]) {
            ++okA;
            if (b4) ++okA1; else ++okA0;
            if (firstA.size() < 10) firstA.push_back(n);
        }
    }

    u64 totB = 0, okB = 0, totB0 = 0, okB0 = 0, totB1 = 0, okB1 = 0;
    std::vector<u64> firstB;
    for (u64 n = 19; n <= N; n += 2) {
        ++totB;
        bool b4 = ((n & 16ULL) != 0);
        if (b4) ++totB1; else ++totB0;
        if (hitB[n >> 1]) {
            ++okB;
            if (b4) ++okB1; else ++okB0;
            if (firstB.size() < 10) firstB.push_back(n);
        }
    }
    auto t2 = std::chrono::steady_clock::now();

    std::printf("Carry-Optimal p + q^4 & Zero-Carry p + k^4 (N = %llu)\n", (unsigned long long)N);
    std::printf("Sieve: %.2f s | Mark+Census: %.2f s | Lock viol: %llu | BF mismatches [..%llu]: A=%llu B=%llu\n\n",
                std::chrono::duration<double>(t1 - t0).count(),
                std::chrono::duration<double>(t2 - t1).count(),
                (unsigned long long)lockViol, (unsigned long long)bfLim,
                (unsigned long long)bfMismatchA, (unsigned long long)bfMismatchB);

    std::printf("Part A: Carry-optimal n = p + q^4 (%zu odd primes q <= %llu, even n in [6, N]):\n",
                qList.size(), (unsigned long long)qList.back());
    std::printf("  Overall          : %10llu / %10llu (%.5f%%)\n",
                (unsigned long long)okA, (unsigned long long)totA, 100.0 * (double)okA / (double)totA);
    std::printf("  (n-2) & 16 == 0  : %10llu / %10llu (%.5f%%)  [q in {1,7} mod 8 only]\n",
                (unsigned long long)okA0, (unsigned long long)totA0, 100.0 * (double)okA0 / (double)totA0);
    std::printf("  (n-2) & 16 != 0  : %10llu / %10llu (%.5f%%)\n",
                (unsigned long long)okA1, (unsigned long long)totA1, 100.0 * (double)okA1 / (double)totA1);
    std::printf("  First 10 hits    : ");
    for (size_t i = 0; i < firstA.size(); ++i) std::printf("%llu%s", (unsigned long long)firstA[i], (i + 1 < firstA.size()) ? ", " : "\n\n");

    std::printf("Part B: Zero-carry n = p + k^4 (%zu even k <= %llu, odd n in [19, N]):\n",
                kList.size(), (unsigned long long)kList.back());
    std::printf("  Overall          : %10llu / %10llu (%.5f%%)\n",
                (unsigned long long)okB, (unsigned long long)totB, 100.0 * (double)okB / (double)totB);
    std::printf("  n & 16 == 0      : %10llu / %10llu (%.5f%%)\n",
                (unsigned long long)okB0, (unsigned long long)totB0, 100.0 * (double)okB0 / (double)totB0);
    std::printf("  n & 16 != 0      : %10llu / %10llu (%.5f%%)\n",
                (unsigned long long)okB1, (unsigned long long)totB1, 100.0 * (double)okB1 / (double)totB1);
    std::printf("  First 10 hits    : ");
    for (size_t i = 0; i < firstB.size(); ++i) std::printf("%llu%s", (unsigned long long)firstB[i], (i + 1 < firstB.size()) ? ", " : "\n");

    return (lockViol == 0 && bfMismatchA == 0 && bfMismatchB == 0) ? 0 : 1;
}
