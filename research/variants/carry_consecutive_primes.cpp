// carry_consecutive_primes.cpp - Bertrand-Boundary Theorem for Carry-Optimal Consecutive Primes.
//
// Exact Theorem (Bertrand-Boundary Theorem):
//   Two consecutive odd primes p_k < p_{k+1} form a carry-optimal Goldbach pair
//   (i.e. (p_k - 1) & (p_{k+1} - 1) == 0) ONLY IF there exists m >= 2 such that
//     p_k < 2^m < p_{k+1}   (straddling a power of 2).
//   Writing p_k = 2^m - delta1 and p_{k+1} = 2^m + delta2 (both delta1, delta2 odd),
//   (p_k - 1) & (p_{k+1} - 1) == 0  iff  ((delta2 - 1) & ~delta1) == 0.
//   In particular, every Fermat prime 2^m + 1 (delta2 = 1) automatically yields a hit!
//
// This program:
//   1. Exhaustively verifies the theorem over ALL consecutive odd prime pairs <= N (default 10^8).
//   2. Exhaustively finds EVERY carry-optimal consecutive prime pair up to 2^62 (~4.61e18)
//      using deterministic 64-bit Miller-Rabin (portable without __int128).
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Wno-format -Iinclude research/variants/carry_consecutive_primes.cpp -o build/carry_consecutive_primes
// Usage: build/carry_consecutive_primes [N_sieve=1e8]

#define __USE_MINGW_ANSI_STDIO 1
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include "sieve.hpp"

typedef uint64_t u64;

static inline u64 mulmod64(u64 a, u64 b, u64 mod) {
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

static inline u64 powmod64(u64 base, u64 exp, u64 mod) {
    u64 res = 1 % mod;
    base %= mod;
    while (exp) {
        if (exp & 1ULL) res = mulmod64(res, base, mod);
        base = mulmod64(base, base, mod);
        exp >>= 1;
    }
    return res;
}

// Deterministic Miller-Rabin for all 64-bit unsigned integers (Sinclair 2011 bases).
static bool isPrime64(u64 n) {
    if (n < 2) return false;
    static const u64 small[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    for (u64 p : small) {
        if (n == p) return true;
        if (n % p == 0) return false;
    }
    u64 d = n - 1;
    int s = 0;
    while ((d & 1ULL) == 0) {
        d >>= 1;
        ++s;
    }
    static const u64 bases[] = {2, 325, 9375, 28178, 450775, 9780504, 1795265022};
    for (u64 a : bases) {
        if (a % n == 0) continue;
        u64 x = powmod64(a, d, n);
        if (x == 1 || x == n - 1) continue;
        bool composite = true;
        for (int r = 1; r < s; ++r) {
            x = mulmod64(x, x, n);
            if (x == n - 1) {
                composite = false;
                break;
            }
        }
        if (composite) return false;
    }
    return true;
}

int main(int argc, char** argv) {
    u64 N = (argc > 1) ? (u64)std::strtod(argv[1], nullptr) : 100000000ULL;
    if (N < 10000ULL) N = 10000ULL;

    auto t0 = std::chrono::steady_clock::now();
    std::vector<u64> odd;
    gb::build_odd_bitset(N, odd);
    const u64* B = odd.data();

    // Part 1: Exhaustive sieve verification of Bertrand-Boundary Theorem over all odd primes <= N.
    u64 totalPairs = 0, sieveHits = 0, nonBoundaryHits = 0;
    u64 prevP = 3;
    for (u64 p = 5; p <= N; p += 2) {
        if (!gb::is_odd_prime(B, p)) continue;
        ++totalPairs;
        if (((prevP - 1) & (p - 1)) == 0) {
            ++sieveHits;
            // Check whether prevP and p straddle a power of 2.
            int msbPrev = 63 - __builtin_clzll(prevP);
            int msbCur = 63 - __builtin_clzll(p);
            if (msbPrev == msbCur) ++nonBoundaryHits;
        }
        prevP = p;
    }
    auto t1 = std::chrono::steady_clock::now();

    // Part 2: Exhaustive search across ALL dyadic boundaries 2^m for m = 2..62 (up to 4.61e18!).
    std::printf("Bertrand-Boundary Theorem for Carry-Optimal Consecutive Primes\n");
    std::printf("Exhaustive sieve check <= %llu: %llu consecutive odd pairs, %llu hits, %llu non-boundary violations (%.2f s)\n\n",
                (unsigned long long)N, (unsigned long long)totalPairs,
                (unsigned long long)sieveHits, (unsigned long long)nonBoundaryHits,
                std::chrono::duration<double>(t1 - t0).count());

    std::printf("ALL carry-optimal consecutive prime pairs (p_k, p_{k+1}) up to 2^62 (~4.61e18):\n");
    std::printf("   m |                p_k (2^m - d1) |            p_{k+1} (2^m + d2) |  d1 |  d2 | note\n");
    u64 totalUpTo62 = 0;
    for (int m = 2; m <= 62; ++m) {
        u64 pow2 = 1ULL << m;
        u64 pLo = pow2 - 1;
        while (!isPrime64(pLo)) pLo -= 2;
        u64 pHi = pow2 + 1;
        while (!isPrime64(pHi)) pHi += 2;
        u64 d1 = pow2 - pLo;
        u64 d2 = pHi - pow2;
        if (((pLo - 1) & (pHi - 1)) == 0) {
            ++totalUpTo62;
            const char* note = (d2 == 1) ? "Fermat prime 2^m+1" : "non-Fermat submask";
            std::printf("  %2d | %27llu | %27llu | %3llu | %3llu | %s\n",
                        m, (unsigned long long)pLo, (unsigned long long)pHi,
                        (unsigned long long)d1, (unsigned long long)d2, note);
        }
    }
    auto t2 = std::chrono::steady_clock::now();
    std::printf("\nTotal carry-optimal consecutive prime pairs up to 2^62: %llu (MR scan: %.3f s)\n",
                (unsigned long long)totalUpTo62, std::chrono::duration<double>(t2 - t1).count());
    return (nonBoundaryHits == 0) ? 0 : 1;
}
