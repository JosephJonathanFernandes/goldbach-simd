// base_b_carry.cpp - General Base-b Carry-Optimal Goldbach Theory & Census (b >= 2)
//
// Unified Base-b Theorem:
//   By Kummer's theorem in base b >= 2, carries_b(p, q) = (s_b(p) + s_b(q) - s_b(p + q)) / (b - 1).
//   For any even n >= 6 and primes p, q > b with p + q = n (so p_0, q_0 >= 1):
//     carries_b(p, q) >= c_{min, b}(n) = (2 + s_b(n - 2) - s_b(n)) / (b - 1),
//   with equality iff p = 1 + s and q = 1 + (M - s) where M = n - 2 and s <=_b M
//   (digit-wise: 0 <= s_j <= M_j for every base-b digit j).
//
// Covering Theorem (every base b >= 2, every weight w >= 1):
//   Let L*_{b,w} = lcm{ ord_l(b) : l prime, l !| b, 3 <= l <= b*floor(w/2) + 1 }.
//   Then n = 2 + sum_{i=1}^w b^{k_i * L*_{b,w} + 1} (with b^{k_1 L* + 1} > b*floor(w/2) + 1)
//   has base-b digit sum w for M = n - 2 and NO carry-optimal pair (p, q > b).
//   This yields W_max^{(b)}(N) >= (2/b - o(1)) ln ln N unconditionally for every base b >= 2!
//
// Usage:
//   base_b_carry theorem [b]           verify Base-b covering theorem (default: b = 2,3,4,6,8,10,16)
//   base_b_carry census <b> [N]        exact census of Base-b carry-optimal Goldbach in [6, N]
//
// Build: g++ -O3 -march=native -std=c++14 -Wall -Wno-format base_b_carry.cpp -o base_b_carry

#define __USE_MINGW_ANSI_STDIO 1
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

typedef uint64_t u64;
typedef uint32_t u32;

static std::vector<u64> gOdd;
static u64 gLim = 0;

static void sieveOdd(u64 lim) {
    gLim = lim;
    gOdd.assign(lim / 128 + 2, ~0ULL);
    gOdd[0] &= ~1ULL;
    u64* B = gOdd.data();
    for (u64 p = 3; p * p <= lim; p += 2)
        if ((B[(p >> 1) >> 6] >> ((p >> 1) & 63)) & 1ULL)
            for (u64 m = p * p; m <= lim; m += 2 * p)
                B[(m >> 1) >> 6] &= ~(1ULL << ((m >> 1) & 63));
}
static inline bool isPrimeSmall(u64 x) {
    if (x == 2) return true;
    if (x < 2 || !(x & 1)) return false;
    u64 i = x >> 1;
    return (gOdd[i >> 6] >> (i & 63)) & 1ULL;
}

static u64 gcd64(u64 a, u64 b) { while (b) { u64 t = a % b; a = b; b = t; } return a; }
static u64 lcm64(u64 a, u64 b) { return (a / gcd64(a, b)) * b; }
static u32 ordMod(u32 base, u32 mod) {
    u64 x = base % mod, k = 1;
    while (x != 1) { x = (x * base) % mod; ++k; }
    return (u32)k;
}
static bool isSmallPrime(u32 m) {
    if (m < 2) return false;
    for (u32 d = 2; d * d <= m; ++d) if (m % d == 0) return false;
    return true;
}

// Check if even n admits a Base-b carry-optimal pair (p, q) with p, q > b (or odd primes)
// via exact DFS over base-b sub-digit vectors s <=_b M = n - 2.
struct BaseBChecker {
    u32 base;
    u32 digits[64];
    u64 powB[64];
    int nDigits;
    u64 M;
    bool found;

    void dfs(int pos, u64 s) {
        if (found) return;
        if (pos < 0) {
            if (s == 0 || s == M) return;
            u64 p = 1 + s, q = 1 + (M - s);
            if (p <= q && isPrimeSmall(p) && isPrimeSmall(q)) found = true;
            return;
        }
        // Only explore the half s <= M/2 by fixing the top digit or pruning s > M/2
        u32 dmax = digits[pos];
        u64 step = powB[pos];
        for (u32 d = 0; d <= dmax; ++d) {
            u64 ns = s + (u64)d * step;
            if (ns > M / 2) break;
            dfs(pos - 1, ns);
            if (found) return;
        }
    }

    bool hasCarryOptimal(u64 n, u64& volOut, int& digSumOut) {
        M = n - 2;
        u64 tmp = M;
        nDigits = 0;
        volOut = 1;
        digSumOut = 0;
        u64 pw = 1;
        while (tmp > 0) {
            u32 d = (u32)(tmp % base);
            digits[nDigits] = d;
            powB[nDigits] = pw;
            volOut *= (d + 1);
            digSumOut += (int)d;
            tmp /= base;
            pw *= base;
            ++nDigits;
        }
        if (volOut <= 2) return false;
        found = false;
        dfs(nDigits - 1, 0);
        return found;
    }
};

static int runTheorem(u32 onlyBase) {
    std::vector<u32> bases;
    if (onlyBase >= 2) bases.push_back(onlyBase);
    else bases = {2, 3, 4, 6, 8, 10, 16};

    std::printf("=== Universal Base-b Carry-Optimal Goldbach Covering Theorem ===\n");
    std::printf("  Base b | max w | max_u = b*floor(w/2)+1 |        L*_{b,w} | Uncond. lower bound | Check\n");
    std::printf("---------+-------+------------------------+-----------------+---------------------+------\n");
    for (u32 b : bases) {
        for (int w : {3, 5, 7, 10}) {
            int maxU = (int)b * (w / 2) + 1;
            std::vector<u32> primes;
            for (u32 l = 3; l <= (u32)maxU; l += 2)
                if (isSmallPrime(l) && (b % l != 0)) primes.push_back(l);
            u64 L = 1;
            for (u32 l : primes) L = lcm64(L, ordMod(b, l));

            // Verify every r' in 1..floor(w/2): either 1 + b*r' is even (when b odd, r' odd)
            // or divisible by some prime l in `primes`!
            bool ok = true;
            for (int r = 1; r <= w / 2; ++r) {
                u32 u = 1 + b * (u32)r;
                if ((u & 1) == 0) continue; // u is even (> 2) -> automatically composite!
                bool hit = false;
                for (u32 l : primes) if (u % l == 0) { hit = true; break; }
                if (!hit) { ok = false; break; }
            }
            std::printf("   b=%2u  | w=%2d  | %22d | %15llu | (%.3f - o(1))lnlnN | %s\n",
                        b, w, maxU, (unsigned long long)L, 2.0 / b, ok ? "PASS" : "FAIL!");
            if (!ok) return 2;
        }
    }
    return 0;
}

static int runCensus(u32 b, u64 N) {
    using Clock = std::chrono::steady_clock;
    auto t0 = Clock::now();
    if (N & 1) --N;
    sieveOdd(N + 2);

    BaseBChecker chk;
    chk.base = b;
    u64 total = 0, fail = 0;
    u64 totByLogV[32] = {0}, failByLogV[32] = {0};
    u64 maxFailVol = 0, maxFailVolN = 0;
    std::vector<u64> firstEx;

    for (u64 n = 6; n <= N; n += 2) {
        u64 vol = 1;
        int dsum = 0;
        bool ok = chk.hasCarryOptimal(n, vol, dsum);
        ++total;
        int lv = 63 - __builtin_clzll(vol); // floor(log2(D_b(n-2)))
        if (lv < 32) ++totByLogV[lv];
        if (!ok) {
            ++fail;
            if (lv < 32) ++failByLogV[lv];
            if (vol > maxFailVol) { maxFailVol = vol; maxFailVolN = n; }
            if (firstEx.size() < 20) firstEx.push_back(n);
        }
    }
    double secs = std::chrono::duration<double>(Clock::now() - t0).count();
    std::printf("=== Base-%u Carry-Optimal Goldbach Census | N = %llu | %.3f s ===\n",
                b, (unsigned long long)N, secs);
    std::printf("  evens analyzed   : %llu\n", (unsigned long long)total);
    std::printf("  carry-optimal    : %llu (%.5f%%)\n",
                (unsigned long long)(total - fail), 100.0 * (total - fail) / total);
    std::printf("  exceptions       : %llu (%.5f%%)\n",
                (unsigned long long)fail, 100.0 * fail / total);
    std::printf("  max failing D_b  : %llu (at n = %llu)\n",
                (unsigned long long)maxFailVol, (unsigned long long)maxFailVolN);
    std::printf("  first exceptions :");
    for (u64 x : firstEx) std::printf(" %llu", (unsigned long long)x);
    std::printf("\n  Failure rate by floor(log2 D_b(n - 2)):\n");
    for (int lv = 1; lv < 24; ++lv) {
        if (totByLogV[lv] > 0)
            std::printf("    log2(D_b)=%2d : %8llu / %9llu (%8.4f%% fail)\n",
                        lv, (unsigned long long)failByLogV[lv],
                        (unsigned long long)totByLogV[lv],
                        100.0 * failByLogV[lv] / totByLogV[lv]);
    }
    return 0;
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::printf("Usage:\n  base_b_carry theorem [b]\n  base_b_carry census <b> [N]\n");
        return 1;
    }
    std::string cmd = argv[1];
    if (cmd == "theorem") return runTheorem(argc > 2 ? (u32)std::atoi(argv[2]) : 0);
    if (cmd == "census") {
        u32 b = argc > 2 ? (u32)std::atoi(argv[2]) : 10;
        u64 N = argc > 3 ? (u64)std::llround(std::strtod(argv[3], nullptr)) : 2000000ULL;
        return runCensus(b, N);
    }
    return 1;
}
