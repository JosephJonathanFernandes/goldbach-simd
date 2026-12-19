// lemoine_2adic_carry.cpp - Exact 2-Adic Lemoine Carry Lower Bound Theorem &
//                           c_L*(n) in {0, 1, >= 2} Census to N = 10^8.
//
// For odd n >= 7, M = n - 1, r = v_2(n - 1) >= 1:
//   Exact Theorem (2-Adic Lemoine Carry Lower Bound):
//     For every odd n >= 7 with r = v_2(n - 1) >= 2:
//       c_L*(n) = min_{p + 2q = n} carries(p, 2q) >= r - 2,
//     with equality c_L*(n) = r - 2 iff n - 4 is prime (achieved uniquely by q = 2),
//     and otherwise c_L*(n) >= r - 1.
//   In particular:
//     - n == 1 (mod 16) (r >= 4): 100% unconditionally satisfy c_L*(n) >= 2!
//     - n == 9 (mod 16) (r == 3): c_L*(n) == 1 iff n - 4 is prime!
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Wno-format -Iinclude research/lemoine/lemoine_2adic_carry.cpp -o build/lemoine_2adic_carry
// Usage: build/lemoine_2adic_carry [N=1e8] [threads]

#define __USE_MINGW_ANSI_STDIO 1
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include "sieve.hpp"

typedef uint64_t u64;

#if defined(_WIN32) && defined(__GNUC__) && !defined(_GLIBCXX_HAS_GTHREADS)
#  define GB_WIN32_THREADS 1
#  define WIN32_LEAN_AND_MEAN
#  ifndef NOMINMAX
#    define NOMINMAX
#  endif
#  include <windows.h>
#else
#  include <thread>
#endif

namespace gb {
#ifdef GB_WIN32_THREADS
class Thread {
    HANDLE h_ = nullptr;
    struct Ctx { void (*fn)(void*); void* arg; };
    static DWORD WINAPI tramp(LPVOID p) { Ctx* c = (Ctx*)p; c->fn(c->arg); delete c; return 0; }
public:
    Thread(void (*fn)(void*), void* arg) { h_ = CreateThread(nullptr, 0, tramp, new Ctx{fn, arg}, 0, nullptr); }
    Thread(Thread&& o) noexcept : h_(o.h_) { o.h_ = nullptr; }
    void join() { if (h_) { WaitForSingleObject(h_, INFINITE); CloseHandle(h_); h_ = nullptr; } }
};
inline unsigned hardwareThreads() { SYSTEM_INFO si; GetSystemInfo(&si); return si.dwNumberOfProcessors; }
#else
class Thread {
    std::thread t_;
public:
    Thread(void (*fn)(void*), void* arg) : t_(fn, arg) {}
    void join() { t_.join(); }
};
inline unsigned hardwareThreads() { return std::thread::hardware_concurrency(); }
#endif
}  // namespace gb

static std::vector<u64> gOdd;
static u64 gLim = 0;

static inline bool isOddP(u64 x) {
    if (x < 3 || !(x & 1) || x > gLim) return false;
    u64 i = x >> 1;
    return (gOdd[i >> 6] >> (i & 63)) & 1ULL;
}

static inline bool isAnyP(u64 x) {
    return x == 2 || isOddP(x);
}

// Check if odd n = 1 + M has a zero-carry Lemoine pair p + 2q = n (p & 2q == 0).
static inline bool hasLemoine0(u64 M) {
    // q = 2 (t = 4) if bit 2 of M is set and M != 4
    if ((M & 4ULL) && M != 4ULL && isOddP(1ULL | (M ^ 4ULL))) return true;
    // Odd q requires bit 1 of t = 2q to be set, so bit 1 of M must be set.
    if (!(M & 2ULL)) return false;
    u64 Mhi = M ^ 2ULL;  // bits >= 2 of M; t = 2 | sub with sub subseteq Mhi
    u64 sub = Mhi;
    for (;;) {
        u64 t = 2ULL | sub;
        u64 p = 1ULL | (M ^ t);
        if (p >= 3 && isOddP(t >> 1) && isOddP(p)) return true;
        if (sub == 0) break;
        sub = (sub - 1) & Mhi;
    }
    return false;
}

// Check if odd n = 1 + M has a carry-1 Lemoine pair (carries(p - 1, 2q) == 1).
static inline bool hasLemoine1(u64 M) {
    // Exact 2-adic fast paths (verified against brute force on [7, 20001]):
    //   n == 1 (mod 16) -> impossible; n == 9 (mod 16) -> iff n - 4 is prime.
    if ((M & 7ULL) == 0ULL) {
        return ((M & 15ULL) == 8ULL) && isOddP((1ULL + M) - 4ULL);
    }
    // For n == 5 (mod 8), bit 2 of M is 1 and bit 1 is 0, so only j = 1 (B = 2) can yield prime q.
    u64 T = ((M & 7ULL) == 4ULL) ? 2ULL : ((M >> 1) & ~M & ~1ULL);
    while (T) {
        int j = __builtin_ctzll(T);
        T &= T - 1;
        u64 B = 1ULL << j;
        u64 R = M ^ (1ULL << (j + 1));
        if (R == 0) {
            if (isOddP(1ULL | B) && isAnyP(B >> 1)) return true;
            continue;
        }
        u64 msbR = 1ULL << (63 - __builtin_clzll(R));
        u64 Rlo = R ^ msbR;
        u64 s = Rlo;
        for (;;) {
            u64 A = B | s;
            u64 C = B | (R ^ s);
            if ((isOddP(1ULL | A) && isAnyP(C >> 1)) ||
                (isOddP(1ULL | C) && isAnyP(A >> 1))) {
                return true;
            }
            if (s == 0) break;
            s = (s - 1) & Rlo;
        }
    }
    return false;
}

struct Task {
    u64 lo, hi;
    u64 totMod16[16] = {0}, c0Mod16[16] = {0}, c1Mod16[16] = {0}, c2Mod16[16] = {0};
    u64 tot = 0, c0 = 0, c1 = 0, c2 = 0;
    u64 mod3FailC1 = 0, minMod3FailC1 = ~0ULL;  // n == 3 mod 4 with c_L* >= 2
};

static void worker(void* arg) {
    Task* t = static_cast<Task*>(arg);
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        u64 M = n - 1;
        int m16 = (int)(n & 15ULL);
        ++t->tot;
        ++t->totMod16[m16];
        if (hasLemoine0(M)) {
            ++t->c0;
            ++t->c0Mod16[m16];
        } else if (hasLemoine1(M)) {
            ++t->c1;
            ++t->c1Mod16[m16];
        } else {
            ++t->c2;
            ++t->c2Mod16[m16];
            if ((n & 3ULL) == 3ULL) {
                ++t->mod3FailC1;
                if (n < t->minMod3FailC1) t->minMod3FailC1 = n;
            }
        }
    }
}

int main(int argc, char** argv) {
    u64 N = (argc > 1) ? (u64)std::strtod(argv[1], nullptr) : 100000000ULL;
    unsigned nT = (argc > 2) ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (nT < 1) nT = 1;
    if (N < 20001ULL) N = 20001ULL;

    auto t0 = std::chrono::steady_clock::now();
    gLim = N;
    gb::build_odd_bitset(gLim, gOdd);
    auto t1 = std::chrono::steady_clock::now();

    // Brute-force verification of BOTH the 2-Adic Lower Bound Theorem AND c_L = 1 on [7, 20001].
    u64 theoremViolations = 0, c1Mismatches = 0;
    for (u64 n = 7; n <= 20001; n += 2) {
        u64 M = n - 1;
        int r = __builtin_ctzll(M);
        int minC = 999;
        for (u64 q = 2; 2 * q < n; q = (q == 2) ? 3 : q + 2) {
            if (isAnyP(q) && isOddP(n - 2 * q)) {
                u64 p = n - 2 * q;
                int c = __builtin_popcountll(p) + __builtin_popcountll(q) - __builtin_popcountll(n);
                if (c < minC) minC = c;
            }
        }
        if (r >= 2) {
            bool p4 = isOddP(n - 4);
            if (p4) {
                if (minC != r - 2) ++theoremViolations;
            } else {
                if (minC < r - 1) ++theoremViolations;
            }
        }
        int fastClass = hasLemoine0(M) ? 0 : (hasLemoine1(M) ? 1 : 2);
        int bruteClass = (minC >= 2) ? 2 : minC;
        if (fastClass != bruteClass) ++c1Mismatches;
    }

    // Multithreaded census over odd n in [7, N].
    std::vector<Task> tasks(nT);
    std::vector<gb::Thread> threads;
    u64 totalOdds = (N >= 7) ? ((N - 7) / 2 + 1) : 0;
    for (unsigned i = 0; i < nT; ++i) {
        u64 idx0 = (totalOdds * i) / nT;
        u64 idx1 = (i + 1 == nT) ? totalOdds : (totalOdds * (i + 1)) / nT;
        tasks[i].lo = 7 + 2 * idx0;
        tasks[i].hi = (idx1 > idx0) ? (7 + 2 * (idx1 - 1)) : 5;
        threads.emplace_back(worker, &tasks[i]);
    }
    for (auto& th : threads) th.join();
    auto t2 = std::chrono::steady_clock::now();

    u64 tot = 0, c0 = 0, c1 = 0, c2 = 0, mod3FailC1 = 0, minMod3FailC1 = ~0ULL;
    u64 totMod16[16] = {0}, c0Mod16[16] = {0}, c1Mod16[16] = {0}, c2Mod16[16] = {0};
    for (const auto& t : tasks) {
        tot += t.tot;
        c0 += t.c0;
        c1 += t.c1;
        c2 += t.c2;
        mod3FailC1 += t.mod3FailC1;
        if (t.minMod3FailC1 < minMod3FailC1) minMod3FailC1 = t.minMod3FailC1;
        for (int m = 1; m < 16; m += 2) {
            totMod16[m] += t.totMod16[m];
            c0Mod16[m] += t.c0Mod16[m];
            c1Mod16[m] += t.c1Mod16[m];
            c2Mod16[m] += t.c2Mod16[m];
        }
    }

    double sSec = std::chrono::duration<double>(t1 - t0).count();
    double cSec = std::chrono::duration<double>(t2 - t1).count();
    std::printf("Exact 2-Adic Lemoine Carry Spectrum (N = %llu, threads = %u)\n",
                (unsigned long long)N, nT);
    std::printf("Sieve: %.2f s | Census: %.2f s | Brute-force [7, 20001]: 2-adic violations = %llu, c1 mismatches = %llu\n\n",
                sSec, cSec, (unsigned long long)theoremViolations, (unsigned long long)c1Mismatches);
    std::printf("Overall odd n in [7, N] (%llu integers):\n", (unsigned long long)tot);
    std::printf("  c_L*(n) = 0  : %11llu (%.5f%%)\n", (unsigned long long)c0, 100.0 * (double)c0 / (double)tot);
    std::printf("  c_L*(n) = 1  : %11llu (%.5f%%)\n", (unsigned long long)c1, 100.0 * (double)c1 / (double)tot);
    std::printf("  c_L*(n) >= 2 : %11llu (%.5f%%)\n\n", (unsigned long long)c2, 100.0 * (double)c2 / (double)tot);

    std::printf("Breakdown by n mod 16:\n");
    std::printf("  mod16 |      total |     c_L=0%% |     c_L=1%% |    c_L>=2%%\n");
    for (int m = 1; m < 16; m += 2) {
        double d = (double)totMod16[m];
        std::printf("   %2d   | %10llu | %9.5f%% | %9.5f%% | %9.5f%%\n",
                    m, (unsigned long long)totMod16[m],
                    100.0 * (double)c0Mod16[m] / d,
                    100.0 * (double)c1Mod16[m] / d,
                    100.0 * (double)c2Mod16[m] / d);
    }
    std::printf("\nn == 3 (mod 4) with c_L*(n) >= 2: %llu (first n = %llu)\n",
                (unsigned long long)mod3FailC1, (unsigned long long)minMod3FailC1);
    return (theoremViolations == 0 && c1Mismatches == 0) ? 0 : 1;
}
