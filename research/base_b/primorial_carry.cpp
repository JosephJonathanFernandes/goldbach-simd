// primorial_carry.cpp - Carry-Optimal Goldbach in Primorial Mixed-Radix Base
//                       & the Primorial Cascade Obstruction Theorem.
//
// Primorial place values: p_0# = 1 (radix 2), p_1# = 2 (radix 3), p_2# = 6 (radix 5),
// p_3# = 30 (radix 7), p_4# = 210 (radix 11), p_5# = 2310 (radix 13), p_6# = 30030 (radix 17),
// p_7# = 510510 (radix 19), p_8# = 9699690 (radix 23), p_9# = 223092870 (radix 29).
//
// For even n >= 6, M = n - 2 (d_0(M) = 0):
//   Odd primes p = 1 + A, q = 1 + B with p + q = n are primorial carry-optimal iff
//   d_k(A) + d_k(B) = d_k(M) for all k >= 1 (zero carries above place 0).
//
// Exact Theorem (Primorial Cascade Obstruction Theorem):
//   - n == 4 (mod 6): d_1(M) = 1 forces {d_1(A), d_1(B)} = {0, 1}, so p = 3 is mandatory
//     (zero-carry iff n - 3 is prime).
//   - n == 6 (mod 30), n > 6: d_1(M) = 2, d_2(M) = 0 forces p = 5 mandatory
//     (zero-carry iff n - 5 is prime; n = 6 uses 3 + 3).
//   - n == 8 (mod 210), n > 8: d_1(M) = 0, d_2(M) = 1, d_3(M) = 0 forces p = 7 mandatory
//     (zero-carry iff n - 7 is prime; n = 8 uses 3 + 5).
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/base_b/primorial_carry.cpp -o build/primorial_carry
// Usage: build/primorial_carry [N=1e7] [threads]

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

static const u64 kRadix[10] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29};
static const u64 kPlace[10] = {
    1ULL,
    2ULL,
    6ULL,
    30ULL,
    210ULL,
    2310ULL,
    30030ULL,
    510510ULL,
    9699690ULL,
    223092870ULL
};

static std::vector<u64> gOdd;
static u64 gLim = 0;

static inline bool isOddP(u64 x) {
    if (x < 3 || !(x & 1) || x > gLim) return false;
    u64 i = x >> 1;
    return (gOdd[i >> 6] >> (i & 63)) & 1ULL;
}

static bool dfsPrimorial(int idx, u64 curA, u64 M, const int* dig, bool halfSym) {
    if (idx < 2) {
        if (curA == 0 || curA == M) return false;
        return isOddP(1ULL + curA) && isOddP(1ULL + (M - curA));
    }
    int d = dig[idx];
    if (d == 0) return dfsPrimorial(idx - 1, curA, M, dig, halfSym);
    u64 w = kPlace[idx];
    int maxChoice = halfSym ? (d / 2) : d;
    for (int a = 0; a <= maxChoice; ++a) {
        bool nextHalf = halfSym && (2 * a == d);
        if (dfsPrimorial(idx - 1, curA + (u64)a * w, M, dig, nextHalf)) return true;
    }
    return false;
}

static inline bool hasPrimorialCarryPair(u64 n, u64& volOut) {
    u64 M = n - 2;
    int dig[10] = {0};
    u64 tmp = M / 2;  // remove place 0 (radix 2, always 0)
    int top = 1;
    u64 vol = 1;
    for (int k = 1; tmp > 0; ++k) {
        dig[k] = (int)(tmp % kRadix[k]);
        tmp /= kRadix[k];
        vol *= (u64)(dig[k] + 1);
        top = k;
    }
    volOut = vol;
    if (n == 6) return true;  // 3 + 3
    int d1 = dig[1];
    if (d1 == 1) {
        // n == 4 (mod 6): p = 3 mandatory
        return isOddP(n - 3);
    }
    if (d1 == 2) {
        // n == 0 (mod 6), n > 6: fix d_1(A) = 0, d_1(B) = 2 (asymmetric)
        if (dig[2] == 0) return isOddP(n - 5);  // n == 6 (mod 30): p = 5 mandatory
        return dfsPrimorial(top, 0, M, dig, false);
    }
    // d1 == 0 (n == 2 mod 6): d_1(A) = d_1(B) = 0 (symmetric)
    if (dig[2] == 1 && dig[3] == 0) return isOddP(n - 7);  // n == 8 (mod 210): p = 7 mandatory
    return dfsPrimorial(top, 0, M, dig, true);
}

static inline bool isPrimorialZeroCarry(u64 p, u64 q, u64 M) {
    u64 a = (p - 1) / 2, b = (q - 1) / 2, m = M / 2;
    for (int k = 1; m > 0; ++k) {
        u64 r = kRadix[k];
        if ((a % r) + (b % r) != (m % r)) return false;
        a /= r;
        b /= r;
        m /= r;
    }
    return true;
}

struct Task {
    u64 lo, hi;
    u64 totMod30[30] = {0}, okMod30[30] = {0};
    u64 totMod210_8 = 0, okMod210_8 = 0;
    u64 totLogVol[24] = {0}, okLogVol[24] = {0};
    u64 maxFailVol = 0, maxFailVolN = 0;
};

static void worker(void* arg) {
    Task* t = static_cast<Task*>(arg);
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        int m30 = (int)(n % 30);
        int m210 = (int)(n % 210);
        u64 vol = 1;
        bool ok = hasPrimorialCarryPair(n, vol);
        ++t->totMod30[m30];
        if (ok) ++t->okMod30[m30];
        if (m210 == 8) {
            ++t->totMod210_8;
            if (ok) ++t->okMod210_8;
        }
        // Admissible = not forced-single-prime cascade (4 mod 6, 6 mod 30, 8 mod 210).
        if ((n % 6) != 4 && m30 != 6 && m210 != 8) {
            int lv = (vol > 0) ? (63 - __builtin_clzll(vol)) : 0;
            if (lv >= 24) lv = 23;
            ++t->totLogVol[lv];
            if (ok) {
                ++t->okLogVol[lv];
            } else if (vol > t->maxFailVol) {
                t->maxFailVol = vol;
                t->maxFailVolN = n;
            }
        }
    }
}

int main(int argc, char** argv) {
    u64 N = (argc > 1) ? (u64)std::strtod(argv[1], nullptr) : 10000000ULL;
    unsigned nT = (argc > 2) ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (nT < 1) nT = 1;
    if (N < 20000ULL) N = 20000ULL;

    auto t0 = std::chrono::steady_clock::now();
    gLim = N;
    gb::build_odd_bitset(gLim, gOdd);
    auto t1 = std::chrono::steady_clock::now();

    // Brute-force verify Primorial Cascade Obstruction Theorem on [6, 20000]
    // and fast DFS equivalence on [6, 5000].
    u64 viol3 = 0, viol5 = 0, viol7 = 0, dfsMismatch = 0;
    for (u64 n = 6; n <= 20000; n += 2) {
        u64 M = n - 2;
        bool checkDFS = (n <= 5000);
        bool checkMod = ((n % 6) == 4) || (n > 6 && (n % 30) == 6) || (n > 8 && (n % 210) == 8);
        if (!checkDFS && !checkMod) continue;

        bool bruteOk = false;
        for (u64 p = 3; p <= n / 2; p += 2) {
            if (!isOddP(p) || !isOddP(n - p)) continue;
            if (isPrimorialZeroCarry(p, n - p, M)) {
                bruteOk = true;
                if ((n % 6) == 4 && p > 3) ++viol3;
                if (n > 6 && (n % 30) == 6 && p > 5) ++viol5;
                if (n > 8 && (n % 210) == 8 && p > 7) ++viol7;
                if (!checkDFS) continue;
            }
        }
        if (checkDFS) {
            u64 vol = 0;
            bool fastOk = hasPrimorialCarryPair(n, vol);
            if (fastOk != bruteOk) ++dfsMismatch;
        }
    }

    std::vector<Task> tasks(nT);
    std::vector<gb::Thread> threads;
    u64 totalEvens = (N >= 6) ? ((N - 6) / 2 + 1) : 0;
    for (unsigned i = 0; i < nT; ++i) {
        u64 idx0 = (totalEvens * i) / nT;
        u64 idx1 = (i + 1 == nT) ? totalEvens : (totalEvens * (i + 1)) / nT;
        tasks[i].lo = 6 + 2 * idx0;
        tasks[i].hi = (idx1 > idx0) ? (6 + 2 * (idx1 - 1)) : 4;
        threads.emplace_back(worker, &tasks[i]);
    }
    for (auto& th : threads) th.join();
    auto t2 = std::chrono::steady_clock::now();

    u64 totMod30[30] = {0}, okMod30[30] = {0};
    u64 totMod210_8 = 0, okMod210_8 = 0;
    u64 totLogVol[24] = {0}, okLogVol[24] = {0};
    u64 maxFailVol = 0, maxFailVolN = 0;
    for (const auto& t : tasks) {
        for (int m = 0; m < 30; m += 2) {
            totMod30[m] += t.totMod30[m];
            okMod30[m] += t.okMod30[m];
        }
        totMod210_8 += t.totMod210_8;
        okMod210_8 += t.okMod210_8;
        for (int lv = 0; lv < 24; ++lv) {
            totLogVol[lv] += t.totLogVol[lv];
            okLogVol[lv] += t.okLogVol[lv];
        }
        if (t.maxFailVol > maxFailVol) {
            maxFailVol = t.maxFailVol;
            maxFailVolN = t.maxFailVolN;
        }
    }

    u64 totMod6_4 = 0, okMod6_4 = 0, totAll = 0, okAll = 0;
    for (int m = 0; m < 30; m += 2) {
        totAll += totMod30[m];
        okAll += okMod30[m];
        if (m % 6 == 4) {
            totMod6_4 += totMod30[m];
            okMod6_4 += okMod30[m];
        }
    }
    u64 totAdm = 0, okAdm = 0;
    for (int lv = 0; lv < 24; ++lv) {
        totAdm += totLogVol[lv];
        okAdm += okLogVol[lv];
    }

    std::printf("Primorial Carry-Optimal Goldbach & Cascade Obstruction Theorem (N = %llu, threads = %u)\n",
                (unsigned long long)N, nT);
    std::printf("Sieve: %.2f s | Census: %.2f s\n",
                std::chrono::duration<double>(t1 - t0).count(),
                std::chrono::duration<double>(t2 - t1).count());
    std::printf("Brute-force [6, 20000]: viol(p>3)=%llu, viol(p>5)=%llu, viol(p>7)=%llu, DFS mismatches [6,5000]=%llu\n\n",
                (unsigned long long)viol3, (unsigned long long)viol5,
                (unsigned long long)viol7, (unsigned long long)dfsMismatch);

    std::printf("Overall all even n in [6, N]: %llu / %llu (%.5f%%)\n",
                (unsigned long long)okAll, (unsigned long long)totAll,
                100.0 * (double)okAll / (double)totAll);
    std::printf("Cascade-forced classes (density -> 0):\n");
    std::printf("  n == 4 (mod 6)   [p=3 only]: %9llu / %9llu (%.5f%%)\n",
                (unsigned long long)okMod6_4, (unsigned long long)totMod6_4,
                100.0 * (double)okMod6_4 / (double)totMod6_4);
    std::printf("  n == 6 (mod 30)  [p=5 only]: %9llu / %9llu (%.5f%%)\n",
                (unsigned long long)okMod30[6], (unsigned long long)totMod30[6],
                100.0 * (double)okMod30[6] / (double)totMod30[6]);
    std::printf("  n == 8 (mod 210) [p=7 only]: %9llu / %9llu (%.5f%%)\n",
                (unsigned long long)okMod210_8, (unsigned long long)totMod210_8,
                100.0 * (double)okMod210_8 / (double)totMod210_8);
    std::printf("Admissible (excl. 4 mod 6, 6 mod 30, 8 mod 210): %llu / %llu (%.5f%%)\n",
                (unsigned long long)okAdm, (unsigned long long)totAdm,
                100.0 * (double)okAdm / (double)totAdm);
    std::printf("Max failing D_# = %llu at n = %llu\n\n",
                (unsigned long long)maxFailVol, (unsigned long long)maxFailVolN);

    std::printf("All 15 even mod-30 classes:\n");
    for (int m = 0; m < 30; m += 2) {
        std::printf("  %2d mod 30 : %9llu / %9llu (%.5f%%)\n",
                    m, (unsigned long long)okMod30[m], (unsigned long long)totMod30[m],
                    100.0 * (double)okMod30[m] / (double)totMod30[m]);
    }

    std::printf("\nAdmissible failure rate by floor(log2 D_#(n - 2)):\n");
    std::printf("  log2(D_#) |     total |   failing |   fail%%\n");
    for (int lv = 0; lv < 20; ++lv) {
        if (!totLogVol[lv]) continue;
        u64 fail = totLogVol[lv] - okLogVol[lv];
        std::printf("     %2d     | %9llu | %9llu | %7.4f%%\n",
                    lv, (unsigned long long)totLogVol[lv], (unsigned long long)fail,
                    100.0 * (double)fail / (double)totLogVol[lv]);
    }
    return (viol3 == 0 && viol5 == 0 && viol7 == 0 && dfsMismatch == 0) ? 0 : 1;
}
