// factoradic_carry.cpp - Carry-Optimal Goldbach in Factorial Number System (Factoradic Base)
//                        & the Factoradic Mod-6 Obstruction Theorem.
//
// Every x >= 0 has a unique factoradic representation x = sum_{k>=1} d_k * k! (0 <= d_k <= k).
// For odd primes p, q >= 3 with p + q = n (M = n - 2 even, so d_1(M) = 0):
//   (p, q) is factoradic carry-optimal iff A = p - 1 and B = q - 1 satisfy
//   d_k(A) + d_k(B) = d_k(M) for all k >= 2 (zero carries above place 1!).
//
// Exact Theorem (Factoradic Mod-6 Obstruction Theorem):
//   Since 3! = 6, p mod 6 = 1 + 2*d_2(A) (mod 6). Thus d_2(A) = 1 forces p == 3 (mod 6),
//   so p = 3 is the ONLY prime with d_2(p - 1) = 1.
//   Therefore, for EVERY even n == 4 (mod 6) (d_2(M) = 1), one summand MUST be p = 3,
//   so n == 4 (mod 6) is factoradic carry-optimal iff n - 3 is prime (density Theta(1/ln n) -> 0)!
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Wno-format -Iinclude research/base_b/factoradic_carry.cpp -o build/factoradic_carry
// Usage: build/factoradic_carry [N=1e7] [threads]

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
static u64 gFact[16];

static inline bool isOddP(u64 x) {
    if (x < 3 || !(x & 1) || x > gLim) return false;
    u64 i = x >> 1;
    return (gOdd[i >> 6] >> (i & 63)) & 1ULL;
}

// Recursive DFS over factoradic digits k = idx down to 3 (for n == 0 or 2 mod 6).
static bool dfsFactoradic(int idx, u64 curA, u64 M, const int* dig, bool halfSym) {
    if (idx < 3) {
        if (curA == 0 || curA == M) return false;
        return isOddP(1ULL + curA) && isOddP(1ULL + (M - curA));
    }
    int d = dig[idx];
    if (d == 0) return dfsFactoradic(idx - 1, curA, M, dig, halfSym);
    u64 w = gFact[idx];
    int maxChoice = halfSym ? (d / 2) : d;
    for (int a = 0; a <= maxChoice; ++a) {
        bool nextHalf = halfSym && (2 * a == d);
        if (dfsFactoradic(idx - 1, curA + (u64)a * w, M, dig, nextHalf)) return true;
    }
    return false;
}

static inline bool hasFactoradicCarryPair(u64 n, u64& volOut) {
    u64 M = n - 2;
    int dig[16] = {0};
    u64 tmp = M / 2;  // remove 1! place (always 0)
    int top = 1;
    u64 vol = 1;
    for (int k = 2; tmp > 0; ++k) {
        dig[k] = (int)(tmp % (u64)(k + 1));
        tmp /= (u64)(k + 1);
        vol *= (u64)(dig[k] + 1);
        top = k;
    }
    volOut = vol;
    int d2 = dig[2];
    if (d2 == 1) {
        // n == 4 (mod 6): MUST use p = 3 (A = 2).
        return isOddP(n - 3);
    }
    if (d2 == 2) {
        // n == 0 (mod 6): n = 6 -> (3, 3); for n > 6, d_2(A) = 0 and d_2(B) = 2 (asymmetric).
        if (n == 6) return true;
        return dfsFactoradic(top, 0, M, dig, false);
    }
    // d2 == 0 (n == 2 mod 6): d_2(A) = d_2(B) = 0, symmetric across higher digits.
    return dfsFactoradic(top, 0, M, dig, true);
}

struct Task {
    u64 lo, hi;
    u64 totMod6[6] = {0}, okMod6[6] = {0};
    u64 totLogVol[24] = {0}, okLogVol[24] = {0};  // admissible n == 0, 2 mod 6
    u64 maxFailVol = 0, maxFailVolN = 0;
};

static void worker(void* arg) {
    Task* t = static_cast<Task*>(arg);
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        int m6 = (int)(n % 6);
        u64 vol = 1;
        bool ok = hasFactoradicCarryPair(n, vol);
        ++t->totMod6[m6];
        if (ok) ++t->okMod6[m6];
        if (m6 != 4) {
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
    if (N < 10000ULL) N = 10000ULL;

    gFact[0] = 1;
    for (int i = 1; i < 16; ++i) gFact[i] = gFact[i - 1] * (u64)i;

    auto t0 = std::chrono::steady_clock::now();
    gLim = N;
    gb::build_odd_bitset(gLim, gOdd);
    auto t1 = std::chrono::steady_clock::now();

    // Brute-force verify Mod-6 Obstruction Theorem on [6, 10000] (0 non-3 solutions for n == 4 mod 6).
    u64 non3Mod4Viol = 0;
    for (u64 n = 10; n <= 10000; n += 6) {  // n == 4 (mod 6)
        u64 M = n - 2;
        for (u64 p = 5; p <= n / 2; p += 2) {
            if (!isOddP(p) || !isOddP(n - p)) continue;
            // Check factoradic zero-carry between A = p - 1 and B = n - p - 1.
            u64 a = (p - 1) / 2, b = (n - p - 1) / 2, m = M / 2;
            bool zc = true;
            for (u64 k = 2; m > 0; ++k) {
                if ((a % (k + 1)) + (b % (k + 1)) != (m % (k + 1))) { zc = false; break; }
                a /= (k + 1); b /= (k + 1); m /= (k + 1);
            }
            if (zc) ++non3Mod4Viol;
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

    u64 totMod6[6] = {0}, okMod6[6] = {0};
    u64 totLogVol[24] = {0}, okLogVol[24] = {0};
    u64 maxFailVol = 0, maxFailVolN = 0;
    for (const auto& t : tasks) {
        for (int m = 0; m < 6; m += 2) {
            totMod6[m] += t.totMod6[m];
            okMod6[m] += t.okMod6[m];
        }
        for (int lv = 0; lv < 24; ++lv) {
            totLogVol[lv] += t.totLogVol[lv];
            okLogVol[lv] += t.okLogVol[lv];
        }
        if (t.maxFailVol > maxFailVol) {
            maxFailVol = t.maxFailVol;
            maxFailVolN = t.maxFailVolN;
        }
    }

    std::printf("Factoradic Carry-Optimal Goldbach & Mod-6 Obstruction Theorem (N = %llu, threads = %u)\n",
                (unsigned long long)N, nT);
    std::printf("Sieve: %.2f s | Census: %.2f s | Brute-force [10, 10000] non-3 mod-4 violations: %llu\n\n",
                std::chrono::duration<double>(t1 - t0).count(),
                std::chrono::duration<double>(t2 - t1).count(),
                (unsigned long long)non3Mod4Viol);
    for (int m : {0, 2, 4}) {
        std::printf("  n == %d (mod 6) : %9llu / %9llu (%.5f%%)\n",
                    m, (unsigned long long)okMod6[m], (unsigned long long)totMod6[m],
                    100.0 * (double)okMod6[m] / (double)totMod6[m]);
    }
    u64 totAdm = totMod6[0] + totMod6[2], okAdm = okMod6[0] + okMod6[2];
    std::printf("  Admissible (0,2 mod 6): %llu / %llu (%.5f%%) | Max failing D_! = %llu at n = %llu\n\n",
                (unsigned long long)okAdm, (unsigned long long)totAdm,
                100.0 * (double)okAdm / (double)totAdm,
                (unsigned long long)maxFailVol, (unsigned long long)maxFailVolN);

    std::printf("Admissible (n == 0, 2 mod 6) failure rate by floor(log2 D_!(n - 2)):\n");
    std::printf("  log2(D_!) |     total |   failing |   fail%%\n");
    for (int lv = 0; lv < 18; ++lv) {
        if (!totLogVol[lv]) continue;
        u64 fail = totLogVol[lv] - okLogVol[lv];
        std::printf("     %2d     | %9llu | %9llu | %7.4f%%\n",
                    lv, (unsigned long long)totLogVol[lv], (unsigned long long)fail,
                    100.0 * (double)fail / (double)totLogVol[lv]);
    }
    return (non3Mod4Viol == 0) ? 0 : 1;
}
