// carry_fermat_free.cpp - Fermat-Free (k >= 2) & 2-Sparse-Free (k >= 3) Carry-Optimal Goldbach.
//
// For even n >= 6 (M = n - 2, w = popcount(M)), a carry-optimal prime pair (p, q) has
// p = 1 | s, q = 1 | (M ^ s) with s a proper non-empty submask of M, and minimum summand
// bit-weight k(p, q) = min(popcount(p - 1), popcount(q - 1)) = min(popcount(s), w - popcount(s)).
//
// Proved Obstruction Theorem:
//   - k >= 2 (Fermat-free, excluding {3, 5, 17, 257, 65537}): 0 solutions for all w in {1, 2, 3}.
//   - k >= 3 (2-sparse-free):                                  0 solutions for all w in {1, 2, 3, 4, 5}.
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/carry/carry_fermat_free.cpp -o build/carry_fermat_free
// Usage: build/carry_fermat_free [N=1e8] [threads]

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
    if (x < 3 || !(x & 1ULL) || x > gLim) return false;
    u64 i = x >> 1;
    return (gOdd[i >> 6] >> (i & 63)) & 1ULL;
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

static inline void checkSubmasks(u64 n, bool& f1, bool& f2, bool& f3) {
    f1 = f2 = f3 = false;
    u64 M = n - 2ULL;
    if ((M & (M - 1ULL)) == 0) return;
    int w = __builtin_popcountll(M);
    u64 msb = 1ULL << (63 - __builtin_clzll(M));
    u64 Mlo = M ^ msb;
    for (u64 s = Mlo; s; s = (s - 1ULL) & Mlo) {
        u64 a = 1ULL | s;
        u64 b = 1ULL | (M ^ s);
        if (isOddP(a) && isOddP(b)) {
            int ps = __builtin_popcountll(s);
            int k = std::min(ps, w - ps);
            f1 = true;
            if (k >= 2) f2 = true;
            if (k >= 3) { f3 = true; return; }
        }
    }
}

struct Task {
    u64 lo, hi;
    u64 tot = 0, ok1 = 0, ok2 = 0, ok3 = 0;
    u64 totW[32] = {0}, ok1W[32] = {0}, ok2W[32] = {0}, ok3W[32] = {0};
    u64 minFail1[32], minFail2[32], minFail3[32];
    Task() {
        for (int i = 0; i < 32; ++i) {
            minFail1[i] = ~0ULL;
            minFail2[i] = ~0ULL;
            minFail3[i] = ~0ULL;
        }
    }
};

static void worker(void* arg) {
    Task* t = static_cast<Task*>(arg);
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        u64 M = n - 2ULL;
        int w = __builtin_popcountll(M);
        ++t->tot;
        ++t->totW[w];
        bool f1 = false, f2 = false, f3 = false;
        checkSubmasks(n, f1, f2, f3);
        if (f1) { ++t->ok1; ++t->ok1W[w]; }
        else if (n < t->minFail1[w]) t->minFail1[w] = n;
        if (f2) { ++t->ok2; ++t->ok2W[w]; }
        else if (n < t->minFail2[w]) t->minFail2[w] = n;
        if (f3) { ++t->ok3; ++t->ok3W[w]; }
        else if (n < t->minFail3[w]) t->minFail3[w] = n;
    }
}

static int findWCrit(const u64 totW[32], const u64 okW[32]) {
    int wc = -1;
    for (int w = 1; w < 32; ++w) {
        if (!totW[w]) continue;
        if (totW[w] == okW[w]) {
            if (wc < 0) wc = w;
        } else {
            wc = -1;
        }
    }
    return wc;
}

int main(int argc, char** argv) {
    u64 N = (argc > 1) ? (u64)std::strtod(argv[1], nullptr) : 100000000ULL;
    unsigned nT = (argc > 2) ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (nT < 1) nT = 1;
    N = std::max<u64>(N, 10000ULL);

    auto t0 = std::chrono::steady_clock::now();
    gLim = N;
    gb::build_odd_bitset(gLim, gOdd);
    auto t1 = std::chrono::steady_clock::now();

    // Built-in brute-force check on [6, 20000].
    u64 bfLim = std::min<u64>(gLim, 20000ULL);
    u64 bfMismatch = 0;
    for (u64 n = 6; n <= bfLim; n += 2) {
        bool s1 = false, s2 = false, s3 = false;
        checkSubmasks(n, s1, s2, s3);
        int v2 = __builtin_ctzll(n);
        bool b1 = false, b2 = false, b3 = false;
        for (u64 a = 3; a <= n - 3ULL; a += 2) {
            u64 b = n - a;
            if (isOddP(a) && isOddP(b) && rippleCarries(a, b) == v2) {
                int k = std::min(__builtin_popcountll(a - 1ULL), __builtin_popcountll(b - 1ULL));
                b1 = true;
                if (k >= 2) b2 = true;
                if (k >= 3) { b3 = true; break; }
            }
        }
        if (b1 != s1 || b2 != s2 || b3 != s3) ++bfMismatch;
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

    u64 tot = 0, ok1 = 0, ok2 = 0, ok3 = 0;
    u64 totW[32] = {0}, ok1W[32] = {0}, ok2W[32] = {0}, ok3W[32] = {0};
    u64 minFail1[32], minFail2[32], minFail3[32];
    for (int i = 0; i < 32; ++i) { minFail1[i] = minFail2[i] = minFail3[i] = ~0ULL; }
    for (const auto& t : tasks) {
        tot += t.tot; ok1 += t.ok1; ok2 += t.ok2; ok3 += t.ok3;
        for (int w = 0; w < 32; ++w) {
            totW[w] += t.totW[w];
            ok1W[w] += t.ok1W[w];
            ok2W[w] += t.ok2W[w];
            ok3W[w] += t.ok3W[w];
            minFail1[w] = std::min<u64>(minFail1[w], t.minFail1[w]);
            minFail2[w] = std::min<u64>(minFail2[w], t.minFail2[w]);
            minFail3[w] = std::min<u64>(minFail3[w], t.minFail3[w]);
        }
    }

    // Check Obstruction Theorem across entire [6, N] scan.
    u64 obsViol = 0;
    for (int w = 1; w <= 3; ++w) obsViol += ok2W[w];
    for (int w = 1; w <= 5; ++w) obsViol += ok3W[w];

    int wc1 = findWCrit(totW, ok1W);
    int wc2 = findWCrit(totW, ok2W);
    int wc3 = findWCrit(totW, ok3W);

    std::printf("Fermat-Free (k>=2) & 2-Sparse-Free (k>=3) Carry-Optimal Goldbach (N = %llu, threads = %u)\n",
                (unsigned long long)N, nT);
    std::printf("Sieve: %.2f s | Census: %.2f s | BF mismatches [6,%llu]: %llu | Obstruction viol: %llu\n\n",
                std::chrono::duration<double>(t1 - t0).count(),
                std::chrono::duration<double>(t2 - t1).count(),
                (unsigned long long)bfLim, (unsigned long long)bfMismatch,
                (unsigned long long)obsViol);

    std::printf("Even n in [6, N] (%llu integers):\n", (unsigned long long)tot);
    std::printf("  k >= 1 (all carry-optimal) : %11llu (%.5f%%)  w_crit = %d\n",
                (unsigned long long)ok1, 100.0 * (double)ok1 / (double)tot, wc1);
    std::printf("  k >= 2 (Fermat-free)       : %11llu (%.5f%%)  w_crit = %d\n",
                (unsigned long long)ok2, 100.0 * (double)ok2 / (double)tot, wc2);
    std::printf("  k >= 3 (2-sparse-free)     : %11llu (%.5f%%)  w_crit = %d\n\n",
                (unsigned long long)ok3, 100.0 * (double)ok3 / (double)tot, wc3);

    std::printf("By weight w = popcount(n - 2):\n");
    std::printf("  w |       total |  fail(k>=1) | a_1(w)      |  fail(k>=2) | a_2(w)      |  fail(k>=3) | a_3(w)\n");
    for (int w = 1; w <= 16; ++w) {
        if (!totW[w]) continue;
        u64 f1 = totW[w] - ok1W[w];
        u64 f2 = totW[w] - ok2W[w];
        u64 f3 = totW[w] - ok3W[w];
        char b1[32], b2[32], b3[32];
        if (f1) std::snprintf(b1, sizeof(b1), "%llu", (unsigned long long)minFail1[w]);
        else std::snprintf(b1, sizeof(b1), "(none)");
        if (f2) std::snprintf(b2, sizeof(b2), "%llu", (unsigned long long)minFail2[w]);
        else std::snprintf(b2, sizeof(b2), "(none)");
        if (f3) std::snprintf(b3, sizeof(b3), "%llu", (unsigned long long)minFail3[w]);
        else std::snprintf(b3, sizeof(b3), "(none)");
        std::printf(" %2d | %11llu | %11llu | %-11s | %11llu | %-11s | %11llu | %-11s\n",
                    w, (unsigned long long)totW[w],
                    (unsigned long long)f1, b1,
                    (unsigned long long)f2, b2,
                    (unsigned long long)f3, b3);
    }
    return (bfMismatch == 0 && obsViol == 0) ? 0 : 1;
}
