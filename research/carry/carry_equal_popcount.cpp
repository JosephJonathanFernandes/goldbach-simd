// carry_equal_popcount.cpp - Equal-Popcount Carry-Optimal Goldbach (pop(p) == pop(q)):
//   Proved Popcount-Parity Theorem:
//     For every carry-optimal pair p + q = n (p, q >= 3), pop(p) + pop(q) = pop(n - 2) + 2.
//     Hence whenever w = pop(n - 2) is ODD, pop(p) == pop(q) is IMPOSSIBLE (0% unconditionally).
//     On EVEN w, pop(p) == pop(q) == w/2 + 1 is possible.
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/carry/carry_equal_popcount.cpp -o build/carry_equal_popcount
// Usage: build/carry_equal_popcount [N=1e8] [threads]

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

static inline int popcount64(u64 x) { return __builtin_popcountll(x); }

static u64 directBinaryCarries(u64 a, u64 b) {
    u64 carries = 0, c = 0;
    while (a > 0 || b > 0 || c > 0) {
        u64 s = (a & 1ULL) + (b & 1ULL) + c;
        c = (s >= 2ULL) ? 1ULL : 0ULL;
        carries += c;
        a >>= 1;
        b >>= 1;
    }
    return carries;
}

static std::vector<u64> gOdd;
static u64 gN = 0;

struct WorkerRes {
    u64 evenTot = 0, evenHit = 0;
    u64 wTot[32] = {}, wHit[32] = {};
    u64 minFail[32] = {};
    u64 thmViol = 0;
    WorkerRes() { std::fill(minFail, minFail + 32, ~0ULL); }
};

struct Task {
    u64 lo, hi;
    WorkerRes res;
};

static void worker(void* arg) {
    Task* t = (Task*)arg;
    WorkerRes& r = t->res;
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        u64 M = n - 2ULL;
        int w = popcount64(M);
        if (w & 1) continue;  // Unconditionally 0% on odd w

        ++r.evenTot;
        int targetPop = (w >> 1) + 1;
        bool found = false;
        for (u64 s = (M - 1ULL) & M; s > 0; s = (s - 1ULL) & M) {
            u64 p = 1ULL + s;
            if (popcount64(p) != targetPop) continue;
            u64 q = n - p;
            if (q >= 3 && gb::is_odd_prime(gOdd.data(), p) && gb::is_odd_prime(gOdd.data(), q)) {
                found = true;
                break;
            }
        }
        if (w < 32) {
            ++r.wTot[w];
            if (found) ++r.wHit[w];
            else if (n < r.minFail[w]) r.minFail[w] = n;
        }
        if (found) ++r.evenHit;
    }
}

int main(int argc, char** argv) {
    gN = (argc > 1) ? (u64)std::strtod(argv[1], nullptr) : 100000000ULL;
    if (gN < 20000ULL) gN = 20000ULL;
    unsigned nThreads = (argc > 2) ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (nThreads == 0) nThreads = 4;

    auto t0 = std::chrono::steady_clock::now();
    gb::build_odd_bitset(gN, gOdd);
    auto t1 = std::chrono::steady_clock::now();

    u64 startN = 6ULL;
    u64 endN = gN & ~1ULL;
    u64 totalTerms = (endN - startN) / 2ULL + 1ULL;
    if (nThreads > totalTerms) nThreads = (unsigned)totalTerms;

    std::vector<Task> tasks(nThreads);
    u64 chunk = totalTerms / nThreads;
    u64 rem = totalTerms % nThreads;
    u64 cur = startN;
    for (unsigned t = 0; t < nThreads; ++t) {
        u64 cnt = chunk + (t < rem ? 1ULL : 0ULL);
        tasks[t].lo = cur;
        tasks[t].hi = cur + (cnt - 1ULL) * 2ULL;
        cur += cnt * 2ULL;
    }

    std::vector<gb::Thread> threads;
    threads.reserve(nThreads);
    for (unsigned t = 0; t < nThreads; ++t) threads.emplace_back(worker, &tasks[t]);
    for (auto& th : threads) th.join();

    WorkerRes agg;
    for (const auto& t : tasks) {
        agg.evenTot += t.res.evenTot;
        agg.evenHit += t.res.evenHit;
        agg.thmViol += t.res.thmViol;
        for (int w = 0; w < 32; ++w) {
            agg.wTot[w] += t.res.wTot[w];
            agg.wHit[w] += t.res.wHit[w];
            if (t.res.minFail[w] < agg.minFail[w]) agg.minFail[w] = t.res.minFail[w];
        }
    }

    // Built-in direct ripple-carry brute-force check on [6, 20000]
    u64 bfViol = 0;
    for (u64 n = 6; n <= 20000ULL; n += 2) {
        int cmin = popcount64(n - 2ULL) + 2 - popcount64(n);
        int w = popcount64(n - 2ULL);
        bool found = false;
        for (u64 p = 3; p <= n / 2; p += 2) {
            u64 q = n - p;
            if (gb::is_odd_prime(gOdd.data(), p) && gb::is_odd_prime(gOdd.data(), q) &&
                popcount64(p) == popcount64(q) && (int)directBinaryCarries(p, q) == cmin) {
                found = true;
                break;
            }
        }
        if ((w & 1) && found) ++bfViol;
        if (!(w & 1) && found && w < 32 && agg.minFail[w] == n) ++bfViol;
    }

    auto t2 = std::chrono::steady_clock::now();
    double sSieve = std::chrono::duration<double>(t1 - t0).count();
    double sScan = std::chrono::duration<double>(t2 - t1).count();

    int wCritEven = -1;
    for (int w = 2; w < 26; w += 2) {
        if (agg.wTot[w] > 0 && agg.wHit[w] == agg.wTot[w]) {
            if (wCritEven == -1) wCritEven = w;
        } else if (agg.wTot[w] > 0) wCritEven = -1;
    }

    std::printf("Equal-Popcount Carry-Optimal Goldbach (N = %llu, threads = %u):\n",
                (unsigned long long)gN, nThreads);
    std::printf("Sieve: %.2f s | Census: %.2f s | Thm/BF viol [6..20000]: %llu\n",
                sSieve, sScan, (unsigned long long)(agg.thmViol + bfViol));
    std::printf("Even-w coverage: %llu / %llu (%.5f%%) | w_crit_even = %d\n",
                (unsigned long long)agg.evenHit, (unsigned long long)agg.evenTot,
                100.0 * (double)agg.evenHit / (double)agg.evenTot, wCritEven);
    std::printf("Minimal exceptions a_eq(2,4,...):");
    for (int w = 2; w < 26; w += 2) {
        if (agg.minFail[w] != ~0ULL) std::printf(" %d:%llu", w, (unsigned long long)agg.minFail[w]);
    }
    std::printf("\n");
    return (agg.thmViol == 0 && bfViol == 0) ? 0 : 1;
}
