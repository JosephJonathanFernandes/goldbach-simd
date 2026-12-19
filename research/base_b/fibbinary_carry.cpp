// fibbinary_carry.cpp - Carry-Optimal Fibbinary Goldbach & Run-Count Theorem.
//
// A non-negative integer x is fibbinary (OEIS A003714) iff (x & (x << 1)) == 0
// (no two consecutive 1-bits in binary).
//
// Exact Theorem (Fibbinary Carry-Optimal Obstruction & Run-Count Bijection):
//   For even n >= 6 and M = n - 2, let n = p + q be a carry-optimal Goldbach pair
//   (p = 1|s, q = 1|(M^s), s subseteq M). Then both p and q are fibbinary iff:
//     1. n == 2 (mod 4) (bit 1 of M is 0; hence n == 0 mod 4 fails 100% unconditionally).
//     2. On each maximal contiguous run R_i of 1-bits in M, s and M^s alternate bits
//        (2 choices per run regardless of run length).
//   Hence the number of valid fibbinary splits is 2^{c(M)}, where c(M) = popcount(M & ~(M << 1))
//   is the number of maximal 1-runs in M, NOT the Hamming weight popcount(M).
//
// Build: g++ -O3 -std=c++14 -Wall -Wno-format -Iinclude research/base_b/fibbinary_carry.cpp -o build/fibbinary_carry
// Usage: build/fibbinary_carry [N=1e8] [threads]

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

static inline bool isFibbinary(u64 x) {
    return (x & (x << 1)) == 0;
}

// Check if M = n - 2 (with bit 0 and bit 1 clear) has a fibbinary carry-optimal prime pair
// using the exact run-count bijection. Returns true iff a solution exists.
static inline bool hasFibCarryPair(u64 M, int& runCount) {
    // Decompose M into maximal contiguous runs of 1-bits.
    u64 ev[32], od[32];
    int c = 0;
    u64 rem = M;
    while (rem) {
        int lo = __builtin_ctzll(rem);
        u64 shifted = rem >> lo;
        int len = __builtin_ctzll(~shifted);
        u64 eMask = 0, oMask = 0;
        for (int k = 0; k < len; ++k) {
            if ((k & 1) == 0) eMask |= (1ULL << (lo + k));
            else oMask |= (1ULL << (lo + k));
        }
        ev[c] = eMask;
        od[c] = oMask;
        ++c;
        u64 runMask = (len == 64) ? ~0ULL : (((1ULL << len) - 1ULL) << lo);
        rem ^= runMask;
    }
    runCount = c;
    if (c == 0) return false;

    // Fix run (c - 1) to ev[c - 1] by symmetry s <-> M ^ s.
    u64 base = ev[c - 1];
    int freeRuns = c - 1;
    u64 total = 1ULL << freeRuns;
    for (u64 bits = 0; bits < total; ++bits) {
        u64 s = base;
        for (int i = 0; i < freeRuns; ++i) {
            s |= ((bits >> i) & 1ULL) ? od[i] : ev[i];
        }
        if (s && s != M && isOddP(1ULL | s) && isOddP(1ULL | (M ^ s))) {
            return true;
        }
    }
    return false;
}

struct Task {
    u64 lo, hi;
    u64 totMod2 = 0, okMod2 = 0;
    u64 totC[32] = {0}, okC[32] = {0};
    u64 minFailC[32];
    u64 maxFailC[32] = {0};
    Task() {
        for (int i = 0; i < 32; ++i) minFailC[i] = ~0ULL;
    }
};

static void worker(void* arg) {
    Task* t = static_cast<Task*>(arg);
    u64 start = t->lo;
    if ((start & 3ULL) != 2ULL) start += (2ULL - (start & 3ULL)) & 3ULL;
    for (u64 n = start; n <= t->hi; n += 4) {
        u64 M = n - 2;
        int c = 0;
        bool ok = hasFibCarryPair(M, c);
        ++t->totMod2;
        ++t->totC[c];
        if (ok) {
            ++t->okMod2;
            ++t->okC[c];
        } else {
            if (n < t->minFailC[c]) t->minFailC[c] = n;
            if (n > t->maxFailC[c]) t->maxFailC[c] = n;
        }
    }
}

int main(int argc, char** argv) {
    u64 N = (argc > 1) ? (u64)std::strtod(argv[1], nullptr) : 100000000ULL;
    unsigned nT = (argc > 2) ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (nT < 1) nT = 1;
    if (N < 10000ULL) N = 10000ULL;

    auto t0 = std::chrono::steady_clock::now();
    gLim = N;
    gb::build_odd_bitset(gLim, gOdd);
    auto t1 = std::chrono::steady_clock::now();

    // Brute-force verification of the Run-Count Theorem up to 10,000.
    u64 mod0Hits = 0, mismatches = 0;
    for (u64 n = 6; n <= 10000; n += 2) {
        u64 M = n - 2;
        bool bruteOk = false;
        for (u64 s = (M - 1) & M; s; s = (s - 1) & M) {
            u64 p = 1ULL | s, q = 1ULL | (M ^ s);
            if (isFibbinary(p) && isFibbinary(q) && isOddP(p) && isOddP(q)) {
                bruteOk = true;
                break;
            }
        }
        if ((n & 3ULL) == 0) {
            if (bruteOk) ++mod0Hits;
        } else {
            int c = 0;
            bool fastOk = hasFibCarryPair(M, c);
            if (fastOk != bruteOk) ++mismatches;
        }
    }

    // Multithreaded census for n == 2 (mod 4) in [6, N].
    std::vector<Task> tasks(nT);
    std::vector<gb::Thread> threads;
    u64 span = (N >= 6) ? (N - 6 + 1) : 0;
    for (unsigned i = 0; i < nT; ++i) {
        u64 lo = 6 + (span * i) / nT;
        u64 hi = (i + 1 == nT) ? N : (6 + (span * (i + 1)) / nT - 1);
        tasks[i].lo = lo;
        tasks[i].hi = hi;
        threads.emplace_back(worker, &tasks[i]);
    }
    for (auto& th : threads) th.join();
    auto t2 = std::chrono::steady_clock::now();

    u64 totMod2 = 0, okMod2 = 0;
    u64 totC[32] = {0}, okC[32] = {0};
    u64 minFailC[32], maxFailC[32] = {0};
    for (int i = 0; i < 32; ++i) minFailC[i] = ~0ULL;
    for (const auto& t : tasks) {
        totMod2 += t.totMod2;
        okMod2 += t.okMod2;
        for (int c = 0; c < 32; ++c) {
            totC[c] += t.totC[c];
            okC[c] += t.okC[c];
            if (t.minFailC[c] < minFailC[c]) minFailC[c] = t.minFailC[c];
            if (t.maxFailC[c] > maxFailC[c]) maxFailC[c] = t.maxFailC[c];
        }
    }

    double sSec = std::chrono::duration<double>(t1 - t0).count();
    double cSec = std::chrono::duration<double>(t2 - t1).count();
    std::printf("Fibbinary Carry-Optimal Goldbach & Run-Count Theorem (N = %llu, threads = %u)\n",
                (unsigned long long)N, nT);
    std::printf("Sieve: %.2f s | Census: %.2f s\n", sSec, cSec);
    std::printf("Brute-force check [6, 10000]: mod-0 hits = %llu, run-bijection mismatches = %llu\n\n",
                (unsigned long long)mod0Hits, (unsigned long long)mismatches);
    std::printf("Admissible n == 2 (mod 4): %llu / %llu (%.5f%%)\n",
                (unsigned long long)okMod2, (unsigned long long)totMod2,
                100.0 * (double)okMod2 / (double)totMod2);
    std::printf("Overall all even n in [6, N]: %.5f%% (since n == 0 mod 4 is 0%%)\n\n",
                50.0 * (double)okMod2 / (double)totMod2);

    std::printf("Run-count c(M) breakdown (n == 2 mod 4):\n");
    std::printf("  c |       total |     failing |   fail%%  |     f_fib(c) |     max_fail\n");
    for (int c = 1; c < 20; ++c) {
        if (!totC[c]) continue;
        u64 fail = totC[c] - okC[c];
        if (fail) {
            std::printf(" %2d | %11llu | %11llu | %7.4f%% | %12llu | %12llu\n",
                        c, (unsigned long long)totC[c], (unsigned long long)fail,
                        100.0 * (double)fail / (double)totC[c],
                        (unsigned long long)minFailC[c], (unsigned long long)maxFailC[c]);
        } else {
            std::printf(" %2d | %11llu |           0 |  0.0000%% |       (none) |       (none)\n",
                        c, (unsigned long long)totC[c]);
        }
    }
    return (mod0Hits == 0 && mismatches == 0) ? 0 : 1;
}
