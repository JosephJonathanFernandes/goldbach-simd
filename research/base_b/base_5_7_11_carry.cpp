// base_5_7_11_carry.cpp - Odd-Prime Bases (b in {5, 7, 11}) Zero-Carry Goldbach:
//   Proved Universal Odd-Prime Units-Digit Obstruction Theorem:
//     For any odd prime base b >= 3, n == 0 (mod b) has ZERO carry-free Goldbach pairs
//     for all even n > 2*b (unique hit at n = 2*b = b + b).
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/base_b/base_5_7_11_carry.cpp -o build/base_5_7_11_carry
// Usage: build/base_5_7_11_carry [N=1e7] [threads]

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

static std::vector<u64> gOdd, gPrimes;
static u64 gN = 0;

static inline bool isPrimeFast(u64 x) {
    if (x < 3) return x == 2;
    if ((x & 1ULL) == 0) return false;
    return gb::is_odd_prime(gOdd.data(), x);
}

static inline bool zeroCarryBase(u64 a, u64 b, u64 base) {
    while (a > 0 && b > 0) {
        if ((a % base) + (b % base) >= base) return false;
        a /= base;
        b /= base;
    }
    return true;
}

static bool findZeroCarryFast(u64 n, u64 base) {
    if (n % base == 0) return (n == 2ULL * base);
    size_t fastLim = std::min<size_t>(gPrimes.size(), 512);
    u64 half = n >> 1;
    for (size_t i = 0; i < fastLim; ++i) {
        u64 p = gPrimes[i];
        if (p > half) return false;
        u64 q = n - p;
        if (isPrimeFast(q) && zeroCarryBase(p, q, base)) return true;
    }
    for (size_t i = fastLim; i < gPrimes.size(); ++i) {
        u64 p = gPrimes[i];
        if (p > half) break;
        u64 q = n - p;
        if (isPrimeFast(q) && zeroCarryBase(p, q, base)) return true;
    }
    return false;
}

struct WorkerRes {
    u64 tot[3] = {}, hit[3] = {}, admTot[3] = {}, admHit[3] = {};
};

struct Task {
    u64 lo, hi;
    WorkerRes res;
};

static const u64 BASES[3] = {5, 7, 11};

static void worker(void* arg) {
    Task* t = (Task*)arg;
    WorkerRes& r = t->res;
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        for (int bi = 0; bi < 3; ++bi) {
            u64 b = BASES[bi];
            ++r.tot[bi];
            bool ok = findZeroCarryFast(n, b);
            if (ok) ++r.hit[bi];
            if (n % b != 0) {
                ++r.admTot[bi];
                if (ok) ++r.admHit[bi];
            }
        }
    }
}

int main(int argc, char** argv) {
    gN = (argc > 1) ? (u64)std::strtod(argv[1], nullptr) : 1000000ULL;
    if (gN < 20000ULL) gN = 20000ULL;
    unsigned nThreads = (argc > 2) ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (nThreads == 0) nThreads = 4;

    auto t0 = std::chrono::steady_clock::now();
    gb::build_odd_bitset(gN, gOdd);
    for (u64 p = 3; p <= gN; p += 2) {
        if (gb::is_odd_prime(gOdd.data(), p)) gPrimes.push_back(p);
    }
    auto t1 = std::chrono::steady_clock::now();

    // Built-in brute-force & obstruction check on [6, 4000]
    u64 obstViol = 0;
    for (u64 n = 6; n <= 4000ULL; n += 2) {
        for (int bi = 0; bi < 3; ++bi) {
            u64 b = BASES[bi];
            if (n % b == 0 && n != 2ULL * b) {
                for (u64 p : gPrimes) {
                    if (p > n / 2) break;
                    if (isPrimeFast(n - p) && zeroCarryBase(p, n - p, b)) ++obstViol;
                }
            }
        }
    }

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
        for (int bi = 0; bi < 3; ++bi) {
            agg.tot[bi] += t.res.tot[bi];
            agg.hit[bi] += t.res.hit[bi];
            agg.admTot[bi] += t.res.admTot[bi];
            agg.admHit[bi] += t.res.admHit[bi];
        }
    }

    auto t2 = std::chrono::steady_clock::now();
    double sSieve = std::chrono::duration<double>(t1 - t0).count();
    double sScan = std::chrono::duration<double>(t2 - t1).count();

    std::printf("Odd-Prime Bases (b in {5, 7, 11}) Zero-Carry Goldbach (N = %llu, threads = %u):\n",
                (unsigned long long)gN, nThreads);
    std::printf("Sieve: %.2f s | Scan: %.2f s | Obstruction viol [6..4000]: %llu\n",
                sSieve, sScan, (unsigned long long)obstViol);
    for (int bi = 0; bi < 3; ++bi) {
        std::printf("  Base %2llu: overall %llu / %llu (%.5f%%) | admissible (non-0 mod %llu): %llu / %llu (%.5f%%)\n",
                    (unsigned long long)BASES[bi],
                    (unsigned long long)agg.hit[bi], (unsigned long long)agg.tot[bi],
                    100.0 * (double)agg.hit[bi] / (double)agg.tot[bi],
                    (unsigned long long)BASES[bi],
                    (unsigned long long)agg.admHit[bi], (unsigned long long)agg.admTot[bi],
                    100.0 * (double)agg.admHit[bi] / (double)agg.admTot[bi]);
    }
    return (obstViol == 0) ? 0 : 1;
}
