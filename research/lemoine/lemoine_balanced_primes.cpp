// lemoine_balanced_primes.cpp - Zero-Carry Lemoine with Balanced Primes (OEIS A006562):
//   n = p + 2*q, n == 3 (mod 4), p & (2*q) == 0:
//     (1) Pure:     n = p_bal + 2 * q_bal
//     (2) Hybrid-P: n = p_bal + 2 * q
//     (3) Hybrid-Q: n = p + 2 * q_bal
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/lemoine/lemoine_balanced_primes.cpp -o build/lemoine_balanced_primes
// Usage: build/lemoine_balanced_primes [N=1e7] [threads]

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

static std::vector<u64> gOdd, gBalPrimes;
static std::vector<uint8_t> gIsBal;
static u64 gN = 0;

struct WorkerRes {
    u64 tot = 0, hitP = 0, hitQ = 0;
    u64 lawViol = 0;
};

struct Task {
    u64 lo, hi;
    WorkerRes res;
};

static void worker(void* arg) {
    Task* t = (Task*)arg;
    WorkerRes& r = t->res;
    for (u64 n = t->lo; n <= t->hi; n += 4) {
        ++r.tot;
        // Hybrid-P: n = p_bal + 2*q
        for (size_t i = 0; i < gBalPrimes.size(); ++i) {
            u64 p = gBalPrimes[i];
            if (p >= n) break;
            if ((p & 3ULL) != 1ULL) continue;
            u64 q2 = n - p;
            if ((p & q2) != 0) continue;
            u64 q = q2 >> 1;
            if (q >= 3 && gb::is_odd_prime(gOdd.data(), q)) {
                ++r.hitP;
                break;
            }
        }
        // Hybrid-Q: n = p + 2*q_bal
        for (size_t i = 0; i < gBalPrimes.size(); ++i) {
            u64 q = gBalPrimes[i];
            u64 q2 = q << 1;
            if (q2 >= n) break;
            u64 p = n - q2;
            if ((p & q2) != 0) continue;
            if (p >= 3 && gb::is_odd_prime(gOdd.data(), p)) {
                if ((n & 7ULL) == 3ULL && (q & 3ULL) != 1ULL) ++r.lawViol;
                ++r.hitQ;
                break;
            }
        }
    }
}

int main(int argc, char** argv) {
    gN = (argc > 1) ? (u64)std::strtod(argv[1], nullptr) : 10000000ULL;
    if (gN < 40003ULL) gN = 40003ULL;
    unsigned nThreads = (argc > 2) ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (nThreads == 0) nThreads = 4;

    auto t0 = std::chrono::steady_clock::now();
    gb::build_odd_bitset(gN + 1000ULL, gOdd);
    gIsBal.assign((size_t)(gN + 1), 0);

    u64 prev2 = 3, prev1 = 5;
    for (u64 p = 7; p <= gN + 900ULL; p += 2) {
        if (gb::is_odd_prime(gOdd.data(), p)) {
            if (prev1 <= gN && (prev1 - prev2) == (p - prev1)) {
                gIsBal[(size_t)prev1] = 1;
                gBalPrimes.push_back(prev1);
            }
            prev2 = prev1;
            prev1 = p;
        }
    }
    auto t1 = std::chrono::steady_clock::now();

    // Part 1: Pure n = p_bal + 2 * q_bal
    std::vector<uint8_t> pureHit((size_t)(gN + 1), 0);
    u64 purePairs = 0, pureUnique = 0;
    for (size_t i = 0; i < gBalPrimes.size(); ++i) {
        u64 p = gBalPrimes[i];
        if ((p & 3ULL) != 1ULL) continue;
        for (size_t j = 0; j < gBalPrimes.size(); ++j) {
            u64 q = gBalPrimes[j];
            u64 q2 = q << 1;
            if (p + q2 > gN) break;
            if ((p & q2) == 0) {
                ++purePairs;
                u64 n = p + q2;
                if (!pureHit[(size_t)n]) {
                    pureHit[(size_t)n] = 1;
                    ++pureUnique;
                }
            }
        }
    }
    std::vector<u64> first15;
    for (u64 n = 7; n <= gN && first15.size() < 15; n += 4) {
        if (pureHit[(size_t)n]) first15.push_back(n);
    }

    // Part 2: Multithreaded Hybrid-P and Hybrid-Q
    u64 startN = 7ULL;
    u64 endN = gN - ((gN - 3ULL) & 3ULL);
    u64 totalTerms = (endN - startN) / 4ULL + 1ULL;
    if (nThreads > totalTerms) nThreads = (unsigned)totalTerms;

    std::vector<Task> tasks(nThreads);
    u64 chunk = totalTerms / nThreads;
    u64 rem = totalTerms % nThreads;
    u64 cur = startN;
    for (unsigned t = 0; t < nThreads; ++t) {
        u64 cnt = chunk + (t < rem ? 1ULL : 0ULL);
        tasks[t].lo = cur;
        tasks[t].hi = cur + (cnt - 1ULL) * 4ULL;
        cur += cnt * 4ULL;
    }

    std::vector<gb::Thread> threads;
    threads.reserve(nThreads);
    for (unsigned t = 0; t < nThreads; ++t) threads.emplace_back(worker, &tasks[t]);
    for (auto& th : threads) th.join();

    WorkerRes agg;
    for (const auto& t : tasks) {
        agg.tot += t.res.tot;
        agg.hitP += t.res.hitP;
        agg.hitQ += t.res.hitQ;
        agg.lawViol += t.res.lawViol;
    }

    // Built-in direct ripple-carry brute-force check on [7, 40003]
    u64 bfViol = 0;
    for (u64 n = 7; n <= 40003ULL; n += 4) {
        bool pFound = false;
        for (u64 p : gBalPrimes) {
            if (p >= n) break;
            u64 rem2 = n - p;
            if ((rem2 & 1ULL) == 0) {
                u64 q = rem2 >> 1;
                if (q <= gN && gIsBal[(size_t)q] && directBinaryCarries(p, 2ULL * q) == 0) {
                    pFound = true;
                    break;
                }
            }
        }
        if ((pFound ? 1 : 0) != (int)pureHit[(size_t)n]) ++bfViol;
    }

    auto t2 = std::chrono::steady_clock::now();
    double sSieve = std::chrono::duration<double>(t1 - t0).count();
    double sScan = std::chrono::duration<double>(t2 - t1).count();

    std::printf("Balanced-Prime Zero-Carry Lemoine (N = %llu, threads = %u):\n",
                (unsigned long long)gN, nThreads);
    std::printf("Sieve: %.2f s | Scan: %.2f s | Balanced primes: %zu | Law viol: %llu | BF viol [7..40003]: %llu\n",
                sSieve, sScan, gBalPrimes.size(), (unsigned long long)agg.lawViol, (unsigned long long)bfViol);
    std::printf("Pure (p_bal + 2*q_bal): %llu pairs, %llu unique sums (%.5f%% of %llu)\n",
                (unsigned long long)purePairs, (unsigned long long)pureUnique,
                100.0 * (double)pureUnique / (double)agg.tot, (unsigned long long)agg.tot);
    std::printf("  First 15 pure hits:");
    for (u64 x : first15) std::printf(" %llu", (unsigned long long)x);
    std::printf("\n");
    std::printf("Hybrid-P (p_bal + 2*q): %llu / %llu (%.5f%%)\n",
                (unsigned long long)agg.hitP, (unsigned long long)agg.tot,
                100.0 * (double)agg.hitP / (double)agg.tot);
    std::printf("Hybrid-Q (p + 2*q_bal): %llu / %llu (%.5f%%)\n",
                (unsigned long long)agg.hitQ, (unsigned long long)agg.tot,
                100.0 * (double)agg.hitQ / (double)agg.tot);
    return (agg.lawViol == 0 && bfViol == 0) ? 0 : 1;
}
