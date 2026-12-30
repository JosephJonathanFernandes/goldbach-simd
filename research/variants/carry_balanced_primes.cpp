// carry_balanced_primes.cpp - Carry-Optimal Goldbach with Balanced Primes (OEIS A006562):
//   A prime p_k is balanced iff p_k - p_{k-1} == p_{k+1} - p_k.
//   (1) Pure:   n = p_bal + q_bal,  (p_bal - 1) & (q_bal - 1) == 0
//   (2) Hybrid: n = p_bal + q,      (p_bal - 1) & (q - 1) == 0
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/variants/carry_balanced_primes.cpp -o build/carry_balanced_primes
// Usage: build/carry_balanced_primes [N=1e8] [threads]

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
    u64 tot = 0, hitH = 0;
    u64 wTot[32] = {}, wHit[32] = {};
    u64 minFail[32] = {};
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
        ++r.tot;
        u64 M = n - 2ULL;
        int w = popcount64(M);
        bool found = false;

        if (w <= 12) {
            for (u64 s = (M - 1ULL) & M; s > 0; s = (s - 1ULL) & M) {
                u64 p = 1ULL + s;
                if (gIsBal[(size_t)p]) {
                    u64 q = n - p;
                    if (q >= 3 && gb::is_odd_prime(gOdd.data(), q)) {
                        found = true;
                        break;
                    }
                }
            }
        } else {
            for (size_t i = 0; i < gBalPrimes.size(); ++i) {
                u64 p = gBalPrimes[i];
                if (p >= n) break;
                if (((p - 1ULL) & M) != (p - 1ULL)) continue;
                u64 q = n - p;
                if (q >= 3 && gb::is_odd_prime(gOdd.data(), q)) {
                    found = true;
                    break;
                }
            }
        }

        if (w < 32) {
            ++r.wTot[w];
            if (found) {
                ++r.hitH;
                ++r.wHit[w];
            } else if (n < r.minFail[w]) {
                r.minFail[w] = n;
            }
        } else if (found) {
            ++r.hitH;
        }
    }
}

int main(int argc, char** argv) {
    gN = (argc > 1) ? (u64)std::strtod(argv[1], nullptr) : 10000000ULL;
    if (gN < 50000ULL) gN = 50000ULL;
    unsigned nThreads = (argc > 2) ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (nThreads == 0) nThreads = 4;

    auto t0 = std::chrono::steady_clock::now();
    // Sieve slightly past gN to test balancedness of primes near gN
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

    // Part 1: Pure n = p_bal + q_bal (p_bal <= q_bal)
    std::vector<uint8_t> pureHit((size_t)(gN + 1), 0);
    u64 purePairs = 0, pureUnique = 0;
    for (size_t i = 0; i < gBalPrimes.size(); ++i) {
        u64 p = gBalPrimes[i];
        if (2ULL * p > gN) break;
        for (size_t j = i; j < gBalPrimes.size(); ++j) {
            u64 q = gBalPrimes[j];
            u64 s = p + q;
            if (s > gN) break;
            if (((p - 1ULL) & (q - 1ULL)) == 0) {
                ++purePairs;
                if (!pureHit[(size_t)s]) {
                    pureHit[(size_t)s] = 1;
                    ++pureUnique;
                }
            }
        }
    }
    std::vector<u64> first15;
    for (u64 n = 6; n <= gN && first15.size() < 15; n += 2) {
        if (pureHit[(size_t)n]) first15.push_back(n);
    }

    // Part 2: Multithreaded Hybrid n = p_bal + q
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
        agg.tot += t.res.tot;
        agg.hitH += t.res.hitH;
        for (int w = 0; w < 32; ++w) {
            agg.wTot[w] += t.res.wTot[w];
            agg.wHit[w] += t.res.wHit[w];
            if (t.res.minFail[w] < agg.minFail[w]) agg.minFail[w] = t.res.minFail[w];
        }
    }

    // Built-in direct ripple-carry brute-force check on [6, 50000]
    u64 bfViol = 0;
    for (u64 n = 6; n <= 50000ULL; n += 2) {
        int cmin = popcount64(n - 2ULL) + 2 - popcount64(n);
        bool pFound = false;
        for (u64 p : gBalPrimes) {
            if (p > n / 2) break;
            u64 q = n - p;
            if (q <= gN && gIsBal[(size_t)q] && (int)directBinaryCarries(p, q) == cmin) {
                pFound = true;
                break;
            }
        }
        if ((pFound ? 1 : 0) != (int)pureHit[(size_t)n]) ++bfViol;
    }

    auto t2 = std::chrono::steady_clock::now();
    double sSieve = std::chrono::duration<double>(t1 - t0).count();
    double sScan = std::chrono::duration<double>(t2 - t1).count();

    int wCrit = -1;
    for (int w = 1; w < 26; ++w) {
        if (agg.wTot[w] > 0 && agg.wHit[w] == agg.wTot[w]) {
            if (wCrit == -1) wCrit = w;
        } else if (agg.wTot[w] > 0) {
            wCrit = -1;
        }
    }

    std::printf("Balanced-Prime Carry-Optimal Goldbach (N = %llu, threads = %u):\n",
                (unsigned long long)gN, nThreads);
    std::printf("Sieve: %.2f s | Census: %.2f s | Balanced primes: %zu | BF viol [6..50000]: %llu\n",
                sSieve, sScan, gBalPrimes.size(), (unsigned long long)bfViol);
    std::printf("Pure (p_bal + q_bal): %llu pairs, %llu unique sums (%.5f%% of %llu)\n",
                (unsigned long long)purePairs, (unsigned long long)pureUnique,
                100.0 * (double)pureUnique / (double)agg.tot, (unsigned long long)agg.tot);
    std::printf("  First 15 pure hits:");
    for (u64 x : first15) std::printf(" %llu", (unsigned long long)x);
    std::printf("\n");
    std::printf("Hybrid (p_bal + q): %llu / %llu (%.5f%%) | w_crit = %d\n",
                (unsigned long long)agg.hitH, (unsigned long long)agg.tot,
                100.0 * (double)agg.hitH / (double)agg.tot, wCrit);
    std::printf("Hybrid minimal exceptions a_bal_p(w):");
    for (int w = 1; w < 26; ++w) {
        if (agg.minFail[w] != ~0ULL) std::printf(" %d:%llu", w, (unsigned long long)agg.minFail[w]);
    }
    std::printf("\n");
    return (bfViol == 0) ? 0 : 1;
}
