// carry_squarefree_shifted.cpp - Squarefree-Shifted Carry-Optimal Goldbach:
//   p + q = n, (p - 1) & (q - 1) == 0, with mu(p - 1)^2 == 1 (p - 1 squarefree).
//
// Proved No-Both-Squarefree-Shifted Theorem:
//   If (p - 1) and (q - 1) are both squarefree (p, q >= 3 odd primes), then 4 does not divide
//   (p - 1) or (q - 1), so p == q == 3 (mod 4), giving (p - 1) & (q - 1) >= 2 != 0.
//   Hence ZERO carry-optimal Goldbach pairs have both (p - 1) and (q - 1) squarefree!
//   Furthermore, if (p - 1) is squarefree, then p == 3 (mod 4), so n == 0 (mod 4) is forced.
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/carry/carry_squarefree_shifted.cpp -o build/carry_squarefree_shifted
// Usage: build/carry_squarefree_shifted [N=1e8] [threads]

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
static std::vector<uint8_t> gSqfree;  // gSqfree[x] == 1 iff x is squarefree
static std::vector<u64> gSfPrimes;    // primes p >= 3 with (p - 1) squarefree
static u64 gN = 0;

struct WorkerRes {
    u64 tot0 = 0, hit0 = 0;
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
    u64 lo = t->lo, hi = t->hi;
    WorkerRes& r = t->res;

    for (u64 n = lo; n <= hi; n += 4) {
        ++r.tot0;
        u64 M = n - 2ULL;
        int w = popcount64(M);

        bool found = false;
        // Iterate submasks or gSfPrimes depending on w
        if (w <= 12) {
            for (u64 s = (M - 1ULL) & M; s > 0; s = (s - 1ULL) & M) {
                u64 p = 1ULL + s;
                if ((p & 3ULL) != 3ULL) continue;
                if (!gSqfree[(size_t)(p - 1ULL)]) continue;
                if (!gb::is_odd_prime(gOdd.data(), p)) continue;
                u64 q = n - p;
                if (q >= 3 && gb::is_odd_prime(gOdd.data(), q)) {
                    if (gSqfree[(size_t)(q - 1ULL)]) ++r.thmViol;
                    found = true;
                    break;
                }
            }
        } else {
            for (size_t i = 0; i < gSfPrimes.size(); ++i) {
                u64 p = gSfPrimes[i];
                if (p >= n) break;
                if (((p - 1ULL) & M) != (p - 1ULL)) continue;
                u64 q = n - p;
                if (q >= 3 && gb::is_odd_prime(gOdd.data(), q)) {
                    if (gSqfree[(size_t)(q - 1ULL)]) ++r.thmViol;
                    found = true;
                    break;
                }
            }
        }

        if (w < 32) {
            ++r.wTot[w];
            if (found) {
                ++r.hit0;
                ++r.wHit[w];
            } else {
                if (n < r.minFail[w]) r.minFail[w] = n;
            }
        } else if (found) {
            ++r.hit0;
        }
    }
}

int main(int argc, char** argv) {
    gN = (argc > 1) ? (u64)std::strtod(argv[1], nullptr) : 100000000ULL;
    if (gN < 20000ULL) gN = 20000ULL;
    unsigned nThreads = (argc > 2) ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (nThreads == 0) nThreads = 4;

    auto t0 = std::chrono::steady_clock::now();
    gb::build_odd_bitset(gN, gOdd);

    // Sieve squarefree up to gN
    gSqfree.assign((size_t)(gN + 1), 1);
    gSqfree[0] = 0;
    for (u64 p = 2; p * p <= gN; ++p) {
        if (p == 2 || gb::is_odd_prime(gOdd.data(), p)) {
            u64 p2 = p * p;
            for (u64 m = p2; m <= gN; m += p2) gSqfree[(size_t)m] = 0;
        }
    }
    for (u64 p = 3; p <= gN; p += 2) {
        if (gSqfree[(size_t)(p - 1ULL)] && gb::is_odd_prime(gOdd.data(), p)) {
            gSfPrimes.push_back(p);
        }
    }
    auto t1 = std::chrono::steady_clock::now();

    // Multithreaded census on n == 0 (mod 4) in [8, gN]
    u64 startN = 8ULL;
    u64 endN = gN - (gN & 3ULL);
    u64 totalTerms = (endN >= startN) ? ((endN - startN) / 4ULL + 1ULL) : 0ULL;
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
        agg.tot0 += t.res.tot0;
        agg.hit0 += t.res.hit0;
        agg.thmViol += t.res.thmViol;
        for (int w = 0; w < 32; ++w) {
            agg.wTot[w] += t.res.wTot[w];
            agg.wHit[w] += t.res.wHit[w];
            if (t.res.minFail[w] < agg.minFail[w]) agg.minFail[w] = t.res.minFail[w];
        }
    }

    // Built-in brute-force check on [6, 20000] (all evens: verify 0 hits on 2 mod 4 & exact on 0 mod 4)
    u64 bfViol = 0;
    for (u64 n = 6; n <= 20000ULL; n += 2) {
        int cmin = popcount64(n - 2ULL) + 2 - popcount64(n);
        bool found = false;
        for (u64 p : gSfPrimes) {
            if (p >= n) break;
            u64 q = n - p;
            if (q >= 3 && gb::is_odd_prime(gOdd.data(), q) &&
                (int)directBinaryCarries(p, q) == cmin) {
                found = true;
                if (gSqfree[(size_t)(q - 1ULL)]) ++bfViol;
                if ((n & 3ULL) != 0) ++bfViol;
                break;
            }
        }
        if ((n & 3ULL) == 0) {
            int w = popcount64(n - 2ULL);
            bool expectedFail = (w < 32 && agg.minFail[w] == n);
            if (found && expectedFail) ++bfViol;
        }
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

    std::printf("Squarefree-Shifted Carry-Optimal Goldbach (N = %llu, threads = %u):\n",
                (unsigned long long)gN, nThreads);
    std::printf("Sieve: %.2f s | Census: %.2f s | (p-1) sqfree primes: %zu | Thm viol: %llu | BF viol: %llu\n",
                sSieve, sScan, gSfPrimes.size(),
                (unsigned long long)agg.thmViol, (unsigned long long)bfViol);
    std::printf("n == 0 (mod 4) coverage: %llu / %llu (%.5f%%) | w_crit = %d\n",
                (unsigned long long)agg.hit0, (unsigned long long)agg.tot0,
                100.0 * (double)agg.hit0 / (double)agg.tot0, wCrit);

    std::printf("Minimal exception sequence a_sf(w) for n == 0 (mod 4):");
    for (int w = 1; w < 26; ++w) {
        if (agg.minFail[w] != ~0ULL) std::printf(" %d:%llu", w, (unsigned long long)agg.minFail[w]);
    }
    std::printf("\n\nWeight breakdown (w = pop(n - 2), n == 0 mod 4):\n");
    std::printf("  w  |      total |       hits |     fails |      rate %%\n");
    for (int w = 1; w < 26; ++w) {
        if (agg.wTot[w] == 0) continue;
        u64 fails = agg.wTot[w] - agg.wHit[w];
        std::printf("  %2d | %10llu | %10llu | %9llu | %10.5f%%\n",
                    w, (unsigned long long)agg.wTot[w], (unsigned long long)agg.wHit[w],
                    (unsigned long long)fails, 100.0 * (double)agg.wHit[w] / (double)agg.wTot[w]);
    }
    return (agg.thmViol == 0 && bfViol == 0) ? 0 : 1;
}
