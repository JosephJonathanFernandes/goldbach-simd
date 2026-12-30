// lemoine_fermat_free.cpp - Fermat-Free (k >= 2) & 2-Sparse-Free (k >= 3) Zero-Carry Lemoine:
//   n = p + 2*q, n == 3 (mod 4), p & (2*q) == 0, with pop(p) >= k+1 AND pop(q) >= k+1.
//   (Equivalently: pop(p - 1) >= k and pop(q) >= k+1; forbids q = 2 and Fermat primes!)
//
// Proved Obstruction Theorem:
//   - For k >= 2 (pop(p) >= 3, pop(q) >= 3): w = pop(n - 1) <= 4 is unconditionally obstructed (0%).
//   - For k >= 3 (pop(p) >= 4, pop(q) >= 4): w = pop(n - 1) <= 6 is unconditionally obstructed (0%).
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/lemoine/lemoine_fermat_free.cpp -o build/lemoine_fermat_free
// Usage: build/lemoine_fermat_free [N=1e8] [threads]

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
    u64 tot = 0, hit2 = 0, hit3 = 0;
    u64 wTot[32] = {}, wHit2[32] = {}, wHit3[32] = {};
    u64 minFail2[32] = {}, minFail3[32] = {};
    u64 thmViol = 0;
    WorkerRes() {
        std::fill(minFail2, minFail2 + 32, ~0ULL);
        std::fill(minFail3, minFail3 + 32, ~0ULL);
    }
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
        u64 M = n - 1ULL;
        int w = popcount64(M);
        bool ok2 = false, ok3 = false;

        // Iterate submasks s of M where s = p - 1 (so p >= 3 odd, (p - 1) & 1 == 0 => s even)
        // Faster: iterate 2*q = M - s, i.e. submasks s2 of (M >> 1) representing q
        u64 Mh = M >> 1;
        for (u64 q = Mh; q >= 3; q = (q - 1ULL) & Mh) {
            if ((q & 1ULL) == 0) continue;  // q >= 3 odd (q=2 has pop=1 < 3 anyway)
            int pq = popcount64(q);
            if (pq < 3) continue;
            u64 p = n - (q << 1);
            if (p < 3) continue;
            int pp = popcount64(p);
            if (pp < 3) continue;
            if (gb::is_odd_prime(gOdd.data(), q) && gb::is_odd_prime(gOdd.data(), p)) {
                ok2 = true;
                if (w <= 4) ++r.thmViol;
                if (pq >= 4 && pp >= 4) {
                    ok3 = true;
                    if (w <= 6) ++r.thmViol;
                    break;
                }
            }
        }

        if (w < 32) {
            ++r.wTot[w];
            if (ok2) ++r.wHit2[w];
            else if (n < r.minFail2[w]) r.minFail2[w] = n;
            if (ok3) ++r.wHit3[w];
            else if (n < r.minFail3[w]) r.minFail3[w] = n;
        }
        if (ok2) ++r.hit2;
        if (ok3) ++r.hit3;
    }
}

int main(int argc, char** argv) {
    gN = (argc > 1) ? (u64)std::strtod(argv[1], nullptr) : 100000000ULL;
    if (gN < 30003ULL) gN = 30003ULL;
    unsigned nThreads = (argc > 2) ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (nThreads == 0) nThreads = 4;

    auto t0 = std::chrono::steady_clock::now();
    gb::build_odd_bitset(gN, gOdd);
    auto t1 = std::chrono::steady_clock::now();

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
        agg.hit2 += t.res.hit2;
        agg.hit3 += t.res.hit3;
        agg.thmViol += t.res.thmViol;
        for (int w = 0; w < 32; ++w) {
            agg.wTot[w] += t.res.wTot[w];
            agg.wHit2[w] += t.res.wHit2[w];
            agg.wHit3[w] += t.res.wHit3[w];
            if (t.res.minFail2[w] < agg.minFail2[w]) agg.minFail2[w] = t.res.minFail2[w];
            if (t.res.minFail3[w] < agg.minFail3[w]) agg.minFail3[w] = t.res.minFail3[w];
        }
    }

    // Built-in direct ripple-carry brute-force check on [7, 10003]
    u64 bfViol = 0;
    for (u64 n = 7; n <= 10003ULL; n += 4) {
        int w = popcount64(n - 1ULL);
        bool f2 = false, f3 = false;
        for (u64 q = 3; 2ULL * q < n; q += 2) {
            if (!gb::is_odd_prime(gOdd.data(), q)) continue;
            u64 p = n - 2ULL * q;
            if (p >= 3 && gb::is_odd_prime(gOdd.data(), p) && directBinaryCarries(p, 2ULL * q) == 0) {
                int pp = popcount64(p), pq = popcount64(q);
                if (pp >= 3 && pq >= 3) f2 = true;
                if (pp >= 4 && pq >= 4) f3 = true;
            }
        }
        if (f2 && w < 32 && agg.minFail2[w] == n) ++bfViol;
        if (f3 && w < 32 && agg.minFail3[w] == n) ++bfViol;
    }

    auto t2 = std::chrono::steady_clock::now();
    double sSieve = std::chrono::duration<double>(t1 - t0).count();
    double sScan = std::chrono::duration<double>(t2 - t1).count();

    auto findWCrit = [&](const u64* hitArr) {
        int wc = -1;
        for (int w = 2; w < 26; ++w) {
            if (agg.wTot[w] > 0 && hitArr[w] == agg.wTot[w]) {
                if (wc == -1) wc = w;
            } else if (agg.wTot[w] > 0) wc = -1;
        }
        return wc;
    };

    std::printf("Fermat-Free (k>=2) & 2-Sparse-Free (k>=3) Zero-Carry Lemoine (N = %llu, threads = %u):\n",
                (unsigned long long)gN, nThreads);
    std::printf("Sieve: %.2f s | Census: %.2f s | Thm viol: %llu | BF viol [7..10003]: %llu\n",
                sSieve, sScan, (unsigned long long)agg.thmViol, (unsigned long long)bfViol);
    std::printf("k >= 2 (pop >= 3): %llu / %llu (%.5f%%) | w_crit = %d | w=11 fails=%llu\n",
                (unsigned long long)agg.hit2, (unsigned long long)agg.tot,
                100.0 * (double)agg.hit2 / (double)agg.tot, findWCrit(agg.wHit2),
                (unsigned long long)(agg.wTot[11] - agg.wHit2[11]));
    std::printf("  b_2(2..11):");
    for (int w = 2; w <= 11; ++w) {
        if (agg.minFail2[w] != ~0ULL) std::printf(" %d:%llu", w, (unsigned long long)agg.minFail2[w]);
    }
    std::printf("\n");
    std::printf("k >= 3 (pop >= 4): %llu / %llu (%.5f%%) | w_crit = %d | w=12 fails=%llu\n",
                (unsigned long long)agg.hit3, (unsigned long long)agg.tot,
                100.0 * (double)agg.hit3 / (double)agg.tot, findWCrit(agg.wHit3),
                (unsigned long long)(agg.wTot[12] - agg.wHit3[12]));
    std::printf("  b_3(2..12):");
    for (int w = 2; w <= 12; ++w) {
        if (agg.minFail3[w] != ~0ULL) std::printf(" %d:%llu", w, (unsigned long long)agg.minFail3[w]);
    }
    std::printf("\n");
    return (agg.thmViol == 0 && bfViol == 0) ? 0 : 1;
}
