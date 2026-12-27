// carry_mobius_goldbach.cpp - Mobius-Signed Carry-Optimal Estermann Goldbach
//                             (mu(q) = +1 vs mu(q) = -1) & Submask Mobius Cancellation.
//
// For even n >= 6, M = n - 2:
//   Consider carry-optimal Estermann representations n = p + q with
//   p = 1|s odd prime, q = 1|(M^s) >= 3 odd squarefree (s proper non-empty submask of M).
//   1. Separate coverage by sign of mu(q) in {+1, -1}:
//      - mu(q) = +1: even number of distinct odd prime factors (e.g., odd semiprimes p1*p2).
//      - mu(q) = -1: odd number of distinct odd prime factors (includes all odd primes!).
//   2. Submask Mobius Cancellation scan on [1000, 1e6]:
//      S_mu(n) = sum_{s subseteq M, 1|s prime} mu(1|(M^s)),
//      C_sf(n) = sum_{s subseteq M, 1|s prime} |mu(1|(M^s))|.
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/variants/carry_mobius_goldbach.cpp -o build/carry_mobius_goldbach
// Usage: build/carry_mobius_goldbach [N=1e8] [threads]

#define __USE_MINGW_ANSI_STDIO 1
#include <algorithm>
#include <chrono>
#include <cmath>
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
static std::vector<int8_t> gMuOdd;  // gMuOdd[x >> 1] = mu(x) in {-1, 0, +1} for odd x <= gLim
static u64 gLim = 0;

static inline bool isOddP(u64 x) {
    if (x < 3 || !(x & 1) || x > gLim) return false;
    u64 i = x >> 1;
    return (gOdd[i >> 6] >> (i & 63)) & 1ULL;
}

static inline int8_t muOdd(u64 x) {
    if (x < 1 || !(x & 1) || x > gLim) return 0;
    return gMuOdd[x >> 1];
}

// Exact segmented odd-only Mobius sieve up to lim (uses ~1 MB scratch + 0.5*lim bytes output).
static void buildOddMobius(u64 lim) {
    gMuOdd.assign((lim >> 1) + 2, 0);
    gMuOdd[0] = 1;  // mu(1) = +1

    u64 root = (u64)std::sqrt((double)lim) + 2;
    std::vector<u64> smallP;
    for (u64 p = 3; p <= root; p += 2) {
        if (isOddP(p)) smallP.push_back(p);
    }

    const u64 segOdds = 131072ULL;  // 131k odd integers per segment (span 262,144)
    std::vector<int8_t> segMu(segOdds);
    std::vector<uint32_t> segProd(segOdds);

    for (u64 lo = 3; lo <= lim; lo += 2ULL * segOdds) {
        u64 hi = std::min<u64>(lim, lo + 2ULL * segOdds - 2ULL);
        u64 cnt = (hi - lo) / 2ULL + 1ULL;
        for (u64 i = 0; i < cnt; ++i) {
            segMu[i] = 1;
            segProd[i] = 1;
        }
        for (u64 p : smallP) {
            if (p * p > hi) break;
            u64 start = ((lo + p - 1) / p) * p;
            if ((start & 1ULL) == 0) start += p;
            for (u64 x = start; x <= hi; x += 2ULL * p) {
                u64 idx = (x - lo) >> 1;
                if (segMu[idx] != 0) {
                    segMu[idx] = (int8_t)(-segMu[idx]);
                    segProd[idx] *= (uint32_t)p;
                }
            }
            u64 p2 = p * p;
            u64 s2 = ((lo + p2 - 1) / p2) * p2;
            if ((s2 & 1ULL) == 0) s2 += p2;
            for (u64 x = s2; x <= hi; x += 2ULL * p2) {
                segMu[(x - lo) >> 1] = 0;
            }
        }
        for (u64 i = 0; i < cnt; ++i) {
            int8_t m = segMu[i];
            if (m != 0) {
                u64 x = lo + 2ULL * i;
                if ((u64)segProd[i] < x) m = (int8_t)(-m);
            }
            gMuOdd[(lo >> 1) + i] = m;
        }
    }
}

static int8_t trialMobius(u64 x) {
    int k = 0;
    for (u64 d = 3; d * d <= x; d += 2) {
        if (x % d == 0) {
            x /= d;
            if (x % d == 0) return 0;
            ++k;
        }
    }
    if (x > 1) ++k;
    return (k & 1) ? -1 : 1;
}

struct Task {
    u64 lo, hi;
    u64 tot = 0, okPos = 0, okNeg = 0;
    u64 totW[32] = {0}, okPosW[32] = {0}, okNegW[32] = {0};
    u64 minFailPosW[32], minFailNegW[32];
    Task() {
        for (int i = 0; i < 32; ++i) {
            minFailPosW[i] = ~0ULL;
            minFailNegW[i] = ~0ULL;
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

        bool fPos = false, fNeg = false;
        for (u64 s = (M - 1ULL) & M; s; s = (s - 1ULL) & M) {
            u64 p = 1ULL | s;
            if (!isOddP(p)) continue;
            u64 q = 1ULL | (M ^ s);
            int8_t mu = muOdd(q);
            if (mu == 1) fPos = true;
            else if (mu == -1) fNeg = true;
            if (fPos && fNeg) break;
        }
        if (fPos) { ++t->okPos; ++t->okPosW[w]; }
        else if (n < t->minFailPosW[w]) t->minFailPosW[w] = n;

        if (fNeg) { ++t->okNeg; ++t->okNegW[w]; }
        else if (n < t->minFailNegW[w]) t->minFailNegW[w] = n;
    }
}

struct CancelTask {
    u64 lo, hi;
    u64 cnt = 0;
    double sumNorm = 0.0, sumSqNorm = 0.0;
};

static void cancelWorker(void* arg) {
    CancelTask* t = static_cast<CancelTask*>(arg);
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        u64 M = n - 2ULL;
        int64_t smu = 0, csf = 0;
        for (u64 s = (M - 1ULL) & M; s; s = (s - 1ULL) & M) {
            if (!isOddP(1ULL | s)) continue;
            int8_t mu = muOdd(1ULL | (M ^ s));
            if (mu != 0) {
                smu += mu;
                ++csf;
            }
        }
        if (csf > 0) {
            ++t->cnt;
            t->sumNorm += (double)smu / (double)csf;
            t->sumSqNorm += (double)(smu * smu) / (double)csf;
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
    buildOddMobius(gLim);
    auto t1 = std::chrono::steady_clock::now();

    // Verify Mobius sieve on [3, 2000] against direct trial factorization.
    u64 muMismatch = 0;
    for (u64 x = 3; x <= 2000; x += 2) {
        if (muOdd(x) != trialMobius(x)) ++muMismatch;
    }

    // Part 1: Multithreaded coverage census over [6, N].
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

    // Part 2: Submask Mobius cancellation over [1000, min(N, 1e6)].
    u64 cN = std::min<u64>(N, 1000000ULL);
    std::vector<CancelTask> cTasks(nT);
    std::vector<gb::Thread> cThreads;
    u64 cEvens = (cN >= 1000) ? ((cN - 1000) / 2 + 1) : 0;
    for (unsigned i = 0; i < nT; ++i) {
        u64 idx0 = (cEvens * i) / nT;
        u64 idx1 = (i + 1 == nT) ? cEvens : (cEvens * (i + 1)) / nT;
        cTasks[i].lo = 1000 + 2 * idx0;
        cTasks[i].hi = (idx1 > idx0) ? (1000 + 2 * (idx1 - 1)) : 998;
        cThreads.emplace_back(cancelWorker, &cTasks[i]);
    }
    for (auto& th : cThreads) th.join();
    auto t3 = std::chrono::steady_clock::now();

    u64 tot = 0, okPos = 0, okNeg = 0;
    u64 totW[32] = {0}, okPosW[32] = {0}, okNegW[32] = {0};
    u64 minFailPosW[32], minFailNegW[32];
    for (int i = 0; i < 32; ++i) { minFailPosW[i] = ~0ULL; minFailNegW[i] = ~0ULL; }
    for (const auto& t : tasks) {
        tot += t.tot; okPos += t.okPos; okNeg += t.okNeg;
        for (int w = 0; w < 32; ++w) {
            totW[w] += t.totW[w];
            okPosW[w] += t.okPosW[w];
            okNegW[w] += t.okNegW[w];
            minFailPosW[w] = std::min(minFailPosW[w], t.minFailPosW[w]);
            minFailNegW[w] = std::min(minFailNegW[w], t.minFailNegW[w]);
        }
    }

    u64 cCnt = 0;
    double sumNorm = 0.0, sumSqNorm = 0.0;
    for (const auto& ct : cTasks) {
        cCnt += ct.cnt;
        sumNorm += ct.sumNorm;
        sumSqNorm += ct.sumSqNorm;
    }

    std::printf("Mobius-Signed Carry-Optimal Estermann (N = %llu, threads = %u)\n",
                (unsigned long long)N, nT);
    std::printf("Sieve+Mobius: %.2f s | Census: %.2f s | Cancel [1000, %llu]: %.2f s | mu mismatches [3,2000]: %llu\n\n",
                std::chrono::duration<double>(t1 - t0).count(),
                std::chrono::duration<double>(t2 - t1).count(),
                (unsigned long long)cN,
                std::chrono::duration<double>(t3 - t2).count(),
                (unsigned long long)muMismatch);

    std::printf("Even n in [6, N] (%llu integers):\n", (unsigned long long)tot);
    std::printf("  mu(q) = +1 : %11llu (%.5f%%)\n", (unsigned long long)okPos, 100.0 * (double)okPos / (double)tot);
    std::printf("  mu(q) = -1 : %11llu (%.5f%%)\n\n", (unsigned long long)okNeg, 100.0 * (double)okNeg / (double)tot);

    std::printf("By weight w = popcount(n - 2):\n");
    std::printf("  w |       total | fail(mu=+1) | e_+(w)      | fail(mu=-1) | e_-(w)\n");
    for (int w = 1; w <= 12; ++w) {
        if (!totW[w]) continue;
        u64 fp = totW[w] - okPosW[w];
        u64 fn = totW[w] - okNegW[w];
        char bp[32], bn[32];
        if (fp) std::snprintf(bp, sizeof(bp), "%llu", (unsigned long long)minFailPosW[w]);
        else std::snprintf(bp, sizeof(bp), "(none)");
        if (fn) std::snprintf(bn, sizeof(bn), "%llu", (unsigned long long)minFailNegW[w]);
        else std::snprintf(bn, sizeof(bn), "(none)");
        std::printf(" %2d | %11llu | %11llu | %-11s | %11llu | %-11s\n",
                    w, (unsigned long long)totW[w], (unsigned long long)fp, bp, (unsigned long long)fn, bn);
    }

    std::printf("\nSubmask Mobius Cancellation [1000, %llu] (%llu evens with C_sf > 0):\n",
                (unsigned long long)cN, (unsigned long long)cCnt);
    std::printf("  mean(S_mu / C_sf)           = %.6f\n", sumNorm / (double)cCnt);
    std::printf("  RMS sqrt(mean(S_mu^2/C_sf)) = %.6f\n", std::sqrt(sumSqNorm / (double)cCnt));
    return (muMismatch == 0) ? 0 : 1;
}
