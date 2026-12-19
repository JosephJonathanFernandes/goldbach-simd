// carry_weight_balance.cpp - Perfectly Balanced Carry-Optimal Goldbach (|pop(p)-pop(q)| <= 1)
//                            & Fermat-Prime k_min(n) Sparsity Spectrum.
//
// For even n >= 6, M = n - 2, w = popcount(M):
//   A carry-optimal pair (p, q) = (1|s, 1|(M^s)) has pop(p) + pop(q) = w + 2.
//   1. Balanced-Weight Goldbach: |pop(p) - pop(q)| <= 1 iff pop(s) = floor(w / 2).
//      Candidate count is C(w, floor(w/2)) ~ 2^w / sqrt(pi w / 2).
//   2. Sparsest-Weight Witness k_min(n) = min { pop(s) : 1|s, 1|(M^s) prime, 1 <= pop(s) <= w/2 }.
//      Exact Fermat-Prime Theorem: k_min(n) = 1 iff M has bit a set with 2^a + 1 a Fermat prime
//      (for N <= 10^8, a in {1, 2, 4, 8, 16}, p in {3, 5, 17, 257, 65537}) and n - (2^a + 1) prime.
//
// Build: g++ -O3 -std=c++14 -Wall -Wno-format -Iinclude research/carry/carry_weight_balance.cpp -o build/carry_weight_balance
// Usage: build/carry_weight_balance [N=1e8] [threads]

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

// Check if there exists s subseteq M with popcount(s) == k such that 1|s and 1|(M^s) are prime.
// bits[0..w-1] holds the individual 1-bit values (1ULL << pos) of M.
static inline bool hasWeightK(u64 M, const u64* bits, int w, int k) {
    if (k <= 0 || k >= w) return false;
    // Special fast paths for k = 1, 2, 3.
    if (k == 1) {
        // Exact Fermat-prime check for N <= 2^32: a in {1, 2, 4, 8, 16}.
        static const u64 fermatBits[5] = {1ULL << 1, 1ULL << 2, 1ULL << 4, 1ULL << 8, 1ULL << 16};
        for (int i = 0; i < 5; ++i) {
            u64 b = fermatBits[i];
            if ((M & b) && isOddP(1ULL | (M ^ b))) return true;
        }
        return false;
    }
    if (k == 2) {
        for (int i = 0; i < w; ++i) {
            u64 bi = bits[i];
            for (int j = i + 1; j < w; ++j) {
                u64 s = bi | bits[j];
                if (isOddP(1ULL | s) && isOddP(1ULL | (M ^ s))) return true;
            }
        }
        return false;
    }
    if (k == 3) {
        for (int i = 0; i < w; ++i) {
            u64 bi = bits[i];
            for (int j = i + 1; j < w; ++j) {
                u64 bij = bi | bits[j];
                for (int r = j + 1; r < w; ++r) {
                    u64 s = bij | bits[r];
                    if (isOddP(1ULL | s) && isOddP(1ULL | (M ^ s))) return true;
                }
            }
        }
        return false;
    }

    // General Gosper's hack on compressed indices [0..m-1].
    // If 2*k == w, fix highest bit (w-1) to 0 by symmetry and choose k from [0..w-2].
    int m = (2 * k == w) ? (w - 1) : w;
    u64 comb = (1ULL << k) - 1ULL;
    u64 limit = 1ULL << m;
    while (comb < limit) {
        u64 s = 0;
        u64 tmp = comb;
        while (tmp) {
            int idx = __builtin_ctzll(tmp);
            s |= bits[idx];
            tmp &= tmp - 1;
        }
        if (isOddP(1ULL | s) && isOddP(1ULL | (M ^ s))) return true;
        u64 c = comb & (~comb + 1ULL);
        u64 r = comb + c;
        comb = (((r ^ comb) >> 2) / c) | r;
    }
    return false;
}

struct Task {
    u64 lo, hi;
    u64 tot = 0, okBal = 0;
    u64 totW[32] = {0}, okBalW[32] = {0};
    u64 minFailBalW[32];
    u64 kminHist[18] = {0};  // 0 = no carry-optimal pair, 1..15 = k_min(n)
    u64 maxKmin = 0, maxKminN = 0;
    Task() {
        for (int i = 0; i < 32; ++i) minFailBalW[i] = ~0ULL;
    }
};

static void worker(void* arg) {
    Task* t = static_cast<Task*>(arg);
    u64 bits[32];
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        u64 M = n - 2;
        int w = 0;
        u64 tmp = M;
        while (tmp) {
            u64 lsb = tmp & (~tmp + 1ULL);
            bits[w++] = lsb;
            tmp ^= lsb;
        }
        ++t->tot;
        ++t->totW[w];

        int kBal = w / 2;
        bool balOk = (w >= 2) && hasWeightK(M, bits, w, kBal);
        if (balOk) {
            ++t->okBal;
            ++t->okBalW[w];
        } else {
            if (n < t->minFailBalW[w]) t->minFailBalW[w] = n;
        }

        // Find exact k_min(n) in 1 .. floor(w / 2).
        int kFound = 0;
        for (int k = 1; k <= kBal; ++k) {
            if (k == kBal) {
                if (balOk) kFound = k;
            } else if (hasWeightK(M, bits, w, k)) {
                kFound = k;
                break;
            }
        }
        ++t->kminHist[kFound < 18 ? kFound : 17];
        if ((u64)kFound > t->maxKmin) {
            t->maxKmin = (u64)kFound;
            t->maxKminN = n;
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

    u64 tot = 0, okBal = 0;
    u64 totW[32] = {0}, okBalW[32] = {0}, minFailBalW[32];
    u64 kminHist[18] = {0};
    u64 maxKmin = 0, maxKminN = 0;
    for (int i = 0; i < 32; ++i) minFailBalW[i] = ~0ULL;
    for (const auto& t : tasks) {
        tot += t.tot;
        okBal += t.okBal;
        for (int w = 0; w < 32; ++w) {
            totW[w] += t.totW[w];
            okBalW[w] += t.okBalW[w];
            if (t.minFailBalW[w] < minFailBalW[w]) minFailBalW[w] = t.minFailBalW[w];
        }
        for (int k = 0; k < 18; ++k) kminHist[k] += t.kminHist[k];
        if (t.maxKmin > maxKmin || (t.maxKmin == maxKmin && t.maxKminN < maxKminN)) {
            maxKmin = t.maxKmin;
            maxKminN = t.maxKminN;
        }
    }

    double sSec = std::chrono::duration<double>(t1 - t0).count();
    double cSec = std::chrono::duration<double>(t2 - t1).count();
    std::printf("Balanced-Weight Carry-Optimal Goldbach & k_min(n) Spectrum (N = %llu, threads = %u)\n",
                (unsigned long long)N, nT);
    std::printf("Sieve: %.2f s | Census: %.2f s\n\n", sSec, cSec);
    std::printf("Balanced (|pop(p)-pop(q)| <= 1): %llu / %llu (%.5f%%)\n\n",
                (unsigned long long)okBal, (unsigned long long)tot,
                100.0 * (double)okBal / (double)tot);

    std::printf("Balanced-weight breakdown by w = popcount(n - 2):\n");
    std::printf("  w |       total |     failing |   fail%%  |    a_bal(w)\n");
    for (int w = 1; w <= 26; ++w) {
        if (!totW[w]) continue;
        u64 fail = totW[w] - okBalW[w];
        if (fail) {
            std::printf(" %2d | %11llu | %11llu | %7.4f%% | %11llu\n",
                        w, (unsigned long long)totW[w], (unsigned long long)fail,
                        100.0 * (double)fail / (double)totW[w], (unsigned long long)minFailBalW[w]);
        } else {
            std::printf(" %2d | %11llu |           0 |  0.0000%% |      (none)\n",
                        w, (unsigned long long)totW[w]);
        }
    }

    std::printf("\nMinimal-weight witness k_min(n) distribution (0 = not carry-optimal):\n");
    for (int k = 0; k <= 12; ++k) {
        if (!kminHist[k]) continue;
        std::printf("  k_min = %2d : %11llu (%.5f%%)\n",
                    k, (unsigned long long)kminHist[k], 100.0 * (double)kminHist[k] / (double)tot);
    }
    std::printf("  Max k_min(n) observed = %llu at n = %llu\n",
                (unsigned long long)maxKmin, (unsigned long long)maxKminN);
    return 0;
}
