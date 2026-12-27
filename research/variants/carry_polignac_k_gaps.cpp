// carry_polignac_k_gaps.cpp - Zero-Borrow Prime Gap Comet D_0(2k; N), 2^{-w} Thinning Law
//                             & Mod-4/8 Locking Laws.
//
// For even gap 2k >= 2 and odd primes q, p = q + 2k <= N:
//   p - q = 2k has zero binary borrows iff (q & (2k)) == 0.
//
// Proved Mod-4 / Mod-8 Locking Laws:
//   1. If 2k == 2 (mod 4) (bit 1 set): q == 1 (mod 4) ALWAYS.
//   2. If 2k == 4, 6 (mod 8) (bit 2 set): q in {1, 3} (mod 8) ALWAYS.
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/variants/carry_polignac_k_gaps.cpp -o build/carry_polignac_k_gaps
// Usage: build/carry_polignac_k_gaps [N=1e7] [Kmax=2000] [threads]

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
static std::vector<u64> gOddPrimes;
static u64 gLim = 0;

static inline bool isOddP(u64 x) {
    if (x < 3 || !(x & 1ULL) || x > gLim) return false;
    u64 i = x >> 1;
    return (gOdd[i >> 6] >> (i & 63)) & 1ULL;
}

static int rippleBorrows(u64 p, u64 q) {
    int borrows = 0;
    int b = 0;
    while (p || q) {
        int d = (int)(p & 1ULL) - (int)(q & 1ULL) - b;
        if (d < 0) { ++borrows; b = 1; }
        else { b = 0; }
        p >>= 1;
        q >>= 1;
    }
    return borrows;
}

struct GapRes {
    u64 gap = 0, dOrd = 0, d0 = 0, viol = 0;
};

struct Task {
    size_t idx0, idx1;
    std::vector<GapRes>* res;
};

static void worker(void* arg) {
    Task* t = static_cast<Task*>(arg);
    auto& res = *t->res;
    for (size_t idx = t->idx0; idx < t->idx1; ++idx) {
        u64 g = (u64)(idx + 1) * 2ULL;
        u64 maxQ = (gLim > g) ? (gLim - g) : 0ULL;
        u64 dOrd = 0, d0 = 0, viol = 0;
        bool needMod4 = ((g & 2ULL) != 0);
        bool needMod8 = ((g & 4ULL) != 0);
        for (u64 q : gOddPrimes) {
            if (q > maxQ) break;
            if (isOddP(q + g)) {
                ++dOrd;
                if ((q & g) == 0) {
                    ++d0;
                    if (needMod4 && (q & 3ULL) != 1ULL) ++viol;
                    if (needMod8 && (q & 4ULL) != 0ULL) ++viol;
                }
            }
        }
        res[idx] = {g, dOrd, d0, viol};
    }
}

int main(int argc, char** argv) {
    u64 N = (argc > 1) ? (u64)std::strtod(argv[1], nullptr) : 10000000ULL;
    u64 Kmax = (argc > 2) ? (u64)std::strtod(argv[2], nullptr) : 2000ULL;
    unsigned nT = (argc > 3) ? (unsigned)std::atoi(argv[3]) : gb::hardwareThreads();
    if (nT < 1) nT = 1;
    N = std::max<u64>(N, 50000ULL);
    Kmax = std::max<u64>(Kmax, 200ULL);
    Kmax &= ~1ULL;

    auto t0 = std::chrono::steady_clock::now();
    gLim = N;
    gb::build_odd_bitset(gLim, gOdd);
    for (u64 p = 3; p <= gLim; p += 2) {
        if (isOddP(p)) gOddPrimes.push_back(p);
    }
    auto t1 = std::chrono::steady_clock::now();

    // Built-in brute-force borrow-count check for gaps 2k in [2, 200] up to 50000.
    u64 bfLim = std::min<u64>(gLim, 50000ULL);
    u64 bfMismatch = 0;
    for (u64 g = 2; g <= 200; g += 2) {
        u64 maxQ = (bfLim > g) ? (bfLim - g) : 0ULL;
        for (u64 q : gOddPrimes) {
            if (q > maxQ) break;
            if (isOddP(q + g)) {
                bool b0 = (rippleBorrows(q + g, q) == 0);
                bool a0 = ((q & g) == 0);
                if (b0 != a0) ++bfMismatch;
            }
        }
    }

    size_t nGaps = (size_t)(Kmax / 2);
    std::vector<GapRes> res(nGaps);
    std::vector<Task> tasks(nT);
    std::vector<gb::Thread> threads;
    for (unsigned i = 0; i < nT; ++i) {
        tasks[i].idx0 = (nGaps * i) / nT;
        tasks[i].idx1 = (i + 1 == nT) ? nGaps : (nGaps * (i + 1)) / nT;
        tasks[i].res = &res;
        threads.emplace_back(worker, &tasks[i]);
    }
    for (auto& th : threads) th.join();
    auto t2 = std::chrono::steady_clock::now();

    u64 lawViol = 0;
    u64 peakD0 = 0, peakGap = 0;
    double sumW[16] = {0};
    u64 cntW[16] = {0};
    double sum0Mod6 = 0, sum24Mod6 = 0;
    u64 cnt0Mod6 = 0, cnt24Mod6 = 0;

    for (const auto& r : res) {
        lawViol += r.viol;
        if (r.d0 > peakD0) { peakD0 = r.d0; peakGap = r.gap; }
        int w = __builtin_popcountll(r.gap);
        double norm = (double)(1ULL << w) * (double)r.d0 / (double)r.dOrd;
        if (w < 16) { sumW[w] += norm; ++cntW[w]; }
        if (r.gap % 6ULL == 0) { sum0Mod6 += norm; ++cnt0Mod6; }
        else { sum24Mod6 += norm; ++cnt24Mod6; }
    }

    std::printf("Zero-Borrow Prime Gap Comet D_0(2k; N) (N = %llu, 2k in [2, %llu], threads = %u)\n",
                (unsigned long long)N, (unsigned long long)Kmax, nT);
    std::printf("Sieve: %.2f s | Scan: %.2f s | BF mismatches [2,200]: %llu | Mod-4/8 viol: %llu\n\n",
                std::chrono::duration<double>(t1 - t0).count(),
                std::chrono::duration<double>(t2 - t1).count(),
                (unsigned long long)bfMismatch, (unsigned long long)lawViol);

    std::printf("First 15 even gaps 2k = 2..30:\n");
    std::printf("  2k | w |       D_ord |         D_0 | 2^w * D_0 / D_ord\n");
    for (size_t i = 0; i < 15 && i < res.size(); ++i) {
        const auto& r = res[i];
        int w = __builtin_popcountll(r.gap);
        double norm = (double)(1ULL << w) * (double)r.d0 / (double)r.dOrd;
        std::printf("  %2llu | %d | %11llu | %11llu | %17.5f\n",
                    (unsigned long long)r.gap, w,
                    (unsigned long long)r.dOrd, (unsigned long long)r.d0, norm);
    }

    std::printf("\n2^{-w} Thinning Law by weight w = popcount(2k):\n");
    for (int w = 1; w <= 10; ++w) {
        if (!cntW[w]) continue;
        std::printf("  w = %2d (%3llu gaps): mean(2^w * D_0 / D_ord) = %.5f\n",
                    w, (unsigned long long)cntW[w], sumW[w] / (double)cntW[w]);
    }
    double m0 = sum0Mod6 / (double)cnt0Mod6;
    double m24 = sum24Mod6 / (double)cnt24Mod6;
    std::printf("\nMod-6 mean(2^w * D_0 / D_ord): 0 mod 6 = %.5f | 2,4 mod 6 = %.5f | ratio = %.5f\n",
                m0, m24, m0 / m24);
    std::printf("Peak D_0(2k) in [2, %llu]: D_0(%llu) = %llu\n",
                (unsigned long long)Kmax, (unsigned long long)peakGap, (unsigned long long)peakD0);
    return (bfMismatch == 0 && lawViol == 0) ? 0 : 1;
}
