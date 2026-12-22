// lemoine_comet.cpp - Zero-Carry Lemoine Comet L_0(n) (n = p + 2q, p & 2q == 0)
//                     for odd n == 3 (mod 4), Hardy-Littlewood Mod-3 Band Ratio,
//                     Bit-Parity Imbalance Oscillation, and Comparison vs Goldbach G_0(n - 1).
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/lemoine/lemoine_comet.cpp -o build/lemoine_comet
// Usage: build/lemoine_comet [N=1e6] [threads]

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
static u64 gLim = 0;

static inline bool isOddP(u64 x) {
    if (x < 3 || !(x & 1) || x > gLim) return false;
    u64 i = x >> 1;
    return (gOdd[i >> 6] >> (i & 63)) & 1ULL;
}

static inline u64 countL0(u64 n) {
    u64 M = n - 1ULL;  // bit 0 = 0, bit 1 = 1 (since n == 3 mod 4)
    u64 cnt = 0;
    // q = 2 (t = 4) when bit 2 of M is set and M != 4
    if ((M & 4ULL) && M != 4ULL && isOddP(1ULL | (M ^ 4ULL))) ++cnt;
    // Odd q: t = 2q has bit 1 set, so t = 2 | sub with sub subseteq M ^ 2.
    u64 Mhi = M ^ 2ULL;
    u64 sub = Mhi;
    for (;;) {
        u64 t = 2ULL | sub;
        u64 p = 1ULL | (M ^ t);
        if (p >= 3 && isOddP(t >> 1) && isOddP(p)) ++cnt;
        if (sub == 0) break;
        sub = (sub - 1) & Mhi;
    }
    return cnt;
}

static inline u64 countG0(u64 evenN) {
    u64 M = evenN - 2ULL;
    if ((M & (M - 1)) == 0) return 0;
    u64 cnt = 0;
    u64 msb = 1ULL << (63 - __builtin_clzll(M));
    u64 Mlo = M ^ msb;
    for (u64 s = Mlo; s; s = (s - 1) & Mlo) {
        if (isOddP(1ULL | s) && isOddP(1ULL | (M ^ s))) ++cnt;
    }
    return cnt;
}

struct Task {
    u64 lo, hi;
    u64 cnt = 0;
    u64 sumL0 = 0, sumG0 = 0;
    double sumRatioLG = 0.0;
    u64 cntRatioLG = 0;
    u64 peakL0 = 0, peakN = 0;
    int peakW = 0;
    double sumRhoMod24[24] = {0.0};
    u64 cntMod24[24] = {0};
    double sumRhoMod3[3] = {0.0};
    u64 cntMod3[3] = {0};
    double sumRhoImb[16] = {0.0};
    u64 cntImb[16] = {0};
};

static void worker(void* arg) {
    Task* t = static_cast<Task*>(arg);
    const u64 kEvenMask = 0x5555555555555555ULL;
    const u64 kOddMask = 0xAAAAAAAAAAAAAAAAULL;
    u64 start = t->lo;
    if ((start & 3ULL) != 3ULL) start += (3ULL - (start & 3ULL)) & 3ULL;
    for (u64 n = start; n <= t->hi; n += 4) {
        u64 M = n - 1ULL;
        int w = __builtin_popcountll(M);
        u64 l0 = countL0(n);
        u64 g0 = countG0(n - 1ULL);
        ++t->cnt;
        t->sumL0 += l0;
        t->sumG0 += g0;
        if (g0 > 0) {
            t->sumRatioLG += (double)l0 / (double)g0;
            ++t->cntRatioLG;
        }
        if (l0 > t->peakL0 || (l0 == t->peakL0 && n < t->peakN)) {
            t->peakL0 = l0;
            t->peakN = n;
            t->peakW = w;
        }
        double ln = std::log((double)n);
        double rho = (double)l0 * ln * ln / (double)(1ULL << (w - 1));
        int m24 = (int)(n % 24);
        t->sumRhoMod24[m24] += rho;
        ++t->cntMod24[m24];
        int m3 = (int)(n % 3);
        t->sumRhoMod3[m3] += rho;
        ++t->cntMod3[m3];
        int we = __builtin_popcountll(M & kEvenMask);
        int wo = __builtin_popcountll(M & kOddMask);
        int imb = std::abs(we - wo);
        if (imb >= 16) imb = 15;
        t->sumRhoImb[imb] += rho;
        ++t->cntImb[imb];
    }
}

int main(int argc, char** argv) {
    u64 N = (argc > 1) ? (u64)std::strtod(argv[1], nullptr) : 1000000ULL;
    unsigned nT = (argc > 2) ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (nT < 1) nT = 1;
    if (N < 1000ULL) N = 1000ULL;

    auto t0 = std::chrono::steady_clock::now();
    gLim = N;
    gb::build_odd_bitset(gLim, gOdd);
    auto t1 = std::chrono::steady_clock::now();

    std::vector<Task> tasks(nT);
    std::vector<gb::Thread> threads;
    u64 span = (N >= 7) ? (N - 7 + 1) : 0;
    for (unsigned i = 0; i < nT; ++i) {
        u64 lo = 7 + (span * i) / nT;
        u64 hi = (i + 1 == nT) ? N : (7 + (span * (i + 1)) / nT - 1);
        tasks[i].lo = lo;
        tasks[i].hi = hi;
        threads.emplace_back(worker, &tasks[i]);
    }
    for (auto& th : threads) th.join();
    auto t2 = std::chrono::steady_clock::now();

    u64 cnt = 0, sumL0 = 0, sumG0 = 0, cntRatioLG = 0, peakL0 = 0, peakN = 0;
    int peakW = 0;
    double sumRatioLG = 0.0;
    double sumRhoMod24[24] = {0.0}, sumRhoMod3[3] = {0.0}, sumRhoImb[16] = {0.0};
    u64 cntMod24[24] = {0}, cntMod3[3] = {0}, cntImb[16] = {0};
    for (const auto& t : tasks) {
        cnt += t.cnt;
        sumL0 += t.sumL0;
        sumG0 += t.sumG0;
        sumRatioLG += t.sumRatioLG;
        cntRatioLG += t.cntRatioLG;
        if (t.peakL0 > peakL0 || (t.peakL0 == peakL0 && t.peakN < peakN)) {
            peakL0 = t.peakL0;
            peakN = t.peakN;
            peakW = t.peakW;
        }
        for (int m = 0; m < 24; ++m) { sumRhoMod24[m] += t.sumRhoMod24[m]; cntMod24[m] += t.cntMod24[m]; }
        for (int m = 0; m < 3; ++m) { sumRhoMod3[m] += t.sumRhoMod3[m]; cntMod3[m] += t.cntMod3[m]; }
        for (int k = 0; k < 16; ++k) { sumRhoImb[k] += t.sumRhoImb[k]; cntImb[k] += t.cntImb[k]; }
    }

    std::printf("Zero-Carry Lemoine Comet L_0(n) (N = %llu, n == 3 mod 4, threads = %u)\n",
                (unsigned long long)N, nT);
    std::printf("Sieve: %.2f s | Comet scan: %.2f s | Total n == 3 (mod 4): %llu\n\n",
                std::chrono::duration<double>(t1 - t0).count(),
                std::chrono::duration<double>(t2 - t1).count(),
                (unsigned long long)cnt);

    std::printf("First 25 values L_0(7, 11, ..., 103):\n  ");
    for (int i = 0; i < 25; ++i) {
        u64 n = 7 + 4 * (u64)i;
        std::printf("%llu%s", (unsigned long long)countL0(n), (i < 24) ? ", " : "\n");
    }
    std::printf("\nPeak: L_0(%llu) = %llu  (hex = 0x%llX, w = %d)\n",
                (unsigned long long)peakN, (unsigned long long)peakL0,
                (unsigned long long)peakN, peakW);
    std::printf("Lemoine vs Goldbach G_0(n - 1): sum L_0 / sum G_0 = %.5f | mean(L_0 / G_0 | G_0>0) = %.5f\n\n",
                (double)sumL0 / (double)sumG0, sumRatioLG / (double)cntRatioLG);

    std::printf("Mean normalized rho_L(n) = L_0(n) * ln^2(n) / 2^(w-1) by n mod 24:\n");
    for (int m : {3, 7, 11, 15, 19, 23}) {
        std::printf("  n == %2d (mod 24): %.4f  (count = %llu)\n",
                    m, sumRhoMod24[m] / (double)cntMod24[m], (unsigned long long)cntMod24[m]);
    }
    double r0 = sumRhoMod3[0] / (double)cntMod3[0];
    double r1 = sumRhoMod3[1] / (double)cntMod3[1];
    double r2 = sumRhoMod3[2] / (double)cntMod3[2];
    double r12 = (sumRhoMod3[1] + sumRhoMod3[2]) / (double)(cntMod3[1] + cntMod3[2]);
    std::printf("\nHardy-Littlewood mod-3 bands: rho(0)=%.4f, rho(1)=%.4f, rho(2)=%.4f | ratio 0 / {1,2} = %.4f\n\n",
                r0, r1, r2, r0 / r12);

    std::printf("Mean rho_L(n) by bit-parity imbalance |w_even(M) - w_odd(M)|:\n");
    for (int k = 0; k <= 8; ++k) {
        if (!cntImb[k]) continue;
        std::printf("  imbalance = %d : %.4f  (count = %llu)\n",
                    k, sumRhoImb[k] / (double)cntImb[k], (unsigned long long)cntImb[k]);
    }
    return 0;
}
