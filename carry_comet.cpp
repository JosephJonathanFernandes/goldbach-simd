// carry_comet.cpp - Exact Carry-Optimal Goldbach Comet G_0(n) & Singular-Series / Bit-Parity Analysis
//
// Defines G_0(n) = #{ odd primes p <= n/2 : n - p prime AND carries(p, n - p) = v_2(n) }
//                = #{ proper submasks s c M = n - 2 (with top bit clear) : 1|s and 1|(M^s) both prime }.
//
// Computes exact G_0(n) for all even n in [6, N] (default N = 10^6, 12 threads), analyzes:
//   1. Normalized Hardy-Littlewood ratio rho_0(n) = G_0(n) * ln^2(n) / 2^{w-1} by n mod 6 and n mod 8
//   2. Effect of bit-position parity imbalance |w_even - w_odd| (which governs 1 + s mod 3!)
//   3. Global maximum G_0(n) up to N and exports summary CSV for plotting figures/carry_comet.png.
//
// Build: g++ -O3 -march=native -std=c++14 -Wall -Wno-format carry_comet.cpp -o carry_comet
// Usage: carry_comet [N=1e6] [threads] [csv_out]

#define __USE_MINGW_ANSI_STDIO 1
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

#if defined(_WIN32) && defined(__GNUC__) && !defined(_GLIBCXX_HAS_GTHREADS)
#  define GB_WIN32_THREADS 1
#  define WIN32_LEAN_AND_MEAN
#  ifndef NOMINMAX
#    define NOMINMAX
#  endif
#  include <windows.h>
#  undef small
#else
#  include <thread>
#endif

typedef uint64_t u64;
typedef uint32_t u32;

namespace gb {
#ifdef GB_WIN32_THREADS
class Thread {
    HANDLE h_ = nullptr;
    struct Ctx { void (*fn)(void*); void* arg; };
    static DWORD WINAPI tramp(LPVOID p) { Ctx* c = (Ctx*)p; c->fn(c->arg); delete c; return 0; }
public:
    Thread(void (*fn)(void*), void* arg) { h_ = CreateThread(nullptr, 0, tramp, new Ctx{fn, arg}, 0, nullptr); }
    Thread(Thread&& o) : h_(o.h_) { o.h_ = nullptr; }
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
static void sieveOdd(u64 lim) {
    gOdd.assign(lim / 128 + 2, ~0ULL);
    gOdd[0] &= ~1ULL;
    u64* B = gOdd.data();
    for (u64 p = 3; p * p <= lim; p += 2)
        if ((B[(p >> 1) >> 6] >> ((p >> 1) & 63)) & 1ULL)
            for (u64 m = p * p; m <= lim; m += 2 * p)
                B[(m >> 1) >> 6] &= ~(1ULL << ((m >> 1) & 63));
}
static inline bool isOddP(u64 x) {
    u64 i = x >> 1;
    return (gOdd[i >> 6] >> (i & 63)) & 1ULL;
}

static std::vector<u32> gG0; // exact G_0(n) stored at index (n - 6) / 2

struct CometTask {
    u64 lo, hi;
    double sumRhoMod6[6] = {0}; u64 cntMod6[6] = {0};
    double sumRhoMod8[8] = {0}; u64 cntMod8[8] = {0};
    double sumRhoImb[24] = {0}; u64 cntImb[24] = {0};
    u32 maxG0 = 0; u64 maxG0N = 0;
};

static void worker(void* arg) {
    CometTask* t = static_cast<CometTask*>(arg);
    const u64 EVEN_BITS = 0x5555555555555555ULL;
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        const u64 M = n - 2;
        const int w = __builtin_popcountll(M);
        const u64 lo = M ^ (1ULL << (63 - __builtin_clzll(M)));
        u32 cnt = 0;
        for (u64 s = lo & (0ULL - lo); s != 0; s = (s - lo) & lo) {
            if (isOddP(1ULL | s) && isOddP(1ULL | (M ^ s))) ++cnt;
        }
        gG0[(n - 6) >> 1] = cnt;
        if (cnt > t->maxG0 || (cnt == t->maxG0 && n < t->maxG0N)) {
            t->maxG0 = cnt; t->maxG0N = n;
        }
        // Accumulate normalized ratio rho_0 = G_0(n) * ln^2(n) / 2^{w-1} for w >= 8 (asymptotic regime)
        if (w >= 8 && n >= 10000) {
            double ln = std::log((double)n);
            double rho = (double)cnt * ln * ln / (double)(1ULL << (w - 1));
            t->sumRhoMod6[n % 6] += rho; ++t->cntMod6[n % 6];
            t->sumRhoMod8[n & 7] += rho; ++t->cntMod8[n & 7];
            int wEven = __builtin_popcountll(M & EVEN_BITS);
            int wOdd = w - wEven;
            int imb = std::abs(wEven - wOdd);
            if (imb < 24) { t->sumRhoImb[imb] += rho; ++t->cntImb[imb]; }
        }
    }
}

int main(int argc, char** argv) {
    using Clock = std::chrono::steady_clock;
    auto t0 = Clock::now();
    u64 N = argc > 1 ? (u64)std::llround(std::strtod(argv[1], nullptr)) : 1000000ULL;
    if (N & 1) --N;
    unsigned T = argc > 2 ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (T == 0) T = 1;
    const char* csvPath = argc > 3 ? argv[3] : nullptr;

    sieveOdd(N + 2);
    const u64 numEvens = (N - 6) / 2 + 1;
    gG0.assign(numEvens, 0);

    std::vector<CometTask> tasks(T);
    for (unsigned i = 0; i < T; ++i) {
        tasks[i].lo = 6 + 2 * ((numEvens * i) / T);
        tasks[i].hi = 6 + 2 * (((numEvens * (i + 1)) / T) - 1);
    }
    std::vector<gb::Thread> pool;
    for (unsigned i = 0; i < T; ++i) pool.emplace_back(worker, (void*)&tasks[i]);
    for (auto& th : pool) th.join();

    double sumRhoMod6[6] = {0}, sumRhoMod8[8] = {0}, sumRhoImb[24] = {0};
    u64 cntMod6[6] = {0}, cntMod8[8] = {0}, cntImb[24] = {0};
    u32 maxG0 = 0; u64 maxG0N = 0;
    for (auto& tk : tasks) {
        for (int i = 0; i < 6; ++i) { sumRhoMod6[i] += tk.sumRhoMod6[i]; cntMod6[i] += tk.cntMod6[i]; }
        for (int i = 0; i < 8; ++i) { sumRhoMod8[i] += tk.sumRhoMod8[i]; cntMod8[i] += tk.cntMod8[i]; }
        for (int i = 0; i < 24; ++i) { sumRhoImb[i] += tk.sumRhoImb[i]; cntImb[i] += tk.cntImb[i]; }
        if (tk.maxG0 > maxG0 || (tk.maxG0 == maxG0 && tk.maxG0N < maxG0N)) {
            maxG0 = tk.maxG0; maxG0N = tk.maxG0N;
        }
    }
    double secs = std::chrono::duration<double>(Clock::now() - t0).count();

    std::printf("=== Carry-Optimal Goldbach Comet G_0(n) | N = %llu | threads = %u | %.3f s ===\n",
                (unsigned long long)N, T, secs);
    std::printf("  max G_0(n) : %u at n = %llu (0x%llX, w = %d)\n",
                maxG0, (unsigned long long)maxG0N, (unsigned long long)maxG0N,
                __builtin_popcountll(maxG0N - 2));
    std::printf("  G_0(6..50) :");
    for (u64 n = 6; n <= 50 && n <= N; n += 2)
        std::printf("%s%u", n == 6 ? " " : ", ", gG0[(n - 6) >> 1]);
    std::printf("\n\n  Normalized Comet Ratio rho_0(n) = G_0(n) * ln^2(n) / 2^{w-1} (n >= 10^4, w >= 8):\n");
    std::printf("  By n mod 6 (HL predicts 2:1 ratio for n=0 vs n=2,4 mod 6):\n");
    for (int r : {0, 2, 4})
        std::printf("    n = %d (mod 6) : mean rho_0 = %.4f  (count = %llu)\n",
                    r, sumRhoMod6[r] / cntMod6[r], (unsigned long long)cntMod6[r]);
    std::printf("    ratio (0 mod 6) / (2 mod 6) = %.4f\n",
                (sumRhoMod6[0] / cntMod6[0]) / (sumRhoMod6[2] / cntMod6[2]));
    std::printf("  By n mod 8:\n");
    for (int r : {0, 2, 4, 6})
        std::printf("    n = %d (mod 8) : mean rho_0 = %.4f  (count = %llu)\n",
                    r, sumRhoMod8[r] / cntMod8[r], (unsigned long long)cntMod8[r]);
    std::printf("  By bit-parity imbalance |w_even - w_odd| (governs 1+s mod 3):\n");
    for (int imb = 0; imb <= 12; ++imb)
        if (cntImb[imb] >= 100)
            std::printf("    |w_even - w_odd| = %2d : mean rho_0 = %.4f  (count = %llu)\n",
                        imb, sumRhoImb[imb] / cntImb[imb], (unsigned long long)cntImb[imb]);

    if (csvPath) {
        FILE* f = std::fopen(csvPath, "w");
        if (f) {
            std::fprintf(f, "n,w,g0,mod6\n");
            // Subsample every 20th even (25,000 points) for crisp scatter plot
            for (u64 i = 0; i < numEvens; i += 20) {
                u64 n = 6 + 2 * i;
                std::fprintf(f, "%llu,%d,%u,%llu\n",
                             (unsigned long long)n, __builtin_popcountll(n - 2),
                             gG0[i], (unsigned long long)(n % 6));
            }
            std::fclose(f);
            std::printf("\n  Exported comet sample CSV to %s\n", csvPath);
        }
    }
    return 0;
}
