// carry_romanov_hl.cpp - Zero-Carry Romanov (n = p + 2^a) & Zero-Carry Stern/Goldbach-II (n = p + 2k^2)
//
//  1. Zero-Carry Romanov (n = p + 2^a, p & 2^a == 0):
//     An odd integer n admits a zero-carry Romanov representation iff clearing ONE 1-bit at position a >= 1
//     produces a prime p = n ^ 2^a. Since typical n has w ~ (1/2) log_2(n) set bits, expected hits ~ 1/(2 ln 2) ~ 0.721,
//     predicting a non-trivial limiting positive density in (0, 1) (unlike Goldbach's density 1)!
//     Censuses N = 10^6, 10^7, 10^8 on 12 threads to measure the exact limiting density & weight curve.
//
//  2. Zero-Carry Stern / Goldbach-II (n = p + 2k^2, p & 2k^2 == 0):
//     Exact census for all odd n in [5, 10^7] on 12 threads, split by n mod 8 and binary weight w = pop(n - 1).
//
// Build: g++ -O3 -march=native -std=c++14 -Wall -Wno-format carry_romanov_hl.cpp -o carry_romanov_hl
// Usage: carry_romanov_hl [threads]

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
    return x >= 3 && ((gOdd[i >> 6] >> (i & 63)) & 1ULL);
}

// --- 1. Zero-Carry Romanov ---
struct RomTask {
    u64 lo, hi;
    u64 hit1e6 = 0, tot1e6 = 0;
    u64 hit1e7 = 0, tot1e7 = 0;
    u64 hit = 0, tot = 0;
    u64 totW[32] = {0}, hitW[32] = {0};
};

static void romWorker(void* arg) {
    RomTask* t = static_cast<RomTask*>(arg);
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        u64 M = n - 1;
        int w = __builtin_popcountll(M);
        bool ok = false;
        for (u64 bits = M; bits; bits &= bits - 1) {
            u64 b = bits & (0ULL - bits);
            if (isOddP(n ^ b)) { ok = true; break; }
        }
        ++t->tot; ++t->totW[w];
        if (ok) { ++t->hit; ++t->hitW[w]; }
        if (n <= 1000000ULL) { ++t->tot1e6; if (ok) ++t->hit1e6; }
        if (n <= 10000000ULL) { ++t->tot1e7; if (ok) ++t->hit1e7; }
    }
}

// --- 2. Zero-Carry Stern / Goldbach-II (n = p + 2k^2, p & 2k^2 == 0) ---
static std::vector<u64> g2K2;
struct SternTask {
    u64 lo, hi;
    u64 tot = 0, hit = 0;
    u64 totMod8[8] = {0}, hitMod8[8] = {0};
    u64 totW[32] = {0}, failW[32] = {0}, minExW[32];
    SternTask() { std::fill(minExW, minExW + 32, ~0ULL); }
};

static void sternWorker(void* arg) {
    SternTask* t = static_cast<SternTask*>(arg);
    const u64* K2 = g2K2.data();
    const size_t nK = g2K2.size();
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        int w = __builtin_popcountll(n - 1);
        int c = (int)(n & 7);
        bool ok = false;
        // k = 0 -> n itself prime (zero carries!) -> check k >= 1 only for proper p + 2k^2
        for (size_t i = 0; i < nK; ++i) {
            u64 s = K2[i];
            if (s >= n) break;
            if ((n & s) == s && isOddP(n ^ s)) { ok = true; break; }
        }
        ++t->tot; ++t->totMod8[c]; ++t->totW[w];
        if (ok) { ++t->hit; ++t->hitMod8[c]; }
        else {
            ++t->failW[w];
            if (n < t->minExW[w]) t->minExW[w] = n;
        }
    }
}

int main(int argc, char** argv) {
    using Clock = std::chrono::steady_clock;
    auto t0 = Clock::now();
    unsigned T = argc > 1 ? (unsigned)std::atoi(argv[1]) : gb::hardwareThreads();
    if (T == 0) T = 1;

    const u64 N_ROM = 100000000ULL;
    sieveOdd(N_ROM + 2);
    double tSieve = std::chrono::duration<double>(Clock::now() - t0).count();

    // 1. Zero-Carry Romanov up to 10^8
    {
        auto t1 = Clock::now();
        const u64 numOdds = (N_ROM - 1 - 5) / 2 + 1;
        std::vector<RomTask> rt(T);
        for (unsigned i = 0; i < T; ++i) {
            rt[i].lo = 5 + 2 * ((numOdds * i) / T);
            rt[i].hi = 5 + 2 * (((numOdds * (i + 1)) / T) - 1);
        }
        std::vector<gb::Thread> pool;
        for (unsigned i = 0; i < T; ++i) pool.emplace_back(romWorker, (void*)&rt[i]);
        for (auto& th : pool) th.join();

        u64 h6=0,t6=0, h7=0,t7=0, h8=0,t8=0, totW[32]={0}, hitW[32]={0};
        for (auto& tk : rt) {
            h6 += tk.hit1e6; t6 += tk.tot1e6;
            h7 += tk.hit1e7; t7 += tk.tot1e7;
            h8 += tk.hit;    t8 += tk.tot;
            for (int w = 0; w < 32; ++w) { totW[w] += tk.totW[w]; hitW[w] += tk.hitW[w]; }
        }
        double secs = std::chrono::duration<double>(Clock::now() - t1).count();
        std::printf("=== 1. Zero-Carry Romanov (n = p + 2^a, p & 2^a == 0) | sieve %.2f s | census %.3f s (%uT) ===\n",
                    tSieve, secs, T);
        std::printf("  density at N = 10^6 : %.5f%% (%llu / %llu)\n", 100.0 * h6 / t6, (unsigned long long)h6, (unsigned long long)t6);
        std::printf("  density at N = 10^7 : %.5f%% (%llu / %llu)\n", 100.0 * h7 / t7, (unsigned long long)h7, (unsigned long long)t7);
        std::printf("  density at N = 10^8 : %.5f%% (%llu / %llu)\n", 100.0 * h8 / t8, (unsigned long long)h8, (unsigned long long)t8);
        std::printf("  Selected weights at N = 10^8 (hit %%): w=5:%.2f%% w=10:%.2f%% w=15:%.2f%% w=20:%.2f%% w=24:%.2f%%\n\n",
                    100.0*hitW[5]/totW[5], 100.0*hitW[10]/totW[10], 100.0*hitW[15]/totW[15],
                    100.0*hitW[20]/totW[20], 100.0*hitW[24]/totW[24]);
    }

    // 2. Zero-Carry Stern / Goldbach-II (n = p + 2k^2, p & 2k^2 == 0) up to 10^7
    {
        auto t2 = Clock::now();
        const u64 N_ST = 10000000ULL;
        for (u64 k = 1; 2 * k * k < N_ST; ++k) g2K2.push_back(2 * k * k);
        const u64 numOdds = (N_ST - 1 - 5) / 2 + 1;
        std::vector<SternTask> st(T);
        for (unsigned i = 0; i < T; ++i) {
            st[i].lo = 5 + 2 * ((numOdds * i) / T);
            st[i].hi = 5 + 2 * (((numOdds * (i + 1)) / T) - 1);
        }
        std::vector<gb::Thread> pool;
        for (unsigned i = 0; i < T; ++i) pool.emplace_back(sternWorker, (void*)&st[i]);
        for (auto& th : pool) th.join();

        u64 tot=0, hit=0, totM[8]={0}, hitM[8]={0}, totW[32]={0}, failW[32]={0}, minExW[32];
        std::fill(minExW, minExW + 32, ~0ULL);
        for (auto& tk : st) {
            tot += tk.tot; hit += tk.hit;
            for (int c = 0; c < 8; ++c) { totM[c] += tk.totMod8[c]; hitM[c] += tk.hitMod8[c]; }
            for (int w = 0; w < 32; ++w) {
                totW[w] += tk.totW[w]; failW[w] += tk.failW[w];
                if (tk.minExW[w] < minExW[w]) minExW[w] = tk.minExW[w];
            }
        }
        double secs = std::chrono::duration<double>(Clock::now() - t2).count();
        std::printf("=== 2. Zero-Carry Stern / Goldbach-II (n = p + 2k^2, k >= 1, p & 2k^2 == 0) | N = 10^7 | %.3f s ===\n", secs);
        std::printf("  odd integers : %llu | zero-carry representable : %llu (%.5f%%)\n",
                    (unsigned long long)tot, (unsigned long long)hit, 100.0 * hit / tot);
        std::printf("  by n mod 8 (hit %%): 1:%.3f%%  3:%.3f%%  5:%.3f%%  7:%.3f%%\n",
                    100.0*hitM[1]/totM[1], 100.0*hitM[3]/totM[3], 100.0*hitM[5]/totM[5], 100.0*hitM[7]/totM[7]);
        std::printf("  fail %% by w (selected): w=4:%.2f%% w=8:%.2f%% w=12:%.2f%% w=16:%.2f%% w=20:%.2f%%\n",
                    100.0*failW[4]/totW[4], 100.0*failW[8]/totW[8], 100.0*failW[12]/totW[12],
                    100.0*failW[16]/totW[16], 100.0*failW[20]/totW[20]);
    }
    return 0;
}
