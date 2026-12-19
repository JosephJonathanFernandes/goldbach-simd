// carry_evil_odious_pal.cpp - Carry-Optimal Goldbach with Evil/Odious parity restrictions.
//
// Theorem (Evil/Odious Parity Separation):
//   By Theorem 1, every carry-optimal pair (p, q) for even n >= 6 has p = 1|s, q = 1|(M^s)
//   with M = n - 2 and w = popcount(M). Thus pop(p) + pop(q) = w + 2 = w (mod 2):
//     - Odd w:  Evil+Evil and Odious+Odious are 100% IMPOSSIBLE; only Evil+Odious can succeed.
//     - Even w: Evil+Odious is 100% IMPOSSIBLE; only Evil+Evil or Odious+Odious can succeed.
//
// Build: g++ -O3 -std=c++14 -Wall -Wno-format -Iinclude research/variants/carry_evil_odious_pal.cpp -o build/carry_evil_odious_pal
// Usage: build/carry_evil_odious_pal [N=1e8] [threads]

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
typedef uint32_t u32;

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

static inline int pop64(u64 x) { return __builtin_popcountll(x); }

struct Task {
    u64 lo, hi;
    // Modes: 0 = Evil+Evil (EE), 1 = Odious+Odious (OO), 2 = Evil+Odious (EO)
    u64 tot[32] = {0};
    u64 ok[3][32] = {{0}};
    u64 minEx[3][32];
    Task() {
        for (int m = 0; m < 3; ++m)
            for (int w = 0; w < 32; ++w)
                minEx[m][w] = ~0ULL;
    }
};

static void worker(void* arg) {
    Task* t = static_cast<Task*>(arg);
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        u64 M = n - 2;
        int w = pop64(M);
        if (w <= 0 || w >= 32) continue;
        ++t->tot[w];
        bool fEE = false, fOO = false, fEO = false;
        if (w >= 2) {
            u64 hi = 1ULL << (63 - __builtin_clzll(M));
            u64 lo = M ^ hi;
            u64 s = lo;
            while (s) {
                u64 p = 1ULL | s;
                u64 q = 1ULL | (M ^ s);
                if (isOddP(p) && isOddP(q)) {
                    int pp = pop64(p) & 1;
                    int pq = pop64(q) & 1;
                    if (pp == 0 && pq == 0) fEE = true;
                    else if (pp == 1 && pq == 1) fOO = true;
                    else fEO = true;
                    if ((w & 1) ? fEO : (fEE && fOO)) break;
                }
                s = (s - 1) & lo;
            }
        }
        if (fEE) ++t->ok[0][w]; else if (n < t->minEx[0][w]) t->minEx[0][w] = n;
        if (fOO) ++t->ok[1][w]; else if (n < t->minEx[1][w]) t->minEx[1][w] = n;
        if (fEO) ++t->ok[2][w]; else if (n < t->minEx[2][w]) t->minEx[2][w] = n;
    }
}

int main(int argc, char** argv) {
    using Clock = std::chrono::steady_clock;
    u64 N = argc > 1 ? (u64)std::llround(std::strtod(argv[1], nullptr)) : 100000000ULL;
    unsigned T = argc > 2 ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (T == 0) T = 1;
    if (N & 1) --N;

    auto t0 = Clock::now();
    gLim = N + 2;
    gb::build_odd_bitset(gLim, gOdd);
    double tSieve = std::chrono::duration<double>(Clock::now() - t0).count();

    u64 numEvens = (N - 6) / 2 + 1;
    std::vector<Task> tasks(T);
    for (unsigned i = 0; i < T; ++i) {
        tasks[i].lo = 6 + 2 * ((numEvens * i) / T);
        tasks[i].hi = 6 + 2 * (((numEvens * (i + 1)) / T) - 1);
    }
    std::vector<gb::Thread> pool;
    for (unsigned i = 0; i < T; ++i) pool.emplace_back(worker, (void*)&tasks[i]);
    for (auto& th : pool) th.join();

    u64 tot[32] = {0}, ok[3][32] = {{0}}, minEx[3][32];
    for (int m = 0; m < 3; ++m)
        for (int w = 0; w < 32; ++w)
            minEx[m][w] = ~0ULL;
    for (const auto& t : tasks) {
        for (int w = 0; w < 32; ++w) {
            tot[w] += t.tot[w];
            for (int m = 0; m < 3; ++m) {
                ok[m][w] += t.ok[m][w];
                if (t.minEx[m][w] < minEx[m][w]) minEx[m][w] = t.minEx[m][w];
            }
        }
    }

    // Verify Parity Separation Theorem strictly
    u64 forbiddenHits = 0;
    for (int w = 1; w < 32; ++w) {
        if (w & 1) forbiddenHits += ok[0][w] + ok[1][w];
        else forbiddenHits += ok[2][w];
    }

    double secs = std::chrono::duration<double>(Clock::now() - t0).count();
    std::printf("=== Carry-Optimal Evil/Odious Parity Separation | N = %llu | %.2f s (sieve %.2f s) ===\n",
                (unsigned long long)N, secs, tSieve);
    std::printf("  Forbidden-parity carry-optimal hits: %llu (Theorem predicts 0)\n",
                (unsigned long long)forbiddenHits);

    u64 eeTot = 0, eeOk = 0, ooTot = 0, ooOk = 0, eoTot = 0, eoOk = 0;
    for (int w = 2; w < 32; ++w) {
        if (w & 1) { eoTot += tot[w]; eoOk += ok[2][w]; }
        else { eeTot += tot[w]; eeOk += ok[0][w]; ooTot += tot[w]; ooOk += ok[1][w]; }
    }
    std::printf("  Even w (admissible EE/OO): EE = %.5f%% (%llu/%llu), OO = %.5f%% (%llu/%llu)\n",
                100.0 * eeOk / eeTot, (unsigned long long)eeOk, (unsigned long long)eeTot,
                100.0 * ooOk / ooTot, (unsigned long long)ooOk, (unsigned long long)ooTot);
    std::printf("  Odd  w (admissible EO)   : EO = %.5f%% (%llu/%llu)\n",
                100.0 * eoOk / eoTot, (unsigned long long)eoOk, (unsigned long long)eoTot);

    std::printf("\n  Minimal exceptions (EE for even w, OO for even w, EO for odd w):\n");
    for (int m = 0; m < 3; ++m) {
        const char* lbl = (m == 0 ? "EE" : (m == 1 ? "OO" : "EO"));
        std::printf("  %s: ", lbl);
        int maxW = 0;
        for (int w = 2; w < 32; ++w) {
            if (((m == 2) && (w & 1)) || ((m < 2) && !(w & 1))) {
                if (minEx[m][w] != ~0ULL) {
                    std::printf("w=%d:%llu ", w, (unsigned long long)minEx[m][w]);
                    maxW = w;
                }
            }
        }
        std::printf("(max failing w=%d)\n", maxW);
    }
    return forbiddenHits == 0 ? 0 : 1;
}
