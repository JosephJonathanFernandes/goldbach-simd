// bibase_carry.cpp - Simultaneous Multi-Base Carry-Optimal Goldbach
//                    (Base 2 & 3, Base 2 & 5, Base 2 & 10, and Subcritical Base 2 & 3 & 5).
//
// For even n >= 10, M = n - 2:
//   A binary carry-optimal Goldbach pair (p, q) = (1|s, 1|(M^s)) with p, q > b
//   is simultaneously carry-optimal in base b in {3, 5, 10} iff
//     s_b(s) + s_b(M ^ s) == s_b(M).
//
// Heuristic Furstenberg-independence exponent for simultaneous base-2 & base-b submasks:
//   alpha_b = (1/b) * ln(b!) / ln(b):
//     Base 2 & 3  : 0.5000 + 0.5436 - 1 = +0.0436 (borderline supercritical)
//     Base 2 & 5  : 0.5000 + 0.5949 - 1 = +0.0949 (supercritical)
//     Base 2 & 10 : 0.5000 + 0.6560 - 1 = +0.1560 (strongly supercritical)
//     Base 2&3&5  : 0.5000 + 0.5436 + 0.5949 - 2 = -0.3615 (subcritical -> density 0)
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Wno-format -Iinclude research/base_b/bibase_carry.cpp -o build/bibase_carry
// Usage: build/bibase_carry [N=5e6] [threads]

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

static constexpr u64 B3_MOD = 19683;   // 3^9
static constexpr u64 B5_MOD = 15625;   // 5^6
static constexpr u64 B10_MOD = 10000;  // 10^4
static uint8_t gS3[B3_MOD];
static uint8_t gS5[B5_MOD];
static uint8_t gS10[B10_MOD];

static void initDigitTables() {
    for (u64 x = 0; x < B3_MOD; ++x) gS3[x] = (uint8_t)(gS3[x / 3] + (x % 3));
    for (u64 x = 0; x < B5_MOD; ++x) gS5[x] = (uint8_t)(gS5[x / 5] + (x % 5));
    for (u64 x = 0; x < B10_MOD; ++x) gS10[x] = (uint8_t)(gS10[x / 10] + (x % 10));
}

static inline int s3(u64 x) {
    return gS3[x % B3_MOD] + gS3[x / B3_MOD];
}
static inline int s5(u64 x) {
    return gS5[x % B5_MOD] + gS5[x / B5_MOD];
}
static inline int s10(u64 x) {
    return gS10[x % B10_MOD] + gS10[x / B10_MOD];
}

static inline bool isOddP(u64 x) {
    if (x < 3 || !(x & 1) || x > gLim) return false;
    u64 i = x >> 1;
    return (gOdd[i >> 6] >> (i & 63)) & 1ULL;
}

struct Task {
    u64 lo, hi;
    u64 tot = 0;
    u64 ok2 = 0, ok23 = 0, ok25 = 0, ok210 = 0, ok235 = 0;
    u64 first23 = ~0ULL, first25 = ~0ULL, first210 = ~0ULL, first235 = ~0ULL;
    u64 totW[32] = {0}, ok23W[32] = {0}, ok25W[32] = {0}, ok210W[32] = {0}, ok235W[32] = {0};
};

static void worker(void* arg) {
    Task* t = static_cast<Task*>(arg);
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        u64 M = n - 2;
        int w = __builtin_popcountll(M);
        ++t->tot;
        ++t->totW[w];
        if ((M & (M - 1)) == 0) continue;

        int m3 = s3(M), m5 = s5(M), m10 = s10(M);
        bool f2 = false, f23 = false, f25 = false, f210 = false, f235 = false;

        u64 msb = 1ULL << (63 - __builtin_clzll(M));
        u64 Mlo = M ^ msb;
        for (u64 s = Mlo; s; s = (s - 1) & Mlo) {
            u64 p = 1ULL | s;
            if (!isOddP(p)) continue;
            u64 c = M ^ s;
            u64 q = 1ULL | c;
            if (!isOddP(q)) continue;
            f2 = true;
            bool b3 = (p > 3 && q > 3 && s3(s) + s3(c) == m3);
            bool b5 = (p > 5 && q > 5 && s5(s) + s5(c) == m5);
            bool b10 = (p > 10 && q > 10 && s10(s) + s10(c) == m10);
            if (b3) f23 = true;
            if (b5) f25 = true;
            if (b10) f210 = true;
            if (b3 && b5) f235 = true;
            if (f23 && f25 && f210 && f235) break;
        }
        if (f2) ++t->ok2;
        if (f23) { ++t->ok23; ++t->ok23W[w]; if (n < t->first23) t->first23 = n; }
        if (f25) { ++t->ok25; ++t->ok25W[w]; if (n < t->first25) t->first25 = n; }
        if (f210) { ++t->ok210; ++t->ok210W[w]; if (n < t->first210) t->first210 = n; }
        if (f235) { ++t->ok235; ++t->ok235W[w]; if (n < t->first235) t->first235 = n; }
    }
}

int main(int argc, char** argv) {
    u64 N = (argc > 1) ? (u64)std::strtod(argv[1], nullptr) : 5000000ULL;
    unsigned nT = (argc > 2) ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (nT < 1) nT = 1;
    if (N < 1000ULL) N = 1000ULL;
    if (N >= B10_MOD * B10_MOD) N = B10_MOD * B10_MOD - 2;  // 2-chunk table limit: 1e8

    auto t0 = std::chrono::steady_clock::now();
    initDigitTables();
    gLim = N;
    gb::build_odd_bitset(gLim, gOdd);
    auto t1 = std::chrono::steady_clock::now();

    std::vector<Task> tasks(nT);
    std::vector<gb::Thread> threads;
    u64 totalEvens = (N >= 10) ? ((N - 10) / 2 + 1) : 0;
    for (unsigned i = 0; i < nT; ++i) {
        u64 idx0 = (totalEvens * i) / nT;
        u64 idx1 = (i + 1 == nT) ? totalEvens : (totalEvens * (i + 1)) / nT;
        tasks[i].lo = 10 + 2 * idx0;
        tasks[i].hi = (idx1 > idx0) ? (10 + 2 * (idx1 - 1)) : 8;
        threads.emplace_back(worker, &tasks[i]);
    }
    for (auto& th : threads) th.join();
    auto t2 = std::chrono::steady_clock::now();

    u64 tot = 0, ok2 = 0, ok23 = 0, ok25 = 0, ok210 = 0, ok235 = 0;
    u64 first23 = ~0ULL, first25 = ~0ULL, first210 = ~0ULL, first235 = ~0ULL;
    u64 totW[32] = {0}, ok23W[32] = {0}, ok25W[32] = {0}, ok210W[32] = {0}, ok235W[32] = {0};
    for (const auto& t : tasks) {
        tot += t.tot;
        ok2 += t.ok2;
        ok23 += t.ok23;
        ok25 += t.ok25;
        ok210 += t.ok210;
        ok235 += t.ok235;
        first23 = std::min(first23, t.first23);
        first25 = std::min(first25, t.first25);
        first210 = std::min(first210, t.first210);
        first235 = std::min(first235, t.first235);
        for (int w = 0; w < 32; ++w) {
            totW[w] += t.totW[w];
            ok23W[w] += t.ok23W[w];
            ok25W[w] += t.ok25W[w];
            ok210W[w] += t.ok210W[w];
            ok235W[w] += t.ok235W[w];
        }
    }

    double sSec = std::chrono::duration<double>(t1 - t0).count();
    double cSec = std::chrono::duration<double>(t2 - t1).count();
    std::printf("Simultaneous Multi-Base Carry-Optimal Goldbach (N = %llu, threads = %u)\n",
                (unsigned long long)N, nT);
    std::printf("Sieve: %.2f s | Census: %.2f s\n\n", sSec, cSec);
    std::printf("Even n in [10, N] (%llu integers):\n", (unsigned long long)tot);
    std::printf("  Base 2 only      : %10llu (%.5f%%)\n", (unsigned long long)ok2, 100.0 * (double)ok2 / (double)tot);
    std::printf("  Base 2 & 3       : %10llu (%.5f%%)  [first n = %llu]\n", (unsigned long long)ok23, 100.0 * (double)ok23 / (double)tot, (unsigned long long)first23);
    std::printf("  Base 2 & 5       : %10llu (%.5f%%)  [first n = %llu]\n", (unsigned long long)ok25, 100.0 * (double)ok25 / (double)tot, (unsigned long long)first25);
    std::printf("  Base 2 & 10      : %10llu (%.5f%%)  [first n = %llu]\n", (unsigned long long)ok210, 100.0 * (double)ok210 / (double)tot, (unsigned long long)first210);
    std::printf("  Base 2 & 3 & 5   : %10llu (%.5f%%)  [first n = %llu]\n\n", (unsigned long long)ok235, 100.0 * (double)ok235 / (double)tot, (unsigned long long)first235);

    std::printf("Success rate by binary weight w = popcount(n - 2):\n");
    std::printf("  w |     total |   2&3 %% |   2&5 %% |  2&10 %% | 2&3&5 %%\n");
    for (int w = 2; w <= 22; ++w) {
        if (!totW[w]) continue;
        double d = (double)totW[w];
        std::printf(" %2d | %9llu | %6.2f%% | %6.2f%% | %6.2f%% | %6.2f%%\n",
                    w, (unsigned long long)totW[w],
                    100.0 * (double)ok23W[w] / d,
                    100.0 * (double)ok25W[w] / d,
                    100.0 * (double)ok210W[w] / d,
                    100.0 * (double)ok235W[w] / d);
    }
    return 0;
}
