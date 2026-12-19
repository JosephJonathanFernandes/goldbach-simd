// carry_ap_goldbach.cpp - AP-restricted Carry-Optimal Goldbach taxonomy (p, q = a mod m).
//
// Tests carry-optimal Goldbach with both odd primes in the same residue class:
//   - mod 4: (1,1) vs (3,3) [3,3 is 100% obstructed by Theorem 1!]
//   - mod 3: (1,1) [only n=2 mod 3] vs (2,2) [only n=1 mod 3]
//   - mod 8: (1,1), (3,3), (5,5), (7,7) [(3,3),(5,5),(7,7) are 100% obstructed!]
//
// Build: g++ -O3 -std=c++14 -Wall -Wno-format -Iinclude research/variants/carry_ap_goldbach.cpp -o build/carry_ap_goldbach
// Usage: build/carry_ap_goldbach [N=1e8] [threads]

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

// Indices:
//   0: p=q=1 (mod 4) [active: n=2 mod 4]
//   1: p=q=3 (mod 4) [obstructed]
//   2: p=q=1 (mod 3) [active: n=2 mod 3]
//   3: p=q=2 (mod 3) [active: n=1 mod 3]
//   4: p=q=1 (mod 8) [active: n=2 mod 8]
//   5: p=q=3 (mod 8) [obstructed]
//   6: p=q=5 (mod 8) [obstructed]
//   7: p=q=7 (mod 8) [obstructed]
static const int NUM_MODES = 8;

struct Task {
    u64 lo, hi;
    u64 admTot[NUM_MODES] = {0};
    u64 ok[NUM_MODES] = {0};
    u64 minEx[NUM_MODES][32];
    Task() {
        for (int m = 0; m < NUM_MODES; ++m)
            for (int w = 0; w < 32; ++w)
                minEx[m][w] = ~0ULL;
    }
};

static void worker(void* arg) {
    Task* t = static_cast<Task*>(arg);
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        u64 M = n - 2;
        int w = __builtin_popcountll(M);
        bool adm[NUM_MODES];
        adm[0] = (n & 3) == 2;
        adm[1] = (n & 3) == 2;
        adm[2] = (n % 3) == 2;
        adm[3] = (n % 3) == 1;
        adm[4] = (n & 7) == 2;
        adm[5] = (n & 7) == 6;
        adm[6] = (n & 7) == 2;
        adm[7] = (n & 7) == 6;
        for (int m = 0; m < NUM_MODES; ++m) if (adm[m]) ++t->admTot[m];

        bool found[NUM_MODES] = {false};
        if (w >= 2) {
            u64 hi = 1ULL << (63 - __builtin_clzll(M));
            u64 lo = M ^ hi;
            u64 s = lo;
            while (s) {
                u64 p = 1ULL | s;
                u64 q = 1ULL | (M ^ s);
                if (isOddP(p) && isOddP(q)) {
                    u64 p4 = p & 3, q4 = q & 3;
                    if (p4 == 1 && q4 == 1) found[0] = true;
                    if (p4 == 3 && q4 == 3) found[1] = true;
                    u64 p3 = p % 3, q3 = q % 3;
                    if (p3 == 1 && q3 == 1) found[2] = true;
                    if (p3 == 2 && q3 == 2) found[3] = true;
                    u64 p8 = p & 7, q8 = q & 7;
                    if (p8 == 1 && q8 == 1) found[4] = true;
                    if (p8 == 3 && q8 == 3) found[5] = true;
                    if (p8 == 5 && q8 == 5) found[6] = true;
                    if (p8 == 7 && q8 == 7) found[7] = true;

                    bool done = true;
                    for (int m : {0, 2, 3, 4}) {
                        if (adm[m] && !found[m]) { done = false; break; }
                    }
                    if (done) break;
                }
                s = (s - 1) & lo;
            }
        }
        for (int m = 0; m < NUM_MODES; ++m) {
            if (found[m]) ++t->ok[m];
            else if (adm[m] && w < 32 && n < t->minEx[m][w]) t->minEx[m][w] = n;
        }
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

    static const char* names[NUM_MODES] = {
        "p=q=1 mod 4 (n=2 mod 4)",
        "p=q=3 mod 4 [OBSTRUCTED]",
        "p=q=1 mod 3 (n=2 mod 3)",
        "p=q=2 mod 3 (n=1 mod 3)",
        "p=q=1 mod 8 (n=2 mod 8)",
        "p=q=3 mod 8 [OBSTRUCTED]",
        "p=q=5 mod 8 [OBSTRUCTED]",
        "p=q=7 mod 8 [OBSTRUCTED]"
    };

    double secs = std::chrono::duration<double>(Clock::now() - t0).count();
    std::printf("=== AP-Restricted Carry-Optimal Goldbach Taxonomy | N = %llu | %.2f s (sieve %.2f s) ===\n",
                (unsigned long long)N, secs, tSieve);
    u64 obstructedHits = 0;
    for (int m = 0; m < NUM_MODES; ++m) {
        u64 adm = 0, ok = 0, minEx[32];
        std::fill(minEx, minEx + 32, ~0ULL);
        for (const auto& t : tasks) {
            adm += t.admTot[m];
            ok += t.ok[m];
            for (int w = 0; w < 32; ++w) if (t.minEx[m][w] < minEx[w]) minEx[w] = t.minEx[m][w];
        }
        if (m == 1 || m == 5 || m == 6 || m == 7) obstructedHits += ok;
        std::printf("  %-26s : %8.5f%% (%10llu / %10llu)\n",
                    names[m], adm ? 100.0 * ok / adm : 0.0,
                    (unsigned long long)ok, (unsigned long long)adm);
        if (m == 0 || m == 2 || m == 3 || m == 4) {
            std::printf("      minEx:");
            for (int w = 2; w < 20; ++w)
                if (minEx[w] != ~0ULL) std::printf(" w%d=%llu", w, (unsigned long long)minEx[w]);
            std::printf("\n");
        }
    }
    return obstructedHits == 0 ? 0 : 1;
}
