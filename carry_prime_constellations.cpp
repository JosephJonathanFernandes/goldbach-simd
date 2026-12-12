// carry_prime_constellations.cpp - Carry-Optimal Goldbach for Cousin (p +- 4) & Sexy (p +- 6) Primes
//
// Hardy-Littlewood predicts:
//   - Cousin primes (|p - p'| = 4) have the SAME asymptotic density as Twin primes (2*C_2 * x / ln^2 x),
//     so w_crit should match Twin primes (~18 at N = 10^8).
//   - Sexy primes (|p - p'| = 6) have TWICE the density (4*C_2 * x / ln^2 x) -> 4x pair density,
//     shifting w_crit DOWN by log_2(4) = 2 (from 18 to ~16 at N = 10^8)!
//
// Censuses all 50,000,000 even integers in [6, 10^8] on 12 threads for both Cousin and Sexy primes.
//
// Build: g++ -O3 -march=native -std=c++14 -Wall -Wno-format carry_prime_constellations.cpp -o carry_prime_constellations
// Usage: carry_prime_constellations [N=1e8] [threads]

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

static std::vector<u64> gP, gSet;
static const u64* A = nullptr;

static inline bool isP(u64 x) { u64 i = x >> 1; return x >= 3 && ((gP[i >> 6] >> (i & 63)) & 1ULL); }
static inline bool isA(u64 x) { u64 i = x >> 1; return ((A[i >> 6] >> (i & 63)) & 1ULL); }

struct Task {
    u64 lo, hi;
    u64 tot[32] = {0}, fail[32] = {0}, minEx[32];
    Task() { std::fill(minEx, minEx + 32, ~0ULL); }
};

static void worker(void* arg) {
    Task* t = static_cast<Task*>(arg);
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        const u64 M = n - 2;
        const int w = __builtin_popcountll(M);
        ++t->tot[w];
        bool ok = false;
        if (w >= 2) {
            const u64 lo = M ^ (1ULL << (63 - __builtin_clzll(M)));
            for (u64 s = lo & (0ULL - lo); s != 0; s = (s - lo) & lo) {
                if (isA(1ULL | s) && isA(1ULL | (M ^ s))) { ok = true; break; }
            }
        }
        if (!ok) {
            ++t->fail[w];
            if (n < t->minEx[w]) t->minEx[w] = n;
        }
    }
}

static void runConstellation(const char* name, u64 gap, u64 N, unsigned T) {
    using Clock = std::chrono::steady_clock;
    auto t0 = Clock::now();
    gSet.assign(N / 128 + 2, 0ULL);
    u64 setCnt = 0;
    for (u64 x = 3; x <= N; x += 2) {
        if (!isP(x)) continue;
        bool ok = isP(x + gap) || (x >= gap + 3 && isP(x - gap));
        if (ok) { u64 i = x >> 1; gSet[i >> 6] |= 1ULL << (i & 63); ++setCnt; }
    }
    A = gSet.data();

    const u64 numEvens = (N - 6) / 2 + 1;
    std::vector<Task> tasks(T);
    for (unsigned i = 0; i < T; ++i) {
        tasks[i].lo = 6 + 2 * ((numEvens * i) / T);
        tasks[i].hi = 6 + 2 * (((numEvens * (i + 1)) / T) - 1);
    }
    std::vector<gb::Thread> pool;
    for (unsigned i = 0; i < T; ++i) pool.emplace_back(worker, (void*)&tasks[i]);
    for (auto& th : pool) th.join();

    u64 tot[32] = {0}, fail[32] = {0}, minEx[32];
    std::fill(minEx, minEx + 32, ~0ULL);
    u64 gTot = 0, gFail = 0;
    for (auto& tk : tasks) {
        for (int w = 0; w < 32; ++w) {
            tot[w] += tk.tot[w]; fail[w] += tk.fail[w];
            if (tk.minEx[w] < minEx[w]) minEx[w] = tk.minEx[w];
        }
    }
    for (int w = 0; w < 32; ++w) { gTot += tot[w]; gFail += fail[w]; }
    double secs = std::chrono::duration<double>(Clock::now() - t0).count();

    int wCrit = 1;
    for (int w = 1; w < 26; ++w) if (fail[w] > 0) wCrit = w + 1;

    std::printf("=== Carry-Optimal %s (|p - p'| = %llu) | N = %llu | %.2f s (%uT) ===\n",
                name, (unsigned long long)gap, (unsigned long long)N, secs, T);
    std::printf("  constellation primes <= N : %llu | carry-optimal : %.5f%% (%llu / %llu) | w_crit = %d\n",
                (unsigned long long)setCnt, 100.0 * (gTot - gFail) / gTot,
                (unsigned long long)(gTot - gFail), (unsigned long long)gTot, wCrit);
    std::printf("  tail fail %%: ");
    for (int w = std::max(1, wCrit - 5); w <= wCrit + 1 && w < 26; ++w)
        if (tot[w]) std::printf("w=%d:%.4f%%(%llu) ", w, 100.0 * fail[w] / tot[w], (unsigned long long)fail[w]);
    std::printf("\n  minimal sequence (w=1..%d):", wCrit - 1);
    for (int w = 1; w < wCrit && minEx[w] != ~0ULL; ++w)
        std::printf("%s%llu", w == 1 ? " " : ", ", (unsigned long long)minEx[w]);
    std::printf("\n\n");
}

int main(int argc, char** argv) {
    u64 N = argc > 1 ? (u64)std::llround(std::strtod(argv[1], nullptr)) : 100000000ULL;
    if (N & 1) --N;
    unsigned T = argc > 2 ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (T == 0) T = 1;

    u64 lim = N + 10;
    gP.assign(lim / 128 + 2, ~0ULL);
    gP[0] &= ~1ULL;
    u64* B = gP.data();
    for (u64 p = 3; p * p <= lim; p += 2)
        if ((B[(p >> 1) >> 6] >> ((p >> 1) & 63)) & 1ULL)
            for (u64 m = p * p; m <= lim; m += 2 * p)
                B[(m >> 1) >> 6] &= ~(1ULL << ((m >> 1) & 63));

    runConstellation("Cousin Primes", 4, N, T);
    runConstellation("Sexy Primes", 6, N, T);
    return 0;
}
