// heegner2_carry.cpp - Minimal-Carry Goldbach in Z[sqrt(-2)] (norms a^2 + 2b^2, b = 1).
//
// Theorem (Mod-6 Obstruction for Z[sqrt(-2)], b = 1):
//   For odd a > 1, if a^2 + 2 is prime then 3 | a (since a^2 + 2 = 0 mod 3 when 3 !| a).
//   Hence every odd prime a^2 + 2 with a > 1 satisfies a = 3 (mod 6).
//   For any even n >= 6 and carry-optimal pair a = 1|s, c = 1|(M^s) (M = n - 2) with a, c > 1:
//     - n = 2 or 4 (mod 6): 100% IMPOSSIBLE (0 solutions).
//     - n = 0 (mod 6): active class with a sharp binary-weight phase transition!
//
// Build: g++ -O3 -std=c++14 -Wall -Wno-format -Iinclude research/base_b/heegner2_carry.cpp -o build/heegner2_carry
// Usage: build/heegner2_carry [N=1e7] [threads]

#define __USE_MINGW_ANSI_STDIO 1
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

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

static u64 mulmod(u64 a, u64 b, u64 m) {
#if defined(__SIZEOF_INT128__)
    return (u64)((__extension__ (unsigned __int128)a) * b % m);
#else
    u64 r = 0; a %= m;
    while (b) {
        if (b & 1) { r += a; if (r >= m || r < a) r -= m; }
        u64 a2 = a + a; if (a2 >= m || a2 < a) a2 -= m; a = a2;
        b >>= 1;
    }
    return r;
#endif
}
static u64 powmod(u64 a, u64 e, u64 m) {
    u64 r = 1; a %= m;
    while (e) { if (e & 1) r = mulmod(r, a, m); a = mulmod(a, a, m); e >>= 1; }
    return r;
}
static bool isPrimeMR(u64 n) {
    if (n < 2) return false;
    static const u64 bases[12] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    for (u64 p : bases) if (n % p == 0) return n == p;
    u64 d = n - 1; int s = 0;
    while ((d & 1) == 0) { d >>= 1; ++s; }
    for (u64 a : bases) {
        u64 x = powmod(a, d, n);
        if (x == 1 || x == n - 1) continue;
        bool comp = true;
        for (int r = 1; r < s; ++r) {
            x = mulmod(x, x, n);
            if (x == n - 1) { comp = false; break; }
        }
        if (comp) return false;
    }
    return true;
}

// Flag array: gH2[k] == 1 iff a = 6*k + 3 yields prime a^2 + 2
static std::vector<uint8_t> gH2;
static u64 gMaxK = 0;

static void sieveTask(void* arg) {
    struct S { u64 k0, k1; };
    S* s = static_cast<S*>(arg);
    for (u64 k = s->k0; k <= s->k1; ++k) {
        u64 a = 6 * k + 3;
        gH2[k] = isPrimeMR(a * a + 2) ? 1 : 0;
    }
}

static inline bool isH2(u64 a) {
    if (a < 3 || (a % 6) != 3) return false;
    u64 k = (a - 3) / 6;
    return k <= gMaxK && gH2[k];
}

struct CensusTask {
    u64 lo, hi;
    u64 totMod6[6] = {0}, okMod6[6] = {0};
    u64 totW[32] = {0}, failW[32] = {0};
    u64 minEx[32];
    CensusTask() { std::fill(minEx, minEx + 32, ~0ULL); }
};

static void censusWorker(void* arg) {
    CensusTask* t = static_cast<CensusTask*>(arg);
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        int r6 = (int)(n % 6);
        ++t->totMod6[r6];
        u64 M = n - 2;
        int w = __builtin_popcountll(M);
        bool ok = false;
        if (w >= 2) {
            u64 hi = 1ULL << (63 - __builtin_clzll(M));
            u64 lo = M ^ hi;
            u64 s = lo;
            while (s) {
                u64 a = 1ULL | s;
                u64 c = 1ULL | (M ^ s);
                if (isH2(a) && isH2(c)) { ok = true; break; }
                s = (s - 1) & lo;
            }
        }
        if (ok) ++t->okMod6[r6];
        if (r6 == 0 && w < 32) {
            ++t->totW[w];
            if (!ok) {
                ++t->failW[w];
                if (n < t->minEx[w]) t->minEx[w] = n;
            }
        }
    }
}

int main(int argc, char** argv) {
    using Clock = std::chrono::steady_clock;
    u64 N = argc > 1 ? (u64)std::llround(std::strtod(argv[1], nullptr)) : 10000000ULL;
    unsigned T = argc > 2 ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (T == 0) T = 1;
    if (N & 1) --N;

    auto t0 = Clock::now();
    gMaxK = (N + 6) / 6;
    gH2.assign(gMaxK + 1, 0);
    struct S { u64 k0, k1; };
    std::vector<S> ss(T);
    for (unsigned i = 0; i < T; ++i) {
        ss[i].k0 = ((gMaxK + 1) * i) / T;
        ss[i].k1 = ((gMaxK + 1) * (i + 1)) / T - 1;
    }
    {
        std::vector<gb::Thread> pool;
        for (unsigned i = 0; i < T; ++i) pool.emplace_back(sieveTask, (void*)&ss[i]);
        for (auto& th : pool) th.join();
    }
    double tSieve = std::chrono::duration<double>(Clock::now() - t0).count();

    u64 numEvens = (N - 6) / 2 + 1;
    std::vector<CensusTask> tasks(T);
    for (unsigned i = 0; i < T; ++i) {
        tasks[i].lo = 6 + 2 * ((numEvens * i) / T);
        tasks[i].hi = 6 + 2 * (((numEvens * (i + 1)) / T) - 1);
    }
    {
        std::vector<gb::Thread> pool;
        for (unsigned i = 0; i < T; ++i) pool.emplace_back(censusWorker, (void*)&tasks[i]);
        for (auto& th : pool) th.join();
    }

    u64 totMod6[6] = {0}, okMod6[6] = {0}, totW[32] = {0}, failW[32] = {0}, minEx[32];
    std::fill(minEx, minEx + 32, ~0ULL);
    for (const auto& t : tasks) {
        for (int r = 0; r < 6; ++r) { totMod6[r] += t.totMod6[r]; okMod6[r] += t.okMod6[r]; }
        for (int w = 0; w < 32; ++w) {
            totW[w] += t.totW[w]; failW[w] += t.failW[w];
            if (t.minEx[w] < minEx[w]) minEx[w] = t.minEx[w];
        }
    }
    double secs = std::chrono::duration<double>(Clock::now() - t0).count();
    std::printf("=== Minimal-Carry Z[sqrt(-2)] Goldbach (a^2 + 2, b = 1) | N = %llu | %.2f s (MR sieve %.2f s) ===\n",
                (unsigned long long)N, secs, tSieve);
    std::printf("  Mod-6 classes (a, c > 1): n=0 mod 6: %.4f%% (%llu/%llu) | n=2: %llu | n=4: %llu\n",
                100.0 * okMod6[0] / totMod6[0], (unsigned long long)okMod6[0], (unsigned long long)totMod6[0],
                (unsigned long long)okMod6[2], (unsigned long long)okMod6[4]);
    std::printf("  Minimal exceptions h_1(w) for n = 0 mod 6:\n");
    for (int w = 2; w < 32; ++w) {
        if (totW[w] == 0) continue;
        std::printf("    w=%2d : fail=%8llu / %8llu (%.4f%%)  minEx=%llu\n",
                    w, (unsigned long long)failW[w], (unsigned long long)totW[w],
                    100.0 * failW[w] / totW[w],
                    minEx[w] == ~0ULL ? 0ULL : (unsigned long long)minEx[w]);
    }
    return (okMod6[2] == 0 && okMod6[4] == 0) ? 0 : 1;
}
