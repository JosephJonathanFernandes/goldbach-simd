// carry_semiprime_goldbach.cpp - Carry-Optimal Pure Semiprime Goldbach:
//                                (1) n = p + s_2   (odd prime + odd strict semiprime, Omega(s_2)=2)
//                                (2) n = s_1 + s_2 (two odd strict semiprimes, Omega=2)
//
// Both summands are strictly odd (p, s >= 3) with (p - 1) & (s - 1) == 0,
// i.e., carries(a, b) = v_2(n) (globally carry-optimal).
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/variants/carry_semiprime_goldbach.cpp -o build/carry_semiprime_goldbach
// Usage: build/carry_semiprime_goldbach [N=1e8] [threads]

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

static std::vector<u64> gOdd, gSemi;
static u64 gLim = 0;

static inline bool isOddP(u64 x) {
    if (x < 3 || !(x & 1) || x > gLim) return false;
    u64 i = x >> 1;
    return (gOdd[i >> 6] >> (i & 63)) & 1ULL;
}

static inline bool isOddSemi(u64 x) {
    if (x < 9 || !(x & 1) || x > gLim) return false;
    u64 i = x >> 1;
    return (gSemi[i >> 6] >> (i & 63)) & 1ULL;
}

static bool trialIsSemi(u64 x) {
    int omega = 0;
    for (u64 d = 3; d * d <= x; d += 2) {
        while (x % d == 0) {
            ++omega;
            x /= d;
            if (omega > 2) return false;
        }
    }
    if (x > 1) ++omega;
    return omega == 2;
}

struct Task {
    u64 lo, hi;
    u64 tot = 0, ok12 = 0, ok22 = 0;
    u64 totW[32] = {0}, ok12W[32] = {0}, ok22W[32] = {0};
    u64 minFail12W[32], minFail22W[32];
    Task() {
        for (int i = 0; i < 32; ++i) {
            minFail12W[i] = ~0ULL;
            minFail22W[i] = ~0ULL;
        }
    }
};

static void worker(void* arg) {
    Task* t = static_cast<Task*>(arg);
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        u64 M = n - 2ULL;
        int w = __builtin_popcountll(M);
        ++t->tot;
        ++t->totW[w];

        bool f12 = false, f22 = false;
        if ((M & (M - 1ULL)) != 0) {
            u64 msb = 1ULL << (63 - __builtin_clzll(M));
            u64 Mlo = M ^ msb;
            for (u64 s = Mlo; s; s = (s - 1ULL) & Mlo) {
                u64 a = 1ULL | s;
                u64 b = 1ULL | (M ^ s);
                bool pa = isOddP(a), pb = isOddP(b);
                bool sa = !pa && isOddSemi(a);
                bool sb = !pb && isOddSemi(b);
                if (!f12 && ((pa && sb) || (pb && sa))) f12 = true;
                if (!f22 && sa && sb) f22 = true;
                if (f12 && f22) break;
            }
        }

        if (f12) { ++t->ok12; ++t->ok12W[w]; }
        else if (n < t->minFail12W[w]) t->minFail12W[w] = n;

        if (f22) { ++t->ok22; ++t->ok22W[w]; }
        else if (n < t->minFail22W[w]) t->minFail22W[w] = n;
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
    gSemi.assign((gLim >> 7) + 2, 0ULL);

    u64 root = (u64)std::sqrt((double)gLim) + 2;
    std::vector<u64> smallP;
    for (u64 p = 3; p <= root; p += 2) {
        if (isOddP(p)) smallP.push_back(p);
    }
    for (u64 p : smallP) {
        u64 qmax = gLim / p;
        for (u64 q = p; q <= qmax; q += 2) {
            if (isOddP(q)) {
                u64 idx = (p * q) >> 1;
                gSemi[idx >> 6] |= (1ULL << (idx & 63));
            }
        }
    }
    auto t1 = std::chrono::steady_clock::now();

    // Verify gSemi against direct trial factorization on [3, 5000].
    u64 semiMismatch = 0;
    for (u64 x = 3; x <= 5000; x += 2) {
        if (isOddSemi(x) != trialIsSemi(x)) ++semiMismatch;
    }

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

    u64 tot = 0, ok12 = 0, ok22 = 0;
    u64 totW[32] = {0}, ok12W[32] = {0}, ok22W[32] = {0};
    u64 minFail12W[32], minFail22W[32];
    for (int i = 0; i < 32; ++i) { minFail12W[i] = ~0ULL; minFail22W[i] = ~0ULL; }
    for (const auto& t : tasks) {
        tot += t.tot; ok12 += t.ok12; ok22 += t.ok22;
        for (int w = 0; w < 32; ++w) {
            totW[w] += t.totW[w];
            ok12W[w] += t.ok12W[w];
            ok22W[w] += t.ok22W[w];
            minFail12W[w] = std::min<u64>(minFail12W[w], t.minFail12W[w]);
            minFail22W[w] = std::min<u64>(minFail22W[w], t.minFail22W[w]);
        }
    }

    std::printf("Carry-Optimal Pure Semiprime Goldbach (N = %llu, threads = %u)\n",
                (unsigned long long)N, nT);
    std::printf("Sieve+Semiprimes: %.2f s | Census: %.2f s | gSemi mismatches [3,5000]: %llu\n\n",
                std::chrono::duration<double>(t1 - t0).count(),
                std::chrono::duration<double>(t2 - t1).count(),
                (unsigned long long)semiMismatch);

    std::printf("Even n in [6, N] (%llu integers):\n", (unsigned long long)tot);
    std::printf("  p + s_2   (prime + semiprime)     : %11llu (%.5f%%)\n",
                (unsigned long long)ok12, 100.0 * (double)ok12 / (double)tot);
    std::printf("  s_1 + s_2 (semiprime + semiprime) : %11llu (%.5f%%)\n\n",
                (unsigned long long)ok22, 100.0 * (double)ok22 / (double)tot);

    std::printf("By weight w = popcount(n - 2):\n");
    std::printf("  w |       total |   fail(p+s2) | a_12(w)     |  fail(s1+s2) | a_22(w)\n");
    for (int w = 1; w <= 14; ++w) {
        if (!totW[w]) continue;
        u64 f12 = totW[w] - ok12W[w];
        u64 f22 = totW[w] - ok22W[w];
        char b12[32], b22[32];
        if (f12) std::snprintf(b12, sizeof(b12), "%llu", (unsigned long long)minFail12W[w]);
        else std::snprintf(b12, sizeof(b12), "(none)");
        if (f22) std::snprintf(b22, sizeof(b22), "%llu", (unsigned long long)minFail22W[w]);
        else std::snprintf(b22, sizeof(b22), "(none)");
        std::printf(" %2d | %11llu | %12llu | %-11s | %12llu | %-11s\n",
                    w, (unsigned long long)totW[w], (unsigned long long)f12, b12,
                    (unsigned long long)f22, b22);
    }
    return (semiMismatch == 0) ? 0 : 1;
}
