// carry_k_almost_primes.cpp - Carry-Optimal 3-Almost Prime Goldbach:
//                             (1) n = p + q_3   (odd prime + odd 3-almost prime, Omega(q_3)=3)
//                             (2) n = q_3 + q_3' (two odd 3-almost primes, Omega=3)
//
// Both summands are strictly odd (p >= 3, q_3 >= 27) with (a - 1) & (b - 1) == 0,
// i.e., carries(a, b) = v_2(n) (globally carry-optimal).
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/variants/carry_k_almost_primes.cpp -o build/carry_k_almost_primes
// Usage: build/carry_k_almost_primes [N=1e8] [threads]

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

static std::vector<u64> gOdd, gA3;
static u64 gLim = 0;

static inline bool isOddP(u64 x) {
    if (x < 3 || !(x & 1ULL) || x > gLim) return false;
    u64 i = x >> 1;
    return (gOdd[i >> 6] >> (i & 63)) & 1ULL;
}

static inline bool isOddA3(u64 x) {
    if (x < 27 || !(x & 1ULL) || x > gLim) return false;
    u64 i = x >> 1;
    return (gA3[i >> 6] >> (i & 63)) & 1ULL;
}

static bool trialIsA3(u64 x) {
    if (x < 27 || !(x & 1ULL)) return false;
    int omega = 0;
    for (u64 d = 3; d * d <= x; d += 2) {
        while (x % d == 0) {
            ++omega;
            x /= d;
            if (omega > 3) return false;
        }
    }
    if (x > 1) ++omega;
    return omega == 3;
}

static int rippleCarries(u64 a, u64 b) {
    int carries = 0;
    u64 c = 0;
    while (a || b || c) {
        u64 s = (a & 1ULL) + (b & 1ULL) + c;
        c = s >> 1;
        if (c) ++carries;
        a >>= 1;
        b >>= 1;
    }
    return carries;
}

struct Task {
    u64 lo, hi;
    u64 tot = 0, ok13 = 0, ok33 = 0;
    u64 totW[32] = {0}, ok13W[32] = {0}, ok33W[32] = {0};
    u64 minFail13W[32], minFail33W[32];
    Task() {
        for (int i = 0; i < 32; ++i) {
            minFail13W[i] = ~0ULL;
            minFail33W[i] = ~0ULL;
        }
    }
};

static inline void checkSubmasks(u64 n, bool& f13, bool& f33) {
    f13 = false;
    f33 = false;
    u64 M = n - 2ULL;
    if ((M & (M - 1ULL)) == 0) return;
    u64 msb = 1ULL << (63 - __builtin_clzll(M));
    u64 Mlo = M ^ msb;
    for (u64 s = Mlo; s; s = (s - 1ULL) & Mlo) {
        u64 a = 1ULL | s;
        u64 b = 1ULL | (M ^ s);
        bool pa = isOddP(a), pb = isOddP(b);
        bool aa = !pa && isOddA3(a);
        bool ab = !pb && isOddA3(b);
        if (!f13 && ((pa && ab) || (pb && aa))) f13 = true;
        if (!f33 && aa && ab) f33 = true;
        if (f13 && f33) break;
    }
}

static void worker(void* arg) {
    Task* t = static_cast<Task*>(arg);
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        u64 M = n - 2ULL;
        int w = __builtin_popcountll(M);
        ++t->tot;
        ++t->totW[w];

        bool f13 = false, f33 = false;
        checkSubmasks(n, f13, f33);

        if (f13) { ++t->ok13; ++t->ok13W[w]; }
        else if (n < t->minFail13W[w]) t->minFail13W[w] = n;

        if (f33) { ++t->ok33; ++t->ok33W[w]; }
        else if (n < t->minFail33W[w]) t->minFail33W[w] = n;
    }
}

int main(int argc, char** argv) {
    u64 N = (argc > 1) ? (u64)std::strtod(argv[1], nullptr) : 100000000ULL;
    unsigned nT = (argc > 2) ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (nT < 1) nT = 1;
    N = std::max<u64>(N, 10000ULL);

    auto t0 = std::chrono::steady_clock::now();
    gLim = N;
    gb::build_odd_bitset(gLim, gOdd);

    // Exact odd 3-almost prime sieve: any odd m with Omega(m) == 3 has all prime factors <= N / 9.
    size_t halfLen = (size_t)(gLim >> 1) + 1;
    std::vector<uint8_t> omega(halfLen, 0);
    u64 pMax = gLim / 9ULL;
    for (u64 p = 3; p <= pMax; p += 2) {
        if (!isOddP(p)) continue;
        u64 q = p;
        for (;;) {
            u64 step = q << 1;
            for (u64 m = q; ; m += step) {
                size_t idx = (size_t)(m >> 1);
                if (omega[idx] < 4) ++omega[idx];
                if (gLim - m < step) break;
            }
            if (q > gLim / p) break;
            q *= p;
        }
    }
    gA3.assign((gLim >> 7) + 2, 0ULL);
    for (u64 x = 27; x <= gLim; x += 2) {
        size_t idx = (size_t)(x >> 1);
        if (omega[idx] == 3) {
            gA3[idx >> 6] |= (1ULL << (idx & 63));
        }
    }
    {
        std::vector<uint8_t>().swap(omega);
    }
    auto t1 = std::chrono::steady_clock::now();

    // Built-in self-check 1: gA3 vs direct trial factorization on all odd x <= 50000.
    u64 a3Lim = std::min<u64>(gLim, 50000ULL);
    u64 a3Mismatch = 0;
    for (u64 x = 3; x <= a3Lim; x += 2) {
        if (isOddA3(x) != trialIsA3(x)) ++a3Mismatch;
    }

    // Built-in self-check 2: brute-force ripple-carry definition vs submask enumeration on [6, 20000].
    u64 bfLim = std::min<u64>(gLim, 20000ULL);
    u64 bfMismatch = 0;
    for (u64 n = 6; n <= bfLim; n += 2) {
        bool sub13 = false, sub33 = false;
        checkSubmasks(n, sub13, sub33);
        int v2 = __builtin_ctzll(n);
        bool bf13 = false, bf33 = false;
        for (u64 a = 3; a <= n - 3ULL; a += 2) {
            u64 b = n - a;
            bool pa = isOddP(a), pb = isOddP(b);
            bool aa = !pa && isOddA3(a);
            bool ab = !pb && isOddA3(b);
            if (!bf13 && ((pa && ab) || (pb && aa))) {
                if (rippleCarries(a, b) == v2) bf13 = true;
            }
            if (!bf33 && aa && ab) {
                if (rippleCarries(a, b) == v2) bf33 = true;
            }
            if (bf13 && bf33) break;
        }
        if (bf13 != sub13 || bf33 != sub33) ++bfMismatch;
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

    u64 tot = 0, ok13 = 0, ok33 = 0;
    u64 totW[32] = {0}, ok13W[32] = {0}, ok33W[32] = {0};
    u64 minFail13W[32], minFail33W[32];
    for (int i = 0; i < 32; ++i) { minFail13W[i] = ~0ULL; minFail33W[i] = ~0ULL; }
    for (const auto& t : tasks) {
        tot += t.tot; ok13 += t.ok13; ok33 += t.ok33;
        for (int w = 0; w < 32; ++w) {
            totW[w] += t.totW[w];
            ok13W[w] += t.ok13W[w];
            ok33W[w] += t.ok33W[w];
            minFail13W[w] = std::min<u64>(minFail13W[w], t.minFail13W[w]);
            minFail33W[w] = std::min<u64>(minFail33W[w], t.minFail33W[w]);
        }
    }

    int wCrit13 = -1, wCrit33 = -1;
    for (int w = 1; w < 32; ++w) {
        if (!totW[w]) continue;
        if (totW[w] == ok13W[w] && wCrit13 < 0) wCrit13 = w;
        else if (totW[w] != ok13W[w]) wCrit13 = -1;
        if (totW[w] == ok33W[w] && wCrit33 < 0) wCrit33 = w;
        else if (totW[w] != ok33W[w]) wCrit33 = -1;
    }

    std::printf("Carry-Optimal 3-Almost Prime Goldbach (N = %llu, threads = %u)\n",
                (unsigned long long)N, nT);
    std::printf("Sieve+A3: %.2f s | Census: %.2f s | gA3 mismatches [3,%llu]: %llu | BF mismatches [6,%llu]: %llu\n\n",
                std::chrono::duration<double>(t1 - t0).count(),
                std::chrono::duration<double>(t2 - t1).count(),
                (unsigned long long)a3Lim, (unsigned long long)a3Mismatch,
                (unsigned long long)bfLim, (unsigned long long)bfMismatch);

    std::printf("Even n in [6, N] (%llu integers):\n", (unsigned long long)tot);
    std::printf("  p + q_3   (prime + 3-almost prime)   : %11llu (%.5f%%)  w_crit = %d\n",
                (unsigned long long)ok13, 100.0 * (double)ok13 / (double)tot, wCrit13);
    std::printf("  q_3 + q_3' (3-almost + 3-almost)     : %11llu (%.5f%%)  w_crit = %d\n\n",
                (unsigned long long)ok33, 100.0 * (double)ok33 / (double)tot, wCrit33);

    std::printf("By weight w = popcount(n - 2):\n");
    std::printf("  w |       total |   fail(p+q3) | a_13(w)     |  fail(q3+q3) | a_33(w)\n");
    for (int w = 1; w <= 14; ++w) {
        if (!totW[w]) continue;
        u64 f13 = totW[w] - ok13W[w];
        u64 f33 = totW[w] - ok33W[w];
        char b13[32], b33[32];
        if (f13) std::snprintf(b13, sizeof(b13), "%llu", (unsigned long long)minFail13W[w]);
        else std::snprintf(b13, sizeof(b13), "(none)");
        if (f33) std::snprintf(b33, sizeof(b33), "%llu", (unsigned long long)minFail33W[w]);
        else std::snprintf(b33, sizeof(b33), "(none)");
        std::printf(" %2d | %11llu | %12llu | %-11s | %12llu | %-11s\n",
                    w, (unsigned long long)totW[w], (unsigned long long)f13, b13,
                    (unsigned long long)f33, b33);
    }
    return (a3Mismatch == 0 && bfMismatch == 0) ? 0 : 1;
}
