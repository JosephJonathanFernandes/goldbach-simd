// lemoine_k_almost.cpp - Pure Semiprime (Omega=2) & 3-Almost Prime (Omega=3) Zero-Carry Lemoine:
//                        (1) n = p + 2 * s_2   (odd prime p >= 3, odd strict semiprime s_2 >= 9)
//                        (2) n = p + 2 * q_3   (odd prime p >= 3, odd 3-almost prime q_3 >= 27)
//                        with n == 3 (mod 4) and p & 2a == 0.
//
// Proved Mod-8 Residue-Locking Law: on n == 3 (mod 8), bit 2 of (n - 1) is 0, forcing a == 1 (mod 4)
// and p == 1 (mod 8) unconditionally.
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/lemoine/lemoine_k_almost.cpp -o build/lemoine_k_almost
// Usage: build/lemoine_k_almost [N=1e8] [threads]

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

static std::vector<u64> gOdd, gA2, gA3;
static u64 gLim = 0, gHalfLim = 0;

static inline bool isOddP(u64 x) {
    if (x < 3 || !(x & 1ULL) || x > gLim) return false;
    u64 i = x >> 1;
    return (gOdd[i >> 6] >> (i & 63)) & 1ULL;
}

static inline bool isOddA2(u64 x) {
    if (x < 9 || !(x & 1ULL) || x > gHalfLim) return false;
    u64 i = x >> 1;
    return (gA2[i >> 6] >> (i & 63)) & 1ULL;
}

static inline bool isOddA3(u64 x) {
    if (x < 27 || !(x & 1ULL) || x > gHalfLim) return false;
    u64 i = x >> 1;
    return (gA3[i >> 6] >> (i & 63)) & 1ULL;
}

static int trialOmega(u64 x) {
    int om = 0;
    for (u64 d = 3; d * d <= x; d += 2) {
        while (x % d == 0) {
            ++om;
            x /= d;
            if (om > 3) return om;
        }
    }
    if (x > 1) ++om;
    return om;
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

static inline void checkSubmasks(u64 n, bool& f12, bool& f13) {
    f12 = f13 = false;
    u64 Mhi = (n - 1ULL) ^ 2ULL;
    for (u64 s = Mhi; s; s = (s - 1ULL) & Mhi) {
        if (s == Mhi) continue;
        u64 p = 1ULL | (Mhi ^ s);
        if (!isOddP(p)) continue;
        u64 a = 1ULL | (s >> 1);
        if (!f12 && isOddA2(a)) f12 = true;
        if (!f13 && isOddA3(a)) f13 = true;
        if (f12 && f13) return;
    }
}

struct Task {
    u64 lo, hi;
    u64 tot = 0, ok12 = 0, ok13 = 0;
    u64 totW[32] = {0}, ok12W[32] = {0}, ok13W[32] = {0};
    u64 minFail12[32], minFail13[32];
    Task() {
        for (int i = 0; i < 32; ++i) minFail12[i] = minFail13[i] = ~0ULL;
    }
};

static void worker(void* arg) {
    Task* t = static_cast<Task*>(arg);
    for (u64 n = t->lo; n <= t->hi; n += 4) {
        int w = __builtin_popcountll(n - 1ULL);
        ++t->tot;
        ++t->totW[w];
        bool f12 = false, f13 = false;
        checkSubmasks(n, f12, f13);
        if (f12) { ++t->ok12; ++t->ok12W[w]; }
        else if (n < t->minFail12[w]) t->minFail12[w] = n;
        if (f13) { ++t->ok13; ++t->ok13W[w]; }
        else if (n < t->minFail13[w]) t->minFail13[w] = n;
    }
}

static int findWCrit(const u64 totW[32], const u64 okW[32]) {
    int wc = -1;
    for (int w = 2; w < 32; ++w) {
        if (!totW[w]) continue;
        if (totW[w] == okW[w]) { if (wc < 0) wc = w; }
        else wc = -1;
    }
    return wc;
}

int main(int argc, char** argv) {
    u64 N = (argc > 1) ? (u64)std::strtod(argv[1], nullptr) : 100000000ULL;
    unsigned nT = (argc > 2) ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (nT < 1) nT = 1;
    N = std::max<u64>(N, 50000ULL);

    auto t0 = std::chrono::steady_clock::now();
    gLim = N;
    gHalfLim = N / 2ULL;
    gb::build_odd_bitset(gLim, gOdd);

    // Exact odd Omega=2 and Omega=3 bitsets up to N/2 (all prime factors of semiprimes <= gHalfLim/3).
    size_t halfLen = (size_t)(gHalfLim >> 1) + 1;
    std::vector<uint8_t> omega(halfLen, 0);
    u64 pMax = gHalfLim / 3ULL;
    for (u64 p = 3; p <= pMax; p += 2) {
        if (!isOddP(p)) continue;
        u64 q = p;
        for (;;) {
            u64 step = q << 1;
            for (u64 m = q; ; m += step) {
                size_t idx = (size_t)(m >> 1);
                if (omega[idx] < 4) ++omega[idx];
                if (gHalfLim - m < step) break;
            }
            if (q > gHalfLim / p) break;
            q *= p;
        }
    }
    gA2.assign((gHalfLim >> 7) + 2, 0ULL);
    gA3.assign((gHalfLim >> 7) + 2, 0ULL);
    for (u64 x = 9; x <= gHalfLim; x += 2) {
        size_t idx = (size_t)(x >> 1);
        if (omega[idx] == 2) gA2[idx >> 6] |= (1ULL << (idx & 63));
        else if (omega[idx] == 3) gA3[idx >> 6] |= (1ULL << (idx & 63));
    }
    { std::vector<uint8_t>().swap(omega); }
    auto t1 = std::chrono::steady_clock::now();

    // Self-check 1: gA2 and gA3 vs direct trial factorization on [3, min(gHalfLim, 50000)].
    u64 omLim = std::min<u64>(gHalfLim, 50000ULL);
    u64 omMismatch = 0;
    for (u64 x = 3; x <= omLim; x += 2) {
        int om = trialOmega(x);
        if (isOddA2(x) != (om == 2)) ++omMismatch;
        if (isOddA3(x) != (om == 3)) ++omMismatch;
    }

    // Self-check 2: brute-force ripple-carry + Mod-8 Locking on n == 3 mod 4 in [7, 20003].
    u64 bfLim = std::min<u64>(gLim, 20003ULL);
    u64 bfMismatch = 0, lockViol = 0;
    for (u64 n = 7; n <= bfLim; n += 4) {
        bool s12 = false, s13 = false;
        checkSubmasks(n, s12, s13);
        bool b12 = false, b13 = false;
        for (u64 a = 9; 2ULL * a <= n - 3ULL; a += 2) {
            bool a2 = isOddA2(a), a3 = !a2 && isOddA3(a);
            if (!a2 && !a3) continue;
            u64 p = n - 2ULL * a;
            if (!isOddP(p)) continue;
            if (rippleCarries(p, 2ULL * a) == 0) {
                if ((n & 7ULL) == 3ULL && ((a & 3ULL) != 1ULL || (p & 7ULL) != 1ULL)) ++lockViol;
                if (a2) b12 = true;
                if (a3) b13 = true;
            }
        }
        if (b12 != s12 || b13 != s13) ++bfMismatch;
    }

    u64 maxN = 7ULL + ((N - 7ULL) / 4ULL) * 4ULL;
    u64 totalN = (maxN - 7ULL) / 4ULL + 1ULL;
    std::vector<Task> tasks(nT);
    std::vector<gb::Thread> threads;
    for (unsigned i = 0; i < nT; ++i) {
        u64 idx0 = (totalN * i) / nT;
        u64 idx1 = (i + 1 == nT) ? totalN : (totalN * (i + 1)) / nT;
        tasks[i].lo = 7ULL + 4ULL * idx0;
        tasks[i].hi = (idx1 > idx0) ? (7ULL + 4ULL * (idx1 - 1ULL)) : 3ULL;
        threads.emplace_back(worker, &tasks[i]);
    }
    for (auto& th : threads) th.join();
    auto t2 = std::chrono::steady_clock::now();

    u64 tot = 0, ok12 = 0, ok13 = 0;
    u64 totW[32] = {0}, ok12W[32] = {0}, ok13W[32] = {0};
    u64 minFail12[32], minFail13[32];
    for (int i = 0; i < 32; ++i) minFail12[i] = minFail13[i] = ~0ULL;
    for (const auto& t : tasks) {
        tot += t.tot; ok12 += t.ok12; ok13 += t.ok13;
        for (int w = 0; w < 32; ++w) {
            totW[w] += t.totW[w];
            ok12W[w] += t.ok12W[w];
            ok13W[w] += t.ok13W[w];
            minFail12[w] = std::min<u64>(minFail12[w], t.minFail12[w]);
            minFail13[w] = std::min<u64>(minFail13[w], t.minFail13[w]);
        }
    }

    int wc12 = findWCrit(totW, ok12W);
    int wc13 = findWCrit(totW, ok13W);

    std::printf("Pure Semiprime & 3-Almost Prime Zero-Carry Lemoine (n = p + 2a, 3 mod 4, N = %llu, threads = %u)\n",
                (unsigned long long)N, nT);
    std::printf("Sieve+A2+A3: %.2f s | Census: %.2f s | Omega viol: %llu | BF viol: %llu | Lock viol: %llu\n\n",
                std::chrono::duration<double>(t1 - t0).count(),
                std::chrono::duration<double>(t2 - t1).count(),
                (unsigned long long)omMismatch, (unsigned long long)bfMismatch,
                (unsigned long long)lockViol);

    std::printf("Odd n == 3 mod 4 in [7, N] (%llu integers):\n", (unsigned long long)tot);
    std::printf("  p + 2*s_2 (Omega=2) : %11llu (%.5f%%)  w_crit = %d\n",
                (unsigned long long)ok12, 100.0 * (double)ok12 / (double)tot, wc12);
    std::printf("  p + 2*q_3 (Omega=3) : %11llu (%.5f%%)  w_crit = %d\n\n",
                (unsigned long long)ok13, 100.0 * (double)ok13 / (double)tot, wc13);

    std::printf("By weight w = popcount(n - 1):\n");
    std::printf("  w |       total |  fail(p+2s2) | b_12(w)     |  fail(p+2q3) | b_13(w)\n");
    for (int w = 2; w <= 12; ++w) {
        if (!totW[w]) continue;
        u64 f12 = totW[w] - ok12W[w], f13 = totW[w] - ok13W[w];
        char b12[32], b13[32];
        if (f12) std::snprintf(b12, sizeof(b12), "%llu", (unsigned long long)minFail12[w]);
        else std::snprintf(b12, sizeof(b12), "(none)");
        if (f13) std::snprintf(b13, sizeof(b13), "%llu", (unsigned long long)minFail13[w]);
        else std::snprintf(b13, sizeof(b13), "(none)");
        std::printf(" %2d | %11llu | %12llu | %-11s | %12llu | %-11s\n",
                    w, (unsigned long long)totW[w], (unsigned long long)f12, b12,
                    (unsigned long long)f13, b13);
    }
    return (omMismatch == 0 && bfMismatch == 0 && lockViol == 0) ? 0 : 1;
}
