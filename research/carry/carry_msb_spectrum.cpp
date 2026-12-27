// carry_msb_spectrum.cpp - MSB-Tight Carry-Optimal Goldbach & Dyadic Separation Theorem.
//
// For even n >= 6, M = n - 2, w = popcount(M) >= 2:
//   Let B = floor(log2 M) (MSB of M) and B_2 = floor(log2(M ^ 2^B)) (second-highest set bit).
//
// Exact Theorem (Dyadic Separation Theorem):
//   In EVERY carry-optimal Goldbach pair n = p + q (p < q, p = 1|s, q = 1|(M^s)):
//     - floor(log2 p) <= B_2 < B = floor(log2 q).
//     - Whenever B - B_2 >= 2, we have 2 * p < q (i.e., p / q < 1/2).
//
// Definition (MSB-Tight Carry-Optimal Goldbach):
//   A carry-optimal pair (p, q) (p < q) is MSB-tight iff floor(log2 p) == B_2, i.e.,
//   p = 1 | 2^{B_2} | s and q = 1 | 2^B | (M_rem ^ s) for some s subseteq M_rem = M ^ 2^B ^ 2^{B_2}
//   (including s = 0). This halves the search space compared with ordinary Delta_c = 0.
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/carry/carry_msb_spectrum.cpp -o build/carry_msb_spectrum
// Usage: build/carry_msb_spectrum [N=1e8] [threads]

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

static inline bool isOddP(u64 x) {
    if (x < 3 || !(x & 1) || x > gLim) return false;
    u64 i = x >> 1;
    return (gOdd[i >> 6] >> (i & 63)) & 1ULL;
}

static inline bool hasMsbTight(u64 M, u64 bitB, u64 bitB2) {
    u64 Mrem = M ^ bitB ^ bitB2;
    u64 baseP = 1ULL | bitB2;
    u64 baseQ = 1ULL | bitB;
    u64 s = Mrem;
    for (;;) {
        if (isOddP(baseP | s) && isOddP(baseQ | (Mrem ^ s))) return true;
        if (s == 0) break;
        s = (s - 1) & Mrem;
    }
    return false;
}

// Check whether M has a non-MSB-tight carry-optimal pair (both bits B and B2 go to q).
static inline bool hasNonTightOnly(u64 M, u64 bitB, u64 bitB2) {
    u64 Mrem = M ^ bitB ^ bitB2;
    u64 baseQ = 1ULL | bitB | bitB2;
    for (u64 s = Mrem; s; s = (s - 1) & Mrem) {
        if (isOddP(1ULL | s) && isOddP(baseQ | (Mrem ^ s))) return true;
    }
    return false;
}

struct Task {
    u64 lo, hi;
    u64 tot = 0, okTight = 0, okCarryNotTight = 0;
    u64 totW[32] = {0}, okTightW[32] = {0};
    u64 minFailTightW[32];
    Task() {
        for (int i = 0; i < 32; ++i) minFailTightW[i] = ~0ULL;
    }
};

static void worker(void* arg) {
    Task* t = static_cast<Task*>(arg);
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        u64 M = n - 2ULL;
        int w = __builtin_popcountll(M);
        ++t->tot;
        ++t->totW[w];
        if (w < 2) {
            if (n < t->minFailTightW[w]) t->minFailTightW[w] = n;
            continue;
        }
        u64 bitB = 1ULL << (63 - __builtin_clzll(M));
        u64 M1 = M ^ bitB;
        u64 bitB2 = 1ULL << (63 - __builtin_clzll(M1));
        if (hasMsbTight(M, bitB, bitB2)) {
            ++t->okTight;
            ++t->okTightW[w];
        } else {
            if (n < t->minFailTightW[w]) t->minFailTightW[w] = n;
            if (hasNonTightOnly(M, bitB, bitB2)) {
                ++t->okCarryNotTight;
            }
        }
    }
}

int main(int argc, char** argv) {
    u64 N = (argc > 1) ? (u64)std::strtod(argv[1], nullptr) : 100000000ULL;
    unsigned nT = (argc > 2) ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (nT < 1) nT = 1;
    if (N < 20000ULL) N = 20000ULL;

    auto t0 = std::chrono::steady_clock::now();
    gLim = N;
    gb::build_odd_bitset(gLim, gOdd);
    auto t1 = std::chrono::steady_clock::now();

    // Brute-force verify Dyadic Separation Theorem on [6, 20000].
    u64 sepViol = 0, checkedPairs = 0;
    for (u64 n = 6; n <= 20000; n += 2) {
        u64 M = n - 2ULL;
        if ((M & (M - 1)) == 0) continue;
        int B = 63 - __builtin_clzll(M);
        u64 M1 = M ^ (1ULL << B);
        int B2 = 63 - __builtin_clzll(M1);
        for (u64 p = 3; p < n / 2; p += 2) {
            u64 q = n - p;
            if (((p - 1) & (q - 1)) != 0) continue;
            if (!isOddP(p) || !isOddP(q)) continue;
            ++checkedPairs;
            int mp = 63 - __builtin_clzll(p);
            int mq = 63 - __builtin_clzll(q);
            if (mp > B2 || mq != B) ++sepViol;
            if (B - B2 >= 2 && 2ULL * p >= q) ++sepViol;
        }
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

    u64 tot = 0, okTight = 0, okCarryNotTight = 0;
    u64 totW[32] = {0}, okTightW[32] = {0}, minFailTightW[32];
    for (int i = 0; i < 32; ++i) minFailTightW[i] = ~0ULL;
    for (const auto& t : tasks) {
        tot += t.tot;
        okTight += t.okTight;
        okCarryNotTight += t.okCarryNotTight;
        for (int w = 0; w < 32; ++w) {
            totW[w] += t.totW[w];
            okTightW[w] += t.okTightW[w];
            if (t.minFailTightW[w] < minFailTightW[w]) minFailTightW[w] = t.minFailTightW[w];
        }
    }

    std::printf("MSB-Tight Carry-Optimal Goldbach & Dyadic Separation Theorem (N = %llu, threads = %u)\n",
                (unsigned long long)N, nT);
    std::printf("Sieve: %.2f s | Census: %.2f s | Dyadic Separation [6, 20000]: %llu pairs, %llu violations\n\n",
                std::chrono::duration<double>(t1 - t0).count(),
                std::chrono::duration<double>(t2 - t1).count(),
                (unsigned long long)checkedPairs, (unsigned long long)sepViol);

    std::printf("Overall even n in [6, N] (%llu integers):\n", (unsigned long long)tot);
    std::printf("  MSB-tight carry-optimal     : %11llu (%.5f%%)\n",
                (unsigned long long)okTight, 100.0 * (double)okTight / (double)tot);
    std::printf("  Carry-opt but NOT MSB-tight : %11llu (%.5f%%)\n\n",
                (unsigned long long)okCarryNotTight, 100.0 * (double)okCarryNotTight / (double)tot);

    std::printf("Breakdown by w = popcount(n - 2):\n");
    std::printf("  w |       total |     failing |   fail%%  |  a_tight(w)\n");
    for (int w = 1; w <= 25; ++w) {
        if (!totW[w]) continue;
        u64 fail = totW[w] - okTightW[w];
        if (fail) {
            std::printf(" %2d | %11llu | %11llu | %7.4f%% | %11llu\n",
                        w, (unsigned long long)totW[w], (unsigned long long)fail,
                        100.0 * (double)fail / (double)totW[w], (unsigned long long)minFailTightW[w]);
        } else {
            std::printf(" %2d | %11llu |           0 |  0.0000%% |      (none)\n",
                        w, (unsigned long long)totW[w]);
        }
    }
    return (sepViol == 0) ? 0 : 1;
}
