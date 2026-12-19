// double_carryless_goldbach.cpp - Double-Carryless Goldbach (Simultaneous Additive &
//                                 Multiplicative Zero-Carry) & Automatic Carry-Optimality Theorem.
//
// Exact Theorem (Automatic Additive Carry-Optimality of Carryless Odd Products):
//   If p, q are odd integers whose binary product p * q is carryless
//   (popcount(p * q) == popcount(p) * popcount(q)), then for every bit k >= 1:
//     1 >= c_k(p * q) = p_k * q_0 + p_0 * q_k + sum_{i=1}^{k-1} p_i q_{k-i} >= p_k + q_k,
//   so p_k * q_k = 0 for all k >= 1, i.e. (p - 1) & (q - 1) == 0 AUTOMATICALLY!
//   Thus 100% of carryless odd prime products are automatically additively carry-optimal.
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Wno-format -Iinclude research/carry/double_carryless_goldbach.cpp -o build/double_carryless_goldbach
// Usage: build/double_carryless_goldbach [N=5e6] [threads]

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

static inline bool isCarrylessProd(u64 p, u64 q) {
    // Valid for p * q < 2^64 (guaranteed for N <= 4e9).
    return __builtin_popcountll(p * q) == __builtin_popcountll(p) * __builtin_popcountll(q);
}

struct Task {
    u64 lo, hi;
    u64 tot = 0, okDC = 0, okFermatOnly = 0, okNonFermat = 0;
    u64 totW[28] = {0}, okDCW[28] = {0};
    u64 firstDC = ~0ULL, maxDC = 0;
    u64 maxMinPop = 0, maxMinPopN = 0, maxMinPopP = 0, maxMinPopQ = 0;
};

static void worker(void* arg) {
    Task* t = static_cast<Task*>(arg);
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        u64 M = n - 2;
        int w = __builtin_popcountll(M);
        ++t->tot;
        ++t->totW[w];
        if ((M & (M - 1)) == 0) continue;

        bool hitDC = false, hitNonFermat = false;
        u64 msb = 1ULL << (63 - __builtin_clzll(M));
        u64 Mlo = M ^ msb;
        for (u64 s = Mlo; s; s = (s - 1) & Mlo) {
            u64 p = 1ULL | s;
            if (!isOddP(p)) continue;
            u64 q = 1ULL | (M ^ s);
            if (!isOddP(q)) continue;
            if (isCarrylessProd(p, q)) {
                hitDC = true;
                int wp = __builtin_popcountll(p);
                int wq = __builtin_popcountll(q);
                int minW = (wp < wq) ? wp : wq;
                if (minW >= 3) {
                    hitNonFermat = true;
                    if ((u64)minW > t->maxMinPop) {
                        t->maxMinPop = (u64)minW;
                        t->maxMinPopN = n;
                        t->maxMinPopP = p;
                        t->maxMinPopQ = q;
                    }
                    break;
                }
            }
        }
        if (hitDC) {
            ++t->okDC;
            ++t->okDCW[w];
            if (hitNonFermat) ++t->okNonFermat;
            else ++t->okFermatOnly;
            if (n < t->firstDC) t->firstDC = n;
            if (n > t->maxDC) t->maxDC = n;
        }
    }
}

int main(int argc, char** argv) {
    u64 N = (argc > 1) ? (u64)std::strtod(argv[1], nullptr) : 5000000ULL;
    unsigned nT = (argc > 2) ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (nT < 1) nT = 1;
    if (N < 10000ULL) N = 10000ULL;

    auto t0 = std::chrono::steady_clock::now();
    gLim = N;
    gb::build_odd_bitset(gLim, gOdd);
    auto t1 = std::chrono::steady_clock::now();

    // Brute-force verify Automatic Additive Carry-Optimality Theorem over all odd primes <= 5000.
    u64 clPairs = 0, viol = 0;
    std::vector<u64> smallP;
    for (u64 p = 3; p <= 5000; p += 2) {
        if (isOddP(p)) smallP.push_back(p);
    }
    for (size_t i = 0; i < smallP.size(); ++i) {
        for (size_t j = i; j < smallP.size(); ++j) {
            u64 p = smallP[i], q = smallP[j];
            if (isCarrylessProd(p, q)) {
                ++clPairs;
                if (((p - 1) & (q - 1)) != 0) ++viol;
            }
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

    u64 tot = 0, okDC = 0, okFermatOnly = 0, okNonFermat = 0;
    u64 totW[28] = {0}, okDCW[28] = {0};
    u64 firstDC = ~0ULL, maxDC = 0;
    u64 maxMinPop = 0, maxMinPopN = 0, maxMinPopP = 0, maxMinPopQ = 0;
    for (const auto& t : tasks) {
        tot += t.tot;
        okDC += t.okDC;
        okFermatOnly += t.okFermatOnly;
        okNonFermat += t.okNonFermat;
        firstDC = std::min(firstDC, t.firstDC);
        maxDC = std::max(maxDC, t.maxDC);
        for (int w = 0; w < 28; ++w) {
            totW[w] += t.totW[w];
            okDCW[w] += t.okDCW[w];
        }
        if (t.maxMinPop > maxMinPop || (t.maxMinPop == maxMinPop && t.maxMinPopN < maxMinPopN)) {
            maxMinPop = t.maxMinPop;
            maxMinPopN = t.maxMinPopN;
            maxMinPopP = t.maxMinPopP;
            maxMinPopQ = t.maxMinPopQ;
        }
    }

    std::printf("Double-Carryless Goldbach & Automatic Carry-Optimality Theorem (N = %llu, threads = %u)\n",
                (unsigned long long)N, nT);
    std::printf("Sieve: %.2f s | Census: %.2f s | Theorem check (p,q<=5000): %llu carryless pairs, %llu violations\n\n",
                std::chrono::duration<double>(t1 - t0).count(),
                std::chrono::duration<double>(t2 - t1).count(),
                (unsigned long long)clPairs, (unsigned long long)viol);
    std::printf("Even n in [6, N] (%llu integers):\n", (unsigned long long)tot);
    std::printf("  Double-carryless hits : %10llu (%.5f%%)  [first = %llu, max = %llu]\n",
                (unsigned long long)okDC, 100.0 * (double)okDC / (double)tot,
                (unsigned long long)firstDC, (unsigned long long)maxDC);
    std::printf("    Fermat-only (min pop=2) : %10llu (%.2f%% of hits)\n",
                (unsigned long long)okFermatOnly, 100.0 * (double)okFermatOnly / (double)okDC);
    std::printf("    Non-Fermat  (min pop>=3): %10llu (%.2f%% of hits)\n",
                (unsigned long long)okNonFermat, 100.0 * (double)okNonFermat / (double)okDC);
    std::printf("  Max min(pop(p), pop(q)) = %llu at n = %llu (%llu + %llu)\n\n",
                (unsigned long long)maxMinPop, (unsigned long long)maxMinPopN,
                (unsigned long long)maxMinPopP, (unsigned long long)maxMinPopQ);

    std::printf("Hit rate by binary weight w = popcount(n - 2):\n");
    std::printf("  w |     total |   DC_hits |   hit%%\n");
    for (int w = 2; w <= 22; ++w) {
        if (!totW[w]) continue;
        std::printf(" %2d | %9llu | %9llu | %6.2f%%\n",
                    w, (unsigned long long)totW[w], (unsigned long long)okDCW[w],
                    100.0 * (double)okDCW[w] / (double)totW[w]);
    }
    return (viol == 0) ? 0 : 1;
}
