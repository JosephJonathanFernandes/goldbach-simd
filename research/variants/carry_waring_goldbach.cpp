// carry_waring_goldbach.cpp - Carry-Optimal Waring-Goldbach:
//                             (1) n = p_1 + p_2 + q^2 (odd primes, M = n - 3)
//                             (2) n = p_1^2 + p_2^2 + p_3^2 (odd primes, Mod-8 / Mod-24 Obstruction)
//
// Exact Theorem (Waring-Goldbach Prime-Square Mod-8 Obstruction):
//   Every odd prime square satisfies p^2 == 1 (mod 8) (and p^2 == 1 mod 24 for p > 3).
//   Hence any carry-optimal sum of 3 odd prime squares n = p_1^2 + p_2^2 + p_3^2
//   (pairwise bit-disjoint p_i^2 - 1 summing to n - 3) satisfies:
//     - n == 3 (mod 8) unconditionally (0 hits in all other 7 mod-8 classes).
//     - If p_i > 3 for all i, n == 3 (mod 24).
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Wno-format -Iinclude research/variants/carry_waring_goldbach.cpp -o build/carry_waring_goldbach
// Usage: build/carry_waring_goldbach [N=1e7] [threads]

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
static std::vector<u64> gPrimeSqM1;  // q^2 - 1 for odd primes q with q^2 <= N
static u64 gLim = 0;

static inline bool isOddP(u64 x) {
    if (x < 3 || !(x & 1) || x > gLim) return false;
    u64 i = x >> 1;
    return (gOdd[i >> 6] >> (i & 63)) & 1ULL;
}

static inline bool hasBinaryCarryPair(u64 rem) {
    if ((rem & (rem - 1)) == 0) return false;
    u64 msb = 1ULL << (63 - __builtin_clzll(rem));
    u64 rlo = rem ^ msb;
    for (u64 s = rlo; s; s = (s - 1) & rlo) {
        if (isOddP(1ULL | s) && isOddP(1ULL | (rem ^ s))) return true;
    }
    return false;
}

// Check n = p_1 + p_2 + q^2 carry-optimal (M = n - 3).
static inline bool hasP1P2Q2(u64 M) {
    for (u64 qm1 : gPrimeSqM1) {
        if (qm1 >= M) break;
        if ((qm1 & M) == qm1) {
            u64 rem = M ^ qm1;
            if (rem && hasBinaryCarryPair(rem)) return true;
        }
    }
    return false;
}

struct Task {
    u64 lo, hi;
    u64 tot = 0, ok21 = 0;
    u64 totW[32] = {0}, ok21W[32] = {0};
    u64 minFail21W[32];
    u64 firstOk21 = ~0ULL;
    Task() {
        for (int i = 0; i < 32; ++i) minFail21W[i] = ~0ULL;
    }
};

static void worker(void* arg) {
    Task* t = static_cast<Task*>(arg);
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        u64 M = n - 3;
        int w = __builtin_popcountll(M);
        ++t->tot;
        ++t->totW[w];
        if (hasP1P2Q2(M)) {
            ++t->ok21;
            ++t->ok21W[w];
            if (n < t->firstOk21) t->firstOk21 = n;
        } else {
            if (n < t->minFail21W[w]) t->minFail21W[w] = n;
        }
    }
}

int main(int argc, char** argv) {
    u64 N = (argc > 1) ? (u64)std::strtod(argv[1], nullptr) : 10000000ULL;
    unsigned nT = (argc > 2) ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (nT < 1) nT = 1;
    if (N < 10000ULL) N = 10000ULL;

    auto t0 = std::chrono::steady_clock::now();
    gLim = N;
    gb::build_odd_bitset(gLim, gOdd);
    for (u64 q = 3; q * q <= N; q += 2) {
        if (isOddP(q)) gPrimeSqM1.push_back(q * q - 1);
    }
    auto t1 = std::chrono::steady_clock::now();

    // Part 1: Multithreaded census of carry-optimal n = p_1 + p_2 + q^2 for odd n in [15, N].
    std::vector<Task> tasks(nT);
    std::vector<gb::Thread> threads;
    u64 totalOdds = (N >= 15) ? ((N - 15) / 2 + 1) : 0;
    for (unsigned i = 0; i < nT; ++i) {
        u64 idx0 = (totalOdds * i) / nT;
        u64 idx1 = (i + 1 == nT) ? totalOdds : (totalOdds * (i + 1)) / nT;
        tasks[i].lo = 15 + 2 * idx0;
        tasks[i].hi = (idx1 > idx0) ? (15 + 2 * (idx1 - 1)) : 13;
        threads.emplace_back(worker, &tasks[i]);
    }
    for (auto& th : threads) th.join();
    auto t2 = std::chrono::steady_clock::now();

    u64 tot = 0, ok21 = 0, firstOk21 = ~0ULL;
    u64 totW[32] = {0}, ok21W[32] = {0}, minFail21W[32];
    for (int i = 0; i < 32; ++i) minFail21W[i] = ~0ULL;
    for (const auto& t : tasks) {
        tot += t.tot;
        ok21 += t.ok21;
        firstOk21 = std::min(firstOk21, t.firstOk21);
        for (int w = 0; w < 32; ++w) {
            totW[w] += t.totW[w];
            ok21W[w] += t.ok21W[w];
            if (t.minFail21W[w] < minFail21W[w]) minFail21W[w] = t.minFail21W[w];
        }
    }

    // Part 2: Exact enumeration of carry-optimal n = p_1^2 + p_2^2 + p_3^2 <= N.
    std::vector<uint8_t> hit3sq(N + 1, 0);
    size_t nSq = gPrimeSqM1.size();
    for (size_t i = 0; i < nSq; ++i) {
        u64 a = gPrimeSqM1[i];
        if (3 * a + 3 > N) break;
        for (size_t j = i + 1; j < nSq; ++j) {
            u64 b = gPrimeSqM1[j];
            if (a & b) continue;
            u64 ab = a | b;
            if (ab + b + 3 > N) break;
            for (size_t k = j + 1; k < nSq; ++k) {
                u64 c = gPrimeSqM1[k];
                if (ab + c + 3 > N) break;
                if ((ab & c) == 0) {
                    hit3sq[ab + c + 3] = 1;
                }
            }
        }
    }
    u64 cnt3sq = 0, nonMod3sq = 0;
    std::vector<u64> first3sq;
    for (u64 n = 3; n <= N; ++n) {
        if (hit3sq[n]) {
            ++cnt3sq;
            if ((n & 7ULL) != 3ULL) ++nonMod3sq;
            if (first3sq.size() < 15) first3sq.push_back(n);
        }
    }
    auto t3 = std::chrono::steady_clock::now();

    std::printf("Carry-Optimal Waring-Goldbach (N = %llu, threads = %u, %zu odd prime squares)\n",
                (unsigned long long)N, nT, nSq);
    std::printf("Sieve: %.2f s | p1+p2+q^2 census: %.2f s | p1^2+p2^2+p3^2 scan: %.2f s\n\n",
                std::chrono::duration<double>(t1 - t0).count(),
                std::chrono::duration<double>(t2 - t1).count(),
                std::chrono::duration<double>(t3 - t2).count());

    std::printf("1) n = p_1 + p_2 + q^2 (odd n in [15, N]): %llu / %llu (%.5f%%) [first hit = %llu]\n",
                (unsigned long long)ok21, (unsigned long long)tot,
                100.0 * (double)ok21 / (double)tot, (unsigned long long)firstOk21);
    std::printf("  w |     total |   failing |   fail%%  |  w_{2,1}(w)\n");
    for (int w = 1; w <= 22; ++w) {
        if (!totW[w]) continue;
        u64 fail = totW[w] - ok21W[w];
        if (fail) {
            std::printf(" %2d | %9llu | %9llu | %7.4f%% | %11llu\n",
                        w, (unsigned long long)totW[w], (unsigned long long)fail,
                        100.0 * (double)fail / (double)totW[w], (unsigned long long)minFail21W[w]);
        } else {
            std::printf(" %2d | %9llu |         0 |  0.0000%% |      (none)\n",
                        w, (unsigned long long)totW[w]);
        }
    }

    std::printf("\n2) n = p_1^2 + p_2^2 + p_3^2 (distinct odd primes <= N):\n");
    std::printf("   Total representable <= N: %llu (non-3-mod-8 violations: %llu)\n",
                (unsigned long long)cnt3sq, (unsigned long long)nonMod3sq);
    std::printf("   Density on n == 3 (mod 8): %.5f%%\n",
                100.0 * (double)cnt3sq / (double)(N / 8));
    std::printf("   First 15 hits: ");
    for (size_t i = 0; i < first3sq.size(); ++i) {
        std::printf("%llu%s", (unsigned long long)first3sq[i], (i + 1 < first3sq.size()) ? ", " : "\n");
    }
    return (nonMod3sq == 0) ? 0 : 1;
}
