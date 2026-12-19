// carry_excess_spectrum.cpp - Exact Higher-Excess Carry Spectrum (Delta_c*(n) = 0, 1, >= 2)
//                             and the 10-Transition Theorem.
//
// For even n >= 6, M = n - 2, w = popcount(M):
//   Delta_c(p, q) = carries(p, q) - c_min(n) = carries(p - 1, q - 1).
//
// Exact Theorem (10-Transition Characterization of Delta_c = 1):
//   Delta_c(p, q) = 1 iff there exists a bit position j >= 1 where (M >> j) & 3 == 2
//   (a "10" transition in M), such that p - 1 = 2^j | s and q - 1 = 2^j | (R ^ s)
//   for some submask s subseteq R = M ^ 2^{j+1}.
//   Corollary: If M has no "10" transition at j >= 1 (i.e. n = 2^k, M = 2^k - 2),
//   then ZERO Goldbach pairs have Delta_c = 1; any non-carry-optimal n = 2^k has Delta_c* >= 2.
//
// Build: g++ -O3 -std=c++14 -Wall -Wno-format -Iinclude research/carry/carry_excess_spectrum.cpp -o build/carry_excess_spectrum
// Usage: build/carry_excess_spectrum [N=1e8] [threads]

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

static inline bool hasDelta0(u64 M) {
    if ((M & (M - 1)) == 0) return false;  // w == 1: no proper non-empty submask
    u64 msb = 1ULL << (63 - __builtin_clzll(M));
    u64 Mlo = M ^ msb;
    for (u64 s = Mlo; s; s = (s - 1) & Mlo) {
        if (isOddP(1ULL | s) && isOddP(1ULL | (M ^ s))) return true;
    }
    return false;
}

static inline bool hasDelta1(u64 M) {
    u64 T = (M >> 1) & ~M & ~1ULL;  // bit j >= 1 set iff M_{j+1}=1 and M_j=0
    while (T) {
        int j = __builtin_ctzll(T);
        T &= T - 1;
        u64 B = 1ULL << j;
        u64 R = M ^ (1ULL << (j + 1));
        if (R == 0) {
            if (isOddP(1ULL | B)) return true;
            continue;
        }
        u64 msbR = 1ULL << (63 - __builtin_clzll(R));
        u64 Rlo = R ^ msbR;
        u64 s = Rlo;
        for (;;) {
            if (isOddP(1ULL | B | s) && isOddP(1ULL | B | (R ^ s))) return true;
            if (s == 0) break;
            s = (s - 1) & Rlo;
        }
    }
    return false;
}

struct Task {
    u64 lo, hi;
    u64 cnt0 = 0, cnt1 = 0, cnt2p = 0;
    u64 totW[32] = {0}, d1W[32] = {0}, d2pW[32] = {0};
    u64 minD2W[32];
    u64 maxD2 = 0;
    std::vector<u64> d2List;  // collect all Delta_c* >= 2 if small
    Task() {
        for (int i = 0; i < 32; ++i) minD2W[i] = ~0ULL;
    }
};

static void worker(void* arg) {
    Task* t = static_cast<Task*>(arg);
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        u64 M = n - 2;
        int w = __builtin_popcountll(M);
        ++t->totW[w];
        if (hasDelta0(M)) {
            ++t->cnt0;
        } else if (hasDelta1(M)) {
            ++t->cnt1;
            ++t->d1W[w];
        } else {
            ++t->cnt2p;
            ++t->d2pW[w];
            if (n < t->minD2W[w]) t->minD2W[w] = n;
            if (n > t->maxD2) t->maxD2 = n;
            if (t->d2List.size() < 20000) t->d2List.push_back(n);
        }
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
    auto t1 = std::chrono::steady_clock::now();

    // Brute-force verification of Delta_c = 1 theorem up to 20,000.
    u64 mismatches = 0;
    for (u64 n = 6; n <= 20000; n += 2) {
        u64 M = n - 2;
        int w = __builtin_popcountll(M);
        int minDelta = 999;
        for (u64 p = 3; p <= n / 2; p += 2) {
            if (isOddP(p) && isOddP(n - p)) {
                int d = __builtin_popcountll(p - 1) + __builtin_popcountll(n - p - 1) - w;
                if (d < minDelta) minDelta = d;
            }
        }
        int fastClass = hasDelta0(M) ? 0 : (hasDelta1(M) ? 1 : 2);
        int bruteClass = (minDelta >= 2) ? 2 : minDelta;
        if (fastClass != bruteClass) ++mismatches;
    }

    // Multithreaded census in [6, N].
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

    u64 cnt0 = 0, cnt1 = 0, cnt2p = 0, maxD2 = 0;
    u64 totW[32] = {0}, d1W[32] = {0}, d2pW[32] = {0}, minD2W[32];
    for (int i = 0; i < 32; ++i) minD2W[i] = ~0ULL;
    std::vector<u64> allD2;
    for (const auto& t : tasks) {
        cnt0 += t.cnt0;
        cnt1 += t.cnt1;
        cnt2p += t.cnt2p;
        if (t.maxD2 > maxD2) maxD2 = t.maxD2;
        for (int w = 0; w < 32; ++w) {
            totW[w] += t.totW[w];
            d1W[w] += t.d1W[w];
            d2pW[w] += t.d2pW[w];
            if (t.minD2W[w] < minD2W[w]) minD2W[w] = t.minD2W[w];
        }
        allD2.insert(allD2.end(), t.d2List.begin(), t.d2List.end());
    }
    std::sort(allD2.begin(), allD2.end());

    // Compute exact Delta_c*(n) for all n in allD2 with n <= 2,000,000 (and exact count of Delta_c* >= 3).
    u64 exactHist[16] = {0};
    u64 firstD[16] = {0};
    u64 maxDeltaSeen = 0, maxDeltaN = 0;
    for (u64 n : allD2) {
        if (n > 2000000ULL) break;
        u64 M = n - 2;
        int w = __builtin_popcountll(M);
        int minD = 999;
        for (u64 p = 3; p <= n / 2; p += 2) {
            if (isOddP(p) && isOddP(n - p)) {
                int d = __builtin_popcountll(p - 1) + __builtin_popcountll(n - p - 1) - w;
                if (d < minD) minD = d;
            }
        }
        if (minD < 16) {
            ++exactHist[minD];
            if (!firstD[minD]) firstD[minD] = n;
        }
        if ((u64)minD > maxDeltaSeen) {
            maxDeltaSeen = (u64)minD;
            maxDeltaN = n;
        }
    }

    double sSec = std::chrono::duration<double>(t1 - t0).count();
    double cSec = std::chrono::duration<double>(t2 - t1).count();
    std::printf("Exact Higher-Excess Carry Spectrum (N = %llu, threads = %u)\n",
                (unsigned long long)N, nT);
    std::printf("Sieve: %.2f s | Census: %.2f s | Brute-force mismatches [6, 20000]: %llu\n\n",
                sSec, cSec, (unsigned long long)mismatches);
    std::printf("Delta_c*(n) = 0  : %11llu / %llu (%.5f%%)\n",
                (unsigned long long)cnt0, (unsigned long long)totalEvens,
                100.0 * (double)cnt0 / (double)totalEvens);
    std::printf("Delta_c*(n) = 1  : %11llu / %llu (%.5f%%)\n",
                (unsigned long long)cnt1, (unsigned long long)totalEvens,
                100.0 * (double)cnt1 / (double)totalEvens);
    std::printf("Delta_c*(n) >= 2 : %11llu / %llu (%.5f%%)  [max n = %llu]\n\n",
                (unsigned long long)cnt2p, (unsigned long long)totalEvens,
                100.0 * (double)cnt2p / (double)totalEvens, (unsigned long long)maxD2);

    std::printf("First 20 even n with Delta_c*(n) >= 2:\n  ");
    for (size_t i = 0; i < allD2.size() && i < 20; ++i) {
        std::printf("%llu%s", (unsigned long long)allD2[i], (i + 1 < allD2.size() && i + 1 < 20) ? ", " : "\n");
    }
    std::printf("\nExact Delta_c* >= 2 histogram in [6, 2000000]:\n");
    for (int d = 2; d < 16; ++d) {
        if (exactHist[d]) {
            std::printf("  Delta_c* = %2d : %6llu  (first n = %llu)\n",
                        d, (unsigned long long)exactHist[d], (unsigned long long)firstD[d]);
        }
    }
    std::printf("  Max Delta_c* in [6, 2000000] = %llu at n = %llu\n\n",
                (unsigned long long)maxDeltaSeen, (unsigned long long)maxDeltaN);

    std::printf("By weight w = popcount(n - 2):\n");
    std::printf("  w |       total |    Delta=1 |   Delta>=2 |      a^(2)(w)\n");
    for (int w = 1; w <= 16; ++w) {
        if (!totW[w]) continue;
        if (d2pW[w]) {
            std::printf(" %2d | %11llu | %10llu | %10llu | %13llu\n",
                        w, (unsigned long long)totW[w], (unsigned long long)d1W[w],
                        (unsigned long long)d2pW[w], (unsigned long long)minD2W[w]);
        } else {
            std::printf(" %2d | %11llu | %10llu |          0 |        (none)\n",
                        w, (unsigned long long)totW[w], (unsigned long long)d1W[w]);
        }
    }
    return (mismatches == 0) ? 0 : 1;
}
