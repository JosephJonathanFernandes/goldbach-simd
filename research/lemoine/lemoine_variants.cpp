// lemoine_variants.cpp - Zero-Carry Lemoine Variants for odd n == 3 (mod 4):
//                        (1) Chen-Lemoine (p prime, q in P_2)
//                        (2) Twin-Lemoine (p, q both twin primes)
//                        (3) Sophie-Germain Lemoine & Mod-3 Duality Theorem
//
// Exact Theorem (SG-Lemoine Mod-3 Duality Theorem):
//   Every Sophie Germain prime > 3 is == 2 (mod 3), so p + 2q == 2 + 4 == 0 (mod 3).
//   Hence for odd n == 3 (mod 4):
//     - n == 1 (mod 3), n > 7: 0 SG zero-carry solutions with p, q > 3 (must use p = 3).
//     - n == 2 (mod 3)       : 0 SG zero-carry solutions with p, q > 3 (must use q = 3).
//     - n == 0 (mod 3)       : active class (n == 3 mod 12) exhibiting a phase transition.
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/lemoine/lemoine_variants.cpp -o build/lemoine_variants
// Usage: build/lemoine_variants [N=1e7] [threads]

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

static std::vector<u64> gOdd, gTwin, gSG, gP2;
static u64 gLim = 0;

static inline bool getBit(const std::vector<u64>& bs, u64 x) {
    if (x < 3 || !(x & 1) || x > gLim) return false;
    u64 i = x >> 1;
    return (bs[i >> 6] >> (i & 63)) & 1ULL;
}

static inline bool isOddP(u64 x) {
    if (x < 3 || !(x & 1)) return false;
    u64 i = x >> 1;
    return (gOdd[i >> 6] >> (i & 63)) & 1ULL;
}

static inline bool isTwin(u64 x) { return getBit(gTwin, x); }
static inline bool isSG(u64 x) { return x == 2 || getBit(gSG, x); }
static inline bool isP2(u64 x) { return x == 2 || getBit(gP2, x); }

struct Task {
    u64 lo, hi;
    u64 tot = 0;
    u64 okChen = 0, okTwin = 0, okSG = 0;
    u64 totSGMod3[3] = {0}, okSGMod3[3] = {0};
    u64 totW[28] = {0}, okChenW[28] = {0}, okTwinW[28] = {0};
    u64 totSG0W[28] = {0}, okSG0W[28] = {0};
    u64 minChenW[28], minTwinW[28], minSG0W[28];
    Task() {
        for (int i = 0; i < 28; ++i) {
            minChenW[i] = ~0ULL;
            minTwinW[i] = ~0ULL;
            minSG0W[i] = ~0ULL;
        }
    }
};

static void worker(void* arg) {
    Task* t = static_cast<Task*>(arg);
    u64 start = t->lo;
    if ((start & 3ULL) != 3ULL) start += (3ULL - (start & 3ULL)) & 3ULL;
    for (u64 n = start; n <= t->hi; n += 4) {
        u64 M = n - 1ULL;
        int w = __builtin_popcountll(M);
        int m3 = (int)(n % 3);
        ++t->tot;
        ++t->totW[w];
        ++t->totSGMod3[m3];
        if (m3 == 0) ++t->totSG0W[w];

        bool fChen = false, fTwin = false, fSG = false;

        // Check q = 2 (t = 4) when bit 2 of M is set and M != 4.
        if ((M & 4ULL) && M != 4ULL) {
            u64 p = 1ULL | (M ^ 4ULL);
            if (isOddP(p)) {
                fChen = true;              // 2 in P_2
                if (isSG(p)) fSG = true;   // 2 is SG (2*2+1 = 5 prime)
                // 2 is NOT a twin prime.
            }
        }

        // Odd q: t = 2 | sub with sub subseteq M ^ 2.
        u64 Mhi = M ^ 2ULL;
        u64 sub = Mhi;
        for (;;) {
            u64 tval = 2ULL | sub;
            u64 p = 1ULL | (M ^ tval);
            if (p >= 3 && isOddP(p)) {
                u64 q = tval >> 1;
                if (!fChen && isP2(q)) fChen = true;
                if (!fTwin && isTwin(p) && isTwin(q)) fTwin = true;
                if (!fSG && isSG(p) && isSG(q)) fSG = true;
                if (fChen && fTwin && fSG) break;
            }
            if (sub == 0) break;
            sub = (sub - 1) & Mhi;
        }

        if (fChen) { ++t->okChen; ++t->okChenW[w]; }
        else if (n < t->minChenW[w]) t->minChenW[w] = n;

        if (fTwin) { ++t->okTwin; ++t->okTwinW[w]; }
        else if (n < t->minTwinW[w]) t->minTwinW[w] = n;

        if (fSG) {
            ++t->okSG;
            ++t->okSGMod3[m3];
            if (m3 == 0) ++t->okSG0W[w];
        } else if (m3 == 0 && n < t->minSG0W[w]) {
            t->minSG0W[w] = n;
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
    // Build odd prime bitset up to 2*N + 1 so SG check 2*p+1 is O(1).
    gb::build_odd_bitset(2ULL * N + 1ULL, gOdd);

    size_t words = (N >> 7) + 2;
    gTwin.assign(words, 0ULL);
    gSG.assign(words, 0ULL);
    gP2.assign(words, 0ULL);
    std::copy_n(gOdd.begin(), words, gP2.begin());

    std::vector<u64> smallPrimes;
    for (u64 p = 3; p <= N; p += 2) {
        if (!isOddP(p)) continue;
        u64 idx = p >> 1;
        if (isOddP(p - 2) || isOddP(p + 2)) gTwin[idx >> 6] |= (1ULL << (idx & 63));
        if (isOddP(2ULL * p + 1ULL)) gSG[idx >> 6] |= (1ULL << (idx & 63));
        if (p * p <= N) smallPrimes.push_back(p);
    }
    // Mark odd semiprimes p * q <= N into gP2.
    for (size_t i = 0; i < smallPrimes.size(); ++i) {
        u64 p = smallPrimes[i];
        u64 qmax = N / p;
        for (u64 q = p; q <= qmax; q += 2) {
            if (isOddP(q)) {
                u64 idx = (p * q) >> 1;
                gP2[idx >> 6] |= (1ULL << (idx & 63));
            }
        }
    }
    auto t1 = std::chrono::steady_clock::now();

    // Brute-force verify SG-Lemoine Mod-3 Duality Theorem on [7, 10000].
    u64 sgViol1 = 0, sgViol2 = 0;
    for (u64 n = 7; n <= 10000; n += 4) {
        int m3 = (int)(n % 3);
        if (m3 == 0) continue;
        for (u64 p = 5; p < n; p += 2) {
            if (!isSG(p)) continue;
            u64 rem = n - p;
            if ((rem & 1ULL) || (p & rem) != 0) continue;
            u64 q = rem >> 1;
            if (q > 3 && isSG(q)) {
                if (m3 == 1 && n > 7) ++sgViol1;
                if (m3 == 2) ++sgViol2;
            }
        }
    }

    std::vector<Task> tasks(nT);
    std::vector<gb::Thread> threads;
    u64 span = (N >= 7) ? (N - 7 + 1) : 0;
    for (unsigned i = 0; i < nT; ++i) {
        u64 lo = 7 + (span * i) / nT;
        u64 hi = (i + 1 == nT) ? N : (7 + (span * (i + 1)) / nT - 1);
        tasks[i].lo = lo;
        tasks[i].hi = hi;
        threads.emplace_back(worker, &tasks[i]);
    }
    for (auto& th : threads) th.join();
    auto t2 = std::chrono::steady_clock::now();

    u64 tot = 0, okChen = 0, okTwin = 0, okSG = 0;
    u64 totSGMod3[3] = {0}, okSGMod3[3] = {0};
    u64 totW[28] = {0}, okChenW[28] = {0}, okTwinW[28] = {0};
    u64 totSG0W[28] = {0}, okSG0W[28] = {0};
    u64 minChenW[28], minTwinW[28], minSG0W[28];
    for (int i = 0; i < 28; ++i) { minChenW[i] = ~0ULL; minTwinW[i] = ~0ULL; minSG0W[i] = ~0ULL; }
    for (const auto& t : tasks) {
        tot += t.tot;
        okChen += t.okChen;
        okTwin += t.okTwin;
        okSG += t.okSG;
        for (int m = 0; m < 3; ++m) { totSGMod3[m] += t.totSGMod3[m]; okSGMod3[m] += t.okSGMod3[m]; }
        for (int w = 0; w < 28; ++w) {
            totW[w] += t.totW[w];
            okChenW[w] += t.okChenW[w];
            okTwinW[w] += t.okTwinW[w];
            totSG0W[w] += t.totSG0W[w];
            okSG0W[w] += t.okSG0W[w];
            minChenW[w] = std::min(minChenW[w], t.minChenW[w]);
            minTwinW[w] = std::min(minTwinW[w], t.minTwinW[w]);
            minSG0W[w] = std::min(minSG0W[w], t.minSG0W[w]);
        }
    }

    std::printf("Zero-Carry Lemoine Variants (N = %llu, n == 3 mod 4, threads = %u)\n",
                (unsigned long long)N, nT);
    std::printf("Sieve+Bitsets: %.2f s | Census: %.2f s\n",
                std::chrono::duration<double>(t1 - t0).count(),
                std::chrono::duration<double>(t2 - t1).count());
    std::printf("SG Mod-3 Duality [7, 10000]: viol(1 mod 3, p,q>3)=%llu, viol(2 mod 3, p,q>3)=%llu\n\n",
                (unsigned long long)sgViol1, (unsigned long long)sgViol2);

    std::printf("Overall (n == 3 mod 4, %llu integers):\n", (unsigned long long)tot);
    std::printf("  Chen-Lemoine (q in P_2) : %9llu (%.5f%%)\n", (unsigned long long)okChen, 100.0 * (double)okChen / (double)tot);
    std::printf("  Twin-Lemoine            : %9llu (%.5f%%)\n", (unsigned long long)okTwin, 100.0 * (double)okTwin / (double)tot);
    std::printf("  SG-Lemoine (all mod 3)  : %9llu (%.5f%%)\n", (unsigned long long)okSG, 100.0 * (double)okSG / (double)tot);
    for (int m = 0; m < 3; ++m) {
        std::printf("    SG n == %d (mod 3)     : %9llu / %9llu (%.5f%%)\n",
                    m, (unsigned long long)okSGMod3[m], (unsigned long long)totSGMod3[m],
                    100.0 * (double)okSGMod3[m] / (double)totSGMod3[m]);
    }

    std::printf("\nChen-Lemoine by w = popcount(n - 1):\n");
    for (int w = 2; w <= 22; ++w) {
        if (!totW[w]) continue;
        u64 fail = totW[w] - okChenW[w];
        if (fail) std::printf("  w=%2d: fail=%9llu / %9llu (%7.4f%%) min=%llu\n", w, (unsigned long long)fail, (unsigned long long)totW[w], 100.0 * (double)fail / (double)totW[w], (unsigned long long)minChenW[w]);
        else std::printf("  w=%2d: fail=        0 / %9llu ( 0.0000%%)\n", w, (unsigned long long)totW[w]);
    }

    std::printf("\nTwin-Lemoine by w = popcount(n - 1):\n");
    for (int w = 2; w <= 22; ++w) {
        if (!totW[w]) continue;
        u64 fail = totW[w] - okTwinW[w];
        if (fail) std::printf("  w=%2d: fail=%9llu / %9llu (%7.4f%%) min=%llu\n", w, (unsigned long long)fail, (unsigned long long)totW[w], 100.0 * (double)fail / (double)totW[w], (unsigned long long)minTwinW[w]);
        else std::printf("  w=%2d: fail=        0 / %9llu ( 0.0000%%)\n", w, (unsigned long long)totW[w]);
    }

    std::printf("\nSG-Lemoine active class n == 0 (mod 3) [i.e. 3 mod 12] by w = popcount(n - 1):\n");
    for (int w = 2; w <= 22; ++w) {
        if (!totSG0W[w]) continue;
        u64 fail = totSG0W[w] - okSG0W[w];
        if (fail) std::printf("  w=%2d: fail=%9llu / %9llu (%7.4f%%) min=%llu\n", w, (unsigned long long)fail, (unsigned long long)totSG0W[w], 100.0 * (double)fail / (double)totSG0W[w], (unsigned long long)minSG0W[w]);
        else std::printf("  w=%2d: fail=        0 / %9llu ( 0.0000%%)\n", w, (unsigned long long)totSG0W[w]);
    }
    return (sgViol1 == 0 && sgViol2 == 0) ? 0 : 1;
}
