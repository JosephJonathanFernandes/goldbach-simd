// carry_dual.cpp - Subtraction & Multiplication Duals of Carry-Optimal Goldbach (CPU multithreaded)
//
//  1. Zero-Borrow Prime Differences (p - q = 2k with zero binary borrows, i.e., q & 2k == 0, p = q | 2k):
//     - Verifies every even gap 2k in [2, maxGap] admits a zero-borrow prime pair (q, q | 2k)
//     - Counts 1-bit-flip prime pairs (q, q + 2^a) with bit a clear in q for a = 1..26 up to N = 10^8
//  2. Carryless ("Polynomial-Like") Semiprimes (n = p * q with zero binary multiplication carries):
//     - Exact characterization: binary long multiplication p * q has zero carries iff pop(p * q) == pop(p) * pop(q)
//       (equivalently, Z-product p * q equals F_2[x] carryless product clmul(p, q)).
//     - Exact census of all odd carryless semiprimes <= N (default 10^8).
//
// Build: g++ -O3 -march=native -std=c++14 -Wall -Wno-format carry_dual.cpp -o carry_dual
// Usage: carry_dual [N=1e8] [maxGap=2e5] [threads]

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

static std::vector<u64> gOdd;
static std::vector<u32> gPrimes;
static u64 gLim = 0;

static inline bool isOddP(u64 x) {
    if (x < 3 || !(x & 1) || x > gLim) return false;
    u64 i = x >> 1;
    return (gOdd[i >> 6] >> (i & 63)) & 1ULL;
}

static void sieveOdd(u64 lim) {
    gLim = lim;
    gOdd.assign(lim / 128 + 2, ~0ULL);
    gOdd[0] &= ~1ULL;
    u64* B = gOdd.data();
    for (u64 p = 3; p * p <= lim; p += 2)
        if ((B[(p >> 1) >> 6] >> ((p >> 1) & 63)) & 1ULL)
            for (u64 m = p * p; m <= lim; m += 2 * p)
                B[(m >> 1) >> 6] &= ~(1ULL << ((m >> 1) & 63));
    for (u64 x = 3; x <= lim; x += 2)
        if ((B[(x >> 1) >> 6] >> ((x >> 1) & 63)) & 1ULL)
            gPrimes.push_back((u32)x);
}

// --- Part 1: Zero-Borrow Prime Gaps ---
struct GapTask {
    u64 kLo, kHi;
    u64 missing = 0;
    u64 maxQ = 0, maxQG = 0;
    std::vector<u64> first20;
};

static void gapWorker(void* arg) {
    GapTask* t = static_cast<GapTask*>(arg);
    const size_t nP = gPrimes.size();
    const u32* P = gPrimes.data();
    for (u64 k = t->kLo; k <= t->kHi; ++k) {
        const u64 g = 2 * k;
        u64 qFound = 0;
        for (size_t i = 0; i < nP; ++i) {
            u64 q = P[i];
            if (q + g > gLim) break;
            if ((q & g) == 0 && isOddP(q + g)) { qFound = q; break; }
        }
        if (k <= 20) t->first20.push_back(qFound);
        if (!qFound) ++t->missing;
        else if (qFound > t->maxQ) { t->maxQ = qFound; t->maxQG = g; }
    }
}

// --- Part 2: 1-Bit-Flip Prime Pairs (q, q + 2^a) with bit a clear in q ---
struct FlipTask {
    size_t iLo, iHi;
    u64 N;
    u64 cnt[28] = {0};
};

static void flipWorker(void* arg) {
    FlipTask* t = static_cast<FlipTask*>(arg);
    const u32* P = gPrimes.data();
    for (size_t i = t->iLo; i < t->iHi; ++i) {
        const u64 q = P[i];
        for (int a = 1; a <= 26; ++a) {
            const u64 bit = 1ULL << a;
            if (q + bit > t->N) break;
            if ((q & bit) == 0 && isOddP(q | bit)) ++t->cnt[a];
        }
    }
}

// --- Part 3: Carryless ("Polynomial-Like") Semiprimes ---
struct SemiTask {
    size_t iLo, iHi;
    u64 N;
    u64 totalSemi = 0;
    u64 carryless = 0;
    int maxPop = 0;
    u64 maxPopN = 0, maxPopP = 0, maxPopQ = 0;
    std::vector<u64> smallHits; // hits <= 10000 for exact ascending listing
};

static void semiWorker(void* arg) {
    SemiTask* t = static_cast<SemiTask*>(arg);
    const size_t nP = gPrimes.size();
    const u32* P = gPrimes.data();
    for (size_t i = t->iLo; i < t->iHi; ++i) {
        const u64 p = P[i];
        if (p * p > t->N) break;
        const int popP = __builtin_popcountll(p);
        const u64 maxQ = t->N / p;
        // Binary search upper index for maxQ
        size_t jEnd = std::upper_bound(P + i, P + nP, (u32)std::min<u64>(maxQ, 0xFFFFFFFFULL)) - P;
        t->totalSemi += (jEnd - i);
        for (size_t j = i; j < jEnd; ++j) {
            const u64 q = P[j];
            const u64 n = p * q;
            const int target = popP * __builtin_popcountll(q);
            if (__builtin_popcountll(n) == target) {
                ++t->carryless;
                if (n <= 20000) t->smallHits.push_back(n);
                if (target > t->maxPop || (target == t->maxPop && n < t->maxPopN)) {
                    t->maxPop = target; t->maxPopN = n; t->maxPopP = p; t->maxPopQ = q;
                }
            }
        }
    }
}

int main(int argc, char** argv) {
    using Clock = std::chrono::steady_clock;
    const u64 N = argc > 1 ? (u64)std::llround(std::strtod(argv[1], nullptr)) : 100000000ULL;
    const u64 maxGap = argc > 2 ? (u64)std::llround(std::strtod(argv[2], nullptr)) : 200000ULL;
    unsigned T = argc > 3 ? (unsigned)std::atoi(argv[3]) : gb::hardwareThreads();
    if (T == 0) T = 1;

    auto t0 = Clock::now();
    sieveOdd(N);
    double tSieve = std::chrono::duration<double>(Clock::now() - t0).count();
    std::printf("Sieved %zu odd primes up to %llu in %.3f s (threads = %u)\n\n",
                gPrimes.size(), (unsigned long long)N, tSieve, T);

    // --- 1. Zero-Borrow Prime Gaps ---
    {
        auto t1 = Clock::now();
        const u64 maxK = maxGap / 2;
        std::vector<GapTask> tasks(T);
        for (unsigned i = 0; i < T; ++i) {
            tasks[i].kLo = 1 + (maxK * i) / T;
            tasks[i].kHi = (maxK * (i + 1)) / T;
        }
        std::vector<gb::Thread> pool;
        for (unsigned i = 0; i < T; ++i) pool.emplace_back(gapWorker, (void*)&tasks[i]);
        for (auto& th : pool) th.join();

        u64 missing = 0, maxQ = 0, maxQG = 0;
        std::vector<u64> first20;
        for (auto& tk : tasks) {
            missing += tk.missing;
            if (tk.maxQ > maxQ) { maxQ = tk.maxQ; maxQG = tk.maxQG; }
            for (u64 x : tk.first20) first20.push_back(x);
        }
        double secs = std::chrono::duration<double>(Clock::now() - t1).count();
        std::printf("=== 1. Zero-Borrow Prime Gaps (p - q = 2k, q & 2k == 0) | 2k <= %llu | %.3f s ===\n",
                    (unsigned long long)maxGap, secs);
        std::printf("  gaps verified  : %llu / %llu (missing = %llu)\n",
                    (unsigned long long)(maxK - missing), (unsigned long long)maxK, (unsigned long long)missing);
        std::printf("  largest min q  : %llu (at gap 2k = %llu, p = %llu)\n",
                    (unsigned long long)maxQ, (unsigned long long)maxQG, (unsigned long long)(maxQ + maxQG));
        std::printf("  q_min(2k) k=1..20 :");
        for (size_t i = 0; i < first20.size() && i < 20; ++i)
            std::printf("%s%llu", i ? ", " : " ", (unsigned long long)first20[i]);
        std::printf("\n\n");
    }

    // --- 2. 1-Bit-Flip Prime Pairs ---
    {
        auto t2 = Clock::now();
        std::vector<FlipTask> tasks(T);
        const size_t nP = gPrimes.size();
        for (unsigned i = 0; i < T; ++i) {
            tasks[i].iLo = (nP * i) / T;
            tasks[i].iHi = (nP * (i + 1)) / T;
            tasks[i].N = N;
        }
        std::vector<gb::Thread> pool;
        for (unsigned i = 0; i < T; ++i) pool.emplace_back(flipWorker, (void*)&tasks[i]);
        for (auto& th : pool) th.join();

        u64 cnt[28] = {0};
        for (auto& tk : tasks) for (int a = 1; a <= 26; ++a) cnt[a] += tk.cnt[a];
        double secs = std::chrono::duration<double>(Clock::now() - t2).count();
        std::printf("=== 2. 1-Bit-Flip Prime Pairs (q, q | 2^a) <= %llu | %.3f s ===\n",
                    (unsigned long long)N, secs);
        std::printf("   a |        2^a |    pairs | ratio vs a=1 (twin mod 4=1)\n");
        for (int a = 1; a <= 26; ++a) {
            if ((1ULL << a) >= N) break;
            if (a <= 10 || a == 16 || a == 20 || a == 24 || a == 26)
                std::printf("  %2d | %10llu | %8llu | %.4f\n",
                            a, (unsigned long long)(1ULL << a), (unsigned long long)cnt[a],
                            (double)cnt[a] / (double)cnt[1]);
        }
        std::printf("\n");
    }

    // --- 3. Carryless Semiprimes ---
    {
        auto t3 = Clock::now();
        // Find index of sqrt(N) in gPrimes
        u32 sq = (u32)std::sqrt((double)N) + 1;
        size_t nSq = std::upper_bound(gPrimes.begin(), gPrimes.end(), sq) - gPrimes.begin();
        std::vector<SemiTask> tasks(T);
        for (unsigned i = 0; i < T; ++i) {
            tasks[i].iLo = (nSq * i) / T;
            tasks[i].iHi = (nSq * (i + 1)) / T;
            tasks[i].N = N;
        }
        std::vector<gb::Thread> pool;
        for (unsigned i = 0; i < T; ++i) pool.emplace_back(semiWorker, (void*)&tasks[i]);
        for (auto& th : pool) th.join();

        u64 totSemi = 0, carryless = 0;
        int maxPop = 0; u64 maxPopN = 0, maxPopP = 0, maxPopQ = 0;
        std::vector<u64> smallHits;
        for (auto& tk : tasks) {
            totSemi += tk.totalSemi;
            carryless += tk.carryless;
            if (tk.maxPop > maxPop || (tk.maxPop == maxPop && tk.maxPopN < maxPopN)) {
                maxPop = tk.maxPop; maxPopN = tk.maxPopN; maxPopP = tk.maxPopP; maxPopQ = tk.maxPopQ;
            }
            for (u64 x : tk.smallHits) smallHits.push_back(x);
        }
        std::sort(smallHits.begin(), smallHits.end());
        double secs = std::chrono::duration<double>(Clock::now() - t3).count();
        std::printf("=== 3. Carryless Semiprimes (pop(p*q) == pop(p)*pop(q)) <= %llu | %.3f s ===\n",
                    (unsigned long long)N, secs);
        std::printf("  odd semiprimes : %llu\n", (unsigned long long)totSemi);
        std::printf("  carryless      : %llu (%.5f%%)\n",
                    (unsigned long long)carryless, 100.0 * carryless / totSemi);
        std::printf("  max pop(p*q)   : %d (n = %llu = %llu * %llu)\n",
                    maxPop, (unsigned long long)maxPopN, (unsigned long long)maxPopP, (unsigned long long)maxPopQ);
        std::printf("  first 25 carryless semiprimes:");
        for (size_t i = 0; i < smallHits.size() && i < 25; ++i)
            std::printf("%s%llu", i ? ", " : " ", (unsigned long long)smallHits[i]);
        std::printf("\n");
    }
    return 0;
}
