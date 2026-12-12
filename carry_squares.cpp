// carry_squares.cpp - Zero-Carry Lagrange 4-Squares Obstruction Law & Zero-Carry p + k^2
//
// 1. Zero-Carry Sum of <= 4 Squares (n = a^2 + b^2 + c^2 + d^2 with pairwise bit-disjoint squares):
//    Theorem (Mod-16 Obstruction):
//      Every square x^2 == 0, 1, 4, or 9 (mod 16). Hence:
//        - Bit 1 is NEVER set in any square -> n == 2, 3 (mod 4) ALWAYS FAILS (for ANY # of squares!).
//        - Bit 3 (8 mod 16) ONLY occurs via x^2 == 9 (mod 16) (which ALSO sets bit 0) ->
//          n == 8, 12 (mod 16) ALWAYS FAILS (for ANY # of squares!).
//      Only 6 of 16 residue classes mod 16 ({0, 1, 4, 5, 9, 13}) can EVER be zero-carry sums of squares!
//    Censuses all n in [1, N_SQ] (default 10^6) by exact DP on pairwise-disjoint square bitmasks.
//
// 2. Zero-Carry Hardy-Littlewood n = p + k^2 (p & k^2 == 0, k >= 1, odd n in [5, 10^7]).
//
// Build: g++ -O3 -march=native -std=c++14 -Wall -Wno-format carry_squares.cpp -o carry_squares
// Usage: carry_squares [threads]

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

// --- Part 2: Zero-Carry p + k^2 ---
static std::vector<u64> gOdd;
static std::vector<u64> gEvenK2;

static inline bool isOddP(u64 x) {
    u64 i = x >> 1;
    return x >= 3 && ((gOdd[i >> 6] >> (i & 63)) & 1ULL);
}

struct PK2Task {
    u64 lo, hi;
    u64 tot = 0, hit = 0;
    u64 totM8[8] = {0}, hitM8[8] = {0};
};

static void pk2Worker(void* arg) {
    PK2Task* t = static_cast<PK2Task*>(arg);
    const u64* K2 = gEvenK2.data();
    const size_t nK = gEvenK2.size();
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        int c = (int)(n & 7);
        bool ok = false;
        for (size_t i = 0; i < nK; ++i) {
            u64 s = K2[i];
            if (s >= n) break;
            if ((n & s) == s && isOddP(n ^ s)) { ok = true; break; }
        }
        ++t->tot; ++t->totM8[c];
        if (ok) { ++t->hit; ++t->hitM8[c]; }
    }
}

int main(int argc, char** argv) {
    using Clock = std::chrono::steady_clock;
    unsigned T = argc > 1 ? (unsigned)std::atoi(argv[1]) : gb::hardwareThreads();
    if (T == 0) T = 1;

    // --- 1. Zero-Carry Sum of <= 4 Squares up to N_SQ = 1,000,000 ---
    {
        auto t0 = Clock::now();
        const u32 N = 1000000U;
        std::vector<u32> sq;
        for (u32 a = 1; a * a <= N; ++a) sq.push_back(a * a);

        // minSq[n] = minimum number of pairwise-bit-disjoint squares summing to n (0 = impossible)
        std::vector<uint8_t> minSq(N + 1, 0);
        for (u32 s : sq) minSq[s] = 1;

        // 2 disjoint squares
        std::vector<u32> twoSq;
        twoSq.reserve(250000);
        for (size_t i = 0; i < sq.size(); ++i) {
            u32 a = sq[i];
            for (size_t j = i + 1; j < sq.size(); ++j) {
                u32 b = sq[j];
                if (a + b > N) break;
                if ((a & b) == 0) {
                    u32 s = a | b;
                    if (!minSq[s]) { minSq[s] = 2; twoSq.push_back(s); }
                }
            }
        }
        // 3 disjoint squares (twoSq | sq)
        std::vector<u32> threeSq;
        threeSq.reserve(300000);
        for (u32 ab : twoSq) {
            for (u32 c : sq) {
                if (ab + c > N) break;
                if ((ab & c) == 0) {
                    u32 s = ab | c;
                    if (!minSq[s]) { minSq[s] = 3; threeSq.push_back(s); }
                }
            }
        }
        // 4 disjoint squares (threeSq | sq)
        for (u32 abc : threeSq) {
            for (u32 d : sq) {
                if (abc + d > N) break;
                if ((abc & d) == 0) {
                    u32 s = abc | d;
                    if (!minSq[s]) minSq[s] = 4;
                }
            }
        }

        u32 cntK[5] = {0};
        u32 totM16[16] = {0}, hitM16[16] = {0};
        for (u32 n = 1; n <= N; ++n) {
            ++cntK[minSq[n]];
            ++totM16[n & 15];
            if (minSq[n]) ++hitM16[n & 15];
        }
        double secs = std::chrono::duration<double>(Clock::now() - t0).count();
        std::printf("=== 1. Zero-Carry Sum of <= 4 Squares (pairwise bit-disjoint) | N = %u | %.3f s ===\n", N, secs);
        std::printf("  1 sq: %u | 2 sq: %u | 3 sq: %u | 4 sq: %u | total rep: %u (%.4f%%)\n",
                    cntK[1], cntK[2], cntK[3], cntK[4], N - cntK[0], 100.0 * (N - cntK[0]) / N);
        std::printf("  Exact Mod-16 Obstruction Law (representable %% by n mod 16):\n    ");
        for (int r = 0; r < 16; ++r) {
            std::printf("%2d:%.1f%%%s", r, 100.0 * hitM16[r] / totM16[r], (r == 7 ? "\n    " : " "));
        }
        std::printf("\n  Active mod-16 classes {0,1,4,5,9,13} combined hit rate: %.4f%%\n\n",
                    100.0 * (hitM16[0]+hitM16[1]+hitM16[4]+hitM16[5]+hitM16[9]+hitM16[13]) /
                            (totM16[0]+totM16[1]+totM16[4]+totM16[5]+totM16[9]+totM16[13]));
    }

    // --- 2. Zero-Carry Hardy-Littlewood n = p + k^2 (k >= 1 even, p & k^2 == 0) up to 10^7 ---
    {
        auto t1 = Clock::now();
        const u64 N = 10000000ULL;
        gOdd.assign(N / 128 + 2, ~0ULL);
        gOdd[0] &= ~1ULL;
        u64* B = gOdd.data();
        for (u64 p = 3; p * p <= N; p += 2)
            if ((B[(p >> 1) >> 6] >> ((p >> 1) & 63)) & 1ULL)
                for (u64 m = p * p; m <= N; m += 2 * p)
                    B[(m >> 1) >> 6] &= ~(1ULL << ((m >> 1) & 63));
        for (u64 k = 2; k * k < N; k += 2) gEvenK2.push_back(k * k);

        const u64 numOdds = (N - 1 - 5) / 2 + 1;
        std::vector<PK2Task> tasks(T);
        for (unsigned i = 0; i < T; ++i) {
            tasks[i].lo = 5 + 2 * ((numOdds * i) / T);
            tasks[i].hi = 5 + 2 * (((numOdds * (i + 1)) / T) - 1);
        }
        std::vector<gb::Thread> pool;
        for (unsigned i = 0; i < T; ++i) pool.emplace_back(pk2Worker, (void*)&tasks[i]);
        for (auto& th : pool) th.join();

        u64 tot = 0, hit = 0, totM[8] = {0}, hitM[8] = {0};
        for (auto& tk : tasks) {
            tot += tk.tot; hit += tk.hit;
            for (int c = 0; c < 8; ++c) { totM[c] += tk.totM8[c]; hitM[c] += tk.hitM8[c]; }
        }
        double secs = std::chrono::duration<double>(Clock::now() - t1).count();
        std::printf("=== 2. Zero-Carry n = p + k^2 (even k >= 2, p & k^2 == 0) | N = 10^7 | %.3f s (%uT) ===\n", secs, T);
        std::printf("  odd integers : %llu | zero-carry representable : %llu (%.5f%%)\n",
                    (unsigned long long)tot, (unsigned long long)hit, 100.0 * hit / tot);
        std::printf("  by n mod 8 (hit %%): 1:%.3f%%  3:%.3f%%  5:%.3f%%  7:%.3f%%\n",
                    100.0*hitM[1]/totM[1], 100.0*hitM[3]/totM[3], 100.0*hitM[5]/totM[5], 100.0*hitM[7]/totM[7]);
    }
    return 0;
}
