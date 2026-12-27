// carry_minimal_witness_spectrum.cpp - Minimal Carry-Optimal Witness p_{0,min}(n):
//                                      Entropy, Mod-4/8 Locking, Run-Length Ceiling & Record Ladder.
//
// For carry-optimal even n >= 6 (M = n - 2), enumerate proper non-empty submasks of M in
// strictly increasing numeric order via s = (s - M) & M, stopping once s >= (M ^ s).
// The first prime pair (p = 1 | s, q = 1 | (M ^ s)) gives exact p_{0,min}(n).
//
// Proved Laws verified across [6, N]:
//   1. p_{0,min}(n) == 3 never occurs for n == 2 (mod 4) (max consecutive run of 3 is 1).
//   2. p_{0,min}(n) == 5 never occurs for n == 2, 4 (mod 8).
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/carry/carry_minimal_witness_spectrum.cpp -o build/carry_minimal_witness_spectrum
// Usage: build/carry_minimal_witness_spectrum [N=1e8] [threads]

#define __USE_MINGW_ANSI_STDIO 1
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <functional>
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

static const int HIST_BINS = 256;
static std::vector<u64> gOdd;
static u64 gLim = 0;
static u64 gBinPrime[HIST_BINS - 1];
static int gPrimeToBin[1625];

static inline bool isOddP(u64 x) {
    if (x < 3 || !(x & 1ULL) || x > gLim) return false;
    u64 i = x >> 1;
    return (gOdd[i >> 6] >> (i & 63)) & 1ULL;
}

static inline int primeBin(u64 p) {
    return (p < 1625) ? gPrimeToBin[p] : (HIST_BINS - 1);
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

static inline u64 findP0Min(u64 n) {
    u64 M = n - 2ULL;
    u64 s = M & (0ULL - M);
    while (s != 0 && s < (M ^ s)) {
        u64 p = 1ULL | s;
        u64 q = 1ULL | (M ^ s);
        if (isOddP(p) && isOddP(q)) return p;
        s = (s - M) & M;
    }
    return 0;
}

static double shannonEntropy(const u64 hist[HIST_BINS], u64 total) {
    if (total == 0) return 0.0;
    double H = 0.0;
    double inv = 1.0 / (double)total;
    for (int i = 0; i < HIST_BINS; ++i) {
        if (hist[i] > 0) {
            double pr = (double)hist[i] * inv;
            H -= pr * std::log2(pr);
        }
    }
    return H;
}

struct Task {
    u64 lo, hi;
    u64 ok = 0, lawViol = 0;
    u64 hist[HIST_BINS] = {0};
    u64 mod8Ok[4] = {0};
    u64 mod8Hist[4][HIST_BINS] = {{0}};
    u64 firstP = 0, firstLen = 0, lastP = 0, lastLen = 0;
    u64 maxRun = 0, maxRunP = 0, maxRunN = 0, maxRun3 = 0;
    std::vector<std::pair<u64, u64>> localRecords;  // (n, p0)
};

static void worker(void* arg) {
    Task* t = static_cast<Task*>(arg);
    u64 curP = 0, curLen = 0, localMaxP = 0;
    bool inFirstRun = true;
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        u64 p0 = findP0Min(n);
        if (p0 > 0) {
            ++t->ok;
            int b = primeBin(p0);
            ++t->hist[b];
            int m8 = (int)((n & 7ULL) >> 1);
            ++t->mod8Ok[m8];
            ++t->mod8Hist[m8][b];
            if (p0 == 3 && (n & 3ULL) == 2ULL) ++t->lawViol;
            if (p0 == 5 && ((n & 7ULL) == 2ULL || (n & 7ULL) == 4ULL)) ++t->lawViol;
            if (p0 > localMaxP) {
                localMaxP = p0;
                t->localRecords.push_back({n, p0});
            }
        }
        if (p0 > 0 && p0 == curP) {
            ++curLen;
        } else {
            if (inFirstRun && n > t->lo) {
                t->firstP = curP;
                t->firstLen = curLen;
                inFirstRun = false;
            }
            curP = p0;
            curLen = (p0 > 0) ? 1 : 0;
        }
        if (curP > 0 && curLen > t->maxRun) {
            t->maxRun = curLen;
            t->maxRunP = curP;
            t->maxRunN = n;
        }
        if (curP == 3 && curLen > t->maxRun3) t->maxRun3 = curLen;
    }
    if (inFirstRun) {
        t->firstP = curP;
        t->firstLen = curLen;
    }
    t->lastP = curP;
    t->lastLen = curLen;
}

int main(int argc, char** argv) {
    u64 N = (argc > 1) ? (u64)std::strtod(argv[1], nullptr) : 100000000ULL;
    unsigned nT = (argc > 2) ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (nT < 1) nT = 1;
    N = std::max<u64>(N, 10000ULL);

    auto t0 = std::chrono::steady_clock::now();
    gLim = N;
    gb::build_odd_bitset(gLim, gOdd);

    // Map first 255 odd primes (3..1619) to bins 0..254, >= 1621 to bin 255.
    for (int i = 0; i < 1625; ++i) gPrimeToBin[i] = HIST_BINS - 1;
    int cnt = 0;
    for (u64 p = 3; p < 1625 && cnt < HIST_BINS - 1; p += 2) {
        if (isOddP(p)) {
            gBinPrime[cnt] = p;
            gPrimeToBin[p] = cnt;
            ++cnt;
        }
    }
    if (cnt != HIST_BINS - 1 || gBinPrime[HIST_BINS - 2] != 1619) {
        std::fprintf(stderr, "Unexpected bin prime setup: cnt=%d last=%llu\n",
                     cnt, (unsigned long long)gBinPrime[HIST_BINS - 2]);
        return 1;
    }
    auto t1 = std::chrono::steady_clock::now();

    // Built-in brute-force self-check on [6, 20000].
    u64 bfLim = std::min<u64>(gLim, 20000ULL);
    u64 bfMismatch = 0;
    for (u64 n = 6; n <= bfLim; n += 2) {
        u64 got = findP0Min(n);
        int v2 = __builtin_ctzll(n);
        u64 bf = 0;
        for (u64 p = 3; 2ULL * p <= n; p += 2) {
            u64 q = n - p;
            if (q >= p && isOddP(p) && isOddP(q) && rippleCarries(p, q) == v2) {
                bf = p;
                break;
            }
        }
        if (got != bf) ++bfMismatch;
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

    u64 ok = 0, lawViol = 0;
    u64 hist[HIST_BINS] = {0};
    u64 mod8Ok[4] = {0};
    u64 mod8Hist[4][HIST_BINS] = {{0}};
    u64 maxRun = 0, maxRunP = 0, maxRunN = 0, maxRun3 = 0;
    u64 prevP = 0, prevLen = 0;
    std::vector<std::pair<u64, u64>> records;
    u64 gMaxP = 0;

    for (unsigned i = 0; i < nT; ++i) {
        const auto& t = tasks[i];
        ok += t.ok;
        lawViol += t.lawViol;
        for (int b = 0; b < HIST_BINS; ++b) {
            hist[b] += t.hist[b];
            for (int m8 = 0; m8 < 4; ++m8) mod8Hist[m8][b] += t.mod8Hist[m8][b];
        }
        for (int m8 = 0; m8 < 4; ++m8) mod8Ok[m8] += t.mod8Ok[m8];
        if (t.maxRun > maxRun) { maxRun = t.maxRun; maxRunP = t.maxRunP; maxRunN = t.maxRunN; }
        if (t.maxRun3 > maxRun3) maxRun3 = t.maxRun3;
        if (prevP > 0 && t.firstP == prevP) {
            u64 merged = prevLen + t.firstLen;
            if (merged > maxRun) { maxRun = merged; maxRunP = prevP; maxRunN = t.lo + 2 * (t.firstLen - 1); }
            if (prevP == 3 && merged > maxRun3) maxRun3 = merged;
            if (t.firstLen == (t.hi - t.lo) / 2 + 1) prevLen = merged;
            else { prevP = t.lastP; prevLen = t.lastLen; }
        } else {
            prevP = t.lastP;
            prevLen = t.lastLen;
        }
        for (const auto& rec : t.localRecords) {
            if (rec.second > gMaxP) {
                gMaxP = rec.second;
                records.push_back(rec);
            }
        }
    }

    if (maxRun3 > 1) ++lawViol;

    double H = shannonEntropy(hist, ok);
    std::printf("Minimal Carry-Optimal Witness p_{0,min}(n) Spectrum (N = %llu, threads = %u)\n",
                (unsigned long long)N, nT);
    std::printf("Sieve: %.2f s | Census: %.2f s | BF mismatches [6,%llu]: %llu | Law viol: %llu\n\n",
                std::chrono::duration<double>(t1 - t0).count(),
                std::chrono::duration<double>(t2 - t1).count(),
                (unsigned long long)bfLim, (unsigned long long)bfMismatch,
                (unsigned long long)lawViol);

    std::printf("Carry-optimal evens: %llu / %llu (%.5f%%)\n",
                (unsigned long long)ok, (unsigned long long)totalEvens,
                100.0 * (double)ok / (double)totalEvens);
    std::printf("H(p_{0,min}) [256 bins, <= 1619 + overflow] = %.6f bits\n", H);
    for (int m8 = 0; m8 < 4; ++m8) {
        std::printf("  H(p_{0,min} | n == %d mod 8) = %.6f bits (%llu evens)\n",
                    m8 * 2, shannonEntropy(mod8Hist[m8], mod8Ok[m8]), (unsigned long long)mod8Ok[m8]);
    }
    std::printf("\nMax consecutive run: %llu (at p_{0,min} = %llu, ending n = %llu) | max run(p=3) = %llu\n\n",
                (unsigned long long)maxRun, (unsigned long long)maxRunP,
                (unsigned long long)maxRunN, (unsigned long long)maxRun3);

    // Top 10 witnesses.
    std::vector<std::pair<u64, u64>> top;
    for (int b = 0; b < HIST_BINS - 1; ++b) top.push_back({hist[b], gBinPrime[b]});
    std::sort(top.begin(), top.end(), std::greater<std::pair<u64, u64>>());
    std::printf("Top 10 minimal carry-optimal witnesses:\n");
    for (int i = 0; i < 10; ++i) {
        std::printf("  #%2d: p = %5llu : %11llu (%.5f%%)\n",
                    i + 1, (unsigned long long)top[i].second,
                    (unsigned long long)top[i].first,
                    100.0 * (double)top[i].first / (double)ok);
    }

    std::printf("\nRecord ladder of p_{0,min}(n) (%zu records; showing first 15 & last 5):\n", records.size());
    for (size_t i = 0; i < records.size(); ++i) {
        if (i < 15 || i + 5 >= records.size()) {
            std::printf("  n = %10llu -> p_{0,min} = %llu\n",
                        (unsigned long long)records[i].first, (unsigned long long)records[i].second);
        } else if (i == 15) {
            std::printf("  ...\n");
        }
    }
    return (bfMismatch == 0 && lawViol == 0) ? 0 : 1;
}
