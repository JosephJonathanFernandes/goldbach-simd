// lemoine_minimal_witness.cpp - Minimal Zero-Carry Lemoine Witness q_{0,min}(n):
//                               Entropy, Mod-8 Dichotomy, Run Ceiling & Record Ladder.
//
// For odd n == 3 (mod 4) in [7, N]:
//   1. If n == 7 (mod 8) and n - 4 is prime, then q_{0,min}(n) = 2 (smallest possible prime).
//   2. Otherwise enumerate proper non-empty submasks s of Mhi = (n - 1) ^ 2 in strictly
//      increasing numeric order via s = (s - Mhi) & Mhi; the first prime pair
//      (q = 1 | (s >> 1), p = 1 | (Mhi ^ s)) yields exact q_{0,min}(n).
//
// Proved Law verified across [7, N]:
//   On n == 3 (mod 8), q_{0,min}(n) == 1 (mod 4) ALWAYS (never 2 or 3 mod 4).
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/lemoine/lemoine_minimal_witness.cpp -o build/lemoine_minimal_witness
// Usage: build/lemoine_minimal_witness [N=1e8] [threads]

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
static int gPrimeToBin[1620];

static inline bool isOddP(u64 x) {
    if (x < 3 || !(x & 1ULL) || x > gLim) return false;
    u64 i = x >> 1;
    return (gOdd[i >> 6] >> (i & 63)) & 1ULL;
}

static inline int primeBin(u64 q) {
    if (q == 2) return 0;
    return (q < 1620) ? gPrimeToBin[q] : (HIST_BINS - 1);
}

static inline u64 findQ0Min(u64 n) {
    if ((n & 7ULL) == 7ULL && n > 6ULL && isOddP(n - 4ULL)) return 2ULL;
    u64 Mhi = (n - 1ULL) ^ 2ULL;
    u64 s = Mhi & (0ULL - Mhi);
    while (s != 0 && s < Mhi) {
        u64 q = 1ULL | (s >> 1);
        u64 p = 1ULL | (Mhi ^ s);
        if (isOddP(q) && isOddP(p)) return q;
        s = (s - Mhi) & Mhi;
    }
    return 0;
}

static double shannonEntropy(const u64 hist[HIST_BINS], u64 total) {
    if (total == 0) return 0.0;
    double H = 0.0, inv = 1.0 / (double)total;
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
    u64 tot = 0, ok = 0, lawViol = 0;
    u64 hist[HIST_BINS] = {0};
    u64 m8Ok[2] = {0};
    u64 m8Hist[2][HIST_BINS] = {{0}};
    u64 firstQ = 0, firstLen = 0, lastQ = 0, lastLen = 0;
    u64 maxRun = 0, maxRunQ = 0, maxRunN = 0;
    std::vector<std::pair<u64, u64>> localRecords;
};

static void worker(void* arg) {
    Task* t = static_cast<Task*>(arg);
    u64 curQ = 0, curLen = 0, localMaxQ = 0;
    bool inFirst = true;
    for (u64 n = t->lo; n <= t->hi; n += 4) {
        ++t->tot;
        u64 q0 = findQ0Min(n);
        if (q0 > 0) {
            ++t->ok;
            int b = primeBin(q0);
            ++t->hist[b];
            int idx8 = ((n & 7ULL) == 3ULL) ? 0 : 1;
            ++t->m8Ok[idx8];
            ++t->m8Hist[idx8][b];
            if (idx8 == 0 && (q0 == 2 || (q0 & 3ULL) != 1ULL)) ++t->lawViol;
            if (q0 > localMaxQ) {
                localMaxQ = q0;
                t->localRecords.push_back({n, q0});
            }
        }
        if (q0 > 0 && q0 == curQ) {
            ++curLen;
        } else {
            if (inFirst && n > t->lo) {
                t->firstQ = curQ;
                t->firstLen = curLen;
                inFirst = false;
            }
            curQ = q0;
            curLen = (q0 > 0) ? 1 : 0;
        }
        if (curQ > 0 && curLen > t->maxRun) {
            t->maxRun = curLen;
            t->maxRunQ = curQ;
            t->maxRunN = n;
        }
    }
    if (inFirst) { t->firstQ = curQ; t->firstLen = curLen; }
    t->lastQ = curQ;
    t->lastLen = curLen;
}

int main(int argc, char** argv) {
    u64 N = (argc > 1) ? (u64)std::strtod(argv[1], nullptr) : 100000000ULL;
    unsigned nT = (argc > 2) ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (nT < 1) nT = 1;
    N = std::max<u64>(N, 50000ULL);

    auto t0 = std::chrono::steady_clock::now();
    gLim = N;
    gb::build_odd_bitset(gLim, gOdd);

    for (int i = 0; i < 1620; ++i) gPrimeToBin[i] = HIST_BINS - 1;
    gBinPrime[0] = 2;
    int cnt = 1;
    for (u64 p = 3; p < 1620 && cnt < HIST_BINS - 1; p += 2) {
        if (isOddP(p)) {
            gBinPrime[cnt] = p;
            gPrimeToBin[p] = cnt;
            ++cnt;
        }
    }
    if (cnt != HIST_BINS - 1 || gBinPrime[HIST_BINS - 2] != 1613) {
        std::fprintf(stderr, "Unexpected bin setup: cnt=%d last=%llu\n",
                     cnt, (unsigned long long)gBinPrime[HIST_BINS - 2]);
        return 1;
    }
    auto t1 = std::chrono::steady_clock::now();

    // Built-in brute-force self-check on all n == 3 mod 4 in [7, 40003].
    u64 bfLim = std::min<u64>(gLim, 40003ULL);
    u64 bfMismatch = 0;
    for (u64 n = 7; n <= bfLim; n += 4) {
        u64 got = findQ0Min(n);
        u64 bf = 0;
        if (n > 6 && isOddP(n - 4ULL) && (((n - 4ULL) & 4ULL) == 0)) {
            bf = 2ULL;
        } else {
            for (u64 q = 3; 2ULL * q <= n - 3ULL; q += 2) {
                if (!isOddP(q)) continue;
                u64 p = n - 2ULL * q;
                if (isOddP(p) && ((p & (2ULL * q)) == 0)) { bf = q; break; }
            }
        }
        if (got != bf) ++bfMismatch;
    }

    u64 maxN = 7ULL + ((N - 7ULL) / 4ULL) * 4ULL;
    u64 totalN = (maxN - 7ULL) / 4ULL + 1ULL;
    std::vector<Task> tasks(nT);
    std::vector<gb::Thread> threads;
    for (unsigned i = 0; i < nT; ++i) {
        u64 idx0 = (totalN * i) / nT;
        u64 idx1 = (i + 1 == nT) ? totalN : (totalN * (i + 1)) / nT;
        tasks[i].lo = 7 + 4 * idx0;
        tasks[i].hi = (idx1 > idx0) ? (7 + 4 * (idx1 - 1)) : 3;
        threads.emplace_back(worker, &tasks[i]);
    }
    for (auto& th : threads) th.join();
    auto t2 = std::chrono::steady_clock::now();

    u64 tot = 0, ok = 0, lawViol = 0;
    u64 hist[HIST_BINS] = {0}, m8Ok[2] = {0}, m8Hist[2][HIST_BINS] = {{0}};
    u64 maxRun = 0, maxRunQ = 0, maxRunN = 0, prevQ = 0, prevLen = 0, gMaxQ = 0;
    std::vector<std::pair<u64, u64>> records;

    for (unsigned i = 0; i < nT; ++i) {
        const auto& t = tasks[i];
        tot += t.tot; ok += t.ok; lawViol += t.lawViol;
        for (int b = 0; b < HIST_BINS; ++b) {
            hist[b] += t.hist[b];
            m8Hist[0][b] += t.m8Hist[0][b];
            m8Hist[1][b] += t.m8Hist[1][b];
        }
        m8Ok[0] += t.m8Ok[0]; m8Ok[1] += t.m8Ok[1];
        if (t.maxRun > maxRun) { maxRun = t.maxRun; maxRunQ = t.maxRunQ; maxRunN = t.maxRunN; }
        if (prevQ > 0 && t.firstQ == prevQ) {
            u64 merged = prevLen + t.firstLen;
            if (merged > maxRun) { maxRun = merged; maxRunQ = prevQ; maxRunN = t.lo + 4 * (t.firstLen - 1); }
            if (t.firstLen == (t.hi - t.lo) / 4 + 1) prevLen = merged;
            else { prevQ = t.lastQ; prevLen = t.lastLen; }
        } else {
            prevQ = t.lastQ; prevLen = t.lastLen;
        }
        for (const auto& rec : t.localRecords) {
            if (rec.second > gMaxQ) { gMaxQ = rec.second; records.push_back(rec); }
        }
    }

    std::printf("Minimal Zero-Carry Lemoine Witness q_{0,min}(n) Spectrum (N = %llu, threads = %u)\n",
                (unsigned long long)N, nT);
    std::printf("Sieve: %.2f s | Census: %.2f s | BF mismatches [7,%llu]: %llu | Law viol: %llu\n\n",
                std::chrono::duration<double>(t1 - t0).count(),
                std::chrono::duration<double>(t2 - t1).count(),
                (unsigned long long)bfLim, (unsigned long long)bfMismatch,
                (unsigned long long)lawViol);

    std::printf("Zero-carry Lemoine (n == 3 mod 4): %llu / %llu (%.5f%%)\n",
                (unsigned long long)ok, (unsigned long long)tot,
                100.0 * (double)ok / (double)tot);
    std::printf("H(q_{0,min}) [256 bins, <= 1613 + overflow] = %.6f bits\n", shannonEntropy(hist, ok));
    std::printf("  H(q_{0,min} | n == 3 mod 8) = %.6f bits (%llu integers)\n",
                shannonEntropy(m8Hist[0], m8Ok[0]), (unsigned long long)m8Ok[0]);
    std::printf("  H(q_{0,min} | n == 7 mod 8) = %.6f bits (%llu integers)\n\n",
                shannonEntropy(m8Hist[1], m8Ok[1]), (unsigned long long)m8Ok[1]);
    std::printf("Max consecutive run along n == 3 mod 4: %llu (at q_{0,min} = %llu, ending n = %llu)\n\n",
                (unsigned long long)maxRun, (unsigned long long)maxRunQ, (unsigned long long)maxRunN);

    std::vector<std::pair<u64, u64>> top;
    for (int b = 0; b < HIST_BINS - 1; ++b) top.push_back({hist[b], gBinPrime[b]});
    std::sort(top.begin(), top.end(), std::greater<std::pair<u64, u64>>());
    std::printf("Top 10 minimal zero-carry Lemoine witnesses:\n");
    for (int i = 0; i < 10; ++i) {
        std::printf("  #%2d: q = %5llu : %11llu (%.5f%%)\n",
                    i + 1, (unsigned long long)top[i].second,
                    (unsigned long long)top[i].first,
                    100.0 * (double)top[i].first / (double)ok);
    }

    std::printf("\nRecord ladder of q_{0,min}(n) (%zu records; showing first 15 & last 5):\n", records.size());
    for (size_t i = 0; i < records.size(); ++i) {
        if (i < 15 || i + 5 >= records.size()) {
            std::printf("  n = %10llu -> q_{0,min} = %llu\n",
                        (unsigned long long)records[i].first, (unsigned long long)records[i].second);
        } else if (i == 15) {
            std::printf("  ...\n");
        }
    }
    return (bfMismatch == 0 && lawViol == 0) ? 0 : 1;
}
