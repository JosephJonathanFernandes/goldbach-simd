// carry_twin_witness_coupling.cpp - Lag-1 Mutual Information I(p_{0,min}(n); p_{0,min}(n+2)),
//                                   Mod-4 Anti-Coupling Theorem & Twin-Prime Propagation.
//
// For adjacent carry-optimal even pairs (n, n + 2) in [6, N]:
//   - p_{0,min}(n) is found via strictly increasing submask enumeration s = (s - M) & M.
//   - Proved Mod-4 Anti-Coupling Theorem: Because every n == 2 (mod 4) forces p_{0,min}(n) == 1 (mod 4),
//     NO adjacent carry-optimal pair (n, n + 2) can have BOTH p_{0,min}(n) == 3 and p_{0,min}(n+2) == 3 (mod 4).
//   - Uses TRANS_K = 32 bins (first 31 odd primes 3..131 + overflow bin >= 137), matching research_suite.cpp.
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/carry/carry_twin_witness_coupling.cpp -o build/carry_twin_witness_coupling
// Usage: build/carry_twin_witness_coupling [N=1e8] [threads]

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

static const int TRANS_K = 32;
static std::vector<u64> gOdd;
static u64 gLim = 0;
static u64 gBinPrime[TRANS_K - 1];
static int gPrimeToBin[135];

static inline bool isOddP(u64 x) {
    if (x < 3 || !(x & 1ULL) || x > gLim) return false;
    u64 i = x >> 1;
    return (gOdd[i >> 6] >> (i & 63)) & 1ULL;
}

static inline int transBin(u64 p) {
    return (p < 135) ? gPrimeToBin[p] : (TRANS_K - 1);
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

struct Task {
    u64 lo, hi;
    u64 pairs = 0, viol = 0, twinProp = 0, twinProp1 = 0, twinProp3 = 0;
    u64 joint[TRANS_K][TRANS_K] = {{0}};
};

static void worker(void* arg) {
    Task* t = static_cast<Task*>(arg);
    if (t->lo > t->hi) return;
    u64 prev = findP0Min(t->lo);
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        u64 cur = findP0Min(n + 2ULL);
        if (prev > 0 && cur > 0) {
            ++t->pairs;
            ++t->joint[transBin(prev)][transBin(cur)];
            if ((prev & 3ULL) == 3ULL && (cur & 3ULL) == 3ULL) ++t->viol;
            if (cur == prev + 2ULL) {
                ++t->twinProp;
                if ((prev & 3ULL) == 1ULL) ++t->twinProp1;
                else ++t->twinProp3;
            }
        }
        prev = cur;
    }
}

int main(int argc, char** argv) {
    u64 N = (argc > 1) ? (u64)std::strtod(argv[1], nullptr) : 100000000ULL;
    unsigned nT = (argc > 2) ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (nT < 1) nT = 1;
    N = std::max<u64>(N, 20000ULL);
    if (N & 1ULL) --N;

    auto t0 = std::chrono::steady_clock::now();
    gLim = N;
    gb::build_odd_bitset(gLim, gOdd);

    for (int i = 0; i < 135; ++i) gPrimeToBin[i] = TRANS_K - 1;
    int cnt = 0;
    for (u64 p = 3; p < 135 && cnt < TRANS_K - 1; p += 2) {
        if (isOddP(p)) {
            gBinPrime[cnt] = p;
            gPrimeToBin[p] = cnt;
            ++cnt;
        }
    }
    if (cnt != TRANS_K - 1 || gBinPrime[TRANS_K - 2] != 131) {
        std::fprintf(stderr, "Unexpected TRANS_K bin setup: cnt=%d last=%llu\n",
                     cnt, (unsigned long long)gBinPrime[TRANS_K - 2]);
        return 1;
    }
    auto t1 = std::chrono::steady_clock::now();

    // Built-in brute-force self-check on [6, 20000].
    u64 bfLim = std::min<u64>(gLim, 20000ULL);
    u64 bfMismatch = 0, bfViol = 0;
    u64 prevBF = 0;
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
        if (prevBF > 0 && bf > 0 && (prevBF & 3ULL) == 3ULL && (bf & 3ULL) == 3ULL) ++bfViol;
        prevBF = bf;
    }

    // Each n in [6, N - 2] pairs with n + 2 <= N.
    u64 totalStarts = (N - 6ULL) / 2ULL;
    std::vector<Task> tasks(nT);
    std::vector<gb::Thread> threads;
    for (unsigned i = 0; i < nT; ++i) {
        u64 idx0 = (totalStarts * i) / nT;
        u64 idx1 = (i + 1 == nT) ? totalStarts : (totalStarts * (i + 1)) / nT;
        tasks[i].lo = 6ULL + 2ULL * idx0;
        tasks[i].hi = (idx1 > idx0) ? (6ULL + 2ULL * (idx1 - 1ULL)) : 4ULL;
        threads.emplace_back(worker, &tasks[i]);
    }
    for (auto& th : threads) th.join();
    auto t2 = std::chrono::steady_clock::now();

    u64 pairs = 0, viol = 0, twinProp = 0, twinProp1 = 0, twinProp3 = 0;
    u64 joint[TRANS_K][TRANS_K] = {{0}};
    u64 row[TRANS_K] = {0}, col[TRANS_K] = {0};
    for (const auto& t : tasks) {
        pairs += t.pairs;
        viol += t.viol;
        twinProp += t.twinProp;
        twinProp1 += t.twinProp1;
        twinProp3 += t.twinProp3;
        for (int i = 0; i < TRANS_K; ++i) {
            for (int j = 0; j < TRANS_K; ++j) {
                joint[i][j] += t.joint[i][j];
                row[i] += t.joint[i][j];
                col[j] += t.joint[i][j];
            }
        }
    }

    double invN = 1.0 / (double)pairs;
    double HX = 0.0, HY = 0.0, MI = 0.0;
    for (int i = 0; i < TRANS_K; ++i) {
        if (row[i]) { double px = (double)row[i] * invN; HX -= px * std::log2(px); }
        if (col[i]) { double py = (double)col[i] * invN; HY -= py * std::log2(py); }
    }
    for (int i = 0; i < TRANS_K; ++i) {
        if (!row[i]) continue;
        double px = (double)row[i] * invN;
        for (int j = 0; j < TRANS_K; ++j) {
            if (!joint[i][j]) continue;
            double pxy = (double)joint[i][j] * invN;
            double py = (double)col[j] * invN;
            MI += pxy * std::log2(pxy / (px * py));
        }
    }
    int boundViol = (MI < -1e-9 || MI > std::min(HX, HY) + 1e-9 || MI > 5.0 + 1e-9) ? 1 : 0;

    std::printf("Carry-Optimal Lag-1 Witness Coupling I(p_{0,min}(n); p_{0,min}(n+2)) (N = %llu, threads = %u)\n",
                (unsigned long long)N, nT);
    std::printf("Sieve: %.2f s | Census: %.2f s | BF mismatches [6,%llu]: %llu | (3,3) mod 4 viol: %llu\n\n",
                std::chrono::duration<double>(t1 - t0).count(),
                std::chrono::duration<double>(t2 - t1).count(),
                (unsigned long long)bfLim, (unsigned long long)bfMismatch,
                (unsigned long long)(viol + bfViol));

    std::printf("Adjacent carry-optimal pairs (n, n+2): %llu\n", (unsigned long long)pairs);
    std::printf("TRANS_K = 32 (<= 131 + overflow): H(X) = %.6f bits | H(Y) = %.6f bits | I(X;Y) = %.6f bits\n",
                HX, HY, MI);
    std::printf("Twin-prime witness propagation (p0(n+2) == p0(n)+2): %llu (%.5f%%) [1 mod 4: %llu, 3 mod 4: %llu]\n\n",
                (unsigned long long)twinProp, 100.0 * (double)twinProp / (double)pairs,
                (unsigned long long)twinProp1, (unsigned long long)twinProp3);

    struct PairEnt { u64 cnt; u64 p, q; };
    std::vector<PairEnt> top;
    for (int i = 0; i < TRANS_K - 1; ++i) {
        for (int j = 0; j < TRANS_K - 1; ++j) {
            if (joint[i][j]) top.push_back({joint[i][j], gBinPrime[i], gBinPrime[j]});
        }
    }
    std::sort(top.begin(), top.end(), [](const PairEnt& a, const PairEnt& b) { return a.cnt > b.cnt; });
    std::printf("Top 10 adjacent transition pairs (p0(n) -> p0(n+2)) [both <= 131]:\n");
    for (int i = 0; i < 10 && i < (int)top.size(); ++i) {
        std::printf("  #%2d: (%3llu -> %3llu) : %11llu (%.5f%%)%s\n",
                    i + 1, (unsigned long long)top[i].p, (unsigned long long)top[i].q,
                    (unsigned long long)top[i].cnt, 100.0 * (double)top[i].cnt / (double)pairs,
                    (top[i].q == top[i].p + 2ULL) ? "  [twin]" : "");
    }
    return (bfMismatch == 0 && viol == 0 && bfViol == 0 && boundViol == 0) ? 0 : 1;
}
