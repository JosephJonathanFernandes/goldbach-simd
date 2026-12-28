// negaternary_carry.cpp - Negaternary (Base -3) Zero-Carry Goldbach &
//                         Unconditional Mod-3 Obstruction Theorem.
//
// In base -3 with digits in {0, 1, 2}, n = p + q (odd primes p, q >= 3) has zero carries
// iff d_i(p) + d_i(q) = d_i(n) <= 2 at every position i (i.e. p <=_{-3} n).
//
// Proved Negaternary Mod-3 Obstruction Theorem (even n >= 6):
//   - n == 0 (mod 3): 0 solutions unconditionally (even n = 6 = 3+3 carries: 3 = (120)_{-3}).
//   - n == 1 (mod 3): 100% forced p = 3, succeeding iff d_1(n) == 2, d_2(n) >= 1, and n - 3 is prime.
//   - n == 2 (mod 3): active class (p == q == 1 mod 3 or p = 3).
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/base_b/negaternary_carry.cpp -o build/negaternary_carry
// Usage: build/negaternary_carry [N=1e7] [threads]

#define __USE_MINGW_ANSI_STDIO 1
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include "sieve.hpp"

typedef uint64_t u64;
typedef int64_t i64;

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
    if (x < 3 || !(x & 1ULL) || x > gLim) return false;
    u64 i = x >> 1;
    return (gOdd[i >> 6] >> (i & 63)) & 1ULL;
}

static int toNega3(i64 x, int d[24]) {
    int len = 0;
    if (x == 0) { d[0] = 0; return 1; }
    while (x != 0) {
        int r = (int)(x % 3);
        if (r < 0) r += 3;
        d[len++] = r;
        x = (x - r) / (-3);
    }
    return len;
}

static i64 fromNega3(const int d[24], int len) {
    i64 val = 0, pw = 1;
    for (int i = 0; i < len; ++i) {
        val += (i64)d[i] * pw;
        pw *= -3;
    }
    return val;
}

static bool hasZeroNega3Carry(u64 a, u64 b) {
    int da[24], db[24];
    int la = toNega3((i64)a, da);
    int lb = toNega3((i64)b, db);
    int m = std::max(la, lb);
    for (int i = 0; i < m; ++i) {
        int va = (i < la) ? da[i] : 0;
        int vb = (i < lb) ? db[i] : 0;
        if (va + vb >= 3) return false;
    }
    return true;
}

static bool dfsNega3(int pos, i64 cur, u64 n, const int d[24],
                     const i64 pw[24], const i64 posRem[24], const i64 negRem[24]) {
    if (cur + posRem[pos + 1] < 3) return false;
    if (cur + negRem[pos + 1] > (i64)(n - 3ULL)) return false;
    if (pos < 0) {
        if (cur < 3 || cur >= (i64)n) return false;
        u64 p = (u64)cur;
        if (!(p & 1ULL)) return false;
        u64 q = n - p;
        return isOddP(p) && isOddP(q);
    }
    int dm = d[pos];
    i64 pwi = pw[pos];
    for (int v = 0; v <= dm; ++v) {
        if (dfsNega3(pos - 1, cur + (i64)v * pwi, n, d, pw, posRem, negRem)) return true;
    }
    return false;
}

static bool checkNega3(u64 n, int& wOut, u64& volOut) {
    int d[24];
    int len = toNega3((i64)n, d);
    int w = 0;
    u64 vol = 1;
    i64 pw[24], posRem[25], negRem[25];
    i64 curPw = 1;
    posRem[0] = 0;
    negRem[0] = 0;
    for (int i = 0; i < len; ++i) {
        w += d[i];
        vol *= (u64)(d[i] + 1);
        pw[i] = curPw;
        posRem[i + 1] = posRem[i] + (curPw > 0 ? (i64)d[i] * curPw : 0);
        negRem[i + 1] = negRem[i] + (curPw < 0 ? (i64)d[i] * curPw : 0);
        curPw *= -3;
    }
    wOut = w;
    volOut = vol;

    u64 r3 = n % 3ULL;
    if (r3 == 0) return false;
    if (r3 == 1) {
        return (len >= 3) && (d[1] == 2) && (d[2] >= 1) && isOddP(n - 3ULL);
    }
    // r3 == 2: check p = 3 first in O(1), then DFS.
    if (len >= 3 && d[1] == 2 && d[2] >= 1 && isOddP(n - 3ULL)) return true;
    return dfsNega3(len - 1, 0, n, d, pw, posRem, negRem);
}

struct Task {
    u64 lo, hi;
    u64 tot = 0, ok = 0;
    u64 totR[3] = {0}, okR[3] = {0};
    u64 totL[40] = {0}, okL[40] = {0};
    u64 maxFailVol = 0, maxFailN = 0;
    u64 totW[40] = {0}, okW[40] = {0};
    u64 minFailW[40];
    Task() { for (int i = 0; i < 40; ++i) minFailW[i] = ~0ULL; }
};

static void worker(void* arg) {
    Task* t = static_cast<Task*>(arg);
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        int w = 0;
        u64 vol = 0;
        bool hit = checkNega3(n, w, vol);
        ++t->tot;
        if (hit) ++t->ok;
        u64 r3 = n % 3ULL;
        ++t->totR[r3];
        if (hit) ++t->okR[r3];
        if (r3 == 2) {
            int lg = (vol > 0) ? (63 - __builtin_clzll(vol)) : 0;
            if (lg >= 40) lg = 39;
            ++t->totL[lg];
            if (hit) ++t->okL[lg];
            else if (vol > t->maxFailVol) { t->maxFailVol = vol; t->maxFailN = n; }
            if (w < 40) {
                ++t->totW[w];
                if (hit) ++t->okW[w];
                else if (n < t->minFailW[w]) t->minFailW[w] = n;
            }
        }
    }
}

int main(int argc, char** argv) {
    u64 N = (argc > 1) ? (u64)std::strtod(argv[1], nullptr) : 10000000ULL;
    unsigned nT = (argc > 2) ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (nT < 1) nT = 1;
    N = std::max<u64>(N, 10000ULL);
    if (N & 1ULL) --N;

    auto t0 = std::chrono::steady_clock::now();
    gLim = N;
    gb::build_odd_bitset(gLim, gOdd);
    auto t1 = std::chrono::steady_clock::now();

    // Self-check 1: round-trip toNega3 / fromNega3 on [0, 50000].
    u64 rtViol = 0;
    for (u64 x = 0; x <= 50000ULL; ++x) {
        int d[24];
        int len = toNega3((i64)x, d);
        if (fromNega3(d, len) != (i64)x) ++rtViol;
    }

    // Self-check 2: brute-force on even n in [6, 5000].
    u64 bfLim = std::min<u64>(gLim, 5000ULL);
    u64 bfMismatch = 0, obsViol = 0;
    for (u64 n = 6; n <= bfLim; n += 2) {
        int w = 0;
        u64 vol = 0;
        bool fast = checkNega3(n, w, vol);
        bool bf = false;
        for (u64 p = 3; p <= n - 3ULL; p += 2) {
            u64 q = n - p;
            if (isOddP(p) && isOddP(q) && hasZeroNega3Carry(p, q)) {
                bf = true;
                if (n % 3ULL == 0) ++obsViol;
                if (n % 3ULL == 1 && p != 3 && q != 3) ++obsViol;
            }
        }
        if (fast != bf) ++bfMismatch;
    }

    u64 totalEvens = (N - 6ULL) / 2ULL + 1ULL;
    std::vector<Task> tasks(nT);
    std::vector<gb::Thread> threads;
    for (unsigned i = 0; i < nT; ++i) {
        u64 idx0 = (totalEvens * i) / nT;
        u64 idx1 = (i + 1 == nT) ? totalEvens : (totalEvens * (i + 1)) / nT;
        tasks[i].lo = 6ULL + 2ULL * idx0;
        tasks[i].hi = (idx1 > idx0) ? (6ULL + 2ULL * (idx1 - 1ULL)) : 4ULL;
        threads.emplace_back(worker, &tasks[i]);
    }
    for (auto& th : threads) th.join();
    auto t2 = std::chrono::steady_clock::now();

    u64 tot = 0, ok = 0, totR[3] = {0}, okR[3] = {0};
    u64 totL[40] = {0}, okL[40] = {0}, totW[40] = {0}, okW[40] = {0};
    u64 minFailW[40];
    for (int i = 0; i < 40; ++i) minFailW[i] = ~0ULL;
    u64 maxFailVol = 0, maxFailN = 0;

    for (const auto& t : tasks) {
        tot += t.tot; ok += t.ok;
        for (int r = 0; r < 3; ++r) { totR[r] += t.totR[r]; okR[r] += t.okR[r]; }
        for (int i = 0; i < 40; ++i) {
            totL[i] += t.totL[i]; okL[i] += t.okL[i];
            totW[i] += t.totW[i]; okW[i] += t.okW[i];
            minFailW[i] = std::min<u64>(minFailW[i], t.minFailW[i]);
        }
        if (t.maxFailVol > maxFailVol) { maxFailVol = t.maxFailVol; maxFailN = t.maxFailN; }
    }

    int zeroLg = -1;
    u64 zeroCnt = 0;
    for (int lg = 0; lg < 40; ++lg) {
        if (!totL[lg]) continue;
        if (totL[lg] == okL[lg]) { if (zeroLg < 0) zeroLg = lg; }
        else zeroLg = -1;
    }
    if (zeroLg >= 0) for (int lg = zeroLg; lg < 40; ++lg) zeroCnt += totL[lg];

    std::printf("Negaternary (Base -3) Zero-Carry Goldbach (even n in [6, %llu], threads = %u)\n",
                (unsigned long long)N, nT);
    std::printf("Sieve: %.2f s | Census: %.2f s | RT viol: %llu | BF mismatches [6,%llu]: %llu | Obs viol: %llu\n\n",
                std::chrono::duration<double>(t1 - t0).count(),
                std::chrono::duration<double>(t2 - t1).count(),
                (unsigned long long)rtViol, (unsigned long long)bfLim,
                (unsigned long long)bfMismatch, (unsigned long long)obsViol);

    std::printf("Overall: %llu / %llu (%.5f%%)\n",
                (unsigned long long)ok, (unsigned long long)tot, 100.0 * (double)ok / (double)tot);
    for (int r = 0; r < 3; ++r) {
        std::printf("  n == %d mod 3: %10llu / %10llu (%.5f%%)\n",
                    r, (unsigned long long)okR[r], (unsigned long long)totR[r],
                    100.0 * (double)okR[r] / (double)totR[r]);
    }
    std::printf("\nActive class (2 mod 3) zero-fail: floor(log2 D_{-3}(n)) >= %d (0 / %llu) | maxFailVol = %llu (n = %llu)\n",
                zeroLg, (unsigned long long)zeroCnt,
                (unsigned long long)maxFailVol, (unsigned long long)maxFailN);
    std::printf("Minimal exceptions on n == 2 mod 3 by digit sum w = s_{-3}(n):\n");
    std::printf("   w |      total |     failed |  a_{-3}(w)\n");
    for (int w = 2; w <= 22; w += 2) {
        if (!totW[w]) continue;
        u64 fail = totW[w] - okW[w];
        if (fail) {
            std::printf("  %2d | %10llu | %10llu | %10llu\n",
                        w, (unsigned long long)totW[w], (unsigned long long)fail,
                        (unsigned long long)minFailW[w]);
        } else {
            std::printf("  %2d | %10llu | %10llu | (none)\n",
                        w, (unsigned long long)totW[w], (unsigned long long)fail);
        }
    }
    return (rtViol == 0 && bfMismatch == 0 && obsViol == 0) ? 0 : 1;
}
