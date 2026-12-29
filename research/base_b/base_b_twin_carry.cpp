// base_b_twin_carry.cpp - Pure Zero-Carry Base-b Twin-Prime Goldbach (b in {3, 4, 6, 10})
//                         & Unified Units-Digit Obstruction Theorem.
//
// Odd prime p belongs to Twin iff p - 2 or p + 2 is prime. Even n = p + q (p, q in Twin)
// has zero base-b carries iff p <=_b n at every base-b digit position.
//
// Proved Unified Units-Digit Obstructions (even n >= 6):
//   - Base 3 : n == 0 mod 3 => unique n = 6 (3+3); n == 1 mod 3 => forced p = 3; n == 2 mod 3 active.
//   - Base 4 : n == 0 mod 4 => 0% unconditionally; n == 2 mod 4 active.
//   - Base 6 : n == 0 mod 6 => 0% unconditionally; n == 4 mod 6 => forced p = 3; n == 2 mod 6 active.
//   - Base 10: n == 0 mod 10 => 0% unconditionally; 2, 4, 6, 8 mod 10 active.
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/base_b/base_b_twin_carry.cpp -o build/base_b_twin_carry
// Base-10 Mod-30 Twin-Units Obstruction: n % 30 in {4, 6, 8, 16} => only p in {3, 5, 7} can work.
// Usage: build/base_b_twin_carry [N=1e6] [threads]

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

static std::vector<u64> gOdd, gTwin;
static std::vector<u64> gTwinPrimes;
static u64 gLim = 0;

static inline bool isOddP(u64 x) {
    if (x < 3 || !(x & 1ULL) || x > gLim + 2ULL) return false;
    u64 i = x >> 1;
    return (gOdd[i >> 6] >> (i & 63)) & 1ULL;
}

static inline bool isTwin(u64 x) {
    if (x < 3 || !(x & 1ULL) || x > gLim) return false;
    u64 i = x >> 1;
    return (gTwin[i >> 6] >> (i & 63)) & 1ULL;
}

static inline bool isSubDigit(u64 a, u64 m, u64 base) {
    while (a > 0) {
        if ((a % base) > (m % base)) return false;
        a /= base;
        m /= base;
    }
    return true;
}

static bool hasZeroBaseBCarry(u64 a, u64 b, u64 base) {
    while (a || b) {
        if ((a % base) + (b % base) >= base) return false;
        a /= base;
        b /= base;
    }
    return true;
}

static bool dfsTwin(int pos, u64 cur, u64 n, u64 half, const int* d, const u64* pw) {
    if (cur > half) return false;
    if (pos < 0) return (cur >= 3ULL) && isTwin(cur) && isTwin(n - cur);
    int dm = d[pos];
    u64 pwi = pw[pos];
    for (int v = 0; v <= dm; ++v) {
        if (dfsTwin(pos - 1, cur + (u64)v * pwi, n, half, d, pw)) return true;
    }
    return false;
}

static bool isActiveClass(u64 n, u64 b) {
    if (b == 3) return (n % 3ULL == 2ULL);
    if (b == 4) return (n % 4ULL == 2ULL);
    if (b == 6) return (n % 6ULL == 2ULL);
    if (b == 10) {
        u64 r30 = n % 30ULL;
        return (n % 10ULL != 0ULL) && r30 != 4 && r30 != 6 && r30 != 8 && r30 != 16;
    }
    return true;
}

static bool checkBaseBTwin(u64 n, u64 b, u64& volOut) {
    int d[32];
    u64 pw[32];
    int len = 0;
    u64 vol = 1, p = 1, tmp = n;
    while (tmp > 0) {
        int dm = (int)(tmp % b);
        d[len] = dm;
        pw[len] = p;
        vol *= (u64)(dm + 1);
        ++len;
        tmp /= b;
        p *= b;
    }
    volOut = vol;

    if (b == 3) {
        u64 r3 = n % 3ULL;
        if (r3 == 0) return (n == 6ULL);
        if (r3 == 1) return (len >= 2 && d[1] >= 1 && isTwin(n - 3ULL));
    } else if (b == 4) {
        if ((n & 3ULL) == 0) return false;
    } else if (b == 6) {
        u64 r6 = n % 6ULL;
        if (r6 == 0) return false;
        if (r6 == 4) return isTwin(n - 3ULL);
    } else if (b == 10) {
        if (n % 10ULL == 0) return false;
        u64 r30 = n % 30ULL;
        if (r30 == 4 || r30 == 6 || r30 == 8 || r30 == 16) {
            // Mod-30 Twin-Units Obstruction: only p in {3, 5, 7} can work.
            return (n > 3ULL && isTwin(n - 3ULL) && hasZeroBaseBCarry(3ULL, n - 3ULL, 10ULL)) ||
                   (n > 5ULL && isTwin(n - 5ULL) && hasZeroBaseBCarry(5ULL, n - 5ULL, 10ULL)) ||
                   (n > 7ULL && isTwin(n - 7ULL) && hasZeroBaseBCarry(7ULL, n - 7ULL, 10ULL));
        }
    }

    u64 half = n >> 1;
    if (vol <= 8192ULL) {
        return dfsTwin(len - 1, 0ULL, n, half, d, pw);
    }
    for (u64 tp : gTwinPrimes) {
        if (tp > half) break;
        if (isSubDigit(tp, n, b) && isTwin(n - tp)) return true;
    }
    return false;
}

struct Task {
    u64 lo, hi, base;
    u64 tot = 0, ok = 0, actTot = 0, actOk = 0;
    u64 totR[10] = {0}, okR[10] = {0};
    u64 actTotL[40] = {0}, actOkL[40] = {0};
    u64 maxFailVol = 0, maxFailN = 0;
};

static void worker(void* arg) {
    Task* t = static_cast<Task*>(arg);
    u64 b = t->base;
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        u64 vol = 0;
        bool hit = checkBaseBTwin(n, b, vol);
        ++t->tot;
        u64 r = n % b;
        ++t->totR[r];
        if (hit) { ++t->ok; ++t->okR[r]; }
        if (isActiveClass(n, b)) {
            ++t->actTot;
            if (hit) ++t->actOk;
            int lg = (vol > 0) ? (63 - __builtin_clzll(vol)) : 0;
            if (lg >= 40) lg = 39;
            ++t->actTotL[lg];
            if (hit) ++t->actOkL[lg];
            else if (vol > t->maxFailVol) { t->maxFailVol = vol; t->maxFailN = n; }
        }
    }
}

int main(int argc, char** argv) {
    u64 N = (argc > 1) ? (u64)std::strtod(argv[1], nullptr) : 1000000ULL;
    unsigned nT = (argc > 2) ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (nT < 1) nT = 1;
    N = std::max<u64>(N, 10000ULL);
    if (N & 1ULL) --N;

    auto t0 = std::chrono::steady_clock::now();
    gLim = N;
    gb::build_odd_bitset(gLim + 2ULL, gOdd);
    gTwin.assign((gLim >> 7) + 2, 0ULL);
    for (u64 p = 3; p <= gLim; p += 2) {
        if (isOddP(p) && ((p >= 5 && isOddP(p - 2ULL)) || isOddP(p + 2ULL))) {
            u64 idx = p >> 1;
            gTwin[idx >> 6] |= (1ULL << (idx & 63));
            gTwinPrimes.push_back(p);
        }
    }
    auto t1 = std::chrono::steady_clock::now();

    static const u64 bases[] = {3, 4, 6, 10};
    u64 totalViol = 0;

    // Built-in brute-force check on even n in [6, 10000].
    u64 bfLim = std::min<u64>(gLim, 10000ULL);
    for (u64 b : bases) {
        u64 mismatches = 0, obsViol = 0;
        for (u64 n = 6; n <= bfLim; n += 2) {
            u64 vol = 0;
            bool fast = checkBaseBTwin(n, b, vol);
            bool bf = false;
            for (u64 p : gTwinPrimes) {
                if (2ULL * p > n) break;
                u64 q = n - p;
                if (isTwin(q) && hasZeroBaseBCarry(p, q, b)) {
                    bf = true;
                    if (b == 3 && (n % 3ULL == 0) && n > 6ULL) ++obsViol;
                    if (b == 3 && (n % 3ULL == 1) && p != 3) ++obsViol;
                    if (b == 4 && (n % 4ULL == 0)) ++obsViol;
                    if (b == 6 && (n % 6ULL == 0)) ++obsViol;
                    if (b == 6 && (n % 6ULL == 4) && p != 3) ++obsViol;
                    if (b == 10 && (n % 10ULL == 0)) ++obsViol;
                    if (b == 10 && p > 7 && (n % 30ULL == 4 || n % 30ULL == 6 || n % 30ULL == 8 || n % 30ULL == 16)) ++obsViol;
                }
            }
            if (fast != bf) ++mismatches;
        }
        totalViol += mismatches + obsViol;
        std::printf("Self-check base %2llu [6,%llu]: mismatches=%llu, obstruction viol=%llu\n",
                    (unsigned long long)b, (unsigned long long)bfLim,
                    (unsigned long long)mismatches, (unsigned long long)obsViol);
    }

    std::printf("\nPure Zero-Carry Base-b Twin-Prime Goldbach (N = %llu, %zu twin primes, threads = %u)\n",
                (unsigned long long)N, gTwinPrimes.size(), nT);

    u64 totalEvens = (N - 6ULL) / 2ULL + 1ULL;
    for (u64 b : bases) {
        auto tb0 = std::chrono::steady_clock::now();
        std::vector<Task> tasks(nT);
        std::vector<gb::Thread> threads;
        for (unsigned i = 0; i < nT; ++i) {
            u64 idx0 = (totalEvens * i) / nT;
            u64 idx1 = (i + 1 == nT) ? totalEvens : (totalEvens * (i + 1)) / nT;
            tasks[i].lo = 6ULL + 2ULL * idx0;
            tasks[i].hi = (idx1 > idx0) ? (6ULL + 2ULL * (idx1 - 1ULL)) : 4ULL;
            tasks[i].base = b;
            threads.emplace_back(worker, &tasks[i]);
        }
        for (auto& th : threads) th.join();
        auto tb1 = std::chrono::steady_clock::now();

        u64 tot = 0, ok = 0, actTot = 0, actOk = 0;
        u64 totR[10] = {0}, okR[10] = {0}, actTotL[40] = {0}, actOkL[40] = {0};
        u64 maxFailVol = 0, maxFailN = 0;
        for (const auto& t : tasks) {
            tot += t.tot; ok += t.ok; actTot += t.actTot; actOk += t.actOk;
            for (u64 r = 0; r < b; ++r) { totR[r] += t.totR[r]; okR[r] += t.okR[r]; }
            for (int lg = 0; lg < 40; ++lg) { actTotL[lg] += t.actTotL[lg]; actOkL[lg] += t.actOkL[lg]; }
            if (t.maxFailVol > maxFailVol) { maxFailVol = t.maxFailVol; maxFailN = t.maxFailN; }
        }
        int zeroLg = -1;
        u64 zeroCnt = 0;
        for (int lg = 0; lg < 40; ++lg) {
            if (!actTotL[lg]) continue;
            if (actTotL[lg] == actOkL[lg]) { if (zeroLg < 0) zeroLg = lg; }
            else zeroLg = -1;
        }
        if (zeroLg >= 0) for (int lg = zeroLg; lg < 40; ++lg) zeroCnt += actTotL[lg];

        std::printf("\nBase %2llu (%.2f s): %llu / %llu (%.5f%%)\n",
                    (unsigned long long)b, std::chrono::duration<double>(tb1 - tb0).count(),
                    (unsigned long long)ok, (unsigned long long)tot,
                    100.0 * (double)ok / (double)tot);
        std::printf("  Active: %llu / %llu (%.5f%%) | zero-fail: floor(log2 D_b) >= %d (0 / %llu) | maxFailVol=%llu (n=%llu)\n",
                    (unsigned long long)actOk, (unsigned long long)actTot,
                    100.0 * (double)actOk / (double)actTot, zeroLg, (unsigned long long)zeroCnt,
                    (unsigned long long)maxFailVol, (unsigned long long)maxFailN);
        std::printf("  By n mod %llu:", (unsigned long long)b);
        for (u64 r = 0; r < b; ++r) {
            if (!totR[r]) continue;
            std::printf(" %llu:%.5f%%", (unsigned long long)r, 100.0 * (double)okR[r] / (double)totR[r]);
        }
        std::printf("\n");
    }

    auto t2 = std::chrono::steady_clock::now();
    std::printf("\nSieve: %.2f s | Total time: %.2f s | Total violations: %llu\n",
                std::chrono::duration<double>(t1 - t0).count(),
                std::chrono::duration<double>(t2 - t0).count(),
                (unsigned long long)totalViol);
    return (totalViol == 0) ? 0 : 1;
}
