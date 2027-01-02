// carry_strong_weak_primes.cpp - Strong-Prime (p_k > (p_{k-1}+p_{k+1})/2) vs Weak-Prime
//                                Carry-Optimal Goldbach up to N = 1e8.
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/variants/carry_strong_weak_primes.cpp -o build/carry_strong_weak_primes
// Usage: build/carry_strong_weak_primes [N=1e8] [threads]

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

static inline int popcount64(u64 x) { return __builtin_popcountll(x); }

static u64 directBinaryCarries(u64 a, u64 b) {
    u64 carries = 0, c = 0;
    while (a > 0 || b > 0 || c > 0) {
        u64 s = (a & 1ULL) + (b & 1ULL) + c;
        c = (s >= 2ULL) ? 1ULL : 0ULL;
        carries += c;
        a >>= 1;
        b >>= 1;
    }
    return carries;
}

static std::vector<u64> gOdd, gStrong, gWeak;
static std::vector<uint8_t> gCls;  // 1 = strong, 2 = weak
static u64 gN = 0;

struct WorkerRes {
    u64 tot = 0, hitS = 0, hitW = 0;
    u64 wTot[32] = {}, wHitS[32] = {}, wHitW[32] = {};
    u64 minFailS[32] = {}, minFailW[32] = {};
    WorkerRes() {
        std::fill(minFailS, minFailS + 32, ~0ULL);
        std::fill(minFailW, minFailW + 32, ~0ULL);
    }
};

struct Task {
    u64 lo, hi;
    WorkerRes res;
};

static void worker(void* arg) {
    Task* t = (Task*)arg;
    WorkerRes& r = t->res;
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        ++r.tot;
        u64 M = n - 2ULL;
        int w = popcount64(M);
        bool okS = false, okW = false;

        if (w <= 12) {
            for (u64 s = (M - 1ULL) & M; s > 0; s = (s - 1ULL) & M) {
                u64 p = 1ULL + s;
                uint8_t cp = gCls[(size_t)p];
                if (!cp) continue;
                u64 q = n - p;
                if (q > p) continue;
                uint8_t cq = gCls[(size_t)q];
                if (cp == 1 && cq == 1) okS = true;
                else if (cp == 2 && cq == 2) okW = true;
                if (okS && okW) break;
            }
        } else {
            for (size_t i = 0; i < gStrong.size(); ++i) {
                u64 p = gStrong[i];
                if (p > n / 2) break;
                if (((p - 1ULL) & M) != (p - 1ULL)) continue;
                if (gCls[(size_t)(n - p)] == 1) { okS = true; break; }
            }
            for (size_t i = 0; i < gWeak.size(); ++i) {
                u64 p = gWeak[i];
                if (p > n / 2) break;
                if (((p - 1ULL) & M) != (p - 1ULL)) continue;
                if (gCls[(size_t)(n - p)] == 2) { okW = true; break; }
            }
        }

        if (w < 32) {
            ++r.wTot[w];
            if (okS) ++r.wHitS[w];
            else if (n < r.minFailS[w]) r.minFailS[w] = n;
            if (okW) ++r.wHitW[w];
            else if (n < r.minFailW[w]) r.minFailW[w] = n;
        }
        if (okS) ++r.hitS;
        if (okW) ++r.hitW;
    }
}

int main(int argc, char** argv) {
    gN = (argc > 1) ? (u64)std::strtod(argv[1], nullptr) : 10000000ULL;
    if (gN < 20000ULL) gN = 20000ULL;
    unsigned nThreads = (argc > 2) ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (nThreads == 0) nThreads = 4;

    auto t0 = std::chrono::steady_clock::now();
    gb::build_odd_bitset(gN + 1000ULL, gOdd);
    gCls.assign((size_t)(gN + 1), 0);

    u64 prev2 = 3, prev1 = 5;
    for (u64 p = 7; p <= gN + 900ULL; p += 2) {
        if (gb::is_odd_prime(gOdd.data(), p)) {
            if (prev1 <= gN) {
                u64 dL = prev1 - prev2, dR = p - prev1;
                if (dL > dR) { gCls[(size_t)prev1] = 1; gStrong.push_back(prev1); }
                else if (dL < dR) { gCls[(size_t)prev1] = 2; gWeak.push_back(prev1); }
            }
            prev2 = prev1;
            prev1 = p;
        }
    }
    auto t1 = std::chrono::steady_clock::now();

    u64 startN = 6ULL;
    u64 endN = gN & ~1ULL;
    u64 totalTerms = (endN - startN) / 2ULL + 1ULL;
    if (nThreads > totalTerms) nThreads = (unsigned)totalTerms;

    std::vector<Task> tasks(nThreads);
    u64 chunk = totalTerms / nThreads;
    u64 rem = totalTerms % nThreads;
    u64 cur = startN;
    for (unsigned t = 0; t < nThreads; ++t) {
        u64 cnt = chunk + (t < rem ? 1ULL : 0ULL);
        tasks[t].lo = cur;
        tasks[t].hi = cur + (cnt - 1ULL) * 2ULL;
        cur += cnt * 2ULL;
    }

    std::vector<gb::Thread> threads;
    threads.reserve(nThreads);
    for (unsigned t = 0; t < nThreads; ++t) threads.emplace_back(worker, &tasks[t]);
    for (auto& th : threads) th.join();

    WorkerRes agg;
    for (const auto& t : tasks) {
        agg.tot += t.res.tot;
        agg.hitS += t.res.hitS;
        agg.hitW += t.res.hitW;
        for (int w = 0; w < 32; ++w) {
            agg.wTot[w] += t.res.wTot[w];
            agg.wHitS[w] += t.res.wHitS[w];
            agg.wHitW[w] += t.res.wHitW[w];
            if (t.res.minFailS[w] < agg.minFailS[w]) agg.minFailS[w] = t.res.minFailS[w];
            if (t.res.minFailW[w] < agg.minFailW[w]) agg.minFailW[w] = t.res.minFailW[w];
        }
    }

    // Built-in direct ripple-carry brute-force check on [6, 20000]
    u64 bfViol = 0;
    for (u64 n = 6; n <= 20000ULL; n += 2) {
        int cmin = popcount64(n - 2ULL) + 2 - popcount64(n);
        int w = popcount64(n - 2ULL);
        bool fS = false, fW = false;
        for (u64 p = 5; p <= n / 2; p += 2) {
            if (!gCls[(size_t)p]) continue;
            u64 q = n - p;
            if (gCls[(size_t)p] == gCls[(size_t)q] && (int)directBinaryCarries(p, q) == cmin) {
                if (gCls[(size_t)p] == 1) fS = true;
                else fW = true;
            }
        }
        if (fS && w < 32 && agg.minFailS[w] == n) ++bfViol;
        if (fW && w < 32 && agg.minFailW[w] == n) ++bfViol;
    }

    auto t2 = std::chrono::steady_clock::now();
    double sSieve = std::chrono::duration<double>(t1 - t0).count();
    double sScan = std::chrono::duration<double>(t2 - t1).count();

    auto findWCrit = [&](const u64* hitArr) {
        int wc = -1;
        for (int w = 1; w < 26; ++w) {
            if (agg.wTot[w] > 0 && hitArr[w] == agg.wTot[w]) {
                if (wc == -1) wc = w;
            } else if (agg.wTot[w] > 0) wc = -1;
        }
        return wc;
    };

    std::printf("Strong-Prime vs Weak-Prime Carry-Optimal Goldbach (N = %llu, threads = %u):\n",
                (unsigned long long)gN, nThreads);
    std::printf("Sieve: %.2f s | Census: %.2f s | Strong: %zu | Weak: %zu | BF viol [6..20000]: %llu\n",
                sSieve, sScan, gStrong.size(), gWeak.size(), (unsigned long long)bfViol);
    std::printf("Strong (p_S + q_S): %llu / %llu (%.5f%%) | w_crit = %d\n",
                (unsigned long long)agg.hitS, (unsigned long long)agg.tot,
                100.0 * (double)agg.hitS / (double)agg.tot, findWCrit(agg.wHitS));
    std::printf("  a_strong(1..12):");
    for (int w = 1; w <= 12; ++w) if (agg.minFailS[w] != ~0ULL) std::printf(" %d:%llu", w, (unsigned long long)agg.minFailS[w]);
    std::printf("\n");
    std::printf("Weak   (p_W + q_W): %llu / %llu (%.5f%%) | w_crit = %d\n",
                (unsigned long long)agg.hitW, (unsigned long long)agg.tot,
                100.0 * (double)agg.hitW / (double)agg.tot, findWCrit(agg.wHitW));
    std::printf("  a_weak(1..12):");
    for (int w = 1; w <= 12; ++w) if (agg.minFailW[w] != ~0ULL) std::printf(" %d:%llu", w, (unsigned long long)agg.minFailW[w]);
    std::printf("\n");
    return (bfViol == 0) ? 0 : 1;
}
