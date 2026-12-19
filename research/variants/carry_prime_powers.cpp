// carry_prime_powers.cpp - Carry-optimal Goldbach with prime powers: n = p + q^2 and n = p + q^3.
//
// For even n >= 6, M = n - 2:
//   By Theorem 1, carries(p, q^k) = v_2(n) iff p = 1|s and q^k = 1|(M^s)
//   for some proper non-empty submask s of M, with p odd prime and q odd prime.
//
// Build: g++ -O3 -std=c++14 -Wall -Wno-format -Iinclude research/variants/carry_prime_powers.cpp -o build/carry_prime_powers
// Usage: build/carry_prime_powers [N=1e8] [threads]

#define __USE_MINGW_ANSI_STDIO 1
#include <algorithm>
#include <chrono>
#include <cmath>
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
static std::vector<u64> gP2, gP3;
static u64 gLim = 0;

static inline bool isOddP(u64 x) {
    if (x < 3 || !(x & 1) || x > gLim) return false;
    u64 i = x >> 1;
    return (gOdd[i >> 6] >> (i & 63)) & 1ULL;
}

static inline bool isOddPrimeSq(u64 x) {
    u64 r = (u64)std::llround(std::sqrt((double)x));
    return r * r == x && isOddP(r);
}

static inline bool isOddPrimeCb(u64 x) {
    u64 r = (u64)std::llround(std::cbrt((double)x));
    return r * r * r == x && isOddP(r);
}

struct Task {
    u64 lo, hi;
    u64 tot = 0;
    u64 ok2 = 0, ok3 = 0;
    u64 totW[32] = {0}, ok2W[32] = {0}, ok3W[32] = {0};
    u64 mod8Tot[8] = {0}, mod8Ok2[8] = {0}, mod8Ok3[8] = {0};
    u64 firstOk2 = ~0ULL, firstOk3 = ~0ULL;
};

static void worker(void* arg) {
    Task* t = static_cast<Task*>(arg);
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        u64 M = n - 2;
        int w = __builtin_popcountll(M);
        ++t->tot;
        ++t->mod8Tot[n & 7];
        if (w < 32) ++t->totW[w];

        // Fast check: iterate prime powers q^k <= n - 3 with (n - q^k) & q^k == 2*... via Theorem 1:
        // carries(p, q^k) == v_2(n) iff q^k = 1 | t where t is a proper submask of M,
        // i.e. ((q^k - 1) & M) == (q^k - 1) and p = n - q^k is odd prime.
        bool f2 = false;
        for (u64 q2 : gP2) {
            if (q2 >= n - 2) break;
            u64 s = q2 - 1;
            if ((s & M) == s && isOddP(n - q2)) { f2 = true; break; }
        }
        bool f3 = false;
        for (u64 q3 : gP3) {
            if (q3 >= n - 2) break;
            u64 s = q3 - 1;
            if ((s & M) == s && isOddP(n - q3)) { f3 = true; break; }
        }

        if (f2) {
            ++t->ok2; ++t->mod8Ok2[n & 7];
            if (w < 32) ++t->ok2W[w];
            if (n < t->firstOk2) t->firstOk2 = n;
        }
        if (f3) {
            ++t->ok3; ++t->mod8Ok3[n & 7];
            if (w < 32) ++t->ok3W[w];
            if (n < t->firstOk3) t->firstOk3 = n;
        }
    }
}

int main(int argc, char** argv) {
    using Clock = std::chrono::steady_clock;
    u64 N = argc > 1 ? (u64)std::llround(std::strtod(argv[1], nullptr)) : 100000000ULL;
    unsigned T = argc > 2 ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (T == 0) T = 1;
    if (N & 1) --N;

    auto t0 = Clock::now();
    gLim = N + 2;
    gb::build_odd_bitset(gLim, gOdd);
    for (u64 q = 3; q * q <= N; q += 2) {
        if (isOddP(q)) {
            gP2.push_back(q * q);
            if (q <= 200000ULL && q * q * q <= N) gP3.push_back(q * q * q);
        }
    }
    double tSieve = std::chrono::duration<double>(Clock::now() - t0).count();

    u64 numEvens = (N - 6) / 2 + 1;
    std::vector<Task> tasks(T);
    for (unsigned i = 0; i < T; ++i) {
        tasks[i].lo = 6 + 2 * ((numEvens * i) / T);
        tasks[i].hi = 6 + 2 * (((numEvens * (i + 1)) / T) - 1);
    }
    std::vector<gb::Thread> pool;
    for (unsigned i = 0; i < T; ++i) pool.emplace_back(worker, (void*)&tasks[i]);
    for (auto& th : pool) th.join();

    u64 tot = 0, ok2 = 0, ok3 = 0;
    u64 mod8Tot[8] = {0}, mod8Ok2[8] = {0}, mod8Ok3[8] = {0};
    u64 totW[32] = {0}, ok2W[32] = {0}, ok3W[32] = {0};
    u64 f2 = ~0ULL, f3 = ~0ULL;
    for (const auto& t : tasks) {
        tot += t.tot; ok2 += t.ok2; ok3 += t.ok3;
        if (t.firstOk2 < f2) f2 = t.firstOk2;
        if (t.firstOk3 < f3) f3 = t.firstOk3;
        for (int r = 0; r < 8; ++r) {
            mod8Tot[r] += t.mod8Tot[r]; mod8Ok2[r] += t.mod8Ok2[r]; mod8Ok3[r] += t.mod8Ok3[r];
        }
        for (int w = 0; w < 32; ++w) {
            totW[w] += t.totW[w]; ok2W[w] += t.ok2W[w]; ok3W[w] += t.ok3W[w];
        }
    }

    double secs = std::chrono::duration<double>(Clock::now() - t0).count();
    std::printf("=== Carry-Optimal Prime-Power Goldbach (p+q^2, p+q^3) | N = %llu | %.2f s (sieve %.2f s) ===\n",
                (unsigned long long)N, secs, tSieve);
    std::printf("  p + q^2 (|q^2|=%zu): %.5f%% (%llu / %llu), first hit=%llu\n",
                gP2.size(), 100.0 * ok2 / tot, (unsigned long long)ok2, (unsigned long long)tot,
                (unsigned long long)f2);
    std::printf("  p + q^3 (|q^3|=%zu): %.5f%% (%llu / %llu), first hit=%llu\n",
                gP3.size(), 100.0 * ok3 / tot, (unsigned long long)ok3, (unsigned long long)tot,
                (unsigned long long)f3);
    std::printf("  By n mod 8 (p + q^2 | p + q^3):\n");
    for (int r : {0, 2, 4, 6}) {
        std::printf("    n=%d mod 8 : p+q^2 %.4f%% | p+q^3 %.4f%%\n",
                    r, 100.0 * mod8Ok2[r] / mod8Tot[r], 100.0 * mod8Ok3[r] / mod8Tot[r]);
    }
    std::printf("  By binary weight w = popcount(n - 2):\n");
    for (int w = 10; w <= 26; ++w) {
        if (totW[w] == 0) continue;
        std::printf("    w=%2d : p+q^2 %6.2f%% | p+q^3 %6.2f%% (tot=%llu)\n",
                    w, 100.0 * ok2W[w] / totW[w], 100.0 * ok3W[w] / totW[w],
                    (unsigned long long)totW[w]);
    }
    return 0;
}
