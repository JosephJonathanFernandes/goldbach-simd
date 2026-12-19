// base_b_comet.cpp - Base-2, Base-3, and Base-4 Carry-Optimal Goldbach Comets G_0^(b)(n).
//
// Theorem (Base-4 vs Base-2 Dominance):
//   Since base-4 groups pairs of binary bits (digits in {0,1,2,3}), zero binary carry between
//   s and M-s implies zero base-4 carry between s and M-s, so every carry-optimal pair in base 2
//   is also carry-optimal in base 4:  G_0^(4)(n) >= G_0^(2)(n)  for all even n >= 10 (p, q > 4).
//
// Build: g++ -O3 -std=c++14 -Wall -Wno-format -Iinclude research/base_b/base_b_comet.cpp -o build/base_b_comet
// Usage: build/base_b_comet [N=5e5] [threads]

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
typedef uint32_t u32;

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
    if (x < 3 || !(x & 1) || x > gLim) return false;
    u64 i = x >> 1;
    return (gOdd[i >> 6] >> (i & 63)) & 1ULL;
}

static u32 countG0BaseB(u64 n, u32 b, u64 minPrime) {
    u64 M = n - 2;
    u32 d[24];
    u64 pw[24];
    int k = 0;
    u64 tmp = M;
    u64 p = 1;
    while (tmp > 0) {
        d[k] = (u32)(tmp % b);
        pw[k] = p;
        tmp /= b;
        p *= b;
        ++k;
    }
    u32 cnt = 0;
    auto dfs = [&](auto&& self, int pos, u64 s) -> void {
        if (pos == k) {
            u64 p1 = 1 + s;
            u64 q1 = 1 + (M - s);
            if (p1 <= q1 && p1 > minPrime && q1 > minPrime && isOddP(p1) && isOddP(q1)) {
                ++cnt;
            }
            return;
        }
        u64 base = pw[pos];
        u32 md = d[pos];
        for (u32 x = 0; x <= md; ++x) {
            u64 ns = s + x * base;
            if (ns > M / 2) break;
            self(self, pos + 1, ns);
        }
    };
    dfs(dfs, 0, 0);
    return cnt;
}

static double subDigitVol(u64 M, u32 b) {
    double v = 1.0;
    while (M > 0) { v *= (double)((M % b) + 1); M /= b; }
    return v;
}

struct Task {
    u64 lo, hi;
    u64 domViol = 0;
    u32 peak2 = 0, peak3 = 0, peak4 = 0;
    u64 peak2N = 0, peak3N = 0, peak4N = 0;
    double rho3Mod6[6] = {0}, rho4Mod6[6] = {0};
    u64 cntMod6[6] = {0};
};

static void worker(void* arg) {
    Task* t = static_cast<Task*>(arg);
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        u32 g2 = countG0BaseB(n, 2, 4);  // count p, q > 4 for apples-to-apples base-4 dominance
        u32 g3 = countG0BaseB(n, 3, 4);
        u32 g4 = countG0BaseB(n, 4, 4);
        if (g4 < g2) ++t->domViol;
        if (g2 > t->peak2) { t->peak2 = g2; t->peak2N = n; }
        if (g3 > t->peak3) { t->peak3 = g3; t->peak3N = n; }
        if (g4 > t->peak4) { t->peak4 = g4; t->peak4N = n; }
        if (n >= 1000) {
            double ln2 = std::log((double)n);
            ln2 *= ln2;
            int r = (int)(n % 6);
            ++t->cntMod6[r];
            t->rho3Mod6[r] += (double)g3 * ln2 / (subDigitVol(n - 2, 3) * 0.5);
            t->rho4Mod6[r] += (double)g4 * ln2 / (subDigitVol(n - 2, 4) * 0.5);
        }
    }
}

int main(int argc, char** argv) {
    using Clock = std::chrono::steady_clock;
    u64 N = argc > 1 ? (u64)std::llround(std::strtod(argv[1], nullptr)) : 500000ULL;
    unsigned T = argc > 2 ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (T == 0) T = 1;
    if (N & 1) --N;

    auto t0 = Clock::now();
    gLim = N + 2;
    gb::build_odd_bitset(gLim, gOdd);

    u64 numEvens = (N - 10) / 2 + 1;
    std::vector<Task> tasks(T);
    for (unsigned i = 0; i < T; ++i) {
        tasks[i].lo = 10 + 2 * ((numEvens * i) / T);
        tasks[i].hi = 10 + 2 * (((numEvens * (i + 1)) / T) - 1);
    }
    std::vector<gb::Thread> pool;
    for (unsigned i = 0; i < T; ++i) pool.emplace_back(worker, (void*)&tasks[i]);
    for (auto& th : pool) th.join();

    u64 viol = 0, cnt6[6] = {0};
    u32 p2 = 0, p3 = 0, p4 = 0;
    u64 p2n = 0, p3n = 0, p4n = 0;
    double r3[6] = {0}, r4[6] = {0};
    for (const auto& t : tasks) {
        viol += t.domViol;
        if (t.peak2 > p2) { p2 = t.peak2; p2n = t.peak2N; }
        if (t.peak3 > p3) { p3 = t.peak3; p3n = t.peak3N; }
        if (t.peak4 > p4) { p4 = t.peak4; p4n = t.peak4N; }
        for (int r = 0; r < 6; ++r) {
            cnt6[r] += t.cntMod6[r];
            r3[r] += t.rho3Mod6[r];
            r4[r] += t.rho4Mod6[r];
        }
    }
    double secs = std::chrono::duration<double>(Clock::now() - t0).count();
    std::printf("=== Base-2/3/4 Carry-Optimal Comets (p,q > 4) | N = %llu | %.2f s ===\n",
                (unsigned long long)N, secs);
    std::printf("  Dominance G_0^(4)(n) >= G_0^(2)(n) violations: %llu (Theorem predicts 0)\n",
                (unsigned long long)viol);
    std::printf("  Peak G_0^(2): %u at n=%llu\n", p2, (unsigned long long)p2n);
    std::printf("  Peak G_0^(3): %u at n=%llu\n", p3, (unsigned long long)p3n);
    std::printf("  Peak G_0^(4): %u at n=%llu\n", p4, (unsigned long long)p4n);
    std::printf("  HL Mod-6 band ratio (n=0 vs n=2,4):\n");
    std::printf("    Base-3: rho(0)=%.3f  rho(2)=%.3f  rho(4)=%.3f  ratio(0/2)=%.3f\n",
                r3[0] / cnt6[0], r3[2] / cnt6[2], r3[4] / cnt6[4],
                (r3[0] / cnt6[0]) / (r3[2] / cnt6[2]));
    std::printf("    Base-4: rho(0)=%.3f  rho(2)=%.3f  rho(4)=%.3f  ratio(0/2)=%.3f\n",
                r4[0] / cnt6[0], r4[2] / cnt6[2], r4[4] / cnt6[4],
                (r4[0] / cnt6[0]) / (r4[2] / cnt6[2]));
    return viol == 0 ? 0 : 1;
}
