// balanced_ternary_carry.cpp - Balanced Ternary (Signed Digits {-1, 0, +1}) Carry-Optimal Goldbach
//
// Every integer x has a unique balanced ternary representation x = sum_i d_i * 3^i, d_i in {-1, 0, +1}.
// Parity theorem: since 3^i == 1 (mod 2), x is even iff its support weight w_BT(x) = #{i : d_i != 0} is EVEN.
// Support-disjoint (zero-carry, zero-cancellation) Goldbach partition:
//   n = p + q with supp_BT(p) u supp_BT(q) = supp_BT(n) disjoint, p, q >= 3 odd primes.
//   Since p and q must be odd, |supp_BT(p)| must be ODD (so w_BT(n) >= 2 even).
//
// Build: g++ -O3 -march=native -std=c++14 -Wall -Wno-format balanced_ternary_carry.cpp -o balanced_ternary_carry
// Usage: balanced_ternary_carry [N=1e7] [threads]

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
typedef int64_t  i64;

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
static u64 gLim = 0;

static void sieveOdd(u64 lim) {
    gLim = lim;
    gOdd.assign(lim / 128 + 2, ~0ULL);
    gOdd[0] &= ~1ULL;
    u64* B = gOdd.data();
    for (u64 p = 3; p * p <= lim; p += 2)
        if ((B[(p >> 1) >> 6] >> ((p >> 1) & 63)) & 1ULL)
            for (u64 m = p * p; m <= lim; m += 2 * p)
                B[(m >> 1) >> 6] &= ~(1ULL << ((m >> 1) & 63));
}
static inline bool isOddP(i64 x) {
    if (x < 3 || !(x & 1) || (u64)x > gLim) return false;
    u64 i = (u64)x >> 1;
    return (gOdd[i >> 6] >> (i & 63)) & 1ULL;
}

static inline bool checkBT(u64 n, int& wOut) {
    i64 terms[24];
    int k = 0;
    i64 rem = (i64)n;
    i64 pw = 1;
    while (rem != 0) {
        int r = (int)(rem % 3);
        if (r == 1) { terms[k++] = pw; rem = (rem - 1) / 3; }
        else if (r == 2) { terms[k++] = -pw; rem = (rem + 1) / 3; }
        else { rem /= 3; }
        pw *= 3;
    }
    wOut = k; // always even for even n
    if (k < 2) return false;
    // Fix top term terms[k-1] (> 0) in q; enumerate odd-sized subsets of terms[0..k-2]
    const int m = k - 1;
    const u32 lim = 1u << m;
    for (u32 mask = 1; mask < lim; ++mask) {
        if ((__builtin_popcount(mask) & 1) == 0) continue; // p must be odd -> odd # of trits
        i64 p = 0;
        for (u32 t = mask; t; t &= t - 1) p += terms[__builtin_ctz(t)];
        if (p >= 3 && (i64)n - p >= 3 && isOddP(p) && isOddP((i64)n - p)) return true;
    }
    return false;
}

struct Task {
    u64 lo, hi;
    u64 tot[32] = {0}, fail[32] = {0}, minEx[32];
    Task() { std::fill(minEx, minEx + 32, ~0ULL); }
};

static void worker(void* arg) {
    Task* t = static_cast<Task*>(arg);
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        int w = 0;
        bool ok = checkBT(n, w);
        if (w < 32) ++t->tot[w];
        if (!ok && w < 32) {
            ++t->fail[w];
            if (n < t->minEx[w]) t->minEx[w] = n;
        }
    }
}

int main(int argc, char** argv) {
    using Clock = std::chrono::steady_clock;
    auto t0 = Clock::now();
    u64 N = argc > 1 ? (u64)std::llround(std::strtod(argv[1], nullptr)) : 10000000ULL;
    if (N & 1) --N;
    unsigned T = argc > 2 ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (T == 0) T = 1;

    // Max possible value of a subset of balanced ternary trits for n <= N is < 1.5 * N
    sieveOdd((u64)(1.5 * (double)N) + 100);
    const u64 numEvens = (N - 6) / 2 + 1;
    std::vector<Task> tasks(T);
    for (unsigned i = 0; i < T; ++i) {
        tasks[i].lo = 6 + 2 * ((numEvens * i) / T);
        tasks[i].hi = 6 + 2 * (((numEvens * (i + 1)) / T) - 1);
    }
    std::vector<gb::Thread> pool;
    for (unsigned i = 0; i < T; ++i) pool.emplace_back(worker, (void*)&tasks[i]);
    for (auto& th : pool) th.join();

    u64 tot[32] = {0}, fail[32] = {0}, minEx[32];
    std::fill(minEx, minEx + 32, ~0ULL);
    u64 gTot = 0, gFail = 0;
    for (auto& tk : tasks) {
        for (int w = 0; w < 32; ++w) {
            tot[w] += tk.tot[w]; fail[w] += tk.fail[w];
            if (tk.minEx[w] < minEx[w]) minEx[w] = tk.minEx[w];
        }
    }
    for (int w = 0; w < 32; ++w) { gTot += tot[w]; gFail += fail[w]; }
    double secs = std::chrono::duration<double>(Clock::now() - t0).count();

    std::printf("=== Balanced Ternary (Signed {-1,0,+1}) Carry-Optimal Goldbach | N = %llu | %.3f s ===\n",
                (unsigned long long)N, secs);
    std::printf("  evens analyzed : %llu\n", (unsigned long long)gTot);
    std::printf("  carry-optimal  : %llu (%.5f%%)\n",
                (unsigned long long)(gTot - gFail), 100.0 * (gTot - gFail) / gTot);
    std::printf("  exceptions     : %llu (%.5f%%)\n",
                (unsigned long long)gFail, 100.0 * gFail / gTot);
    std::printf("   w |  exceptions /     total |   fail %%   | smallest exception\n");
    for (int w = 2; w < 32; w += 2) {
        if (!tot[w]) continue;
        std::printf("  %2d | %11llu / %9llu | %9.5f%% | ",
                    w, (unsigned long long)fail[w], (unsigned long long)tot[w],
                    100.0 * fail[w] / tot[w]);
        if (minEx[w] != ~0ULL) std::printf("%llu\n", (unsigned long long)minEx[w]);
        else std::printf("-\n");
    }
    std::printf("  a_BT(2,4..) sequence :");
    for (int w = 2; w < 32 && minEx[w] != ~0ULL; w += 2)
        std::printf("%s%llu", w == 2 ? " " : ", ", (unsigned long long)minEx[w]);
    std::printf("\n");
    return 0;
}
