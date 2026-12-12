// nonstandard_carry.cpp - Carry-Optimal Goldbach in Non-Standard Numeration Systems (12T CPU)
//
//  1. Zeckendorf (Fibonacci) Base:
//     Every integer x has a unique sum of non-consecutive Fibonacci numbers F_2=1, F_3=2, F_4=3, F_5=5, ...
//     Zero-carry Zeckendorf Goldbach: n = p + q (odd primes) with Z(p) u Z(q) = Z(n) disjoint & non-adjacent.
//     Exact characterization: proper non-empty submask S c Z(n) with val_F(S) and val_F(Z(n) ^ S) both odd primes!
//
//  2. Negabinary (Base -2):
//     Every integer x >= 0 has a unique base-(-2) bitmask nb(x) = (x + 0xAA...AA) ^ 0xAA...AA.
//     Writing p = 1 + s, q = 1 + t with s + t = M = n - 2, s + t has zero base-(-2) carries iff
//     nb(s) c nb(M) is a proper non-empty submask (and p, q >= 3 are odd primes).
//
// Build: g++ -O3 -march=native -std=c++14 -Wall -Wno-format nonstandard_carry.cpp -o nonstandard_carry
// Usage: nonstandard_carry [N=1e7] [threads]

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

static u64 gFib[64];
static int gNFib = 0;

static void initFib(u64 N) {
    gFib[0] = 1; gFib[1] = 2;
    gNFib = 2;
    while (gFib[gNFib - 1] <= N && gNFib < 60) {
        gFib[gNFib] = gFib[gNFib - 1] + gFib[gNFib - 2];
        ++gNFib;
    }
}

struct Task {
    int mode; // 0 = Zeckendorf, 1 = Negabinary
    u64 lo, hi;
    u64 tot[48] = {0}, fail[48] = {0}, minEx[48];
    Task() { std::fill(minEx, minEx + 48, ~0ULL); }
};

static inline bool checkZeck(u64 n, int& wOut) {
    u64 rem = n;
    u64 vals[32];
    int k = 0;
    for (int i = gNFib - 1; i >= 0 && rem > 0; --i) {
        if (gFib[i] <= rem) {
            vals[k++] = gFib[i];
            rem -= gFib[i];
            --i; // skip adjacent
        }
    }
    wOut = k;
    if (k < 2) return false;
    // Fix top Fibonacci term vals[0] in q; enumerate non-empty submasks of vals[1..k-1]
    const int m = k - 1;
    const u32 lim = 1u << m;
    for (u32 mask = 1; mask < lim; ++mask) {
        u64 p = 0;
        for (u32 t = mask; t; t &= t - 1) p += vals[1 + __builtin_ctz(t)];
        if (isOddP((i64)p) && isOddP((i64)(n - p))) return true;
    }
    return false;
}

static inline u64 toNega(u64 x) {
    const u64 M = 0xAAAAAAAAAAAAAAAAULL;
    return (x + M) ^ M;
}
static inline i64 fromNega(u64 nb) {
    const u64 POS = 0x5555555555555555ULL;
    const u64 NEG = 0xAAAAAAAAAAAAAAAAULL;
    return (i64)(nb & POS) - (i64)(nb & NEG);
}

static inline bool checkNega(u64 n, int& wOut) {
    const u64 M = n - 2;
    const u64 nb = toNega(M);
    const int w = __builtin_popcountll(nb);
    wOut = w;
    if (w < 2) return false;
    const u64 lo = nb ^ (1ULL << (63 - __builtin_clzll(nb)));
    for (u64 s = lo & (0ULL - lo); s != 0; s = (s - lo) & lo) {
        i64 sv = fromNega(s);
        i64 p = 1 + sv;
        i64 q = (i64)n - p;
        if (p >= 3 && q >= 3 && isOddP(p) && isOddP(q)) return true;
    }
    return false;
}

static void worker(void* arg) {
    Task* t = static_cast<Task*>(arg);
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        int w = 0;
        bool ok = (t->mode == 0) ? checkZeck(n, w) : checkNega(n, w);
        if (w < 48) ++t->tot[w];
        if (!ok && w < 48) {
            ++t->fail[w];
            if (n < t->minEx[w]) t->minEx[w] = n;
        }
    }
}

static void runSystem(int mode, const char* name, u64 N, unsigned T) {
    using Clock = std::chrono::steady_clock;
    auto t0 = Clock::now();
    const u64 numEvens = (N - 6) / 2 + 1;
    std::vector<Task> tasks(T);
    for (unsigned i = 0; i < T; ++i) {
        tasks[i].mode = mode;
        tasks[i].lo = 6 + 2 * ((numEvens * i) / T);
        tasks[i].hi = 6 + 2 * (((numEvens * (i + 1)) / T) - 1);
    }
    std::vector<gb::Thread> pool;
    for (unsigned i = 0; i < T; ++i) pool.emplace_back(worker, (void*)&tasks[i]);
    for (auto& th : pool) th.join();

    u64 tot[48] = {0}, fail[48] = {0}, minEx[48];
    std::fill(minEx, minEx + 48, ~0ULL);
    u64 grandTot = 0, grandFail = 0;
    for (auto& tk : tasks) {
        for (int w = 0; w < 48; ++w) {
            tot[w] += tk.tot[w];
            fail[w] += tk.fail[w];
            if (tk.minEx[w] < minEx[w]) minEx[w] = tk.minEx[w];
        }
    }
    for (int w = 0; w < 48; ++w) { grandTot += tot[w]; grandFail += fail[w]; }
    double secs = std::chrono::duration<double>(Clock::now() - t0).count();

    std::printf("=== %s Carry-Optimal Goldbach | N = %llu | threads = %u | %.3f s ===\n",
                name, (unsigned long long)N, T, secs);
    std::printf("  evens analyzed : %llu\n", (unsigned long long)grandTot);
    std::printf("  carry-optimal  : %llu (%.5f%%)\n",
                (unsigned long long)(grandTot - grandFail), 100.0 * (grandTot - grandFail) / grandTot);
    std::printf("  exceptions     : %llu (%.5f%%)\n",
                (unsigned long long)grandFail, 100.0 * grandFail / grandTot);
    std::printf("   w |  exceptions /     total |   fail %%   | smallest exception\n");
    for (int w = 1; w < 48; ++w) {
        if (!tot[w]) continue;
        std::printf("  %2d | %11llu / %9llu | %9.5f%% | ",
                    w, (unsigned long long)fail[w], (unsigned long long)tot[w],
                    100.0 * fail[w] / tot[w]);
        if (minEx[w] != ~0ULL) std::printf("%llu\n", (unsigned long long)minEx[w]);
        else std::printf("-\n");
    }
    std::printf("  minimal sequence (w=1..):");
    for (int w = 1; w < 48 && minEx[w] != ~0ULL; ++w)
        std::printf("%s%llu", w == 1 ? " " : ", ", (unsigned long long)minEx[w]);
    std::printf("\n\n");
}

int main(int argc, char** argv) {
    u64 N = argc > 1 ? (u64)std::llround(std::strtod(argv[1], nullptr)) : 10000000ULL;
    if (N & 1) --N;
    unsigned T = argc > 2 ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (T == 0) T = 1;

    sieveOdd(N + 2);
    initFib(N);
    runSystem(0, "Zeckendorf (Fibonacci)", N, T);
    runSystem(1, "Negabinary (Base -2)", N, T);
    return 0;
}
