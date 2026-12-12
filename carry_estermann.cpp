// carry_estermann.cpp - Carry-Optimal Estermann Theorem (n = p + s, p prime, s odd squarefree)
//
// Estermann (1931) proved every sufficiently large integer is p + s (prime + squarefree).
// Under our exact submask characterization, carries_2(p, s) = v_2(n) iff p = 1 | t is prime and
// s = 1 | (M ^ t) is odd squarefree (s >= 1, or s >= 3) for some proper submask t c M = n - 2.
// Here we require proper non-empty t (so p, s >= 3, s odd squarefree).
//
// Censuses all 50,000,000 even integers in [6, 10^8] on 12 threads.
//
// Build: g++ -O3 -march=native -std=c++14 -Wall -Wno-format carry_estermann.cpp -o carry_estermann
// Usage: carry_estermann [N=1e8] [threads]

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

static std::vector<u64> gP, gSF;
static inline bool isP(u64 x)  { u64 i = x >> 1; return (gP[i >> 6]  >> (i & 63)) & 1ULL; }
static inline bool isSF(u64 x) { u64 i = x >> 1; return (gSF[i >> 6] >> (i & 63)) & 1ULL; }

struct EstTask {
    u64 lo, hi;
    u64 tot[32] = {0}, fail[32] = {0}, minEx[32];
    EstTask() { std::fill(minEx, minEx + 32, ~0ULL); }
};

static void worker(void* arg) {
    EstTask* t = static_cast<EstTask*>(arg);
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        const u64 M = n - 2;
        const int w = __builtin_popcountll(M);
        ++t->tot[w];
        bool ok = false;
        if (w >= 2) {
            const u64 lo = M ^ (1ULL << (63 - __builtin_clzll(M)));
            for (u64 s = lo & (0ULL - lo); s != 0; s = (s - lo) & lo) {
                u64 a = 1ULL | s, b = 1ULL | (M ^ s);
                if ((isP(a) && isSF(b)) || (isSF(a) && isP(b))) { ok = true; break; }
            }
        }
        if (!ok) {
            ++t->fail[w];
            if (n < t->minEx[w]) t->minEx[w] = n;
        }
    }
}

int main(int argc, char** argv) {
    using Clock = std::chrono::steady_clock;
    auto t0 = Clock::now();
    u64 N = argc > 1 ? (u64)std::llround(std::strtod(argv[1], nullptr)) : 100000000ULL;
    if (N & 1) --N;
    unsigned T = argc > 2 ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (T == 0) T = 1;

    // Sieve odd primes and odd squarefree numbers up to N
    gP.assign(N / 128 + 2, ~0ULL);
    gP[0] &= ~1ULL;
    gSF.assign(N / 128 + 2, ~0ULL);
    gSF[0] &= ~1ULL; // exclude 1 so s >= 3
    u64* BP = gP.data();
    u64* BS = gSF.data();
    for (u64 p = 3; p * p <= N; p += 2) {
        if ((BP[(p >> 1) >> 6] >> ((p >> 1) & 63)) & 1ULL) {
            for (u64 m = p * p; m <= N; m += 2 * p)
                BP[(m >> 1) >> 6] &= ~(1ULL << ((m >> 1) & 63));
            u64 p2 = p * p;
            for (u64 m = p2; m <= N; m += 2 * p2)
                BS[(m >> 1) >> 6] &= ~(1ULL << ((m >> 1) & 63));
        }
    }
    double tSieve = std::chrono::duration<double>(Clock::now() - t0).count();

    auto t1 = Clock::now();
    const u64 numEvens = (N - 6) / 2 + 1;
    std::vector<EstTask> tasks(T);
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
    double tCen = std::chrono::duration<double>(Clock::now() - t1).count();

    std::printf("=== Carry-Optimal Estermann (p + odd squarefree >= 3, carries = v_2(n)) | N = %llu ===\n",
                (unsigned long long)N);
    std::printf("  sieve %.2f s | census %.3f s (%uT) | carry-optimal : %.5f%% (%llu / %llu) | exc: %llu\n",
                tSieve, tCen, T, 100.0 * (gTot - gFail) / gTot,
                (unsigned long long)(gTot - gFail), (unsigned long long)gTot, (unsigned long long)gFail);
    std::printf("  w = pop(n-2) |  exceptions /     total |   fail %%   | smallest exception e_sf(w)\n");
    for (int w = 1; w < 15; ++w) {
        if (!tot[w]) continue;
        std::printf("  w=%2d         | %11llu / %9llu | %9.5f%% | ",
                    w, (unsigned long long)fail[w], (unsigned long long)tot[w], 100.0 * fail[w] / tot[w]);
        if (minEx[w] != ~0ULL) std::printf("%llu\n", (unsigned long long)minEx[w]); else std::printf("-\n");
    }
    std::printf("  Estermann e_sf(1..) sequence :");
    for (int w = 1; w < 32 && minEx[w] != ~0ULL; ++w)
        std::printf("%s%llu", w == 1 ? " " : ", ", (unsigned long long)minEx[w]);
    std::printf("\n");
    return 0;
}
