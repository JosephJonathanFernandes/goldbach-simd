// carry_gen_lemoine.cpp - Unified Generalized Lemoine Dichotomy Theorem (n = p + 2^m * q, p & 2^m*q == 0)
//
// Theorem (Generalized Lemoine Bit-Pair Dichotomy):
//   For any m >= 1 and odd n >= 2^{m+1} + 3, let c = (n >> m) & 3 (the 2 bits at positions m, m+1):
//     c == 0 : 100% FAIL unconditionally (neither odd q nor q = 2 fits bit-disjointly!)
//     c == 2 : succeeds iff n - 2^{m+1} is prime (ONLY q = 2 is possible; ~88% fail)
//     c == 1 : binary-weight phase transition (odd q only)
//     c == 3 : binary-weight phase transition (odd q OR q = 2 -> ~5x lower failure rate than c == 1!)
//
// Verifies this dichotomy for m = 1, 2, 3, 4 up to N = 10^7 on 12 threads and extracts b_m(w).
//
// Build: g++ -O3 -march=native -std=c++14 -Wall -Wno-format carry_gen_lemoine.cpp -o carry_gen_lemoine
// Usage: carry_gen_lemoine [N=1e7] [threads]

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

static std::vector<u64> gP;
static inline bool isOddP(u64 x) { u64 i = x >> 1; return x >= 3 && (x & 1) && ((gP[i >> 6] >> (i & 63)) & 1ULL); }

struct LemTask {
    int m;
    u64 lo, hi;
    u64 totC[4] = {0}, failC[4] = {0};
    u64 totW[32] = {0}, failW[32] = {0}, minExW[32]; // for active classes c in {1, 3}
    LemTask() { std::fill(minExW, minExW + 32, ~0ULL); }
};

static void worker(void* arg) {
    LemTask* t = static_cast<LemTask*>(arg);
    const int m = t->m;
    const u64 bitM = 1ULL << m;
    const u64 bitM1 = 1ULL << (m + 1);
    const u64 hiMask = ~((1ULL << (m + 1)) - 1ULL); // bits > m
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        const int c = (int)((n >> m) & 3ULL);
        ++t->totC[c];
        bool ok = false;
        // Case q = 2: requires bit m+1 set and n - 2^{m+1} odd prime
        if ((n & bitM1) && n > bitM1 + 2 && isOddP(n ^ bitM1)) {
            ok = true;
        } else if (n & bitM) {
            // Case odd q >= 3: t = 2^m * q has bit m set and remaining bits R c (n & hiMask) non-empty
            const u64 R = n & hiMask;
            for (u64 s = R & (0ULL - R); s != 0; s = (s - R) & R) {
                u64 tq = bitM | s;
                u64 p = n ^ tq;
                if (p >= 3 && isOddP(tq >> m) && isOddP(p)) { ok = true; break; }
            }
        }
        if (!ok) ++t->failC[c];
        if (c == 1 || c == 3) {
            int w = __builtin_popcountll(n - 1);
            ++t->totW[w];
            if (!ok) {
                ++t->failW[w];
                if (n < t->minExW[w]) t->minExW[w] = n;
            }
        }
    }
}

int main(int argc, char** argv) {
    u64 N = argc > 1 ? (u64)std::llround(std::strtod(argv[1], nullptr)) : 10000000ULL;
    if (!(N & 1)) --N;
    unsigned T = argc > 2 ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (T == 0) T = 1;

    gP.assign(N / 128 + 2, ~0ULL);
    gP[0] &= ~1ULL;
    u64* B = gP.data();
    for (u64 p = 3; p * p <= N; p += 2)
        if ((B[(p >> 1) >> 6] >> ((p >> 1) & 63)) & 1ULL)
            for (u64 m = p * p; m <= N; m += 2 * p)
                B[(m >> 1) >> 6] &= ~(1ULL << ((m >> 1) & 63));

    std::printf("=== Unified Generalized Lemoine Dichotomy (n = p + 2^m * q, p & 2^m*q == 0) | N = %llu ===\n",
                (unsigned long long)N);
    for (int m = 1; m <= 4; ++m) {
        using Clock = std::chrono::steady_clock;
        auto t0 = Clock::now();
        u64 start = (1ULL << (m + 1)) + 3;
        const u64 numOdds = (N - start) / 2 + 1;
        std::vector<LemTask> tasks(T);
        for (unsigned i = 0; i < T; ++i) {
            tasks[i].m = m;
            tasks[i].lo = start + 2 * ((numOdds * i) / T);
            tasks[i].hi = start + 2 * (((numOdds * (i + 1)) / T) - 1);
        }
        std::vector<gb::Thread> pool;
        for (unsigned i = 0; i < T; ++i) pool.emplace_back(worker, (void*)&tasks[i]);
        for (auto& th : pool) th.join();

        u64 totC[4] = {0}, failC[4] = {0}, totW[32] = {0}, failW[32] = {0}, minExW[32];
        std::fill(minExW, minExW + 32, ~0ULL);
        for (auto& tk : tasks) {
            for (int c = 0; c < 4; ++c) { totC[c] += tk.totC[c]; failC[c] += tk.failC[c]; }
            for (int w = 0; w < 32; ++w) {
                totW[w] += tk.totW[w]; failW[w] += tk.failW[w];
                if (tk.minExW[w] < minExW[w]) minExW[w] = tk.minExW[w];
            }
        }
        int wCrit = 1;
        for (int w = 1; w < 24; ++w) if (failW[w] > 0) wCrit = w + 1;
        double secs = std::chrono::duration<double>(Clock::now() - t0).count();
        std::printf("  m = %d (2^m=%2u) | %.2f s | fail%% by bits(m,m+1): c=0:%6.2f%% c=2:%5.2f%% c=1:%5.3f%% c=3:%5.3f%% | active w_crit=%d\n",
                    m, 1u << m, secs,
                    100.0 * failC[0] / totC[0], 100.0 * failC[2] / totC[2],
                    100.0 * failC[1] / totC[1], 100.0 * failC[3] / totC[3], wCrit);
        std::printf("    b_%d(2..) :", m);
        int printed = 0;
        for (int w = 2; w < wCrit && minExW[w] != ~0ULL; ++w) {
            std::printf("%s%llu", printed++ ? ", " : " ", (unsigned long long)minExW[w]);
        }
        std::printf("\n");
    }
    return 0;
}
