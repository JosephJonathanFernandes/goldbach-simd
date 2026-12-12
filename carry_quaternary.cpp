// carry_quaternary.cpp - Quaternary Carry-Optimal Goldbach (n = p1 + p2 + p3 + p4, even n >= 12)
//
// Tests Euler's e-Optimality Prediction for k-Part Carry-Optimal Goldbach:
//   Heuristic threshold w_crit^{(k)}(n) ~ (k / ln k) * ln(ln n):
//     k = 2 (Binary)    : 2 / ln 2 = 2.8854
//     k = 3 (Ternary)   : 3 / ln 3 = 2.7307  <-- MINIMUM among all integers k >= 2 (closest to e = 2.718)!
//     k = 4 (Quaternary): 4 / ln 4 = 2.8854  (ties k = 2, strictly WORSE than k = 3!)
//
// Exact characterization: sum pop(p_i) - pop(n) >= 4 + pop(n - 4) - pop(n), with equality iff
// p_i = 1 + s_i where {s1, s2, s3, s4} is a 4-way partition of the bits of M = n - 4 into non-empty parts.
//
// Build: g++ -O3 -march=native -std=c++14 -Wall -Wno-format carry_quaternary.cpp -o carry_quaternary
// Usage: carry_quaternary [N=1e7] [threads]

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
static inline bool isP(u64 x) { u64 i = x >> 1; return x >= 3 && (x & 1) && ((gP[i >> 6] >> (i & 63)) & 1ULL); }

// Fast exact check: does M = n - 4 split into 4 non-empty bit-disjoint parts s1..s4 with 1+s_i all prime?
static inline bool hasQuaternary(u64 M) {
    if (__builtin_popcountll(M) < 4) return false;
    // Enumerate s1 in increasing order (small submasks first -> fast early exit!)
    // Fix top bit of M in s4 (eliminates 4x symmetry); fix top of remaining in s3, etc.
    const u64 top4 = 1ULL << (63 - __builtin_clzll(M));
    const u64 lo4 = M ^ top4;
    for (u64 s1 = lo4 & (0ULL - lo4); s1 != 0; s1 = (s1 - lo4) & lo4) {
        if (!isP(1ULL | s1)) continue;
        u64 R1 = M ^ s1;
        if (__builtin_popcountll(R1) < 3) continue;
        // s1 < s2 in colex or fix top of R1 in s4; enumerate s2 c (R1 ^ top4)
        u64 lo3 = R1 ^ top4;
        for (u64 s2 = lo3 & (0ULL - lo3); s2 != 0; s2 = (s2 - lo3) & lo3) {
            if (s2 <= s1 || !isP(1ULL | s2)) continue;
            u64 R2 = R1 ^ s2;
            if (__builtin_popcountll(R2) < 2) continue;
            u64 lo2 = R2 ^ top4;
            for (u64 s3 = lo2 & (0ULL - lo2); s3 != 0; s3 = (s3 - lo2) & lo2) {
                if (s3 <= s2) continue;
                u64 s4 = R2 ^ s3;
                if (isP(1ULL | s3) && isP(1ULL | s4)) return true;
            }
        }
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
        const u64 M = n - 4;
        const int w = __builtin_popcountll(M);
        ++t->tot[w];
        if (!hasQuaternary(M)) {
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

    gP.assign(N / 128 + 2, ~0ULL);
    gP[0] &= ~1ULL;
    u64* B = gP.data();
    for (u64 p = 3; p * p <= N; p += 2)
        if ((B[(p >> 1) >> 6] >> ((p >> 1) & 63)) & 1ULL)
            for (u64 m = p * p; m <= N; m += 2 * p)
                B[(m >> 1) >> 6] &= ~(1ULL << ((m >> 1) & 63));

    const u64 numEvens = (N - 12) / 2 + 1;
    std::vector<Task> tasks(T);
    for (unsigned i = 0; i < T; ++i) {
        tasks[i].lo = 12 + 2 * ((numEvens * i) / T);
        tasks[i].hi = 12 + 2 * (((numEvens * (i + 1)) / T) - 1);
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

    std::printf("=== Quaternary Carry-Optimal Goldbach (p1+p2+p3+p4) | N = %llu | %.3f s (%uT) ===\n",
                (unsigned long long)N, secs, T);
    std::printf("  evens analyzed : %llu | carry-optimal : %llu (%.5f%%) | exceptions : %llu\n",
                (unsigned long long)gTot, (unsigned long long)(gTot - gFail),
                100.0 * (gTot - gFail) / gTot, (unsigned long long)gFail);
    std::printf("  w = pop(n-4) |  exceptions /     total |   fail %%   | smallest exception q_4(w)\n");
    for (int w = 1; w < 22; ++w) {
        if (!tot[w]) continue;
        std::printf("  w=%2d         | %11llu / %9llu | %9.5f%% | ",
                    w, (unsigned long long)fail[w], (unsigned long long)tot[w], 100.0 * fail[w] / tot[w]);
        if (minEx[w] != ~0ULL) std::printf("%llu\n", (unsigned long long)minEx[w]); else std::printf("-\n");
    }
    std::printf("  q_4(1..) sequence :");
    for (int w = 1; w < 32 && minEx[w] != ~0ULL; ++w)
        std::printf("%s%llu", w == 1 ? " " : ", ", (unsigned long long)minEx[w]);
    std::printf("\n");
    return 0;
}
