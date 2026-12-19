// carry_prime_ap3.cpp - Carry-Optimal 3-Term Arithmetic Progressions of Primes
//                       (p_1 + p_3 = 2 * p_2 with (p_1 - 1) & (p_3 - 1) == 0).
//
// Exact Theorem (Mod-4 & Mod-8 Law for Carry-Optimal 3-APs of Primes):
//   For any odd prime midpoint p_2 >= 5, M = 2 * (p_2 - 1) has bit 1 clear (M == 0 mod 4).
//   Hence EVERY carry-optimal 3-AP (p_1, p_2, p_3) satisfies:
//     1. p_1 == p_3 == 1 (mod 4) unconditionally.
//     2. If p_2 == 1 (mod 4), then p_1 == p_3 == 1 (mod 8) and 4 | (p_2 - p_1).
//     3. If p_2 == 3 (mod 4), then {p_1, p_3} == {1, 5} (mod 8) and (p_2 - p_1) == 2 (mod 4).
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Wno-format -Iinclude research/variants/carry_prime_ap3.cpp -o build/carry_prime_ap3
// Usage: build/carry_prime_ap3 [P_max=5e7] [threads]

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

static std::vector<u64> gOdd;
static u64 gLim = 0;

static inline bool isOddP(u64 x) {
    if (x < 3 || !(x & 1) || x > gLim) return false;
    u64 i = x >> 1;
    return (gOdd[i >> 6] >> (i & 63)) & 1ULL;
}

struct Task {
    u64 lo, hi;
    u64 totP = 0, okAP3 = 0;
    u64 totMod4[4] = {0}, okMod4[4] = {0};
    u64 totW[32] = {0}, okW[32] = {0};
    u64 minFailW[32];
    u64 firstHit = ~0ULL;
    u64 modLawViol = 0;
    Task() {
        for (int i = 0; i < 32; ++i) minFailW[i] = ~0ULL;
    }
};

static void worker(void* arg) {
    Task* t = static_cast<Task*>(arg);
    for (u64 p2 = t->lo; p2 <= t->hi; p2 += 2) {
        if (!isOddP(p2)) continue;
        u64 M = 2ULL * (p2 - 1ULL);
        int w = __builtin_popcountll(M);  // == popcount(p2) - 1
        int m4 = (int)(p2 & 3ULL);
        ++t->totP;
        ++t->totMod4[m4];
        ++t->totW[w];

        bool ok = false;
        if ((M & (M - 1)) != 0) {
            u64 msb = 1ULL << (63 - __builtin_clzll(M));
            u64 Mlo = M ^ msb;
            for (u64 s = Mlo; s; s = (s - 1) & Mlo) {
                u64 p1 = 1ULL | s;
                if (!isOddP(p1)) continue;
                u64 p3 = 1ULL | (M ^ s);
                if (!isOddP(p3)) continue;
                ok = true;
                // Verify Mod-4 & Mod-8 law on the witness.
                if ((p1 & 3ULL) != 1ULL || (p3 & 3ULL) != 1ULL) ++t->modLawViol;
                if (m4 == 1 && (((p1 & 7ULL) != 1ULL) || ((p3 & 7ULL) != 1ULL))) ++t->modLawViol;
                if (m4 == 3 && (((p1 & 7ULL) + (p3 & 7ULL)) != 6ULL)) ++t->modLawViol;
                break;
            }
        }
        if (ok) {
            ++t->okAP3;
            ++t->okMod4[m4];
            ++t->okW[w];
            if (p2 < t->firstHit) t->firstHit = p2;
        } else {
            if (p2 < t->minFailW[w]) t->minFailW[w] = p2;
        }
    }
}

int main(int argc, char** argv) {
    u64 Pmax = (argc > 1) ? (u64)std::strtod(argv[1], nullptr) : 50000000ULL;
    unsigned nT = (argc > 2) ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (nT < 1) nT = 1;
    if (Pmax < 10000ULL) Pmax = 10000ULL;

    auto t0 = std::chrono::steady_clock::now();
    gLim = 2ULL * Pmax;
    gb::build_odd_bitset(gLim, gOdd);
    auto t1 = std::chrono::steady_clock::now();

    std::vector<Task> tasks(nT);
    std::vector<gb::Thread> threads;
    u64 totalOdds = (Pmax >= 3) ? ((Pmax - 3) / 2 + 1) : 0;
    for (unsigned i = 0; i < nT; ++i) {
        u64 idx0 = (totalOdds * i) / nT;
        u64 idx1 = (i + 1 == nT) ? totalOdds : (totalOdds * (i + 1)) / nT;
        tasks[i].lo = 3 + 2 * idx0;
        tasks[i].hi = (idx1 > idx0) ? (3 + 2 * (idx1 - 1)) : 1;
        threads.emplace_back(worker, &tasks[i]);
    }
    for (auto& th : threads) th.join();
    auto t2 = std::chrono::steady_clock::now();

    u64 totP = 0, okAP3 = 0, firstHit = ~0ULL, modLawViol = 0;
    u64 totMod4[4] = {0}, okMod4[4] = {0};
    u64 totW[32] = {0}, okW[32] = {0}, minFailW[32];
    for (int i = 0; i < 32; ++i) minFailW[i] = ~0ULL;
    for (const auto& t : tasks) {
        totP += t.totP;
        okAP3 += t.okAP3;
        firstHit = std::min(firstHit, t.firstHit);
        modLawViol += t.modLawViol;
        for (int m : {1, 3}) {
            totMod4[m] += t.totMod4[m];
            okMod4[m] += t.okMod4[m];
        }
        for (int w = 0; w < 32; ++w) {
            totW[w] += t.totW[w];
            okW[w] += t.okW[w];
            if (t.minFailW[w] < minFailW[w]) minFailW[w] = t.minFailW[w];
        }
    }

    std::printf("Carry-Optimal 3-Term Prime APs (p_2 <= %llu, 2*p_2 <= %llu, threads = %u)\n",
                (unsigned long long)Pmax, (unsigned long long)(2 * Pmax), nT);
    std::printf("Sieve: %.2f s | Census: %.2f s | Mod-4/Mod-8 law violations: %llu\n\n",
                std::chrono::duration<double>(t1 - t0).count(),
                std::chrono::duration<double>(t2 - t1).count(),
                (unsigned long long)modLawViol);
    std::printf("Odd primes p_2 <= P_max: %llu / %llu (%.5f%%) are carry-optimal 3-AP midpoints [first = %llu]\n",
                (unsigned long long)okAP3, (unsigned long long)totP,
                100.0 * (double)okAP3 / (double)totP, (unsigned long long)firstHit);
    std::printf("  p_2 == 1 (mod 4): %llu / %llu (%.5f%%)\n",
                (unsigned long long)okMod4[1], (unsigned long long)totMod4[1],
                100.0 * (double)okMod4[1] / (double)totMod4[1]);
    std::printf("  p_2 == 3 (mod 4): %llu / %llu (%.5f%%)\n\n",
                (unsigned long long)okMod4[3], (unsigned long long)totMod4[3],
                100.0 * (double)okMod4[3] / (double)totMod4[3]);

    std::printf("Breakdown by w = popcount(p_2) - 1:\n");
    std::printf("  w |     total |   failing |   fail%%  |    p_min(w)\n");
    for (int w = 1; w <= 24; ++w) {
        if (!totW[w]) continue;
        u64 fail = totW[w] - okW[w];
        if (fail) {
            std::printf(" %2d | %9llu | %9llu | %7.4f%% | %11llu\n",
                        w, (unsigned long long)totW[w], (unsigned long long)fail,
                        100.0 * (double)fail / (double)totW[w], (unsigned long long)minFailW[w]);
        } else {
            std::printf(" %2d | %9llu |         0 |  0.0000%% |      (none)\n",
                        w, (unsigned long long)totW[w]);
        }
    }
    return (modLawViol == 0) ? 0 : 1;
}
