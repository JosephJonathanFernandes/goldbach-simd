// lemoine_prime_powers.cpp - Zero-Carry Prime-Power Lemoine: n = p + 2q^2 and n = p + 2q^3.
//
// Exact Theorems (Mod-16 / Mod-32 Obstructions for Zero-Carry Prime-Power Lemoine):
//   1. n = p + 2q^2 (p odd prime, q prime, p & 2q^2 == 0):
//      - For odd q, 2q^2 == 2 (mod 16), forcing p == 1 (mod 4) and hence n == 3 (mod 4).
//      - For q = 2, 2q^2 = 8, forcing (p & 8) == 0 and hence n mod 16 in {9, 11, 13, 15}.
//      - Therefore n == 1, 5 (mod 16) have 0 hits unconditionally, and n == 9, 13 (mod 16)
//        admit q = 2 only (0 odd-q hits).
//   2. n = p + 2q^3 (p odd prime, q prime, p & 2q^3 == 0):
//      - For odd q, 2q^3 == 2 (mod 4), forcing n == 3 (mod 4) (0 odd-q hits for n == 1 mod 4).
//      - For q = 2, 2q^3 = 16, forcing (p & 16) == 0 and hence n mod 32 >= 17.
//      - Therefore n mod 32 in {1, 5, 9, 13} have 0 hits unconditionally.
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/lemoine/lemoine_prime_powers.cpp -o build/lemoine_prime_powers
// Usage: build/lemoine_prime_powers [N=1e8] [threads]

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
static std::vector<u64> g2Q2, g2Q3;
static u64 gLim = 0;

static inline bool isOddP(u64 x) {
    if (x < 3 || !(x & 1) || x > gLim) return false;
    u64 i = x >> 1;
    return (gOdd[i >> 6] >> (i & 63)) & 1ULL;
}

struct Task {
    u64 lo, hi;
    u64 tot = 0, ok2 = 0, ok3 = 0;
    u64 mod16Tot[16] = {0}, mod16Ok2[16] = {0}, mod16Ok3[16] = {0};
    u64 firstOk2 = ~0ULL, firstOk3 = ~0ULL;
};

static void worker(void* arg) {
    Task* t = static_cast<Task*>(arg);
    u64 start = t->lo;
    if ((start & 1ULL) == 0) ++start;
    for (u64 n = start; n <= t->hi; n += 2) {
        u64 M = n - 1ULL;
        int m16 = (int)(n & 15ULL);
        ++t->tot;
        ++t->mod16Tot[m16];

        bool f2 = false;
        for (u64 v : g2Q2) {
            if (v >= n) break;
            if ((v & M) == v) {
                u64 p = n - v;
                if (isOddP(p)) {
                    f2 = true;
                    break;
                }
            }
        }
        if (f2) {
            ++t->ok2;
            ++t->mod16Ok2[m16];
            if (n < t->firstOk2) t->firstOk2 = n;
        }

        bool f3 = false;
        for (u64 v : g2Q3) {
            if (v >= n) break;
            if ((v & M) == v) {
                u64 p = n - v;
                if (isOddP(p)) {
                    f3 = true;
                    break;
                }
            }
        }
        if (f3) {
            ++t->ok3;
            ++t->mod16Ok3[m16];
            if (n < t->firstOk3) t->firstOk3 = n;
        }
    }
}

int main(int argc, char** argv) {
    u64 N = (argc > 1) ? (u64)std::strtod(argv[1], nullptr) : 100000000ULL;
    unsigned nT = (argc > 2) ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (nT < 1) nT = 1;
    if (N < 50001ULL) N = 50001ULL;

    auto t0 = std::chrono::steady_clock::now();
    gLim = N;
    gb::build_odd_bitset(gLim, gOdd);

    g2Q2.push_back(8ULL);   // q = 2
    g2Q3.push_back(16ULL);  // q = 2
    for (u64 q = 3; 2ULL * q * q <= N; q += 2) {
        if (!isOddP(q)) continue;
        u64 q2 = q * q;
        g2Q2.push_back(2ULL * q2);
        if (q <= N / (2ULL * q2)) {
            g2Q3.push_back(2ULL * q2 * q);
        }
    }
    auto t1 = std::chrono::steady_clock::now();

    // Brute-force verify Mod-16 / Mod-32 Obstruction Theorems on [11, 50001].
    u64 viol2 = 0, viol3 = 0;
    for (u64 n = 11; n <= 50001; n += 2) {
        int m16 = (int)(n & 15ULL);
        int m32 = (int)(n & 31ULL);
        for (u64 v : g2Q2) {
            if (v >= n) break;
            u64 p = n - v;
            if ((p & v) == 0 && isOddP(p)) {
                if (m16 == 1 || m16 == 5) ++viol2;
                if ((m16 == 9 || m16 == 13) && v != 8ULL) ++viol2;
            }
        }
        for (u64 v : g2Q3) {
            if (v >= n) break;
            u64 p = n - v;
            if ((p & v) == 0 && isOddP(p)) {
                if (m32 == 1 || m32 == 5 || m32 == 9 || m32 == 13) ++viol3;
                if ((n & 3ULL) == 1ULL && v != 16ULL) ++viol3;
            }
        }
    }

    std::vector<Task> tasks(nT);
    std::vector<gb::Thread> threads;
    u64 totalOdds = (N >= 11) ? ((N - 11) / 2 + 1) : 0;
    for (unsigned i = 0; i < nT; ++i) {
        u64 idx0 = (totalOdds * i) / nT;
        u64 idx1 = (i + 1 == nT) ? totalOdds : (totalOdds * (i + 1)) / nT;
        tasks[i].lo = 11 + 2 * idx0;
        tasks[i].hi = (idx1 > idx0) ? (11 + 2 * (idx1 - 1)) : 9;
        threads.emplace_back(worker, &tasks[i]);
    }
    for (auto& th : threads) th.join();
    auto t2 = std::chrono::steady_clock::now();

    u64 tot = 0, ok2 = 0, ok3 = 0, firstOk2 = ~0ULL, firstOk3 = ~0ULL;
    u64 mod16Tot[16] = {0}, mod16Ok2[16] = {0}, mod16Ok3[16] = {0};
    for (const auto& t : tasks) {
        tot += t.tot;
        ok2 += t.ok2;
        ok3 += t.ok3;
        firstOk2 = std::min(firstOk2, t.firstOk2);
        firstOk3 = std::min(firstOk3, t.firstOk3);
        for (int m = 1; m < 16; m += 2) {
            mod16Tot[m] += t.mod16Tot[m];
            mod16Ok2[m] += t.mod16Ok2[m];
            mod16Ok3[m] += t.mod16Ok3[m];
        }
    }

    std::printf("Zero-Carry Prime-Power Lemoine (N = %llu, threads = %u)\n",
                (unsigned long long)N, nT);
    std::printf("Terms: %zu prime squares (2q^2), %zu prime cubes (2q^3)\n",
                g2Q2.size(), g2Q3.size());
    std::printf("Sieve: %.2f s | Census: %.2f s | Obstruction checks [11, 50001]: viol2=%llu, viol3=%llu\n\n",
                std::chrono::duration<double>(t1 - t0).count(),
                std::chrono::duration<double>(t2 - t1).count(),
                (unsigned long long)viol2, (unsigned long long)viol3);

    std::printf("Overall odd n in [11, N] (%llu integers):\n", (unsigned long long)tot);
    std::printf("  p + 2q^2 : %10llu (%.5f%%)  [first hit = %llu]\n",
                (unsigned long long)ok2, 100.0 * (double)ok2 / (double)tot, (unsigned long long)firstOk2);
    std::printf("  p + 2q^3 : %10llu (%.5f%%)  [first hit = %llu]\n\n",
                (unsigned long long)ok3, 100.0 * (double)ok3 / (double)tot, (unsigned long long)firstOk3);

    std::printf("Breakdown by n mod 16:\n");
    std::printf("  mod16 |      total |  p+2q^2 %% |  p+2q^3 %%\n");
    for (int m = 1; m < 16; m += 2) {
        double d = (double)mod16Tot[m];
        std::printf("   %2d   | %10llu | %9.5f%% | %9.5f%%\n",
                    m, (unsigned long long)mod16Tot[m],
                    100.0 * (double)mod16Ok2[m] / d,
                    100.0 * (double)mod16Ok3[m] / d);
    }
    return (viol2 == 0 && viol3 == 0) ? 0 : 1;
}
