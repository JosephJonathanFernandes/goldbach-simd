// carry_position_spectrum.cpp - Bitwise-AND Law for Delta_c = 1 &
//                               Smallest Borrow-Bit Position j_min(n) Spectrum.
//
// Exact Theorem (Bitwise-AND Law for Delta_c = 1):
//   An odd prime pair (p, q) with p + q = n (M = n - 2) satisfies Delta_c(p, q) == 1
//   IF AND ONLY IF there exists a unique bit position j >= 1 such that:
//     1. (p & q) == (1ULL | (1ULL << j))      (exact single shared bit above bit 0),
//     2. bit (j + 1) of M is 1 and bit j of M is 0 (a "10" transition in M),
//     3. ((p - 1 - 2^j) & (q - 1 - 2^j)) == 0 and bit (j + 1) is clear in both p-1, q-1.
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/carry/carry_position_spectrum.cpp -o build/carry_position_spectrum
// Usage: build/carry_position_spectrum [N=1e8] [threads]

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

static inline bool hasDelta0(u64 M) {
    if ((M & (M - 1ULL)) == 0) return false;
    u64 msb = 1ULL << (63 - __builtin_clzll(M));
    u64 Mlo = M ^ msb;
    for (u64 s = Mlo; s; s = (s - 1ULL) & Mlo) {
        if (isOddP(1ULL | s) && isOddP(1ULL | (M ^ s))) return true;
    }
    return false;
}

// Return smallest j >= 1 yielding a Delta_c = 1 prime pair, or 0 if none exists.
static inline int smallestDelta1J(u64 M) {
    u64 T = (M >> 1) & ~M & ~1ULL;  // bit j >= 1 set iff M_{j+1}=1, M_j=0
    while (T) {
        int j = __builtin_ctzll(T);
        T &= T - 1ULL;
        u64 B = 1ULL << j;
        u64 R = M ^ (1ULL << (j + 1));
        if (R == 0) {
            if (isOddP(1ULL | B)) return j;
            continue;
        }
        u64 msbR = 1ULL << (63 - __builtin_clzll(R));
        u64 Rlo = R ^ msbR;
        u64 s = Rlo;
        for (;;) {
            if (isOddP(1ULL | B | s) && isOddP(1ULL | B | (R ^ s))) return j;
            if (s == 0) break;
            s = (s - 1ULL) & Rlo;
        }
    }
    return 0;
}

struct Task {
    u64 lo, hi;
    u64 cntD1 = 0;
    u64 jHist[32] = {0};
    u64 mod8D1[8] = {0}, mod8J1[8] = {0};
    std::vector<std::pair<u64, int>> first10;
};

static void worker(void* arg) {
    Task* t = static_cast<Task*>(arg);
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        u64 M = n - 2ULL;
        if (hasDelta0(M)) continue;
        int j = smallestDelta1J(M);
        if (j > 0) {
            ++t->cntD1;
            if (j < 32) ++t->jHist[j];
            int m8 = (int)(n & 7ULL);
            ++t->mod8D1[m8];
            if (j == 1) ++t->mod8J1[m8];
            if (t->first10.size() < 10) t->first10.push_back({n, j});
        }
    }
}

int main(int argc, char** argv) {
    u64 N = (argc > 1) ? (u64)std::strtod(argv[1], nullptr) : 100000000ULL;
    unsigned nT = (argc > 2) ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (nT < 1) nT = 1;
    if (N < 20000ULL) N = 20000ULL;

    auto t0 = std::chrono::steady_clock::now();
    gLim = N;
    gb::build_odd_bitset(gLim, gOdd);
    auto t1 = std::chrono::steady_clock::now();

    // Brute-force verify Bitwise-AND Law for Delta_c == 1 on [6, 20000].
    u64 viol = 0, checkedD1Pairs = 0;
    for (u64 n = 6; n <= 20000; n += 2) {
        u64 M = n - 2ULL;
        int w = __builtin_popcountll(M);
        for (u64 p = 3; p <= n / 2; p += 2) {
            u64 q = n - p;
            if (!isOddP(p) || !isOddP(q)) continue;
            int delta = __builtin_popcountll(p - 1) + __builtin_popcountll(q - 1) - w;
            bool isD1ByDelta = (delta == 1);
            u64 pq = p & q;
            u64 highShared = pq & ~1ULL;
            bool isD1ByAnd = false;
            if (highShared != 0 && (highShared & (highShared - 1ULL)) == 0) {
                int j = __builtin_ctzll(highShared);
                u64 bj = 1ULL << j;
                u64 bj1 = 1ULL << (j + 1);
                if (((M & bj1) != 0) && ((M & bj) == 0) &&
                    (((p - 1) & bj1) == 0) && (((q - 1) & bj1) == 0) &&
                    (((p - 1 - bj) & (q - 1 - bj)) == 0)) {
                    isD1ByAnd = true;
                }
            }
            if (isD1ByDelta != isD1ByAnd) ++viol;
            if (isD1ByDelta) ++checkedD1Pairs;
        }
    }

    std::vector<Task> tasks(nT);
    std::vector<gb::Thread> threads;
    u64 totalEvens = (N >= 6) ? ((N - 6) / 2 + 1) : 0;
    for (unsigned i = 0; i < nT; ++i) {
        u64 idx0 = (totalEvens * i) / nT;
        u64 idx1 = (i + 1 == nT) ? totalEvens : (totalEvens * (i + 1)) / nT;
        tasks[i].lo = 6 + 2 * idx0;
        tasks[i].hi = (idx1 > idx0) ? (6 + 2 * (idx1 - 1)) : 4;
        threads.emplace_back(worker, &tasks[i]);
    }
    for (auto& th : threads) th.join();
    auto t2 = std::chrono::steady_clock::now();

    u64 cntD1 = 0, jHist[32] = {0}, mod8D1[8] = {0}, mod8J1[8] = {0};
    std::vector<std::pair<u64, int>> first10;
    for (const auto& t : tasks) {
        cntD1 += t.cntD1;
        for (int j = 0; j < 32; ++j) jHist[j] += t.jHist[j];
        for (int m = 0; m < 8; m += 2) {
            mod8D1[m] += t.mod8D1[m];
            mod8J1[m] += t.mod8J1[m];
        }
        for (const auto& pr : t.first10) first10.push_back(pr);
    }
    std::sort(first10.begin(), first10.end());

    std::printf("Carry-Position Spectrum (Delta_c*(n) = 1, N = %llu, threads = %u)\n",
                (unsigned long long)N, nT);
    std::printf("Sieve: %.2f s | Census: %.2f s | Bitwise-AND Law [6, 20000]: %llu pairs, %llu violations\n\n",
                std::chrono::duration<double>(t1 - t0).count(),
                std::chrono::duration<double>(t2 - t1).count(),
                (unsigned long long)checkedD1Pairs, (unsigned long long)viol);

    std::printf("Total Delta_c*(n) = 1 in [6, N]: %llu\n\n", (unsigned long long)cntD1);
    std::printf("First 10 (n, j_min(n)): ");
    for (size_t i = 0; i < first10.size() && i < 10; ++i) {
        std::printf("(%llu,%d)%s", (unsigned long long)first10[i].first, first10[i].second,
                    (i + 1 < first10.size() && i + 1 < 10) ? ", " : "\n");
    }

    std::printf("\nBreakdown by n mod 8:\n");
    for (int m = 0; m < 8; m += 2) {
        std::printf("  n == %d (mod 8): %9llu  (j_min = 1 share: %9llu = %.2f%%)\n",
                    m, (unsigned long long)mod8D1[m], (unsigned long long)mod8J1[m],
                    mod8D1[m] ? 100.0 * (double)mod8J1[m] / (double)mod8D1[m] : 0.0);
    }

    std::printf("\nDistribution of smallest borrow-bit position j_min(n):\n");
    for (int j = 1; j <= 26; ++j) {
        if (!jHist[j]) continue;
        std::printf("  j_min = %2d : %9llu (%.4f%%)\n",
                    j, (unsigned long long)jHist[j], 100.0 * (double)jHist[j] / (double)cntD1);
    }
    return (viol == 0) ? 0 : 1;
}
