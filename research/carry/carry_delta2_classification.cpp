// carry_delta2_classification.cpp - Exact 3-Type Classification Theorem for Delta_c = 2,
//                                   Power-of-Two Carry-Rigidity Theorem, and
//                                   a^(3)(w) Census to N = 10^8.
//
// For even n >= 6, M = n - 2, w = popcount(M):
//   Delta_c(p, q) = carries(p - 1, q - 1) = pop(p - 1) + pop(q - 1) - pop(M).
//
// Exact Theorem (3-Type Classification of Delta_c = 2):
//   Delta_c(p, q) = 2 iff one of three disjoint carry configurations occurs in A + B = M:
//     - Type I   (two disjoint "10" transitions at 1 <= j1 < j2, j2 >= j1 + 2):
//                B = 2^j1 | 2^j2, R = M ^ 2^(j1+1) ^ 2^(j2+1), s subseteq R.
//     - Type IIa (length-2 propagate chain "100" at j >= 1):
//                B = 2^j, R = M ^ 2^(j+2), asymmetric 2^(j+1) in one summand, s subseteq R.
//     - Type IIb (length-2 double-generate chain "110" at j >= 1):
//                B = 2^j | 2^(j+1), R = M ^ 2^(j+2) ^ 2^(j+1), s subseteq R.
//
// Exact Theorem (Power-of-Two Carry-Rigidity):
//   - For n = 2^k (k >= 3): EVERY Goldbach partition (p, q) has Delta_c(p, q) = 0.
//   - For n = 2^k + 2 (k >= 3): EVERY Goldbach partition has Delta_c(p, q) = k - v_2(p - 1).
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/carry/carry_delta2_classification.cpp -o build/carry_delta2_classification
// Usage: build/carry_delta2_classification [N=1e8] [threads]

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

static inline bool checkSym(u64 B, u64 R) {
    u64 base = 1ULL | B;
    if (R == 0) return isOddP(base);
    u64 msbR = 1ULL << (63 - __builtin_clzll(R));
    u64 Rlo = R ^ msbR;
    u64 s = Rlo;
    for (;;) {
        if (isOddP(base | s) && isOddP(base | (R ^ s))) return true;
        if (s == 0) break;
        s = (s - 1ULL) & Rlo;
    }
    return false;
}

static inline bool checkAsym(u64 baseA, u64 baseB, u64 R) {
    u64 s = R;
    for (;;) {
        if (isOddP(baseA | s) && isOddP(baseB | (R ^ s))) return true;
        if (s == 0) break;
        s = (s - 1ULL) & R;
    }
    return false;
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

static inline bool hasDelta1(u64 M) {
    u64 T = (M >> 1) & ~M & ~1ULL;
    while (T) {
        int j = __builtin_ctzll(T);
        T &= T - 1ULL;
        if (checkSym(1ULL << j, M ^ (1ULL << (j + 1)))) return true;
    }
    return false;
}

static inline bool hasDelta2(u64 M) {
    // Type I: two disjoint "10" transitions at 1 <= j1 < j2, j2 >= j1 + 2.
    u64 T = (M >> 1) & ~M & ~1ULL;
    u64 T1 = T;
    while (T1) {
        int j1 = __builtin_ctzll(T1);
        T1 &= T1 - 1ULL;
        u64 T2 = T1;
        while (T2) {
            int j2 = __builtin_ctzll(T2);
            T2 &= T2 - 1ULL;
            if (j2 < j1 + 2) continue;
            u64 B = (1ULL << j1) | (1ULL << j2);
            u64 R = M ^ (1ULL << (j1 + 1)) ^ (1ULL << (j2 + 1));
            if (checkSym(B, R)) return true;
        }
    }
    // Type IIa: length-2 propagate chain "100" at j >= 1.
    u64 T2a = (M >> 2) & ~(M >> 1) & ~M & ~1ULL;
    while (T2a) {
        int j = __builtin_ctzll(T2a);
        T2a &= T2a - 1ULL;
        u64 bj = 1ULL << j;
        u64 bj1 = 1ULL << (j + 1);
        u64 bj2 = 1ULL << (j + 2);
        if (checkAsym(1ULL | bj | bj1, 1ULL | bj, M ^ bj2)) return true;
    }
    // Type IIb: length-2 double-generate chain "110" at j >= 1.
    u64 T2b = (M >> 2) & (M >> 1) & ~M & ~1ULL;
    while (T2b) {
        int j = __builtin_ctzll(T2b);
        T2b &= T2b - 1ULL;
        u64 B = (1ULL << j) | (1ULL << (j + 1));
        u64 R = M ^ (1ULL << (j + 2)) ^ (1ULL << (j + 1));
        if (checkSym(B, R)) return true;
    }
    return false;
}

struct Task {
    u64 lo, hi;
    u64 cnt0 = 0, cnt1 = 0, cnt2 = 0, cnt3p = 0;
    u64 totW[32] = {0}, d2W[32] = {0}, d3pW[32] = {0};
    u64 minD3W[32];
    u64 maxD3 = 0;
    std::vector<u64> firstD3;
    Task() {
        for (int i = 0; i < 32; ++i) minD3W[i] = ~0ULL;
    }
};

static void worker(void* arg) {
    Task* t = static_cast<Task*>(arg);
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        u64 M = n - 2ULL;
        int w = __builtin_popcountll(M);
        ++t->totW[w];
        if (hasDelta0(M)) {
            ++t->cnt0;
        } else if (hasDelta1(M)) {
            ++t->cnt1;
        } else if (hasDelta2(M)) {
            ++t->cnt2;
            ++t->d2W[w];
        } else {
            ++t->cnt3p;
            ++t->d3pW[w];
            if (n < t->minD3W[w]) t->minD3W[w] = n;
            if (n > t->maxD3) t->maxD3 = n;
            if (t->firstD3.size() < 20) t->firstD3.push_back(n);
        }
    }
}

int main(int argc, char** argv) {
    u64 N = (argc > 1) ? (u64)std::strtod(argv[1], nullptr) : 100000000ULL;
    unsigned nT = (argc > 2) ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (nT < 1) nT = 1;
    if (N < 65538ULL) N = 65538ULL;

    auto t0 = std::chrono::steady_clock::now();
    gLim = N;
    gb::build_odd_bitset(gLim, gOdd);
    auto t1 = std::chrono::steady_clock::now();

    // 1. Brute-force verify 3-type classification of Delta_c == 2 on [6, 20000].
    u64 d2Mismatches = 0;
    for (u64 n = 6; n <= 20000; n += 2) {
        u64 M = n - 2ULL;
        int w = __builtin_popcountll(M);
        int minD = 999;
        for (u64 p = 3; p <= n / 2; p += 2) {
            if (isOddP(p) && isOddP(n - p)) {
                int d = __builtin_popcountll(p - 1) + __builtin_popcountll(n - p - 1) - w;
                if (d < minD) minD = d;
            }
        }
        int bruteC = (minD >= 3) ? 3 : minD;
        int fastC = hasDelta0(M) ? 0 : (hasDelta1(M) ? 1 : (hasDelta2(M) ? 2 : 3));
        if (fastC != bruteC) ++d2Mismatches;
    }

    // 2. Verify Power-of-Two Carry-Rigidity Theorem.
    u64 pow2Viol = 0, pow2Pairs = 0;
    for (int k = 3; k <= 16; ++k) {
        u64 n = 1ULL << k;
        int w = k - 1;
        for (u64 p = 3; p <= n / 2; p += 2) {
            if (isOddP(p) && isOddP(n - p)) {
                ++pow2Pairs;
                int d = __builtin_popcountll(p - 1) + __builtin_popcountll(n - p - 1) - w;
                if (d != 0) ++pow2Viol;
            }
        }
    }
    u64 pow2p2Viol = 0, pow2p2Pairs = 0;
    for (int k = 3; k <= 14; ++k) {
        u64 n = (1ULL << k) + 2ULL;
        for (u64 p = 3; p <= n / 2; p += 2) {
            if (isOddP(p) && isOddP(n - p)) {
                ++pow2p2Pairs;
                int d = __builtin_popcountll(p - 1) + __builtin_popcountll(n - p - 1) - 1;
                int expected = k - __builtin_ctzll(p - 1);
                if (d != expected) ++pow2p2Viol;
            }
        }
    }

    // 3. Multithreaded census over [6, N].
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

    u64 cnt0 = 0, cnt1 = 0, cnt2 = 0, cnt3p = 0, maxD3 = 0;
    u64 totW[32] = {0}, d2W[32] = {0}, d3pW[32] = {0}, minD3W[32];
    for (int i = 0; i < 32; ++i) minD3W[i] = ~0ULL;
    std::vector<u64> firstD3;
    for (const auto& t : tasks) {
        cnt0 += t.cnt0; cnt1 += t.cnt1; cnt2 += t.cnt2; cnt3p += t.cnt3p;
        maxD3 = std::max<u64>(maxD3, t.maxD3);
        for (int w = 0; w < 32; ++w) {
            totW[w] += t.totW[w];
            d2W[w] += t.d2W[w];
            d3pW[w] += t.d3pW[w];
            minD3W[w] = std::min<u64>(minD3W[w], t.minD3W[w]);
        }
        for (u64 v : t.firstD3) firstD3.push_back(v);
    }
    std::sort(firstD3.begin(), firstD3.end());

    std::printf("Delta_c = 2 3-Type Classification & Power-of-Two Rigidity (N = %llu, threads = %u)\n",
                (unsigned long long)N, nT);
    std::printf("Sieve: %.2f s | Census: %.2f s | Delta<=2 mismatches [6,20000]: %llu\n",
                std::chrono::duration<double>(t1 - t0).count(),
                std::chrono::duration<double>(t2 - t1).count(),
                (unsigned long long)d2Mismatches);
    std::printf("Rigidity: 2^k (k=3..16) %llu pairs, viol=%llu | 2^k+2 (k=3..14) %llu pairs, viol=%llu\n\n",
                (unsigned long long)pow2Pairs, (unsigned long long)pow2Viol,
                (unsigned long long)pow2p2Pairs, (unsigned long long)pow2p2Viol);

    std::printf("Delta_c*(n) = 0  : %11llu / %llu (%.5f%%)\n",
                (unsigned long long)cnt0, (unsigned long long)totalEvens, 100.0 * (double)cnt0 / (double)totalEvens);
    std::printf("Delta_c*(n) = 1  : %11llu / %llu (%.5f%%)\n",
                (unsigned long long)cnt1, (unsigned long long)totalEvens, 100.0 * (double)cnt1 / (double)totalEvens);
    std::printf("Delta_c*(n) = 2  : %11llu / %llu (%.5f%%)\n",
                (unsigned long long)cnt2, (unsigned long long)totalEvens, 100.0 * (double)cnt2 / (double)totalEvens);
    std::printf("Delta_c*(n) >= 3 : %11llu / %llu (%.5f%%)  [max n = %llu]\n\n",
                (unsigned long long)cnt3p, (unsigned long long)totalEvens, 100.0 * (double)cnt3p / (double)totalEvens,
                (unsigned long long)maxD3);

    std::printf("First 15 even n with Delta_c*(n) >= 3:\n  ");
    for (size_t i = 0; i < firstD3.size() && i < 15; ++i) {
        std::printf("%llu%s", (unsigned long long)firstD3[i], (i + 1 < firstD3.size() && i + 1 < 15) ? ", " : "\n");
    }

    std::printf("\nBy weight w = popcount(n - 2):\n");
    std::printf("  w |       total |    Delta=2 |   Delta>=3 |      a^(3)(w)\n");
    for (int w = 1; w <= 14; ++w) {
        if (!totW[w]) continue;
        if (d3pW[w]) {
            std::printf(" %2d | %11llu | %10llu | %10llu | %13llu\n",
                        w, (unsigned long long)totW[w], (unsigned long long)d2W[w],
                        (unsigned long long)d3pW[w], (unsigned long long)minD3W[w]);
        } else {
            std::printf(" %2d | %11llu | %10llu |          0 |        (none)\n",
                        w, (unsigned long long)totW[w], (unsigned long long)d2W[w]);
        }
    }
    return (d2Mismatches == 0 && pow2Viol == 0 && pow2p2Viol == 0) ? 0 : 1;
}
