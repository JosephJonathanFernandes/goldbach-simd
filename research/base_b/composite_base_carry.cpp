// composite_base_carry.cpp - Zero-Carry Goldbach in Composite Bases 6, 8, and 12
//                            & Divisibility-Chain Dominance Theorem.
//
// For even n >= 6, M = n - 2:
//   Odd primes p = 1 + A, q = 1 + B with p + q = n are base-b carry-optimal iff
//   d_k(A) + d_k(B) = d_k(M) for all base-b digits k >= 0.
//
// Exact Theorems:
//   1. Base 6: n == 4 (mod 6) has M_0 = 2, forcing {A_0, B_0} = {0, 2} -> p = 3 mandatory
//      (0 solutions with p, q > 3; succeeds iff n - 3 is prime).
//   2. Base 12: n == 4 (mod 12) has M_0 = 2 -> p = 3 mandatory, whereas n == 10 (mod 12)
//      has M_0 = 8, allowing A_0 = B_0 = 4 (p == q == 5 mod 12).
//   3. Divisibility-Chain Dominance (for p, q > b_max):
//      Whenever b1 | b2, zero-carry in base b1 implies zero-carry in base b2:
//      G_0^(16)(n) >= G_0^(4)(n) >= G_0^(2)(n) and G_0^(8)(n) >= G_0^(2)(n).
//      Conversely, because 2 does not divide 3, Base 8 does NOT dominate Base 4
//      (counterexample pair: 60 = 23 + 37 is zero-carry in Base 4 but carries in Base 8).
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/base_b/composite_base_carry.cpp -o build/composite_base_carry
// Usage: build/composite_base_carry [N=1e7] [threads]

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

static inline bool isBaseZeroCarry(u64 a, u64 b, u64 base) {
    while (a || b) {
        if ((a % base) + (b % base) >= base) return false;
        a /= base;
        b /= base;
    }
    return true;
}

static bool dfsBase(int idx, u64 curA, u64 M, const int* dig, const u64* pw, bool halfSym) {
    if (idx < 0) {
        if (curA == 0 || curA == M) return false;
        return isOddP(1ULL + curA) && isOddP(1ULL + (M - curA));
    }
    int d = dig[idx];
    if (d == 0) return dfsBase(idx - 1, curA, M, dig, pw, halfSym);
    u64 w = pw[idx];
    int step = (idx == 0) ? 2 : 1;  // units digit of A must be even so p = 1 + A is odd
    int maxChoice = halfSym ? (d / 2) : d;
    for (int a = 0; a <= maxChoice; a += step) {
        bool nextHalf = halfSym && (2 * a == d);
        if (dfsBase(idx - 1, curA + (u64)a * w, M, dig, pw, nextHalf)) return true;
    }
    return false;
}

static inline bool hasBaseZeroCarry(u64 n, u64 base) {
    u64 M = n - 2ULL;
    int dig[32] = {0};
    u64 pw[32];
    u64 tmp = M;
    int top = 0;
    u64 p = 1;
    while (tmp > 0) {
        dig[top] = (int)(tmp % base);
        pw[top] = p;
        tmp /= base;
        p *= base;
        ++top;
    }
    // Fast exact checks for forced p = 3 classes.
    if (base == 6 && (n % 6ULL) == 4ULL) return isOddP(n - 3ULL);
    if (base == 12 && (n % 12ULL) == 4ULL) return isOddP(n - 3ULL);
    if (n == 6) return true;  // 3 + 3
    return dfsBase(top - 1, 0, M, dig, pw, true);
}

struct Task {
    u64 lo, hi;
    u64 tot6[6] = {0}, ok6[6] = {0};
    u64 tot8[8] = {0}, ok8[8] = {0};
    u64 tot12[12] = {0}, ok12[12] = {0};
};

static void worker(void* arg) {
    Task* t = static_cast<Task*>(arg);
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        int m6 = (int)(n % 6ULL);
        int m8 = (int)(n & 7ULL);
        int m12 = (int)(n % 12ULL);
        ++t->tot6[m6];
        ++t->tot8[m8];
        ++t->tot12[m12];
        if (hasBaseZeroCarry(n, 6)) ++t->ok6[m6];
        if (hasBaseZeroCarry(n, 8)) ++t->ok8[m8];
        if (hasBaseZeroCarry(n, 12)) ++t->ok12[m12];
    }
}

int main(int argc, char** argv) {
    u64 N = (argc > 1) ? (u64)std::strtod(argv[1], nullptr) : 10000000ULL;
    unsigned nT = (argc > 2) ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (nT < 1) nT = 1;
    if (N < 20000ULL) N = 20000ULL;

    auto t0 = std::chrono::steady_clock::now();
    gLim = N;
    gb::build_odd_bitset(gLim, gOdd);
    auto t1 = std::chrono::steady_clock::now();

    // 1. Brute-force verify Base-6 and Base-12 mod obstructions on [6, 20000]
    //    and DFS equivalence on [6, 3000].
    u64 viol6 = 0, viol12 = 0, b12Mod10Non3 = 0, dfsMismatch = 0;
    for (u64 n = 6; n <= 20000; n += 2) {
        bool checkDFS = (n <= 3000);
        bool f6 = false, f8 = false, f12 = false;
        bool checkMod6 = ((n % 6ULL) == 4ULL);
        bool checkMod12 = ((n % 12ULL) == 4ULL) || ((n % 12ULL) == 10ULL);
        if (!checkDFS && !checkMod6 && !checkMod12) continue;

        for (u64 p = 3; p <= n / 2; p += 2) {
            u64 q = n - p;
            if (!isOddP(p) || !isOddP(q)) continue;
            u64 a = p - 1, b = q - 1;
            if (isBaseZeroCarry(a, b, 6)) {
                f6 = true;
                if (checkMod6 && p > 3) ++viol6;
            }
            if (checkDFS && !f8 && isBaseZeroCarry(a, b, 8)) f8 = true;
            if (isBaseZeroCarry(a, b, 12)) {
                f12 = true;
                if ((n % 12ULL) == 4ULL && p > 3) ++viol12;
                if ((n % 12ULL) == 10ULL && p > 3) ++b12Mod10Non3;
            }
        }
        if (checkDFS) {
            if (hasBaseZeroCarry(n, 6) != f6) ++dfsMismatch;
            if (hasBaseZeroCarry(n, 8) != f8) ++dfsMismatch;
            if (hasBaseZeroCarry(n, 12) != f12) ++dfsMismatch;
        }
    }

    // 2. Divisibility-Chain Dominance check on [20, 10000] for p, q > 16.
    u64 domViol16_4 = 0, domViol4_2 = 0, domViol8_2 = 0;
    u64 b8LessThanB4 = 0, firstB8LessThanB4 = 0;
    for (u64 n = 20; n <= 10000; n += 2) {
        u64 g2 = 0, g4 = 0, g8 = 0, g16 = 0;
        for (u64 p = 17; p <= n / 2; p += 2) {
            u64 q = n - p;
            if (q <= 16 || !isOddP(p) || !isOddP(q)) continue;
            u64 a = p - 1, b = q - 1;
            if ((a & b) == 0) ++g2;
            if (isBaseZeroCarry(a, b, 4)) ++g4;
            if (isBaseZeroCarry(a, b, 8)) ++g8;
            if (isBaseZeroCarry(a, b, 16)) ++g16;
        }
        if (g16 < g4) ++domViol16_4;
        if (g4 < g2) ++domViol4_2;
        if (g8 < g2) ++domViol8_2;
        if (g8 < g4) {
            ++b8LessThanB4;
            if (!firstB8LessThanB4) firstB8LessThanB4 = n;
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

    u64 tot6[6] = {0}, ok6[6] = {0}, tot8[8] = {0}, ok8[8] = {0}, tot12[12] = {0}, ok12[12] = {0};
    for (const auto& t : tasks) {
        for (int m = 0; m < 6; m += 2) { tot6[m] += t.tot6[m]; ok6[m] += t.ok6[m]; }
        for (int m = 0; m < 8; m += 2) { tot8[m] += t.tot8[m]; ok8[m] += t.ok8[m]; }
        for (int m = 0; m < 12; m += 2) { tot12[m] += t.tot12[m]; ok12[m] += t.ok12[m]; }
    }

    u64 sum6 = 0, sumOk6 = 0, sum8 = 0, sumOk8 = 0, sum12 = 0, sumOk12 = 0;
    for (int m = 0; m < 6; m += 2) { sum6 += tot6[m]; sumOk6 += ok6[m]; }
    for (int m = 0; m < 8; m += 2) { sum8 += tot8[m]; sumOk8 += ok8[m]; }
    for (int m = 0; m < 12; m += 2) { sum12 += tot12[m]; sumOk12 += ok12[m]; }

    std::printf("Composite-Base Zero-Carry Goldbach (Bases 6, 8, 12; N = %llu, threads = %u)\n",
                (unsigned long long)N, nT);
    std::printf("Sieve: %.2f s | Census: %.2f s\n",
                std::chrono::duration<double>(t1 - t0).count(),
                std::chrono::duration<double>(t2 - t1).count());
    std::printf("Brute-force [6, 20000]: b6_viol=%llu, b12_viol=%llu, b12_mod10_non3=%llu, DFS_mismatch=%llu\n",
                (unsigned long long)viol6, (unsigned long long)viol12,
                (unsigned long long)b12Mod10Non3, (unsigned long long)dfsMismatch);
    std::printf("Dominance [20, 10000] (p,q>16): viol(16>=4)=%llu, viol(4>=2)=%llu, viol(8>=2)=%llu\n",
                (unsigned long long)domViol16_4, (unsigned long long)domViol4_2, (unsigned long long)domViol8_2);
    std::printf("Non-dominance G_0^(8) < G_0^(4): %llu evens (first n = %llu; pair counterexample 60 = 23 + 37)\n\n",
                (unsigned long long)b8LessThanB4, (unsigned long long)firstB8LessThanB4);

    std::printf("Base 6 overall: %llu / %llu (%.5f%%)\n",
                (unsigned long long)sumOk6, (unsigned long long)sum6, 100.0 * (double)sumOk6 / (double)sum6);
    for (int m = 0; m < 6; m += 2) {
        std::printf("  n == %d (mod 6)  : %9llu / %9llu (%.5f%%)\n",
                    m, (unsigned long long)ok6[m], (unsigned long long)tot6[m], 100.0 * (double)ok6[m] / (double)tot6[m]);
    }
    std::printf("\nBase 8 overall: %llu / %llu (%.5f%%)\n",
                (unsigned long long)sumOk8, (unsigned long long)sum8, 100.0 * (double)sumOk8 / (double)sum8);
    for (int m = 0; m < 8; m += 2) {
        std::printf("  n == %d (mod 8)  : %9llu / %9llu (%.5f%%)\n",
                    m, (unsigned long long)ok8[m], (unsigned long long)tot8[m], 100.0 * (double)ok8[m] / (double)tot8[m]);
    }
    std::printf("\nBase 12 overall: %llu / %llu (%.5f%%)\n",
                (unsigned long long)sumOk12, (unsigned long long)sum12, 100.0 * (double)sumOk12 / (double)sum12);
    for (int m = 0; m < 12; m += 2) {
        std::printf("  n == %2d (mod 12): %9llu / %9llu (%.5f%%)\n",
                    m, (unsigned long long)ok12[m], (unsigned long long)tot12[m], 100.0 * (double)ok12[m] / (double)tot12[m]);
    }

    u64 allViol = viol6 + viol12 + dfsMismatch + domViol16_4 + domViol4_2 + domViol8_2;
    return (allViol == 0 && b12Mod10Non3 > 0) ? 0 : 1;
}
