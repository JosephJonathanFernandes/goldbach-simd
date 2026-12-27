// base_b_ternary_carry.cpp - Base-b Zero-Carry Ternary Goldbach (n = p_1 + p_2 + p_3,
//                            b in {3, 4, 6, 10}) & Universal Units-Digit Obstruction Theorem.
//
// Zero-carry ternary Goldbach in base b: primes p_1, p_2, p_3 >= 2 summing to odd n >= 9
// such that at every base-b digit position j, d_j(p_1) + d_j(p_2) + d_j(p_3) = d_j(n) < b.
//
// Proved Universal Units-Digit Obstructions (odd n >= 9):
//   - Base 3: 0 solutions with p_1,p_2,p_3 > 3; n == 0 mod 3 => 0 solutions unconditionally
//             (even n = 9: 3+3+3 = (10)_3 + (10)_3 + (10)_3 carries!);
//             n == 1 mod 3 => p_1=p_2=3 (n % 9 == 7 and n-6 prime);
//             n == 2 mod 3 => at least one p_i = 3.
//   - Base 4: n == 1 mod 4 has 0 solutions unconditionally.
//   - Base 6: n == 1 mod 6 has 0 solutions unconditionally.
//   - Base 10: n == 1 mod 10 has 0 solutions unconditionally.
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/base_b/base_b_ternary_carry.cpp -o build/base_b_ternary_carry
// Usage: build/base_b_ternary_carry [N=1e6] [threads]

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
static std::vector<u64> gOddPrimes;
static u64 gLim = 0;

static inline bool isP(u64 x) {
    if (x == 2) return true;
    if (x < 3 || !(x & 1ULL) || x > gLim) return false;
    u64 i = x >> 1;
    return (gOdd[i >> 6] >> (i & 63)) & 1ULL;
}

static inline bool isSubDigit(u64 a, u64 m, u64 base) {
    while (a > 0) {
        if ((a % base) > (m % base)) return false;
        a /= base;
        m /= base;
    }
    return true;
}

static inline bool zeroCarry3(u64 a, u64 b, u64 c, u64 base) {
    while (a || b || c) {
        if ((a % base) + (b % base) + (c % base) >= base) return false;
        a /= base;
        b /= base;
        c /= base;
    }
    return true;
}

static bool dfsBinary(int pos, u64 cur, u64 m, u64 minP, u64 half, const int* digits, const u64* pw) {
    if (cur > half) return false;
    if (pos < 0) {
        return (cur >= minP) && isP(cur) && isP(m - cur);
    }
    int d = digits[pos];
    u64 pwi = pw[pos];
    for (int v = 0; v <= d; ++v) {
        if (dfsBinary(pos - 1, cur + (u64)v * pwi, m, minP, half, digits, pw)) return true;
    }
    return false;
}

static bool hasBinaryZeroCarry(u64 m, u64 minP, u64 base) {
    u64 half = m >> 1;
    if (half < minP) return false;
    // Compute sub-digit volume D_b(m); use DFS when smaller than linear prime scan.
    int digits[32];
    u64 pw[32];
    int len = 0;
    u64 vol = 1, p = 1, tmp = m;
    while (tmp > 0) {
        int d = (int)(tmp % base);
        digits[len] = d;
        pw[len] = p;
        vol *= (u64)(d + 1);
        ++len;
        tmp /= base;
        p *= base;
    }
    if (vol <= 4096ULL) {
        return dfsBinary(len - 1, 0ULL, m, minP, half, digits, pw);
    }
    // Check if there exist odd primes p2 >= minP, p3 >= p2 with p2 + p3 = m and p2 <=_b m.
    for (u64 p2 : gOddPrimes) {
        if (p2 < minP) continue;
        if (p2 > half) break;
        if (isSubDigit(p2, m, base) && isP(m - p2)) return true;
    }
    return false;
}

static bool dfsTernary(int pos, u64 cur, u64 n, u64 third, u64 base, const int* digits, const u64* pw) {
    if (cur > third) return false;
    if (pos < 0) {
        return (cur >= 3ULL) && isP(cur) && hasBinaryZeroCarry(n - cur, cur, base);
    }
    int d = digits[pos];
    u64 pwi = pw[pos];
    for (int v = 0; v <= d; ++v) {
        if (dfsTernary(pos - 1, cur + (u64)v * pwi, n, third, base, digits, pw)) return true;
    }
    return false;
}

static bool checkBaseBTernary(u64 n, u64 base) {
    // Check p1 = p2 = 2 case first (only way 2 can appear in an odd sum).
    if (n >= 7 && isP(n - 4ULL) && zeroCarry3(2ULL, 2ULL, n - 4ULL, base)) return true;

    // Proved O(1) obstructions for odd sums p1 + p2 + p3 (p_i >= 3).
    if (base == 4 && (n % 4ULL == 1)) return false;
    if (base == 6 && (n % 6ULL == 1)) return false;
    if (base == 10 && (n % 10ULL == 1)) return false;

    if (base == 3) {
        u64 r3 = n % 3ULL;
        if (r3 == 0) return false;  // 3+3+3 = (10)_3 + (10)_3 + (10)_3 carries!
        if (r3 == 1) return (n % 9ULL == 7ULL) && (n > 6ULL) && isP(n - 6ULL);
        // r3 == 2: at least one p_i must be 3.
        if (!isSubDigit(3ULL, n, 3ULL)) return false;
        return hasBinaryZeroCarry(n - 3ULL, 3ULL, 3ULL);
    }

    if (base == 6 && (n % 6ULL == 5ULL)) {
        // Odd case forces one p_i = 3.
        if (!isSubDigit(3ULL, n, 6ULL)) return false;
        return hasBinaryZeroCarry(n - 3ULL, 3ULL, 6ULL);
    }

    // General search: odd primes 3 <= p1 <= n/3 with p1 <=_b n.
    u64 third = n / 3ULL;
    int digits[32];
    u64 pw[32];
    int len = 0;
    u64 vol = 1, p = 1, tmp = n;
    while (tmp > 0) {
        int d = (int)(tmp % base);
        digits[len] = d;
        pw[len] = p;
        vol *= (u64)(d + 1);
        ++len;
        tmp /= base;
        p *= base;
    }
    if (vol <= 4096ULL) {
        return dfsTernary(len - 1, 0ULL, n, third, base, digits, pw);
    }
    for (u64 p1 : gOddPrimes) {
        if (p1 > third) break;
        if (isSubDigit(p1, n, base) && hasBinaryZeroCarry(n - p1, p1, base)) return true;
    }
    return false;
}

struct Task {
    u64 lo, hi, base, modN;
    u64 tot = 0, ok = 0;
    u64 totR[16] = {0}, okR[16] = {0};
    u64 firstHit = 0;
};

static void worker(void* arg) {
    Task* t = static_cast<Task*>(arg);
    u64 b = t->base, modN = t->modN;
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        bool hit = checkBaseBTernary(n, b);
        ++t->tot;
        u64 r = n % modN;
        ++t->totR[r];
        if (hit) {
            ++t->ok;
            ++t->okR[r];
            if (!t->firstHit) t->firstHit = n;
        }
    }
}

int main(int argc, char** argv) {
    u64 N = (argc > 1) ? (u64)std::strtod(argv[1], nullptr) : 1000000ULL;
    unsigned nT = (argc > 2) ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (nT < 1) nT = 1;
    N = std::max<u64>(N, 10000ULL);

    auto t0 = std::chrono::steady_clock::now();
    gLim = N;
    gb::build_odd_bitset(gLim, gOdd);
    for (u64 p = 3; p <= gLim; p += 2) {
        if (isP(p)) gOddPrimes.push_back(p);
    }
    auto t1 = std::chrono::steady_clock::now();

    static const u64 bases[] = {3, 4, 6, 10};
    u64 totalViol = 0;

    // Built-in brute-force triple ripple-carry check on odd n in [9, 1001].
    u64 bfLim = std::min<u64>(gLim, 1001ULL);
    std::vector<u64> bfPrimes;
    bfPrimes.push_back(2ULL);
    for (u64 p : gOddPrimes) {
        if (p > bfLim) break;
        bfPrimes.push_back(p);
    }
    for (u64 b : bases) {
        u64 mismatches = 0, obsViol = 0;
        for (u64 n = 9; n <= bfLim; n += 2) {
            bool bf = false;
            for (size_t i = 0; i < bfPrimes.size(); ++i) {
                u64 p1 = bfPrimes[i];
                if (3ULL * p1 > n) break;
                for (size_t j = i; j < bfPrimes.size(); ++j) {
                    u64 p2 = bfPrimes[j];
                    if (p1 + 2ULL * p2 > n) break;
                    u64 p3 = n - p1 - p2;
                    if (p3 >= p2 && isP(p3) && zeroCarry3(p1, p2, p3, b)) {
                        bf = true;
                        if (b == 3) {
                            if (p1 > 3) ++obsViol;
                            if (n % 3ULL == 0) ++obsViol;
                            if (n % 3ULL == 1 && (p1 != 3 || p2 != 3 || n % 9ULL != 7)) ++obsViol;
                        }
                        if (b == 4 && n % 4ULL == 1) ++obsViol;
                        if (b == 6 && n % 6ULL == 1) ++obsViol;
                        if (b == 10 && n % 10ULL == 1) ++obsViol;
                    }
                }
            }
            bool fast = checkBaseBTernary(n, b);
            if (fast != bf) ++mismatches;
        }
        totalViol += mismatches + obsViol;
        std::printf("Self-check base %2llu [9,%llu]: mismatches=%llu, obstruction viol=%llu\n",
                    (unsigned long long)b, (unsigned long long)bfLim,
                    (unsigned long long)mismatches, (unsigned long long)obsViol);
    }

    std::printf("\nBase-b Zero-Carry Ternary Goldbach Censuses (odd n in [9, %llu], threads = %u)\n",
                (unsigned long long)N, nT);
    for (u64 b : bases) {
        auto tb0 = std::chrono::steady_clock::now();
        u64 modN = (b == 3) ? 9ULL : b;
        u64 endN = (N & 1ULL) ? N : (N - 1ULL);
        u64 totalCount = (endN >= 9ULL) ? ((endN - 9ULL) / 2 + 1) : 0;
        std::vector<Task> tasks(nT);
        std::vector<gb::Thread> threads;
        for (unsigned i = 0; i < nT; ++i) {
            u64 idx0 = (totalCount * i) / nT;
            u64 idx1 = (i + 1 == nT) ? totalCount : (totalCount * (i + 1)) / nT;
            tasks[i].lo = 9 + 2 * idx0;
            tasks[i].hi = (idx1 > idx0) ? (9 + 2 * (idx1 - 1)) : 7;
            tasks[i].base = b;
            tasks[i].modN = modN;
            threads.emplace_back(worker, &tasks[i]);
        }
        for (auto& th : threads) th.join();
        auto tb1 = std::chrono::steady_clock::now();

        u64 tot = 0, ok = 0, totR[16] = {0}, okR[16] = {0}, firstHit = 0;
        for (const auto& t : tasks) {
            tot += t.tot; ok += t.ok;
            for (u64 r = 0; r < modN; ++r) { totR[r] += t.totR[r]; okR[r] += t.okR[r]; }
            if (!firstHit && t.firstHit) firstHit = t.firstHit;
        }
        std::printf("\nBase %2llu (%.2f s): %llu / %llu (%.5f%%) | first = %llu\n",
                    (unsigned long long)b, std::chrono::duration<double>(tb1 - tb0).count(),
                    (unsigned long long)ok, (unsigned long long)tot,
                    100.0 * (double)ok / (double)tot, (unsigned long long)firstHit);
        std::printf("  By n mod %llu:", (unsigned long long)modN);
        for (u64 r = 0; r < modN; ++r) {
            if (!totR[r]) continue;
            std::printf(" %llu:%.5f%%", (unsigned long long)r,
                        100.0 * (double)okR[r] / (double)totR[r]);
        }
        std::printf("\n");
    }

    auto t2 = std::chrono::steady_clock::now();
    std::printf("\nSieve: %.2f s | Total time: %.2f s | Total violations: %llu\n",
                std::chrono::duration<double>(t1 - t0).count(),
                std::chrono::duration<double>(t2 - t0).count(),
                (unsigned long long)totalViol);
    return (totalViol == 0) ? 0 : 1;
}
