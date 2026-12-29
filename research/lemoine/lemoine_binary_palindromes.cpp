// lemoine_binary_palindromes.cpp - Binary-Palindromic Zero-Carry Lemoine (n == 3 mod 4):
//                                    (1) Pure: n = p_pal + 2 * q_pal,  p_pal & 2*q_pal == 0
//                                    (2) Hybrid-P: n = p_pal + 2 * q
//                                    (3) Hybrid-Q: n = p + 2 * q_pal
//
// Proved Laws:
//   - p_pal = 3 (the unique even-bit-length binary palindromic prime) is FORBIDDEN in zero-carry
//     Lemoine because p & 2q == 0 forces p == 1 (mod 4), whereas 3 == 3 (mod 4).
//   - On n == 3 (mod 8), bit 2 of n-1 is 0, forcing q == 1 (mod 4) (so q_pal = 3 is forbidden).
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/lemoine/lemoine_binary_palindromes.cpp -o build/lemoine_binary_palindromes
// Usage: build/lemoine_binary_palindromes [N=1e7] [threads]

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

static bool isBinaryPalindrome(u64 x) {
    u64 rev = 0, t = x;
    while (t) {
        rev = (rev << 1) | (t & 1ULL);
        t >>= 1;
    }
    return rev == x;
}

static int bitLength(u64 x) {
    int b = 0;
    while (x) { ++b; x >>= 1; }
    return b;
}

static inline int popcount64(u64 x) { return __builtin_popcountll(x); }

static u64 directBinaryCarries(u64 a, u64 b) {
    u64 carries = 0, c = 0;
    while (a > 0 || b > 0 || c > 0) {
        u64 s = (a & 1ULL) + (b & 1ULL) + c;
        c = (s >= 2ULL) ? 1ULL : 0ULL;
        carries += c;
        a >>= 1;
        b >>= 1;
    }
    return carries;
}

static std::vector<u64> gOdd, gPalPrimes;
static std::vector<uint8_t> gPureHits;
static u64 gN = 0;

struct WorkerResult {
    u64 totN = 0, hitsP = 0, hitsQ = 0;
    u64 wTot[32] = {}, wHitP[32] = {}, wHitQ[32] = {};
    u64 lawViol = 0;
};

struct Task {
    u64 lo, hi;
    WorkerResult res;
};

static void worker(void* arg) {
    Task* t = (Task*)arg;
    u64 lo = t->lo, hi = t->hi;
    WorkerResult& r = t->res;

    for (u64 n = lo; n <= hi; n += 4) {
        ++r.totN;
        int w = popcount64(n - 1ULL);
        if (w < 32) ++r.wTot[w];

        // Hybrid-P: n = p_pal + 2 * q (zero carry)
        bool okP = false;
        for (size_t i = 0; i < gPalPrimes.size(); ++i) {
            u64 p = gPalPrimes[i];
            if (p >= n) break;
            if ((p & 3ULL) != 1ULL) continue;
            u64 q2 = n - p;
            if ((p & q2) != 0) continue;
            u64 q = q2 >> 1;
            if (q >= 3 && gb::is_odd_prime(gOdd.data(), q)) {
                if (p == 3 || (bitLength(p) & 1) == 0) ++r.lawViol;
                okP = true;
                break;
            }
        }
        if (okP) {
            ++r.hitsP;
            if (w < 32) ++r.wHitP[w];
        }

        // Hybrid-Q: n = p + 2 * q_pal (zero carry)
        bool okQ = false;
        for (size_t i = 0; i < gPalPrimes.size(); ++i) {
            u64 q = gPalPrimes[i];
            u64 q2 = q << 1;
            if (q2 >= n) break;
            u64 p = n - q2;
            if ((p & q2) != 0) continue;
            if (p >= 3 && gb::is_odd_prime(gOdd.data(), p)) {
                if ((n & 7ULL) == 3ULL && (q & 3ULL) != 1ULL) ++r.lawViol;
                okQ = true;
                break;
            }
        }
        if (okQ) {
            ++r.hitsQ;
            if (w < 32) ++r.wHitQ[w];
        }
    }
}

int main(int argc, char** argv) {
    gN = (argc > 1) ? (u64)std::strtod(argv[1], nullptr) : 10000000ULL;
    if (gN < 40003ULL) gN = 40003ULL;
    unsigned nThreads = (argc > 2) ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (nThreads == 0) nThreads = 4;

    auto t0 = std::chrono::steady_clock::now();
    gb::build_odd_bitset(gN, gOdd);
    auto t1 = std::chrono::steady_clock::now();

    for (u64 p = 3; p <= gN; p += 2) {
        if (gb::is_odd_prime(gOdd.data(), p) && isBinaryPalindrome(p)) {
            gPalPrimes.push_back(p);
        }
    }

    // Part 1: Pure n = p_pal + 2 * q_pal (zero carry)
    gPureHits.assign((size_t)(gN + 1), 0);
    u64 purePairs = 0;
    u64 pureUnique = 0;
    u64 lawViol = 0;
    std::vector<u64> first15;

    for (size_t i = 0; i < gPalPrimes.size(); ++i) {
        u64 p = gPalPrimes[i];
        if ((p & 3ULL) != 1ULL) continue;
        for (size_t j = 0; j < gPalPrimes.size(); ++j) {
            u64 q = gPalPrimes[j];
            u64 q2 = q << 1;
            if (p + q2 > gN) break;
            if ((p & q2) == 0) {
                if (p == 3 || (bitLength(p) & 1) == 0) ++lawViol;
                ++purePairs;
                u64 n = p + q2;
                if (!gPureHits[(size_t)n]) {
                    gPureHits[(size_t)n] = 1;
                    ++pureUnique;
                }
            }
        }
    }
    for (u64 n = 7; n <= gN && first15.size() < 15; n += 4) {
        if (gPureHits[(size_t)n]) first15.push_back(n);
    }

    // Part 2: Multithreaded Hybrid-P and Hybrid-Q
    u64 startN = 7ULL;
    u64 endN = gN - ((gN - 3ULL) & 3ULL);
    u64 totalTerms = (endN >= startN) ? ((endN - startN) / 4ULL + 1ULL) : 0ULL;
    if (nThreads > totalTerms) nThreads = (unsigned)totalTerms;

    std::vector<Task> tasks(nThreads);
    u64 chunk = totalTerms / nThreads;
    u64 rem = totalTerms % nThreads;
    u64 cur = startN;
    for (unsigned t = 0; t < nThreads; ++t) {
        u64 cnt = chunk + (t < rem ? 1ULL : 0ULL);
        tasks[t].lo = cur;
        tasks[t].hi = cur + (cnt - 1ULL) * 4ULL;
        cur += cnt * 4ULL;
    }

    std::vector<gb::Thread> threads;
    threads.reserve(nThreads);
    for (unsigned t = 0; t < nThreads; ++t) threads.emplace_back(worker, &tasks[t]);
    for (auto& th : threads) th.join();

    WorkerResult agg;
    for (const auto& t : tasks) {
        agg.totN += t.res.totN;
        agg.hitsP += t.res.hitsP;
        agg.hitsQ += t.res.hitsQ;
        lawViol += t.res.lawViol;
        for (int w = 0; w < 32; ++w) {
            agg.wTot[w] += t.res.wTot[w];
            agg.wHitP[w] += t.res.wHitP[w];
            agg.wHitQ[w] += t.res.wHitQ[w];
        }
    }

    // Built-in direct ripple-carry brute-force check on [7, 40003]
    u64 bfViol = 0;
    for (u64 n = 7; n <= 40003ULL; n += 4) {
        bool pureFound = false;
        for (u64 p : gPalPrimes) {
            if (p >= n) break;
            u64 rem2 = n - p;
            if ((rem2 & 1ULL) == 0) {
                u64 q = rem2 >> 1;
                if (q >= 3 && gb::is_odd_prime(gOdd.data(), q) && isBinaryPalindrome(q) &&
                    directBinaryCarries(p, 2ULL * q) == 0) {
                    pureFound = true;
                    break;
                }
            }
        }
        if ((pureFound ? 1 : 0) != (int)gPureHits[(size_t)n]) ++bfViol;
    }

    auto t2 = std::chrono::steady_clock::now();
    double sSieve = std::chrono::duration<double>(t1 - t0).count();
    double sScan = std::chrono::duration<double>(t2 - t1).count();

    std::printf("Binary-Palindromic Zero-Carry Lemoine (N = %llu, threads = %u):\n",
                (unsigned long long)gN, nThreads);
    std::printf("Sieve: %.2f s | Scan: %.2f s | Odd pal primes: %zu | Law viol: %llu | BF viol [7..40003]: %llu\n",
                sSieve, sScan, gPalPrimes.size(), (unsigned long long)lawViol, (unsigned long long)bfViol);
    std::printf("Pure (p_pal + 2*q_pal): %llu pairs, %llu unique sums (%.5f%% of %llu)\n",
                (unsigned long long)purePairs, (unsigned long long)pureUnique,
                100.0 * (double)pureUnique / (double)agg.totN, (unsigned long long)agg.totN);
    std::printf("  First 15 pure hits:");
    for (u64 x : first15) std::printf(" %llu", (unsigned long long)x);
    std::printf("\n");
    std::printf("Hybrid-P (p_pal + 2*q): %llu / %llu (%.5f%%)\n",
                (unsigned long long)agg.hitsP, (unsigned long long)agg.totN,
                100.0 * (double)agg.hitsP / (double)agg.totN);
    std::printf("Hybrid-Q (p + 2*q_pal): %llu / %llu (%.5f%%)\n",
                (unsigned long long)agg.hitsQ, (unsigned long long)agg.totN,
                100.0 * (double)agg.hitsQ / (double)agg.totN);

    std::printf("\nWeight breakdown (w = pop(n - 1)):\n");
    std::printf("  w  |     count |   Hybrid-P %% |   Hybrid-Q %%\n");
    for (int w = 2; w < 24; ++w) {
        if (agg.wTot[w] == 0) continue;
        std::printf("  %2d | %9llu | %11.5f%% | %11.5f%%\n",
                    w, (unsigned long long)agg.wTot[w],
                    100.0 * (double)agg.wHitP[w] / (double)agg.wTot[w],
                    100.0 * (double)agg.wHitQ[w] / (double)agg.wTot[w]);
    }
    return (lawViol == 0 && bfViol == 0) ? 0 : 1;
}
