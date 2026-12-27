// lemoine_ap_carry.cpp - AP-Restricted Zero-Carry Lemoine Taxonomy (mod 3, mod 4, mod 8)
//                        & Exact Residue-Locking Theorem (n = p + 2q, p & 2q = 0, p,q >= 3).
//
// Proved Residue-Locking Theorem:
//   For every zero-carry Lemoine pair (p, q) with odd primes p, q >= 3 and p & 2q == 0:
//     1. Bit 1 of 2q is 1, forcing bit 1 of p to be 0 => p == 1 (mod 4) ALWAYS (p == 3 mod 4: 0 hits).
//     2. If p == 5 (mod 8), bit 2 of p is 1, forcing bit 2 of 2q to be 0 => q == 1 (mod 4)
//        ((p mod 8, q mod 4) = (5, 3): 0 hits unconditionally).
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/lemoine/lemoine_ap_carry.cpp -o build/lemoine_ap_carry
// Usage: build/lemoine_ap_carry [N=1e8] [threads]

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
    if (x < 3 || !(x & 1ULL) || x > gLim) return false;
    u64 i = x >> 1;
    return (gOdd[i >> 6] >> (i & 63)) & 1ULL;
}

// Bitmask of classes hit for a given n == 3 (mod 4):
//   bit 0: (p mod 4, q mod 4) = (1, 1)   [domain: n == 3 mod 8]
//   bit 1: (p mod 4, q mod 4) = (1, 3)   [domain: n == 7 mod 8]
//   bit 2: (p mod 8, q mod 4) = (1, 1)   [domain: n == 3 mod 8]
//   bit 3: (p mod 8, q mod 4) = (1, 3)   [domain: n == 7 mod 8]
//   bit 4: (p mod 8, q mod 4) = (5, 1)   [domain: n == 7 mod 8]
//   bit 5: (p mod 3, q mod 3) = (1, 1)   [domain: n == 3 mod 12, p,q > 3]
//   bit 6: (p mod 3, q mod 3) = (2, 2)   [domain: n == 3 mod 12, p,q > 3]
//   bit 7: (p mod 3, q mod 3) = (1, 2)   [domain: n == 11 mod 12, p,q > 3]
//   bit 8: (p mod 3, q mod 3) = (2, 1)   [domain: n == 7 mod 12, p,q > 3]
enum {
    C_4_11 = 0, C_4_13,
    C_8_11, C_8_13, C_8_51,
    C_3_11, C_3_22, C_3_12, C_3_21,
    NUM_CLS
};

static inline uint32_t domainMask(u64 n) {
    uint32_t m = 0;
    u64 r8 = n & 7ULL;
    if (r8 == 3) { m |= (1U << C_4_11) | (1U << C_8_11); }
    else if (r8 == 7) { m |= (1U << C_4_13) | (1U << C_8_13) | (1U << C_8_51); }
    u64 r3 = n % 3ULL;
    if (r3 == 0) m |= (1U << C_3_11) | (1U << C_3_22);
    else if (r3 == 2) m |= (1U << C_3_12);
    else m |= (1U << C_3_21);
    return m;
}

static inline uint32_t evalSubmasks(u64 n) {
    u64 M = n - 1ULL;
    u64 Mhi = M ^ 2ULL;
    uint32_t dom = domainMask(n);
    uint32_t hit = 0;
    for (u64 s = Mhi; s; s = (s - 1ULL) & Mhi) {
        if (s == Mhi) continue;
        u64 q = 1ULL | (s >> 1);
        u64 p = 1ULL | (Mhi ^ s);
        if (isOddP(p) && isOddP(q)) {
            u64 p4 = p & 3ULL, q4 = q & 3ULL, p8 = p & 7ULL;
            if (p4 == 1 && q4 == 1) hit |= (1U << C_4_11);
            if (p4 == 1 && q4 == 3) hit |= (1U << C_4_13);
            if (p8 == 1 && q4 == 1) hit |= (1U << C_8_11);
            if (p8 == 1 && q4 == 3) hit |= (1U << C_8_13);
            if (p8 == 5 && q4 == 1) hit |= (1U << C_8_51);
            if (p > 3 && q > 3) {
                u64 p3 = p % 3ULL, q3 = q % 3ULL;
                if (p3 == 1 && q3 == 1) hit |= (1U << C_3_11);
                if (p3 == 2 && q3 == 2) hit |= (1U << C_3_22);
                if (p3 == 1 && q3 == 2) hit |= (1U << C_3_12);
                if (p3 == 2 && q3 == 1) hit |= (1U << C_3_21);
            }
            if ((hit & dom) == dom) break;
        }
    }
    return hit;
}

struct Task {
    u64 lo, hi;
    u64 tot[NUM_CLS] = {0}, ok[NUM_CLS] = {0};
    u64 totW[NUM_CLS][32] = {{0}}, okW[NUM_CLS][32] = {{0}};
    u64 minFail[NUM_CLS][32];
    Task() {
        for (int c = 0; c < NUM_CLS; ++c)
            for (int w = 0; w < 32; ++w)
                minFail[c][w] = ~0ULL;
    }
};

static void worker(void* arg) {
    Task* t = static_cast<Task*>(arg);
    for (u64 n = t->lo; n <= t->hi; n += 4) {
        u64 M = n - 1ULL;
        int w = __builtin_popcountll(M);
        uint32_t dom = domainMask(n);
        uint32_t hit = evalSubmasks(n);
        for (int c = 0; c < NUM_CLS; ++c) {
            if (!(dom & (1U << c))) continue;
            ++t->tot[c];
            ++t->totW[c][w];
            if (hit & (1U << c)) {
                ++t->ok[c];
                ++t->okW[c][w];
            } else if (n < t->minFail[c][w]) {
                t->minFail[c][w] = n;
            }
        }
    }
}

int main(int argc, char** argv) {
    u64 N = (argc > 1) ? (u64)std::strtod(argv[1], nullptr) : 100000000ULL;
    unsigned nT = (argc > 2) ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (nT < 1) nT = 1;
    N = std::max<u64>(N, 10000ULL);

    auto t0 = std::chrono::steady_clock::now();
    gLim = N;
    gb::build_odd_bitset(gLim, gOdd);
    auto t1 = std::chrono::steady_clock::now();

    // Built-in brute-force check of Residue-Locking Theorem & submask equivalence on odd n in [7, 50001].
    u64 bfLim = std::min<u64>(gLim, 50001ULL);
    u64 lockViol = 0, bfMismatch = 0;
    for (u64 n = 7; n <= bfLim; n += 2) {
        uint32_t bfHit = 0;
        for (u64 q = 3; 2ULL * q <= n - 3ULL; q += 2) {
            if (!isOddP(q)) continue;
            u64 p = n - 2ULL * q;
            if (!isOddP(p)) continue;
            if ((p & (2ULL * q)) != 0) continue;
            u64 p4 = p & 3ULL, q4 = q & 3ULL, p8 = p & 7ULL;
            if (p4 == 3) ++lockViol;
            if (p8 == 5 && q4 == 3) ++lockViol;
            if (p4 == 1 && q4 == 1) bfHit |= (1U << C_4_11);
            if (p4 == 1 && q4 == 3) bfHit |= (1U << C_4_13);
            if (p8 == 1 && q4 == 1) bfHit |= (1U << C_8_11);
            if (p8 == 1 && q4 == 3) bfHit |= (1U << C_8_13);
            if (p8 == 5 && q4 == 1) bfHit |= (1U << C_8_51);
            if (p > 3 && q > 3) {
                u64 p3 = p % 3ULL, q3 = q % 3ULL;
                if (p3 == 1 && q3 == 1) bfHit |= (1U << C_3_11);
                if (p3 == 2 && q3 == 2) bfHit |= (1U << C_3_22);
                if (p3 == 1 && q3 == 2) bfHit |= (1U << C_3_12);
                if (p3 == 2 && q3 == 1) bfHit |= (1U << C_3_21);
            }
        }
        if ((n & 3ULL) == 3ULL) {
            if (bfHit != evalSubmasks(n)) ++bfMismatch;
        } else {
            if (bfHit != 0) ++lockViol;
        }
    }

    // Parallel scan over n == 3 (mod 4) in [7, N].
    u64 maxN = (N >= 7) ? (7 + ((N - 7) / 4) * 4) : 3;
    u64 totalN = (maxN >= 7) ? ((maxN - 7) / 4 + 1) : 0;
    std::vector<Task> tasks(nT);
    std::vector<gb::Thread> threads;
    for (unsigned i = 0; i < nT; ++i) {
        u64 idx0 = (totalN * i) / nT;
        u64 idx1 = (i + 1 == nT) ? totalN : (totalN * (i + 1)) / nT;
        tasks[i].lo = 7 + 4 * idx0;
        tasks[i].hi = (idx1 > idx0) ? (7 + 4 * (idx1 - 1)) : 3;
        threads.emplace_back(worker, &tasks[i]);
    }
    for (auto& th : threads) th.join();
    auto t2 = std::chrono::steady_clock::now();

    static const char* names[NUM_CLS] = {
        "(1,1) mod 4  [n=3 mod 8]",
        "(1,3) mod 4  [n=7 mod 8]",
        "(1,1) mod 8,4[n=3 mod 8]",
        "(1,3) mod 8,4[n=7 mod 8]",
        "(5,1) mod 8,4[n=7 mod 8]",
        "(1,1) mod 3  [n=3 mod12]",
        "(2,2) mod 3  [n=3 mod12]",
        "(1,2) mod 3  [n=11mod12]",
        "(2,1) mod 3  [n=7 mod12]",
    };

    u64 tot[NUM_CLS] = {0}, ok[NUM_CLS] = {0};
    u64 totW[NUM_CLS][32] = {{0}}, okW[NUM_CLS][32] = {{0}};
    u64 minFail[NUM_CLS][32];
    for (int c = 0; c < NUM_CLS; ++c)
        for (int w = 0; w < 32; ++w)
            minFail[c][w] = ~0ULL;

    for (const auto& t : tasks) {
        for (int c = 0; c < NUM_CLS; ++c) {
            tot[c] += t.tot[c];
            ok[c] += t.ok[c];
            for (int w = 0; w < 32; ++w) {
                totW[c][w] += t.totW[c][w];
                okW[c][w] += t.okW[c][w];
                minFail[c][w] = std::min<u64>(minFail[c][w], t.minFail[c][w]);
            }
        }
    }

    std::printf("AP-Restricted Zero-Carry Lemoine Taxonomy (n = p + 2q, N = %llu, threads = %u)\n",
                (unsigned long long)N, nT);
    std::printf("Sieve: %.2f s | Census: %.2f s | Residue-Lock viol [7,%llu]: %llu | BF mismatches: %llu\n\n",
                std::chrono::duration<double>(t1 - t0).count(),
                std::chrono::duration<double>(t2 - t1).count(),
                (unsigned long long)bfLim, (unsigned long long)lockViol,
                (unsigned long long)bfMismatch);
    std::printf("Obstructed unconditionally: p == 3 mod 4 (0%%), (p mod 8, q mod 4) = (5, 3) (0%%)\n\n");
    std::printf("Class                    |       total |         hit |  pct      | wc | minFail(w=2..12)\n");
    for (int c = 0; c < NUM_CLS; ++c) {
        int wc = -1;
        for (int w = 2; w < 32; ++w) {
            if (!totW[c][w]) continue;
            if (totW[c][w] == okW[c][w]) { if (wc < 0) wc = w; }
            else wc = -1;
        }
        std::printf("%-24s | %11llu | %11llu | %8.5f%% | %2d |",
                    names[c], (unsigned long long)tot[c], (unsigned long long)ok[c],
                    100.0 * (double)ok[c] / (double)tot[c], wc);
        for (int w = 2; w <= 12; ++w) {
            if (!totW[c][w]) continue;
            if (totW[c][w] > okW[c][w])
                std::printf(" %llu", (unsigned long long)minFail[c][w]);
            else
                std::printf(" -");
        }
        std::printf("\n");
    }
    return (lockViol == 0 && bfMismatch == 0) ? 0 : 1;
}
