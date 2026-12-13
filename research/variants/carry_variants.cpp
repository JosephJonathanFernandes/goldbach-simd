// carry_variants.cpp - Three extensions of Carry-Optimal Goldbach (pure CPU).
//
//  ternary : weak Goldbach n = p1 + p2 + p3 (odd n >= 9, odd primes).
//            pop(p1)+pop(p2)+pop(p3) - pop(n) >= c3(n) := 3 + pop(n-3) - pop(n), with equality
//            iff p_i = 1 + s_i where {s1, s2, s3} is an ordered partition of the bits of M = n - 3
//            into three non-empty parts. We census existence of such prime triples.
//  twin    : carry-optimal Goldbach (p = 1|s, q = 1|(M^s), M = n-2) restricted to twin primes.
//  sg      : same, restricted to Sophie Germain primes (p and 2p+1 prime).
//  ap      : ordinary carry-optimal Goldbach, split by n mod 8 and witness residues.
//            Forced residues: bit 1 of M = n-2 fixes p, q mod 4:
//              n = 2 (mod 4)  ->  p = q = 1 (mod 4)    n = 0 (mod 4)  ->  {p, q} = {1, 3} (mod 4).
//
// Usage: carry_variants <ternary|twin|sg|ap> [N] [threads]
// Build: g++ -O3 -march=native -std=c++14 -Wall -Wno-format carry_variants.cpp -o carry_variants

#define __USE_MINGW_ANSI_STDIO 1
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <string>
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

static std::vector<u64> gP;   // odd-prime bitset (index x >> 1)
static std::vector<u64> gA;   // allowed-prime bitset (twin / sg); == gP otherwise
static const u64* A = nullptr;

static inline bool bitOdd(const u64* B, u64 x) { u64 i = x >> 1; return (B[i >> 6] >> (i & 63)) & 1ULL; }
static inline bool isP(u64 x) { return (x & 1) && x >= 3 && bitOdd(gP.data(), x); }
static inline bool isA(u64 x) { return (x & 1) && x >= 3 && bitOdd(A, x); }

static void sieve(u64 lim) {
    gP.assign(lim / 128 + 2, ~0ULL);
    gP[0] &= ~1ULL;
    u64* B = gP.data();
    for (u64 p = 3; p * p <= lim; p += 2)
        if (bitOdd(B, p))
            for (u64 m = p * p; m <= lim; m += 2 * p) { u64 i = m >> 1; B[i >> 6] &= ~(1ULL << (i & 63)); }
    // clear bits beyond lim
    for (u64 x = (lim | 1) + 2; x < (u64)gP.size() * 128; x += 2) { u64 i = x >> 1; B[i >> 6] &= ~(1ULL << (i & 63)); }
}

enum Mode { TERNARY, TWIN, SG, AP };
static Mode gMode;
static u64 gN;

// Returns smallest witness p (> 0) or 0 if none.
static inline u64 goldbachWitness(u64 n) {
    const u64 M = n - 2;
    const u64 lo = M ^ (1ULL << (63 - __builtin_clzll(M)));
    for (u64 s = lo & (0ULL - lo); s != 0; s = (s - lo) & lo)
        if (isA(1ULL | s) && isA(1ULL | (M ^ s))) return 1ULL | s;
    return 0;
}

// Ternary: partition bits of M = n - 3 into s1 (contains top bit), s2 (contains top of rest), s3.
static inline u64 ternaryWitness(u64 n) {
    const u64 M = n - 3;
    if (__builtin_popcountll(M) < 3) return 0;
    const u64 top = 1ULL << (63 - __builtin_clzll(M));
    const u64 lo = M ^ top;
    // s1 = top | t, t proper submask of lo (rest must have >= 2 bits)
    for (u64 t = lo;; t = (t - 1) & lo) {
        const u64 s1 = top | t;
        const u64 R = M ^ s1;
        if (__builtin_popcountll(R) >= 2 && isP(1 + s1)) {
            const u64 top2 = 1ULL << (63 - __builtin_clzll(R));
            const u64 lo2 = R ^ top2;
            for (u64 u = lo2 & (0ULL - lo2); u != 0; u = (u - lo2) & lo2) {
                // s3 = u (non-empty, excludes top2), s2 = R ^ u
                if (isP(1 + u) && isP(1 + (R ^ u))) return 1 + u;
            }
        }
        if (t == 0) break;
    }
    return 0;
}

struct Stats {
    u64 tot[64] = {0}, fail[64] = {0}, minEx[64];
    u64 totC[8][64] = {{0}}, failC[8][64] = {{0}};
    u64 wit3[3] = {0}, wit8[8] = {0}, witPair4[4] = {0};
    Stats() { std::fill(minEx, minEx + 64, ~0ULL); }
};

static std::atomic<u64> gNext;
static const u64 BLOCK = 1ULL << 20;

static void worker(void* arg) {
    Stats* st = static_cast<Stats*>(arg);
    const bool tern = (gMode == TERNARY);
    const u64 start = tern ? 9 : 6;
    for (;;) {
        u64 b = gNext.fetch_add(1);
        u64 lo = start + b * BLOCK * 2, hi = lo + BLOCK * 2;
        if (lo > gN) return;
        if (hi > gN + 2) hi = gN + 2;
        for (u64 n = lo; n < hi; n += 2) {
            const u64 M = tern ? n - 3 : n - 2;
            const int w = __builtin_popcountll(M);
            const int c = (gMode == SG) ? (int)(n % 3) : (int)(n & 7);
            const u64 p = tern ? ternaryWitness(n) : goldbachWitness(n);
            ++st->tot[w]; ++st->totC[c][w];
            if (!p) {
                ++st->fail[w]; ++st->failC[c][w];
                if (n < st->minEx[w]) st->minEx[w] = n;
            } else if (gMode == AP) {
                const u64 q = n - p;
                ++st->wit3[p % 3];
                ++st->wit8[p & 7];
                ++st->witPair4[((p & 3) == 1 ? 0 : 2) + ((q & 3) == 1 ? 0 : 1)];
            }
        }
    }
}

int main(int argc, char** argv) {
    using Clock = std::chrono::steady_clock;
    if (argc < 2) { std::printf("Usage: carry_variants <ternary|twin|sg|ap> [N] [threads]\n"); return 1; }
    std::string m = argv[1];
    if (m == "ternary") gMode = TERNARY; else if (m == "twin") gMode = TWIN;
    else if (m == "sg") gMode = SG; else if (m == "ap") gMode = AP;
    else { std::printf("unknown mode\n"); return 1; }
    gN = argc > 2 ? (u64)std::llround(std::strtod(argv[2], nullptr)) : 100000000ULL;
    unsigned T = argc > 3 ? (unsigned)std::atoi(argv[3]) : gb::hardwareThreads();
    if (T == 0) T = 1;
    if (gMode == TERNARY) { if (!(gN & 1)) --gN; } else if (gN & 1) --gN;

    auto t0 = Clock::now();
    sieve(gMode == SG ? 2 * gN + 3 : gN + 3);
    if (gMode == TWIN || gMode == SG) {
        gA.assign(gN / 128 + 2, 0ULL);
        for (u64 x = 3; x <= gN; x += 2) {
            if (!isP(x)) continue;
            bool ok = (gMode == TWIN) ? (isP(x + 2) || (x >= 5 && isP(x - 2))) : isP(2 * x + 1);
            if (ok) { u64 i = x >> 1; gA[i >> 6] |= 1ULL << (i & 63); }
        }
        A = gA.data();
    } else {
        A = gP.data();
    }
    const double tSieve = std::chrono::duration<double>(Clock::now() - t0).count();

    gNext = 0;
    std::vector<Stats> st(T);
    std::vector<gb::Thread> pool;
    for (unsigned t = 0; t < T; ++t) pool.emplace_back(worker, (void*)&st[t]);
    for (auto& th : pool) th.join();
    Stats S;
    for (auto& s : st) {
        for (int w = 0; w < 64; ++w) {
            S.tot[w] += s.tot[w]; S.fail[w] += s.fail[w];
            S.minEx[w] = std::min(S.minEx[w], s.minEx[w]);
            for (int c = 0; c < 8; ++c) { S.totC[c][w] += s.totC[c][w]; S.failC[c][w] += s.failC[c][w]; }
        }
        for (int i = 0; i < 3; ++i) S.wit3[i] += s.wit3[i];
        for (int i = 0; i < 8; ++i) S.wit8[i] += s.wit8[i];
        for (int i = 0; i < 4; ++i) S.witPair4[i] += s.witPair4[i];
    }
    const double secs = std::chrono::duration<double>(Clock::now() - t0).count();

    u64 tot = 0, fail = 0;
    for (int w = 0; w < 64; ++w) { tot += S.tot[w]; fail += S.fail[w]; }
    std::printf("=== carry_variants %s | N = %llu | threads = %u | sieve %.2f s | total %.2f s ===\n",
                m.c_str(), (unsigned long long)gN, T, tSieve, secs);
    std::printf("  integers analyzed : %llu\n", (unsigned long long)tot);
    std::printf("  carry-optimal     : %llu (%.5f%%)\n", (unsigned long long)(tot - fail), 100.0 * (tot - fail) / tot);
    std::printf("  exceptions        : %llu (%.5f%%)\n", (unsigned long long)fail, 100.0 * fail / tot);
    std::printf("  w = pop(M) |   exceptions /     total |   fail %%   | smallest exception\n");
    for (int w = 1; w < 64; ++w) {
        if (!S.tot[w]) continue;
        std::printf("  w=%2d       | %12llu / %9llu | %9.5f%% | ", w, (unsigned long long)S.fail[w],
                    (unsigned long long)S.tot[w], 100.0 * S.fail[w] / S.tot[w]);
        if (S.minEx[w] != ~0ULL) std::printf("%llu\n", (unsigned long long)S.minEx[w]); else std::printf("-\n");
    }
    std::printf("  minimal-exception sequence (consecutive w from first):");
    int wStart = 1; while (wStart < 64 && S.minEx[wStart] == ~0ULL) ++wStart;
    for (int w = wStart; w < 64 && S.minEx[w] != ~0ULL; ++w)
        std::printf("%s%llu", w == wStart ? " " : ", ", (unsigned long long)S.minEx[w]);
    std::printf("   [starting at w=%d]\n", wStart);

    if (gMode == AP || gMode == TERNARY || gMode == SG) {
        const char* md = (gMode == SG) ? "3" : "8";
        std::printf("  Fail rate by n mod %s and w:\n    w ", md);
        for (int c = 0; c < 8; ++c) if (S.totC[c][10] || S.totC[c][5]) std::printf("|   n=%d (mod %s)  ", c, md);
        std::printf("\n");
        for (int w = 1; w < 30; ++w) {
            bool any = false; for (int c = 0; c < 8; ++c) any |= S.totC[c][w] > 0;
            if (!any) continue;
            std::printf("   %2d ", w);
            for (int c = 0; c < 8; ++c) if (S.totC[c][10] || S.totC[c][5])
                std::printf("| %8.4f%% %6llu ", S.totC[c][w] ? 100.0 * S.failC[c][w] / S.totC[c][w] : 0.0,
                            (unsigned long long)S.failC[c][w]);
            std::printf("\n");
        }
    }
    if (gMode == AP) {
        u64 ws = 0; for (int i = 0; i < 3; ++i) ws += S.wit3[i];
        std::printf("  minimal carry-optimal witness p mod 3 : 0:%llu 1:%.4f%% 2:%.4f%%\n",
                    (unsigned long long)S.wit3[0], 100.0 * S.wit3[1] / ws, 100.0 * S.wit3[2] / ws);
        std::printf("  minimal witness p mod 8 :");
        for (int i = 1; i < 8; i += 2) std::printf(" %d:%.4f%%", i, 100.0 * S.wit8[i] / ws);
        std::printf("\n  (p,q) mod 4 classes : (1,1):%llu (1,3):%llu (3,1):%llu (3,3):%llu\n",
                    (unsigned long long)S.witPair4[0], (unsigned long long)S.witPair4[1],
                    (unsigned long long)S.witPair4[2], (unsigned long long)S.witPair4[3]);
    }
    return 0;
}
