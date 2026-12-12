// gaussian_carry.cpp - Zero-Carry Gaussian Prime Goldbach in Z[i] (12T CPU)
//
// Expresses even n = pi_1 + pi_2 with pi_1 = a + b*i, pi_2 = (n - a) - b*i (a even, b >= 1 odd)
// and ZERO binary carries in Re(pi_1) + Re(pi_2) = n, i.e., a & (n - a) == 0 (a proper submask of n),
// such that both norms N(pi_1) = a^2 + b^2 and N(pi_2) = (n - a)^2 + b^2 are rational primes (= 1 mod 4).
//
// Modes:
//   1. Fixed b = 1 (Landau's a^2 + 1 primes): exact census in [4, N], phase transition vs w = pop(n),
//      and minimal exception sequence g_1(w).
//   2. Unrestricted odd b >= 1: finds minimal odd b_min(n) for all even n <= N_b with pop(n) >= 2.
//
// Build: g++ -O3 -march=native -std=c++14 -Wall -Wno-format gaussian_carry.cpp -o gaussian_carry
// Usage: gaussian_carry [N=1e6] [threads]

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

static u64 mulmodSlow(u64 a, u64 b, u64 m) {
    u64 r = 0; a %= m;
    while (b) {
        if (b & 1) { r += a; if (r >= m || r < a) r -= m; }
        u64 a2 = a + a; if (a2 >= m || a2 < a) a2 -= m; a = a2;
        b >>= 1;
    }
    return r;
}
static inline u64 mulmod(u64 a, u64 b, u64 m) {
#if defined(__SIZEOF_INT128__)
    return (u64)((unsigned __int128)a * b % m);
#else
    if (m < (1ULL << 50)) {
        u64 q = (u64)(((long double)a * (long double)b) / (long double)m);
        int64_t r = (int64_t)(a * b - q * m);
        while (r < 0) r += (int64_t)m;
        while ((u64)r >= m) r -= (int64_t)m;
        return (u64)r;
    }
    return mulmodSlow(a, b, m);
#endif
}
static inline u64 powmod(u64 a, u64 e, u64 m) {
    u64 r = 1; a %= m;
    while (e) { if (e & 1) r = mulmod(r, a, m); a = mulmod(a, a, m); e >>= 1; }
    return r;
}
static inline bool mrWitness(u64 a, u64 d, int s, u64 n) {
    a %= n; if (a == 0) return true;
    u64 x = powmod(a, d, n);
    if (x == 1 || x == n - 1) return true;
    for (int r = 1; r < s; ++r) { x = mulmod(x, x, n); if (x == n - 1) return true; }
    return false;
}
static inline bool isPrime64(u64 x) {
    if (x < 2) return false;
    static const u32 sp[12] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    for (u32 p : sp) { if (x == p) return true; if (x % p == 0) return false; }
    u64 d = x - 1; int s = __builtin_ctzll(d); d >>= s;
    if (x < 4759123141ULL) return mrWitness(2, d, s, x) && mrWitness(7, d, s, x) && mrWitness(61, d, s, x);
    static const u64 bases[7] = {2, 325, 9375, 28178, 450775, 9780504, 1795265022};
    for (u64 a : bases) if (!mrWitness(a, d, s, x)) return false;
    return true;
}

// Precompute bitset of even a <= N such that a^2 + 1 is prime!
static std::vector<uint8_t> gA2P1;

struct PreTask { u64 lo, hi; };
static void preWorker(void* arg) {
    PreTask* t = static_cast<PreTask*>(arg);
    for (u64 a = t->lo; a <= t->hi; a += 2) {
        if (isPrime64(a * a + 1)) gA2P1[a >> 1] = 1;
    }
}

struct TaskB1 {
    u64 lo, hi;
    u64 tot[32] = {0}, fail[32] = {0}, minEx[32];
    TaskB1() { std::fill(minEx, minEx + 32, ~0ULL); }
};

static void workerB1(void* arg) {
    TaskB1* t = static_cast<TaskB1*>(arg);
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        const int w = __builtin_popcountll(n);
        ++t->tot[w];
        bool ok = false;
        if (w >= 2) {
            const u64 lo = n ^ (1ULL << (63 - __builtin_clzll(n)));
            for (u64 a = lo & (0ULL - lo); a != 0; a = (a - lo) & lo) {
                if (gA2P1[a >> 1] && gA2P1[(n ^ a) >> 1]) { ok = true; break; }
            }
        }
        if (!ok) {
            ++t->fail[w];
            if (n < t->minEx[w]) t->minEx[w] = n;
        }
    }
}

struct TaskMinB {
    u64 lo, hi;
    u64 checked = 0, failed = 0;
    u32 maxB = 0; u64 maxBN = 0;
    u64 cntB[16] = {0}; // histogram for b = 1,3,5,7,9,11...
};

static void workerMinB(void* arg) {
    TaskMinB* t = static_cast<TaskMinB*>(arg);
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        if (__builtin_popcountll(n) < 2) continue;
        ++t->checked;
        const u64 lo = n ^ (1ULL << (63 - __builtin_clzll(n)));
        u32 foundB = 0;
        // First check b = 1 using precomputed table
        for (u64 a = lo & (0ULL - lo); a != 0; a = (a - lo) & lo) {
            if (gA2P1[a >> 1] && gA2P1[(n ^ a) >> 1]) { foundB = 1; break; }
        }
        if (!foundB) {
            for (u32 b = 3; b <= 2001 && !foundB; b += 2) {
                u64 b2 = (u64)b * b;
                for (u64 a = lo & (0ULL - lo); a != 0; a = (a - lo) & lo) {
                    u64 c = n ^ a;
                    if (isPrime64(a * a + b2) && isPrime64(c * c + b2)) { foundB = b; break; }
                }
            }
        }
        if (!foundB) ++t->failed;
        else {
            if (foundB > t->maxB || (foundB == t->maxB && n < t->maxBN)) { t->maxB = foundB; t->maxBN = n; }
            u32 idx = foundB >> 1;
            if (idx < 16) ++t->cntB[idx];
        }
    }
}

int main(int argc, char** argv) {
    using Clock = std::chrono::steady_clock;
    auto t0 = Clock::now();
    u64 N = argc > 1 ? (u64)std::llround(std::strtod(argv[1], nullptr)) : 1000000ULL;
    if (N & 1) --N;
    unsigned T = argc > 2 ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (T == 0) T = 1;

    // 1. Precompute a^2 + 1 primality for all even a <= N
    gA2P1.assign(N / 2 + 2, 0);
    {
        std::vector<PreTask> pt(T);
        u64 numA = N / 2 + 1;
        for (unsigned i = 0; i < T; ++i) {
            pt[i].lo = 2 * ((numA * i) / T);
            pt[i].hi = 2 * (((numA * (i + 1)) / T) - 1);
            if (pt[i].lo == 0) pt[i].lo = 2;
        }
        std::vector<gb::Thread> pool;
        for (unsigned i = 0; i < T; ++i) pool.emplace_back(preWorker, (void*)&pt[i]);
        for (auto& th : pool) th.join();
    }
    u64 a2p1Cnt = 0; for (uint8_t x : gA2P1) a2p1Cnt += x;
    double tPre = std::chrono::duration<double>(Clock::now() - t0).count();

    // 2. Census b = 1 Zero-Carry Gaussian Goldbach in [4, N]
    auto t1 = Clock::now();
    const u64 numEvens = (N - 4) / 2 + 1;
    std::vector<TaskB1> tb(T);
    for (unsigned i = 0; i < T; ++i) {
        tb[i].lo = 4 + 2 * ((numEvens * i) / T);
        tb[i].hi = 4 + 2 * (((numEvens * (i + 1)) / T) - 1);
    }
    {
        std::vector<gb::Thread> pool;
        for (unsigned i = 0; i < T; ++i) pool.emplace_back(workerB1, (void*)&tb[i]);
        for (auto& th : pool) th.join();
    }
    u64 tot[32] = {0}, fail[32] = {0}, minEx[32];
    std::fill(minEx, minEx + 32, ~0ULL);
    u64 gTot = 0, gFail = 0;
    for (auto& tk : tb) {
        for (int w = 0; w < 32; ++w) {
            tot[w] += tk.tot[w]; fail[w] += tk.fail[w];
            if (tk.minEx[w] < minEx[w]) minEx[w] = tk.minEx[w];
        }
    }
    for (int w = 0; w < 32; ++w) { gTot += tot[w]; gFail += fail[w]; }
    double tB1 = std::chrono::duration<double>(Clock::now() - t1).count();

    std::printf("=== 1. Zero-Carry Gaussian Goldbach (b = 1: a^2+1 & (n-a)^2+1 prime, a & (n-a) == 0) ===\n");
    std::printf("  N = %llu | primes a^2+1 (even a <= N): %llu (%.2f s) | census %.3f s (%uT)\n",
                (unsigned long long)N, (unsigned long long)a2p1Cnt, tPre, tB1, T);
    std::printf("  evens analyzed : %llu | carry-optimal (b=1) : %llu (%.5f%%) | exceptions : %llu\n",
                (unsigned long long)gTot, (unsigned long long)(gTot - gFail),
                100.0 * (gTot - gFail) / gTot, (unsigned long long)gFail);
    std::printf("  w = pop(n) |  exceptions /     total |   fail %%   | smallest exception g_1(w)\n");
    for (int w = 1; w < 32; ++w) {
        if (!tot[w]) continue;
        std::printf("  w=%2d       | %11llu / %9llu | %9.5f%% | ",
                    w, (unsigned long long)fail[w], (unsigned long long)tot[w],
                    100.0 * fail[w] / tot[w]);
        if (minEx[w] != ~0ULL) std::printf("%llu\n", (unsigned long long)minEx[w]);
        else std::printf("-\n");
    }
    std::printf("  g_1(1..) sequence :");
    for (int w = 1; w < 32 && minEx[w] != ~0ULL; ++w)
        std::printf("%s%llu", w == 1 ? " " : ", ", (unsigned long long)minEx[w]);
    std::printf("\n\n");

    // 3. Unrestricted odd b >= 1 census up to min(N, 200000)
    auto t2 = Clock::now();
    u64 Nb = std::min<u64>(N, 200000ULL);
    u64 numB = (Nb - 4) / 2 + 1;
    std::vector<TaskMinB> tm(T);
    for (unsigned i = 0; i < T; ++i) {
        tm[i].lo = 4 + 2 * ((numB * i) / T);
        tm[i].hi = 4 + 2 * (((numB * (i + 1)) / T) - 1);
    }
    {
        std::vector<gb::Thread> pool;
        for (unsigned i = 0; i < T; ++i) pool.emplace_back(workerMinB, (void*)&tm[i]);
        for (auto& th : pool) th.join();
    }
    u64 chk = 0, fl = 0; u32 maxB = 0; u64 maxBN = 0;
    u64 cntB[16] = {0};
    for (auto& tk : tm) {
        chk += tk.checked; fl += tk.failed;
        if (tk.maxB > maxB || (tk.maxB == maxB && tk.maxBN < maxBN)) { maxB = tk.maxB; maxBN = tk.maxBN; }
        for (int i = 0; i < 16; ++i) cntB[i] += tk.cntB[i];
    }
    double tB = std::chrono::duration<double>(Clock::now() - t2).count();
    std::printf("=== 2. Unrestricted Zero-Carry Gaussian Goldbach (odd b >= 1, pop(n) >= 2) | N = %llu | %.3f s ===\n",
                (unsigned long long)Nb, tB);
    std::printf("  verified (pop>=2) : %llu / %llu (failures = %llu)\n",
                (unsigned long long)(chk - fl), (unsigned long long)chk, (unsigned long long)fl);
    std::printf("  max minimal b     : b = %u at n = %llu (pop = %d)\n",
                maxB, (unsigned long long)maxBN, __builtin_popcountll(maxBN));
    std::printf("  b_min distribution: b=1:%.2f%% b=3:%.2f%% b=5:%.2f%% b=7:%.2f%% b>=9:%.2f%%\n",
                100.0 * cntB[0] / chk, 100.0 * cntB[1] / chk, 100.0 * cntB[2] / chk,
                100.0 * cntB[3] / chk, 100.0 * (chk - cntB[0] - cntB[1] - cntB[2] - cntB[3]) / chk);
    return 0;
}
