// eisenstein_carry.cpp - Zero-Carry Eisenstein Prime Goldbach in Z[omega] (12T CPU)
//
// Expresses even n = (a + b*omega) + ((n - a) - b*omega) with a & (n - a) == 0 (zero binary carries)
// such that both norms N(a + b*omega) = a^2 - a*b + b^2 and N((n-a) - b*omega) = (n-a)^2 + (n-a)*b + b^2
// are rational primes (= 1 mod 3, or 3).
//
// Mode 1: Fixed b = 1 (Euler's a^2 - a + 1 and c^2 + c + 1 primes) up to N = 10^7.
// Mode 2: Unrestricted b >= 1 up to N = 2*10^5 (all even n with pop(n) >= 2).
//
// Build: g++ -O3 -march=native -std=c++14 -Wall -Wno-format eisenstein_carry.cpp -o eisenstein_carry
// Usage: eisenstein_carry [N=1e7] [threads]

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

// Precompute bitsets for even a <= N:
// gMinus[a>>1] = isPrime(a^2 - a + 1), gPlus[a>>1] = isPrime(a^2 + a + 1)
static std::vector<uint8_t> gMinus, gPlus;

struct PreTask { u64 lo, hi; };
static void preWorker(void* arg) {
    PreTask* t = static_cast<PreTask*>(arg);
    for (u64 a = t->lo; a <= t->hi; a += 2) {
        if (isPrime64(a * a - a + 1)) gMinus[a >> 1] = 1;
        if (isPrime64(a * a + a + 1)) gPlus[a >> 1] = 1;
    }
}

struct TaskB1 {
    u64 lo, hi;
    u64 tot[32] = {0}, fail[32] = {0}, minEx[32];
    u64 totM3[3] = {0}, failM3[3] = {0};
    TaskB1() { std::fill(minEx, minEx + 32, ~0ULL); }
};

static void workerB1(void* arg) {
    TaskB1* t = static_cast<TaskB1*>(arg);
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        const int w = __builtin_popcountll(n);
        const int r3 = (int)(n % 3);
        ++t->tot[w]; ++t->totM3[r3];
        bool ok = false;
        if (w >= 2) {
            // Check both orientations: (a, n^a) with (minus, plus) or (plus, minus)
            const u64 lo = n ^ (1ULL << (63 - __builtin_clzll(n)));
            for (u64 a = lo & (0ULL - lo); a != 0; a = (a - lo) & lo) {
                u64 c = n ^ a;
                if ((gMinus[a >> 1] && gPlus[c >> 1]) || (gPlus[a >> 1] && gMinus[c >> 1])) {
                    ok = true; break;
                }
            }
        }
        if (!ok) {
            ++t->fail[w]; ++t->failM3[r3];
            if (n < t->minEx[w]) t->minEx[w] = n;
        }
    }
}

struct TaskMinB {
    u64 lo, hi;
    u64 checked = 0, failed = 0;
    u32 maxB = 0; u64 maxBN = 0;
};

static void workerMinB(void* arg) {
    TaskMinB* t = static_cast<TaskMinB*>(arg);
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        if (__builtin_popcountll(n) < 2) continue;
        ++t->checked;
        const u64 lo = n ^ (1ULL << (63 - __builtin_clzll(n)));
        u32 foundB = 0;
        for (u64 a = lo & (0ULL - lo); a != 0; a = (a - lo) & lo) {
            u64 c = n ^ a;
            if ((gMinus[a >> 1] && gPlus[c >> 1]) || (gPlus[a >> 1] && gMinus[c >> 1])) {
                foundB = 1; break;
            }
        }
        if (!foundB) {
            for (u32 b = 3; b <= 2001 && !foundB; b += 2) {
                u64 b2 = (u64)b * b;
                for (u64 a = lo & (0ULL - lo); a != 0; a = (a - lo) & lo) {
                    u64 c = n ^ a;
                    if ((isPrime64(a * a - a * b + b2) && isPrime64(c * c + c * b + b2)) ||
                        (isPrime64(a * a + a * b + b2) && isPrime64(c * c - c * b + b2))) {
                        foundB = b; break;
                    }
                }
            }
        }
        if (!foundB) ++t->failed;
        else if (foundB > t->maxB || (foundB == t->maxB && n < t->maxBN)) { t->maxB = foundB; t->maxBN = n; }
    }
}

int main(int argc, char** argv) {
    using Clock = std::chrono::steady_clock;
    auto t0 = Clock::now();
    u64 N = argc > 1 ? (u64)std::llround(std::strtod(argv[1], nullptr)) : 10000000ULL;
    if (N & 1) --N;
    unsigned T = argc > 2 ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (T == 0) T = 1;

    gMinus.assign(N / 2 + 2, 0);
    gPlus.assign(N / 2 + 2, 0);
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
    double tPre = std::chrono::duration<double>(Clock::now() - t0).count();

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
    u64 tot[32] = {0}, fail[32] = {0}, minEx[32], totM3[3] = {0}, failM3[3] = {0};
    std::fill(minEx, minEx + 32, ~0ULL);
    u64 gTot = 0, gFail = 0;
    for (auto& tk : tb) {
        for (int w = 0; w < 32; ++w) {
            tot[w] += tk.tot[w]; fail[w] += tk.fail[w];
            if (tk.minEx[w] < minEx[w]) minEx[w] = tk.minEx[w];
        }
        for (int r = 0; r < 3; ++r) { totM3[r] += tk.totM3[r]; failM3[r] += tk.failM3[r]; }
    }
    for (int w = 0; w < 32; ++w) { gTot += tot[w]; gFail += fail[w]; }
    double tB1 = std::chrono::duration<double>(Clock::now() - t1).count();

    std::printf("=== 1. Zero-Carry Eisenstein Goldbach (b = 1: a^2-a+1 & c^2+c+1 prime) | N = %llu ===\n", (unsigned long long)N);
    std::printf("  precompute %.2f s | census %.3f s (%uT) | carry-optimal : %.5f%% (%llu / %llu)\n",
                tPre, tB1, T, 100.0 * (gTot - gFail) / gTot, (unsigned long long)(gTot - gFail), (unsigned long long)gTot);
    std::printf("  fail %% by n mod 3 : 0:%.4f%%  1:%.4f%%  2:%.4f%%\n",
                100.0 * failM3[0] / totM3[0], 100.0 * failM3[1] / totM3[1], 100.0 * failM3[2] / totM3[2]);
    std::printf("  w = pop(n) |  exceptions /     total |   fail %%   | smallest exception e_1(w)\n");
    for (int w = 1; w < 24; ++w) {
        if (!tot[w]) continue;
        std::printf("  w=%2d       | %11llu / %9llu | %9.5f%% | ",
                    w, (unsigned long long)fail[w], (unsigned long long)tot[w], 100.0 * fail[w] / tot[w]);
        if (minEx[w] != ~0ULL) std::printf("%llu\n", (unsigned long long)minEx[w]); else std::printf("-\n");
    }
    std::printf("  e_1(1..) sequence :");
    for (int w = 1; w < 32 && minEx[w] != ~0ULL; ++w)
        std::printf("%s%llu", w == 1 ? " " : ", ", (unsigned long long)minEx[w]);
    std::printf("\n\n");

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
    for (auto& tk : tm) {
        chk += tk.checked; fl += tk.failed;
        if (tk.maxB > maxB || (tk.maxB == maxB && tk.maxBN < maxBN)) { maxB = tk.maxB; maxBN = tk.maxBN; }
    }
    double tB = std::chrono::duration<double>(Clock::now() - t2).count();
    std::printf("=== 2. Unrestricted Zero-Carry Eisenstein Goldbach (odd b >= 1) | N = %llu | %.3f s ===\n",
                (unsigned long long)Nb, tB);
    std::printf("  verified (pop>=2) : %llu / %llu (failures = %llu) | max minimal b = %u at n = %llu\n",
                (unsigned long long)(chk - fl), (unsigned long long)chk, (unsigned long long)fl,
                maxB, (unsigned long long)maxBN);
    return 0;
}
