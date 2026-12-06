// orbit_hunt.cpp - Upper bounds for a(w) via residue-class ("orbit") families.
//
// a(13) - 2 = 0x118899998 has all of its bits at exponents = 0 or 3 (mod 4). That suggests
// searching only integers M = n - 2 whose set bits lie in a fixed union of residue classes
// mod m: such M concentrate 1 + s modulo small primes and fail far more often.
//
// For each family F (positions e in [1, 60] with e mod m in R) we enumerate the w-subsets of F in
// increasing numeric order (colex order on an ascending position list == numeric order), and stop
// at the first M with no carry-optimal prime pair. The minimum over families is an UPPER BOUND on
// a(w); it equals a(w) only if a(w) happens to lie in one of the families.
//
// Build: g++ -O3 -march=native -std=c++14 -Wall -Wno-format orbit_hunt.cpp -o orbit_hunt
// Usage: orbit_hunt [w_min] [w_max] [seconds_per_family] [threads]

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

typedef uint64_t u64;
typedef uint32_t u32;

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

static inline int ctz64(u64 x) { return __builtin_ctzll(x); }
static inline int clz64(u64 x) { return __builtin_clzll(x); }

static u64 mulmodSlow(u64 a, u64 b, u64 m) {
    u64 r = 0; a %= m;
    while (b) {
        if (b & 1) { r += a; if (r >= m || r < a) r -= m; }
        u64 a2 = a + a; if (a2 >= m || a2 < a) a2 -= m; a = a2;
        b >>= 1;
    }
    return r;
}

// Fast mulmod: x87/double is exact for m < 2^50 even under Windows 53-bit FPU mode;
// exact shift-add fallback for m >= 2^50 (or __int128 on 64-bit compilers).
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
static inline bool smallFactor(u64 x) {
    const u32 hi = (u32)(x >> 32), lo = (u32)x;
    const u32 rA = (hi % 15015u) * (u32)((1ULL << 32) % 15015u) + (lo % 15015u);
    if (rA % 3u == 0 || rA % 5u == 0 || rA % 7u == 0 || rA % 11u == 0 || rA % 13u == 0) return true;
    const u32 rB = (hi % 7429u) * (u32)((1ULL << 32) % 7429u) + (lo % 7429u);
    if (rB % 17u == 0 || rB % 19u == 0 || rB % 23u == 0) return true;
    const u32 rC = (hi % 33263u) * (u32)((1ULL << 32) % 33263u) + (lo % 33263u);
    if (rC % 29u == 0 || rC % 31u == 0 || rC % 37u == 0) return true;
    return false;
}

static const u32 BITSET_MAX = 1u << 26;
static std::vector<u64> gBits;

static inline bool isOddPrime(u64 x) {
    if (x < BITSET_MAX) { u32 i = (u32)(x >> 1); return (gBits[i >> 6] >> (i & 63)) & 1ULL; }
    if (smallFactor(x)) return false;
    u64 d = x - 1; int s = ctz64(d); d >>= s;
    if (x < 4759123141ULL) return mrWitness(2, d, s, x) && mrWitness(7, d, s, x) && mrWitness(61, d, s, x);
    if (x < 3474749660383ULL) {
        static const u64 b6[6] = {2, 3, 5, 7, 11, 13};
        for (int i = 0; i < 6; ++i) if (!mrWitness(b6[i], d, s, x)) return false;
        return true;
    }
    static const u64 sinclair[7] = {2, 325, 9375, 28178, 450775, 9780504, 1795265022};
    for (int i = 0; i < 7; ++i) if (!mrWitness(sinclair[i], d, s, x)) return false;
    return true;
}

static inline bool hasZeroExcess(u64 M) {
    const u64 lo = M ^ (1ULL << (63 - clz64(M)));
    for (u64 s = lo & (0ULL - lo); s != 0; s = (s - lo) & lo)
        if (isOddPrime(1ULL | s) && isOddPrime(1ULL | (M ^ s))) return true;
    return false;
}

static inline u64 gosperNext(u64 x) {
    u64 c = x & (0ULL - x), r = x + c;
    return (((r ^ x) >> 2) / c) | r;
}

struct Family {
    int m;
    std::vector<int> res;
    std::vector<int> pos;
    std::string name;
};

struct Job {
    int w;
    double budget;
    std::vector<Family> fams;
    std::atomic<size_t> next{0};
    std::atomic<u64> bestM{~0ULL};
    std::vector<int> status;      // 0 = found, 1 = exhausted below 2^61, 2 = pruned by a smaller hit, 3 = timeout
    std::vector<u64> famBest;
    std::vector<u64> tested;
};

static void worker(void* arg) {
    using Clock = std::chrono::steady_clock;
    Job* job = static_cast<Job*>(arg);
    for (;;) {
        const size_t f = job->next.fetch_add(1);
        if (f >= job->fams.size()) return;
        const std::vector<int>& P = job->fams[f].pos;
        const int n = (int)P.size(), w = job->w;
        job->status[f] = 1;
        if (n < w) continue;
        auto t0 = Clock::now();
        u64 comb = (w >= 64) ? ~0ULL : ((1ULL << w) - 1);
        const u64 stop = 1ULL << n;
        u64 cnt = 0;
        while (comb < stop) {
            u64 M = 0;
            for (u64 c = comb; c; c &= c - 1) M |= 1ULL << P[ctz64(c)];
            if (M >= job->bestM.load(std::memory_order_relaxed)) { job->status[f] = 2; break; }
            ++cnt;
            if (!hasZeroExcess(M)) {
                job->famBest[f] = M;
                job->status[f] = 0;
                u64 prev = job->bestM.load();
                while (M < prev && !job->bestM.compare_exchange_weak(prev, M)) {}
                break;
            }
            if ((cnt & 1023) == 0 &&
                std::chrono::duration<double>(Clock::now() - t0).count() > job->budget) {
                job->status[f] = 3;
                break;
            }
            comb = gosperNext(comb);
        }
        job->tested[f] = cnt;
    }
}

int main(int argc, char** argv) {
    using Clock = std::chrono::steady_clock;
    const int wMin = argc > 1 ? std::atoi(argv[1]) : 13;
    const int wMax = argc > 2 ? std::atoi(argv[2]) : 16;
    const double budget = argc > 3 ? std::atof(argv[3]) : 120.0;
    unsigned T = argc > 4 ? (unsigned)std::atoi(argv[4]) : gb::hardwareThreads();
    if (T == 0) T = 1;

    gBits.assign(BITSET_MAX / 128 + 2, ~0ULL);
    gBits[0] &= ~1ULL;
    for (u32 p = 3; p * p < BITSET_MAX; p += 2)
        if ((gBits[(p >> 1) >> 6] >> ((p >> 1) & 63)) & 1ULL)
            for (u32 m = p * p; m < BITSET_MAX; m += 2 * p)
                gBits[(m >> 1) >> 6] &= ~(1ULL << ((m >> 1) & 63));

    // Residue families: pairs mod 4 first (strongest known family sets bestM immediately),
    // then single classes mod 3/4, pairs mod 5/6/8/10, and triples mod 6/8/12.
    std::vector<Family> fams;
    auto add = [&](int m, std::vector<int> res) {
        Family F; F.m = m; F.res = res;
        F.name = "mod " + std::to_string(m) + " {";
        for (size_t i = 0; i < res.size(); ++i) F.name += (i ? "," : "") + std::to_string(res[i]);
        F.name += "}";
        for (int e = 1; e <= 60; ++e)
            for (int r : res) if (e % m == r) { F.pos.push_back(e); break; }
        fams.push_back(F);
    };
    for (int a = 0; a < 4; ++a) for (int b = a + 1; b < 4; ++b) add(4, {a, b});
    for (int a = 0; a < 3; ++a) add(3, {a});
    for (int a = 0; a < 4; ++a) add(4, {a});
    for (int a = 0; a < 5; ++a) for (int b = a + 1; b < 5; ++b) add(5, {a, b});
    for (int a = 0; a < 6; ++a) for (int b = a + 1; b < 6; ++b) add(6, {a, b});
    for (int a = 0; a < 6; ++a) for (int b = a + 1; b < 6; ++b) for (int c = b + 1; c < 6; ++c) {
        if ((a % 2 == b % 2) && (b % 2 == c % 2)) continue;
        add(6, {a, b, c});
    }
    for (int a = 0; a < 8; ++a) for (int b = a + 1; b < 8; ++b) add(8, {a, b});
    for (int a = 0; a < 8; ++a) for (int b = a + 1; b < 8; ++b) for (int c = b + 1; c < 8; ++c)
        add(8, {a, b, c});
    for (int a = 0; a < 10; ++a) for (int b = a + 1; b < 10; ++b) add(10, {a, b});
    for (int a = 0; a < 12; ++a) for (int b = a + 1; b < 12; ++b) for (int c = b + 1; c < 12; ++c) {
        if ((a % 4 == b % 4) && (b % 4 == c % 4)) continue;
        add(12, {a, b, c});
    }

    std::printf("orbit_hunt: %zu residue families, %.0f s budget per family, %u threads\n\n",
                fams.size(), budget, T);
    std::printf("  w |         upper bound on a(w) |              hex | bits | family            | found/exh/pruned/timeout | time (s)\n");
    for (int w = wMin; w <= wMax; ++w) {
        auto t0 = Clock::now();
        Job job;
        job.w = w; job.budget = budget; job.fams = fams;
        job.status.assign(fams.size(), 1);
        job.famBest.assign(fams.size(), ~0ULL);
        job.tested.assign(fams.size(), 0);
        std::vector<gb::Thread> pool;
        for (unsigned t = 0; t < T; ++t) pool.emplace_back(worker, (void*)&job);
        for (auto& th : pool) th.join();
        int cnt[4] = {0, 0, 0, 0};
        for (int s : job.status) ++cnt[s];
        const u64 best = job.bestM.load();
        std::string fam = "-";
        for (size_t f = 0; f < fams.size(); ++f) if (job.famBest[f] == best) fam = fams[f].name;
        const double el = std::chrono::duration<double>(Clock::now() - t0).count();
        if (best != ~0ULL) {
            const u64 n = best + 2;
            std::printf(" %2d | %27llu | %16llX |  %2d  | %-17s | %2d/%2d/%2d/%2d              | %8.1f\n",
                        w, (unsigned long long)n, (unsigned long long)n, 64 - clz64(n), fam.c_str(),
                        cnt[0], cnt[1], cnt[2], cnt[3], el);
        } else {
            std::printf(" %2d | %27s | %16s |   -  | %-17s | %2d/%2d/%2d/%2d              | %8.1f\n",
                        w, "none found", "-", "-", cnt[0], cnt[1], cnt[2], cnt[3], el);
        }
        std::fflush(stdout);
    }
    return 0;
}
