// covering_3class.cpp - 3-Class Modular Covering Systems for Carry-Optimal Goldbach (12T CPU)
//
// Splits w = w0 + w1 + w2 bits across THREE residue classes {e0, e1, e2} (mod L),
// packing bits 3x denser than 1-class coverings (~max(w0,w1,w2)*L bits instead of ~w*L bits).
//
// Build: g++ -O3 -march=native -std=c++14 -Wall -Wno-format covering_3class.cpp -o covering_3class
// Usage: covering_3class

#define __USE_MINGW_ANSI_STDIO 1
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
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

static u32 powMod32(u32 a, u32 e, u32 m) {
    u64 r = 1, base = a % m;
    while (e) { if (e & 1) r = (r * base) % m; base = (base * base) % m; e >>= 1; }
    return (u32)r;
}
static u32 ord2(u32 p) {
    u32 d = p - 1, ord = d, tmp = d;
    for (u32 f = 2; f * f <= tmp; ++f) {
        if (tmp % f == 0) {
            while (tmp % f == 0) tmp /= f;
            while (ord % f == 0 && powMod32(2, ord / f, p) == 1) ord /= f;
        }
    }
    if (tmp > 1) while (ord % tmp == 0 && powMod32(2, ord / tmp, p) == 1) ord /= tmp;
    return ord;
}

struct Hit3 {
    u32 L = 0, e0 = 0, e1 = 0, e2 = 0;
    int w0 = 0, w1 = 0, w2 = 0, bits = 999999;
};

struct Triple { u32 L, e0, e1, e2; };

static const int MAX_W = 24;
static std::vector<u32> gPrimes, gOrders;
static std::vector<Triple> gWork;
static std::atomic<size_t> gNext{0};

struct ThreadRes {
    Hit3 best[MAX_W + 1];
};

static void worker(void* arg) {
    ThreadRes* res = static_cast<ThreadRes*>(arg);
    u32 curL = 0;
    std::vector<u32> pL;
    std::vector<std::vector<u32>> p2;

    for (;;) {
        size_t idx = gNext.fetch_add(1);
        if (idx >= gWork.size()) return;
        const Triple tr = gWork[idx];
        if (tr.L != curL) {
            curL = tr.L;
            pL.clear();
            for (size_t i = 0; i < gPrimes.size(); ++i)
                if (curL % gOrders[i] == 0) pL.push_back(gPrimes[i]);
            p2.assign(curL, std::vector<u32>(pL.size()));
            for (u32 e = 0; e < curL; ++e)
                for (size_t i = 0; i < pL.size(); ++i)
                    p2[e][i] = powMod32(2, e, pL[i]);
        }
        const size_t nP = pL.size();
        const u32 L = tr.L, e0 = tr.e0, e1 = tr.e1, e2 = tr.e2;

        for (int w = 6; w <= MAX_W; ++w) {
            // Lower bound on bits for any 3-way split of w
            int minMaxW = (w + 2) / 3;
            int lb = (minMaxW - 1) * (int)L + (int)e0 + 1;
            if (lb >= res->best[w].bits) continue;

            for (int w0 = 1; w0 <= w / 3; ++w0) {
                for (int w1 = w0; w1 <= (w - w0) / 2; ++w1) {
                    int w2 = w - w0 - w1;
                    // Test all 6 permutations of (w0, w1, w2) assigned to (e0, e1, e2) -> just distinct sizes
                    // Since e0 < e1 < e2, try all distinct assignments of sizes to (e0, e1, e2)
                    int perms[6][3] = {
                        {w0, w1, w2}, {w0, w2, w1}, {w1, w0, w2},
                        {w1, w2, w0}, {w2, w0, w1}, {w2, w1, w0}
                    };
                    for (int pi = 0; pi < 6; ++pi) {
                        bool dup = false;
                        for (int pj = 0; pj < pi; ++pj)
                            if (perms[pi][0] == perms[pj][0] && perms[pi][1] == perms[pj][1]) { dup = true; break; }
                        if (dup) continue;
                        int a0 = perms[pi][0], a1 = perms[pi][1], a2 = perms[pi][2];
                        int quickMax = std::max({(a0 - 1) * (int)L + (int)e0,
                                                 (a1 - 1) * (int)L + (int)e1,
                                                 (a2 - 1) * (int)L + (int)e2}) + 1;
                        if (quickMax >= res->best[w].bits) continue;

                        bool ok = true;
                        u32 maxP = 0;
                        for (int r0 = 0; r0 <= a0 && ok; ++r0) {
                            for (int r1 = 0; r1 <= a1 && ok; ++r1) {
                                for (int r2 = 0; r2 <= a2; ++r2) {
                                    if ((r0 == 0 && r1 == 0 && r2 == 0) ||
                                        (r0 == a0 && r1 == a1 && r2 == a2)) continue;
                                    int c0 = a0 - r0, c1 = a1 - r1, c2 = a2 - r2;
                                    if (r0 > c0 || (r0 == c0 && (r1 > c1 || (r1 == c1 && r2 > c2)))) continue;
                                    bool hit = false;
                                    for (size_t i = 0; i < nP; ++i) {
                                        u32 l = pL[i];
                                        u32 v1 = (1 + p2[e0][i] * r0 + p2[e1][i] * r1 + p2[e2][i] * r2) % l;
                                        if (v1 == 0) { hit = true; if (l > maxP) maxP = l; break; }
                                        u32 v2 = (1 + p2[e0][i] * c0 + p2[e1][i] * c1 + p2[e2][i] * c2) % l;
                                        if (v2 == 0) { hit = true; if (l > maxP) maxP = l; break; }
                                    }
                                    if (!hit) { ok = false; break; }
                                }
                            }
                        }
                        if (ok) {
                            u32 k0 = 0; while (k0 * L + e0 < 20 && (1U << (k0 * L + e0)) <= std::max(maxP, 1U)) ++k0;
                            u32 k1 = 0; while (k1 * L + e1 < 20 && (1U << (k1 * L + e1)) <= std::max(maxP, 1U)) ++k1;
                            u32 k2 = 0; while (k2 * L + e2 < 20 && (1U << (k2 * L + e2)) <= std::max(maxP, 1U)) ++k2;
                            int bits = std::max({(int)((k0 + a0 - 1) * L + e0),
                                                 (int)((k1 + a1 - 1) * L + e1),
                                                 (int)((k2 + a2 - 1) * L + e2)}) + 1;
                            if (bits < res->best[w].bits)
                                res->best[w] = {L, e0, e1, e2, a0, a1, a2, bits};
                        }
                    }
                }
            }
        }
    }
}

int main() {
    const u32 PLIM = 50000;
    std::vector<uint8_t> isComp(PLIM + 1, 0);
    for (u32 i = 3; i <= PLIM; i += 2) {
        if (!isComp[i]) {
            gPrimes.push_back(i);
            gOrders.push_back(ord2(i));
            if ((u64)i * i <= PLIM)
                for (u32 j = i * i; j <= PLIM; j += 2 * i) isComp[j] = 1;
        }
    }

    for (u32 L : {6u, 8u, 12u, 18u, 20u, 24u}) {
        for (u32 e0 = 0; e0 < L; ++e0)
            for (u32 e1 = e0 + 1; e1 < L; ++e1)
                for (u32 e2 = e1 + 1; e2 < L; ++e2)
                    gWork.push_back({L, e0, e1, e2});
    }

    unsigned T = gb::hardwareThreads();
    if (T == 0) T = 1;
    std::vector<ThreadRes> tres(T);
    std::vector<gb::Thread> pool;
    for (unsigned t = 0; t < T; ++t) pool.emplace_back(worker, (void*)&tres[t]);
    for (auto& th : pool) th.join();

    Hit3 best[MAX_W + 1];
    for (auto& tr : tres)
        for (int w = 6; w <= MAX_W; ++w)
            if (tr.best[w].bits < best[w].bits) best[w] = tr.best[w];

    // Known 2-class best bit-lengths from covering_2class.cpp for comparison
    const int b2[25] = {0,0,0,0,9,16,13,20,28,36,39,78,72,95,83,118,134,108,110,156,180,204,228,252,274};

    std::printf("=== 3-Class vs Best(1,2)-Class Constructive Bit-Length (w = 6..%d, %zu triples, %uT) ===\n",
                MAX_W, gWork.size(), T);
    std::printf("  w | Best(1,2) | 3-Class (L, {e0,e1,e2}, w0+w1+w2) -> bits | Savings vs 2-Class\n");
    std::printf("----+-----------+-------------------------------------------+-------------------\n");
    for (int w = 6; w <= MAX_W; ++w) {
        if (!best[w].L) {
            std::printf(" %2d | %4d bits | none                                      | -\n", w, b2[w]);
            continue;
        }
        int diff = b2[w] - best[w].bits;
        std::printf(" %2d | %4d bits | L=%2u {%2u,%2u,%2u} %2d+%2d+%2d -> %4d bits   | %+4d bits%s\n",
                    w, b2[w], best[w].L, best[w].e0, best[w].e1, best[w].e2,
                    best[w].w0, best[w].w1, best[w].w2, best[w].bits,
                    diff, diff > 0 ? "  <-- NEW RECORD!" : "");
    }
    return 0;
}
