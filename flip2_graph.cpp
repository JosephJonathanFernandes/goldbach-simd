// flip2_graph.cpp - Hamming Distance <= 2 (G_{<=2}) & Exact Distance 2 (G_2) Prime Graphs
//
// 1. G_{<=2}(N): odd primes p, q connected iff popcount(p ^ q) in {1, 2}.
//    2-bit flips change d(p) = w_even - w_odd by {-2, 0, +2}, jumping right over the Mod-3 walls of G_1!
// 2. G_2(N): odd primes p, q connected iff popcount(p ^ q) == 2 (exact 2-bit flip).
//    Theorem (Evil/Odious Disconnection): every 2-bit flip preserves popcount(p) mod 2, so G_2(inf)
//    splits unconditionally into TWO disconnected halves: Evil primes (even popcount, p = 3, 5, 17, ...)
//    and Odious primes (odd popcount, p = 7, 11, 13, 19, ...).
//
// Build: g++ -O3 -march=native -std=c++14 -Wall -Wno-format flip2_graph.cpp -o flip2_graph
// Usage: flip2_graph [N=1048576]

#define __USE_MINGW_ANSI_STDIO 1
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

typedef uint64_t u64;
typedef uint32_t u32;

static void analyzeGraph(const std::vector<u32>& primes, const std::vector<int32_t>& idOf,
                         u32 N, int maxBits, bool includeDist1, const char* title) {
    using Clock = std::chrono::steady_clock;
    auto t0 = Clock::now();
    const u32 V = (u32)primes.size();

    std::vector<int32_t> dist(V, -1);
    std::vector<u32> q;
    q.reserve(V);

    // Find all components, recording component sizes, min prime, and BFS eccentricity from min prime
    struct Comp { u32 size, minP, maxDist, farP; };
    std::vector<Comp> comps;
    u32 isoCnt = 0;
    u64 edges2 = 0;

    for (u32 start = 0; start < V; ++start) {
        if (dist[start] >= 0) continue;
        size_t qStart = q.size();
        dist[start] = 0;
        q.push_back(start);
        u32 maxD = 0, farP = primes[start];
        for (size_t head = qStart; head < q.size(); ++head) {
            u32 u = q[head];
            u32 p = primes[u];
            int32_t nd = dist[u] + 1;
            if (includeDist1) {
                for (int b = 1; b < maxBits; ++b) {
                    u32 nb = p ^ (1U << b);
                    if (nb >= 3 && nb < N) {
                        int32_t v = idOf[nb >> 1];
                        if (v >= 0) {
                            ++edges2;
                            if (dist[v] < 0) {
                                dist[v] = nd; q.push_back((u32)v);
                                if ((u32)nd > maxD) { maxD = (u32)nd; farP = nb; }
                            }
                        }
                    }
                }
            }
            for (int b1 = 1; b1 < maxBits; ++b1) {
                u32 p1 = p ^ (1U << b1);
                for (int b2 = b1 + 1; b2 < maxBits; ++b2) {
                    u32 nb = p1 ^ (1U << b2);
                    if (nb >= 3 && nb < N) {
                        int32_t v = idOf[nb >> 1];
                        if (v >= 0) {
                            ++edges2;
                            if (dist[v] < 0) {
                                dist[v] = nd; q.push_back((u32)v);
                                if ((u32)nd > maxD) { maxD = (u32)nd; farP = nb; }
                            }
                        }
                    }
                }
            }
        }
        u32 sz = (u32)(q.size() - qStart);
        if (sz == 1) ++isoCnt;
        comps.push_back({sz, primes[start], maxD, farP});
    }
    std::sort(comps.begin(), comps.end(), [](const Comp& a, const Comp& b) { return a.size > b.size; });

    double secs = std::chrono::duration<double>(Clock::now() - t0).count();
    std::printf("=== %s | N = %u | %.3f s ===\n", title, N, secs);
    std::printf("  vertices : %u | edges : %llu (mean deg = %.2f) | total components : %zu | isolated : %u\n",
                V, (unsigned long long)(edges2 / 2), (double)edges2 / V, comps.size(), isoCnt);
    for (size_t i = 0; i < comps.size() && i < 4; ++i) {
        std::printf("  comp #%zu : size = %6u (%.4f%%) | min p = %u (pop=%d) | max dist = %u (at %u)\n",
                    i + 1, comps[i].size, 100.0 * comps[i].size / V,
                    comps[i].minP, __builtin_popcount(comps[i].minP),
                    comps[i].maxDist, comps[i].farP);
    }
    std::printf("\n");
}

int main(int argc, char** argv) {
    u32 N = argc > 1 ? (u32)std::llround(std::strtod(argv[1], nullptr)) : (1U << 20);
    int maxBits = 31 - __builtin_clz(N);
    if ((1U << maxBits) < N) ++maxBits;

    std::vector<uint8_t> isComp(N / 2 + 1, 0);
    isComp[0] = 1;
    for (u32 p = 3; (u64)p * p < N; p += 2)
        if (!isComp[p >> 1])
            for (u32 m = p * p; m < N; m += 2 * p) isComp[m >> 1] = 1;

    std::vector<u32> primes;
    std::vector<int32_t> idOf(N / 2 + 1, -1);
    for (u32 x = 3; x < N; x += 2) {
        if (!isComp[x >> 1]) {
            idOf[x >> 1] = (int32_t)primes.size();
            primes.push_back(x);
        }
    }

    analyzeGraph(primes, idOf, N, maxBits, true,  "Hamming <= 2 Prime Graph G_{<=2}(N)");
    analyzeGraph(primes, idOf, N, maxBits, false, "Exact 2-Bit-Flip Prime Graph G_2(N) [Evil vs Odious]");
    return 0;
}
