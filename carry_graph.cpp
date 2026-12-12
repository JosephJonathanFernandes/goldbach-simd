// carry_graph.cpp - 1-Bit-Flip Prime Graph G_1(N) Analysis (Giant Component, Islands, Diameter, Degree)
//
// Vertices: odd primes p in [3, N].
// Edges: p -- q iff popcount(p ^ q) == 1 (exact 1-bit flip, i.e., |q - p| = 2^a with zero borrows!).
//
// Computes exact graph invariants up to N (default 10^7):
//   - Giant component size & fraction of all odd primes
//   - Exact eccentricity / max BFS distance from p = 3
//   - Isolated primes ("1-bit-flip prime islands" with degree 0 in G_1(N)) & first 20 islands
//   - Maximum degree prime in G_1(N) & degree distribution
//
// Build: g++ -O3 -march=native -std=c++14 -Wall -Wno-format carry_graph.cpp -o carry_graph
// Usage: carry_graph [N=1e7]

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

int main(int argc, char** argv) {
    using Clock = std::chrono::steady_clock;
    auto t0 = Clock::now();
    u32 N = argc > 1 ? (u32)std::llround(std::strtod(argv[1], nullptr)) : 10000000U;
    int maxBits = 32 - __builtin_clz(N);

    // Sieve odd primes up to N and assign dense vertex IDs
    std::vector<uint8_t> isComp(N / 2 + 1, 0);
    isComp[0] = 1; // 1 is not prime
    for (u32 p = 3; (u64)p * p <= N; p += 2)
        if (!isComp[p >> 1])
            for (u32 m = p * p; m <= N; m += 2 * p) isComp[m >> 1] = 1;

    std::vector<u32> primes;
    std::vector<int32_t> idOf(N / 2 + 1, -1);
    for (u32 x = 3; x <= N; x += 2) {
        if (!isComp[x >> 1]) {
            idOf[x >> 1] = (int32_t)primes.size();
            primes.push_back(x);
        }
    }
    const u32 V = (u32)primes.size();

    // Degree stats + isolated islands
    u64 edges2 = 0;
    u32 maxDeg = 0, maxDegP = 0;
    u32 isoCnt = 0;
    std::vector<u32> firstIso;
    u32 degHist[32] = {0};

    for (u32 i = 0; i < V; ++i) {
        u32 p = primes[i];
        u32 deg = 0;
        for (int b = 1; b < maxBits; ++b) {
            u32 q = p ^ (1U << b);
            if (q >= 3 && q <= N && idOf[q >> 1] >= 0) ++deg;
        }
        edges2 += deg;
        if (deg < 32) ++degHist[deg];
        if (deg == 0) {
            ++isoCnt;
            if (firstIso.size() < 20) firstIso.push_back(p);
        }
        if (deg > maxDeg) { maxDeg = deg; maxDegP = p; }
    }

    // BFS from p = 3 (vertex 0) to measure giant component & exact max distance from 3
    std::vector<int32_t> dist(V, -1);
    std::vector<u32> q;
    q.reserve(V);
    dist[0] = 0;
    q.push_back(0);
    u32 maxDist = 0, farthestP = 3;
    for (size_t head = 0; head < q.size(); ++head) {
        u32 u = q[head];
        u32 p = primes[u];
        int32_t d = dist[u] + 1;
        for (int b = 1; b < maxBits; ++b) {
            u32 nb = p ^ (1U << b);
            if (nb >= 3 && nb <= N) {
                int32_t v = idOf[nb >> 1];
                if (v >= 0 && dist[v] < 0) {
                    dist[v] = d;
                    q.push_back((u32)v);
                    if ((u32)d > maxDist) { maxDist = (u32)d; farthestP = nb; }
                }
            }
        }
    }
    const u32 giantSize = (u32)q.size();

    // Count remaining non-giant non-isolated components (small components of size >= 2)
    u32 smallComps = 0, maxSmallComp = 0;
    for (u32 i = 0; i < V; ++i) {
        if (dist[i] >= 0) continue;
        // BFS from i
        size_t start = q.size();
        dist[i] = 0;
        q.push_back(i);
        for (size_t head = start; head < q.size(); ++head) {
            u32 p = primes[q[head]];
            for (int b = 1; b < maxBits; ++b) {
                u32 nb = p ^ (1U << b);
                if (nb >= 3 && nb <= N) {
                    int32_t v = idOf[nb >> 1];
                    if (v >= 0 && dist[v] < 0) { dist[v] = 1; q.push_back((u32)v); }
                }
            }
        }
        u32 sz = (u32)(q.size() - start);
        if (sz >= 2) { ++smallComps; if (sz > maxSmallComp) maxSmallComp = sz; }
    }

    double secs = std::chrono::duration<double>(Clock::now() - t0).count();
    std::printf("=== 1-Bit-Flip Prime Graph G_1(N) | N = %u | %.3f s ===\n", N, secs);
    std::printf("  vertices (odd primes) : %u\n", V);
    std::printf("  edges (1-bit flips)   : %llu (mean degree = %.4f)\n",
                (unsigned long long)(edges2 / 2), (double)edges2 / V);
    std::printf("  giant component (p=3) : %u / %u (%.5f%%)\n",
                giantSize, V, 100.0 * giantSize / V);
    std::printf("  max distance from p=3 : %u (at p = %u)\n", maxDist, farthestP);
    std::printf("  isolated islands (d=0): %u (%.5f%%)\n", isoCnt, 100.0 * isoCnt / V);
    std::printf("  small components >=2  : %u (largest small comp = %u)\n", smallComps, maxSmallComp);
    std::printf("  max degree prime      : deg = %u at p = %u (0x%X)\n", maxDeg, maxDegP, maxDegP);
    std::printf("  first 20 isolated primes:");
    for (size_t i = 0; i < firstIso.size(); ++i)
        std::printf("%s%u", i ? ", " : " ", firstIso[i]);
    std::printf("\n");
    return 0;
}
