// carry_graph_distances.cpp - Bit-Parallel All-Pairs Shortest Paths, Diameter, Radius,
//                               Isolated-Prime Census & Wiener Index of H_0(2^B).
//
// H_0(2^B) has vertices = odd primes p < 2^B and edges (p, q) iff (p - 1) & (q - 1) == 0.
// Built-in verification:
//   - Compares bit-parallel BFS distance matrix against O(V^3) Floyd-Warshall for B = 4..9.
//   - Checks isolated primes against exact degree-0 count (and checks Mersenne primes 2^p - 1).
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/graphs/carry_graph_distances.cpp -o build/carry_graph_distances
// Usage: build/carry_graph_distances [B_max=14]

#define __USE_MINGW_ANSI_STDIO 1
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include "sieve.hpp"

typedef uint64_t u64;

int main(int argc, char** argv) {
    int Bmax = (argc > 1) ? std::atoi(argv[1]) : 14;
    if (Bmax < 4) Bmax = 4;
    if (Bmax > 16) Bmax = 16;

    auto t0 = std::chrono::steady_clock::now();
    u64 limit = 1ULL << Bmax;
    std::vector<u64> odd;
    gb::build_odd_bitset(limit, odd);

    std::printf("Carry-Optimal Graph H_0(2^B) Distances, Diameter & Isolated Primes (B = 4..%d):\n", Bmax);
    std::printf("  B |     V |       E | iso | |Cmax| | diam | rad |  avgDist |       Wiener | dist(1..4)\n");
    std::printf(" ---+-------+---------+-----+--------+------+-----+----------+--------------+-----------------------\n");

    int totalViol = 0;

    for (int B = 4; B <= Bmax; ++B) {
        u64 lim = 1ULL << B;
        std::vector<u64> primes;
        for (u64 p = 3; p < lim; p += 2) {
            if (gb::is_odd_prime(odd.data(), p)) primes.push_back(p);
        }
        size_t V = primes.size();
        size_t W = (V + 63) / 64;
        std::vector<u64> adj(V * W, 0ULL);
        std::vector<int> deg(V, 0);
        u64 E = 0;

        for (size_t u = 0; u < V; ++u) {
            u64 mu = primes[u] - 1ULL;
            for (size_t v = u + 1; v < V; ++v) {
                if ((mu & (primes[v] - 1ULL)) == 0) {
                    adj[u * W + (v >> 6)] |= (1ULL << (v & 63));
                    adj[v * W + (u >> 6)] |= (1ULL << (u & 63));
                    ++deg[u];
                    ++deg[v];
                    ++E;
                }
            }
        }

        // Full mask for valid vertices
        u64 lastMask = ((V & 63) == 0) ? ~0ULL : ((1ULL << (V & 63)) - 1ULL);

        std::vector<int> ecc(V, 0);
        std::vector<int> compSize(V, 1);
        u64 distHist[16] = {};
        u64 wiener2 = 0;
        u64 reachPairs2 = 0;

        // Also store distance matrix for small B <= 9 to compare with Floyd-Warshall
        bool checkFW = (B <= 9);
        std::vector<int> bfsDist(checkFW ? V * V : 0, -1);

        std::vector<u64> vis(W), frontier(W), nextF(W);

        for (size_t s = 0; s < V; ++s) {
            std::fill(vis.begin(), vis.end(), 0ULL);
            std::fill(frontier.begin(), frontier.end(), 0ULL);
            vis[s >> 6] |= (1ULL << (s & 63));
            frontier[s >> 6] |= (1ULL << (s & 63));
            if (checkFW) bfsDist[s * V + s] = 0;

            int d = 0;
            int cntReach = 1;
            int maxD = 0;
            while (true) {
                std::fill(nextF.begin(), nextF.end(), 0ULL);
                for (size_t k = 0; k < W; ++k) {
                    u64 fw = frontier[k];
                    while (fw) {
                        int b = __builtin_ctzll(fw);
                        fw &= (fw - 1ULL);
                        size_t u = (k << 6) + (size_t)b;
                        const u64* rU = &adj[u * W];
                        for (size_t j = 0; j < W; ++j) nextF[j] |= rU[j];
                    }
                }
                bool any = false;
                int layerCnt = 0;
                for (size_t j = 0; j < W; ++j) {
                    u64 nv = nextF[j] & ~vis[j];
                    if (j == W - 1) nv &= lastMask;
                    nextF[j] = nv;
                    if (nv) {
                        any = true;
                        vis[j] |= nv;
                        int pop = __builtin_popcountll(nv);
                        layerCnt += pop;
                        if (checkFW) {
                            u64 tmp = nv;
                            while (tmp) {
                                int b = __builtin_ctzll(tmp);
                                tmp &= (tmp - 1ULL);
                                size_t v = (j << 6) + (size_t)b;
                                bfsDist[s * V + v] = d + 1;
                            }
                        }
                    }
                }
                if (!any) break;
                ++d;
                maxD = d;
                cntReach += layerCnt;
                if (d < 16) distHist[d] += (u64)layerCnt;
                wiener2 += (u64)d * (u64)layerCnt;
                reachPairs2 += (u64)layerCnt;
                frontier.swap(nextF);
            }
            ecc[s] = maxD;
            compSize[s] = cntReach;
        }

        if (checkFW) {
            const int INF = 1000000;
            std::vector<int> fw(V * V, INF);
            for (size_t u = 0; u < V; ++u) {
                fw[u * V + u] = 0;
                for (size_t v = u + 1; v < V; ++v) {
                    if (((primes[u] - 1ULL) & (primes[v] - 1ULL)) == 0) {
                        fw[u * V + v] = fw[v * V + u] = 1;
                    }
                }
            }
            for (size_t k = 0; k < V; ++k)
                for (size_t i = 0; i < V; ++i)
                    for (size_t j = 0; j < V; ++j)
                        if (fw[i * V + k] + fw[k * V + j] < fw[i * V + j])
                            fw[i * V + j] = fw[i * V + k] + fw[k * V + j];
            for (size_t i = 0; i < V; ++i) {
                for (size_t j = 0; j < V; ++j) {
                    int exp = (fw[i * V + j] >= INF) ? -1 : fw[i * V + j];
                    if (bfsDist[i * V + j] != exp) ++totalViol;
                }
            }
        }

        int iso = 0;
        int cmax = 0;
        for (size_t s = 0; s < V; ++s) {
            if (deg[s] == 0) ++iso;
            if (compSize[s] > cmax) cmax = compSize[s];
        }
        int diam = 0;
        int rad = 1000000;
        for (size_t s = 0; s < V; ++s) {
            if (compSize[s] == cmax) {
                if (ecc[s] > diam) diam = ecc[s];
                if (ecc[s] < rad) rad = ecc[s];
            }
        }
        double avgD = (reachPairs2 > 0) ? (double)wiener2 / (double)reachPairs2 : 0.0;
        u64 wiener = wiener2 / 2ULL;

        std::printf(" %2d | %5zu | %7llu | %3d | %6d | %4d | %3d | %8.4f | %12llu | %llu,%llu,%llu,%llu\n",
                    B, V, (unsigned long long)E, iso, cmax, diam, rad, avgD,
                    (unsigned long long)wiener,
                    (unsigned long long)(distHist[1] / 2),
                    (unsigned long long)(distHist[2] / 2),
                    (unsigned long long)(distHist[3] / 2),
                    (unsigned long long)(distHist[4] / 2));

        // Verify Mersenne prime M_B = 2^B - 1 is isolated if prime
        u64 mersenne = lim - 1ULL;
        if (gb::is_odd_prime(odd.data(), mersenne)) {
            bool foundIso = false;
            for (size_t s = 0; s < V; ++s) {
                if (primes[s] == mersenne && deg[s] == 0) foundIso = true;
            }
            if (!foundIso) ++totalViol;
        }
    }

    auto t1 = std::chrono::steady_clock::now();
    double sec = std::chrono::duration<double>(t1 - t0).count();
    std::printf("\nFloyd-Warshall (B=4..9) & Mersenne-isolation violations: %d | Time: %.2f s\n", totalViol, sec);
    return (totalViol == 0) ? 0 : 1;
}
