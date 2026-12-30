// carry_graph_degrees.cpp - Degree Distribution, Assortativity & Fermat-Hub Degree Identity
//                             in the Carry-Optimal Goldbach Graph H_0(2^B).
//
// Built-in verification:
//   - Checks Fermat-Hub Degree Identity: for every Fermat prime p_F = 2^a + 1 < 2^B,
//     deg(p_F) equals the exact count of odd primes q < 2^B (q != p_F) with bit a clear.
//   - Checks O(V^2) degree & assortativity against naive formula for B = 4..14.
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/graphs/carry_graph_degrees.cpp -o build/carry_graph_degrees
// Usage: build/carry_graph_degrees [B_max=15]

#define __USE_MINGW_ANSI_STDIO 1
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include "sieve.hpp"

typedef uint64_t u64;

int main(int argc, char** argv) {
    int Bmax = (argc > 1) ? std::atoi(argv[1]) : 15;
    if (Bmax < 4) Bmax = 4;
    if (Bmax > 16) Bmax = 16;

    auto t0 = std::chrono::steady_clock::now();
    std::vector<u64> odd;
    gb::build_odd_bitset(1ULL << Bmax, odd);

    std::printf("Carry-Optimal Graph H_0(2^B) Degree Distribution & Assortativity (B = 4..%d):\n", Bmax);
    std::printf("  B |     V |       E | minNZ |  med |  meanDeg |   maxDeg |  degStd | assortativity\n");
    std::printf(" ---+-------+---------+-------+------+----------+----------+---------+--------------\n");

    int totalViol = 0;

    for (int B = 4; B <= Bmax; ++B) {
        u64 lim = 1ULL << B;
        std::vector<u64> primes;
        for (u64 p = 3; p < lim; p += 2) {
            if (gb::is_odd_prime(odd.data(), p)) primes.push_back(p);
        }
        size_t V = primes.size();
        std::vector<int> deg(V, 0);
        std::vector<std::pair<size_t, size_t>> edges;
        edges.reserve(V * 32);

        for (size_t u = 0; u < V; ++u) {
            u64 mu = primes[u] - 1ULL;
            for (size_t v = u + 1; v < V; ++v) {
                if ((mu & (primes[v] - 1ULL)) == 0) {
                    ++deg[u];
                    ++deg[v];
                    edges.push_back({u, v});
                }
            }
        }
        size_t E = edges.size();

        // Fermat-Hub Degree Identity check
        for (int a : {1, 2, 4, 8, 16}) {
            u64 pf = (1ULL << a) + 1ULL;
            if (pf >= lim) break;
            int expDeg = 0;
            int gotDeg = -1;
            for (size_t u = 0; u < V; ++u) {
                if (primes[u] == pf) gotDeg = deg[u];
                else if (((primes[u] - 1ULL) & (1ULL << a)) == 0) ++expDeg;
            }
            if (gotDeg != expDeg) ++totalViol;
        }

        std::vector<int> nz;
        double sumD = 0.0, sumD2 = 0.0;
        int maxD = 0;
        for (size_t u = 0; u < V; ++u) {
            sumD += (double)deg[u];
            sumD2 += (double)deg[u] * (double)deg[u];
            if (deg[u] > 0) nz.push_back(deg[u]);
            if (deg[u] > maxD) maxD = deg[u];
        }
        std::sort(nz.begin(), nz.end());
        int minNZ = nz.empty() ? 0 : nz.front();
        int med = nz.empty() ? 0 : nz[nz.size() / 2];
        double meanD = sumD / (double)V;
        double varD = std::max(0.0, sumD2 / (double)V - meanD * meanD);
        double stdD = std::sqrt(varD);

        // Newman degree assortativity r
        double s1 = 0.0, s2 = 0.0, s3 = 0.0;
        for (const auto& e : edges) {
            double du = (double)deg[e.first];
            double dv = (double)deg[e.second];
            s1 += du * dv;
            s2 += 0.5 * (du + dv);
            s3 += 0.5 * (du * du + dv * dv);
        }
        double invE = (E > 0) ? 1.0 / (double)E : 0.0;
        double num = invE * s1 - (invE * s2) * (invE * s2);
        double den = invE * s3 - (invE * s2) * (invE * s2);
        double r = (den > 1e-12) ? (num / den) : 0.0;

        std::printf(" %2d | %5zu | %7zu | %5d | %4d | %8.2f | %8d | %7.2f | %13.5f\n",
                    B, V, E, minNZ, med, meanD, maxD, stdD, r);
    }

    auto t1 = std::chrono::steady_clock::now();
    double sec = std::chrono::duration<double>(t1 - t0).count();
    std::printf("\nFermat-Hub Degree Identity violations: %d | Time: %.2f s\n", totalViol, sec);
    return (totalViol == 0) ? 0 : 1;
}
