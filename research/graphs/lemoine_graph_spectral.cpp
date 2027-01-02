// lemoine_graph_spectral.cpp - Spectral Radius lambda_1(L_0->(2^B)) & Rayleigh-Quotient
//                              Verification of the Directed Zero-Carry Lemoine Graph.
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/graphs/lemoine_graph_spectral.cpp -o build/lemoine_graph_spectral
// Usage: build/lemoine_graph_spectral [B_max=14]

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
    int Bmax = (argc > 1) ? std::atoi(argv[1]) : 14;
    if (Bmax < 4) Bmax = 4;
    if (Bmax > 15) Bmax = 15;

    auto t0 = std::chrono::steady_clock::now();
    std::vector<u64> odd;
    gb::build_odd_bitset(1ULL << Bmax, odd);

    std::printf("Directed Zero-Carry Lemoine Graph L_0->(2^B) Spectral Radius (B = 4..%d):\n", Bmax);
    std::printf("  B |     V |  V_1m4 |       E |  lambda_1 | residual\n");
    std::printf(" ---+-------+--------+---------+-----------+----------\n");

    int totalViol = 0;

    for (int B = 4; B <= Bmax; ++B) {
        u64 lim = 1ULL << B;
        std::vector<u64> p1m4;
        size_t V = 0;
        for (u64 p = 3; p < lim; p += 2) {
            if (gb::is_odd_prime(odd.data(), p)) {
                ++V;
                if ((p & 3ULL) == 1ULL) p1m4.push_back(p);
            }
        }
        size_t V1 = p1m4.size();
        std::vector<std::vector<size_t>> adj(V1);
        size_t E = 0;
        for (size_t u = 0; u < V1; ++u) {
            for (size_t v = 0; v < V1; ++v) {
                if ((p1m4[u] & (p1m4[v] << 1)) == 0) {
                    adj[u].push_back(v);
                    ++E;
                }
            }
        }

        std::vector<double> x(V1, 1.0 / std::sqrt((double)V1)), y(V1, 0.0);
        double lam = 0.0;
        for (int it = 0; it < 80; ++it) {
            std::fill(y.begin(), y.end(), 0.0);
            for (size_t u = 0; u < V1; ++u) {
                double xu = x[u];
                for (size_t v : adj[u]) y[v] += xu;
            }
            double norm = 0.0, rq = 0.0;
            for (size_t u = 0; u < V1; ++u) {
                rq += x[u] * y[u];
                norm += y[u] * y[u];
            }
            lam = rq;
            double inv = (norm > 0.0) ? (1.0 / std::sqrt(norm)) : 0.0;
            for (size_t u = 0; u < V1; ++u) x[u] = y[u] * inv;
        }

        std::fill(y.begin(), y.end(), 0.0);
        for (size_t u = 0; u < V1; ++u) {
            double xu = x[u];
            for (size_t v : adj[u]) y[v] += xu;
        }
        double res2 = 0.0;
        for (size_t u = 0; u < V1; ++u) {
            double d = y[u] - lam * x[u];
            res2 += d * d;
        }
        double res = std::sqrt(res2);
        if (B >= 5 && res > 1e-6) ++totalViol;

        std::printf(" %2d | %5zu | %6zu | %7zu | %9.4f | %.2e\n",
                    B, V, V1, E, lam, res);
    }

    auto t1 = std::chrono::steady_clock::now();
    double sec = std::chrono::duration<double>(t1 - t0).count();
    std::printf("\nResidual violations (B>=5): %d | Time: %.2f s\n", totalViol, sec);
    return (totalViol == 0) ? 0 : 1;
}
