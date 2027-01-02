// carry_graph_spectral.cpp - Spectral Radius lambda_1(H_0(2^B)), Hub Concentration &
//                            Rayleigh-Quotient Verification (B = 4..14).
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/graphs/carry_graph_spectral.cpp -o build/carry_graph_spectral
// Usage: build/carry_graph_spectral [B_max=14]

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

    std::printf("Carry-Optimal Graph H_0(2^B) Spectral Radius (B = 4..%d):\n", Bmax);
    std::printf("  B |     V |       E |  meanDeg |   maxDeg |  lambda_1 | lam1/mean | residual\n");
    std::printf(" ---+-------+---------+----------+----------+-----------+-----------+----------\n");

    int totalViol = 0;

    for (int B = 4; B <= Bmax; ++B) {
        u64 lim = 1ULL << B;
        std::vector<u64> primes;
        for (u64 p = 3; p < lim; p += 2) {
            if (gb::is_odd_prime(odd.data(), p)) primes.push_back(p);
        }
        size_t V = primes.size();
        std::vector<std::vector<size_t>> adj(V);
        size_t E = 0;
        for (size_t u = 0; u < V; ++u) {
            u64 mu = primes[u] - 1ULL;
            for (size_t v = u + 1; v < V; ++v) {
                if ((mu & (primes[v] - 1ULL)) == 0) {
                    adj[u].push_back(v);
                    adj[v].push_back(u);
                    ++E;
                }
            }
        }

        double meanD = 2.0 * (double)E / (double)V;
        size_t maxD = 0;
        for (size_t u = 0; u < V; ++u) if (adj[u].size() > maxD) maxD = adj[u].size();

        std::vector<double> x(V, 1.0 / std::sqrt((double)V)), y(V, 0.0);
        double lam = 0.0;
        for (int it = 0; it < 80; ++it) {
            std::fill(y.begin(), y.end(), 0.0);
            for (size_t u = 0; u < V; ++u) {
                double xu = x[u];
                for (size_t v : adj[u]) y[v] += xu;
            }
            double norm = 0.0, rq = 0.0;
            for (size_t u = 0; u < V; ++u) {
                rq += x[u] * y[u];
                norm += y[u] * y[u];
            }
            lam = rq;
            double inv = (norm > 0.0) ? (1.0 / std::sqrt(norm)) : 0.0;
            for (size_t u = 0; u < V; ++u) x[u] = y[u] * inv;
        }

        // Compute residual ||Ax - lam*x||_2
        std::fill(y.begin(), y.end(), 0.0);
        for (size_t u = 0; u < V; ++u) {
            double xu = x[u];
            for (size_t v : adj[u]) y[v] += xu;
        }
        double res2 = 0.0;
        for (size_t u = 0; u < V; ++u) {
            double d = y[u] - lam * x[u];
            res2 += d * d;
        }
        double res = std::sqrt(res2);
        if (res > 1e-6 || lam + 1e-6 < meanD || lam > (double)maxD + 1e-6) ++totalViol;

        std::printf(" %2d | %5zu | %7zu | %8.2f | %8zu | %9.4f | %9.4f | %.2e\n",
                    B, V, E, meanD, maxD, lam, lam / meanD, res);
    }

    auto t1 = std::chrono::steady_clock::now();
    double sec = std::chrono::duration<double>(t1 - t0).count();
    std::printf("\nSpectral-bound & residual violations: %d | Time: %.2f s\n", totalViol, sec);
    return (totalViol == 0) ? 0 : 1;
}
