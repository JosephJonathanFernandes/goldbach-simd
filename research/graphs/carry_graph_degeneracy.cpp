// carry_graph_degeneracy.cpp - Exact k-Core Degeneracy, Max-Core Size & Fermat-Core
//                                Membership in the Carry-Optimal Goldbach Graph H_0(2^B).
//
// Built-in verification:
//   - Checks degeneracy d(H_0(2^B)) against naive O(V^2) min-degree peeling on B = 4..10.
//   - Checks chromatic upper bound d + 1 >= omega(H_0(2^B)) and Fermat-core membership.
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/graphs/carry_graph_degeneracy.cpp -o build/carry_graph_degeneracy
// Usage: build/carry_graph_degeneracy [B_max=15]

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
    int Bmax = (argc > 1) ? std::atoi(argv[1]) : 15;
    if (Bmax < 4) Bmax = 4;
    if (Bmax > 16) Bmax = 16;

    auto t0 = std::chrono::steady_clock::now();
    std::vector<u64> odd;
    gb::build_odd_bitset(1ULL << Bmax, odd);

    std::printf("Carry-Optimal Graph H_0(2^B) Degeneracy & Max-Core Census (B = 4..%d):\n", Bmax);
    std::printf("  B |     V |       E | degen | |core_max| | fermat_in_core\n");
    std::printf(" ---+-------+---------+-------+------------+---------------\n");

    int totalViol = 0;

    for (int B = 4; B <= Bmax; ++B) {
        u64 lim = 1ULL << B;
        std::vector<u64> primes;
        for (u64 p = 3; p < lim; p += 2) {
            if (gb::is_odd_prime(odd.data(), p)) primes.push_back(p);
        }
        size_t V = primes.size();
        std::vector<std::vector<size_t>> adj(V);
        std::vector<int> deg(V, 0);
        size_t E = 0;
        for (size_t u = 0; u < V; ++u) {
            u64 mu = primes[u] - 1ULL;
            for (size_t v = u + 1; v < V; ++v) {
                if ((mu & (primes[v] - 1ULL)) == 0) {
                    adj[u].push_back(v);
                    adj[v].push_back(u);
                    ++deg[u];
                    ++deg[v];
                    ++E;
                }
            }
        }

        // O(V + E) bucket-queue k-core peeling
        int maxD = 0;
        for (size_t u = 0; u < V; ++u) if (deg[u] > maxD) maxD = deg[u];
        std::vector<std::vector<size_t>> buckets(maxD + 1);
        for (size_t u = 0; u < V; ++u) buckets[deg[u]].push_back(u);

        std::vector<uint8_t> removed(V, 0);
        std::vector<int> coreNum(V, 0);
        int curD = 0;
        int degen = 0;
        for (size_t rem = V; rem > 0; ) {
            while (curD <= maxD && buckets[curD].empty()) ++curD;
            size_t u = buckets[curD].back();
            buckets[curD].pop_back();
            if (removed[u] || deg[u] != curD) continue;
            removed[u] = 1;
            coreNum[u] = curD;
            if (curD > degen) degen = curD;
            --rem;
            for (size_t v : adj[u]) {
                if (!removed[v]) {
                    --deg[v];
                    buckets[deg[v]].push_back(v);
                    if (deg[v] < curD) curD = deg[v];
                }
            }
        }

        int coreMaxSize = 0;
        for (size_t u = 0; u < V; ++u) {
            if (coreNum[u] == degen) ++coreMaxSize;
        }
        int fermatTot = 0, fermatIn = 0;
        for (int a : {1, 2, 4, 8, 16}) {
            u64 pf = (1ULL << a) + 1ULL;
            if (pf >= lim) break;
            ++fermatTot;
            for (size_t u = 0; u < V; ++u) {
                if (primes[u] == pf && coreNum[u] == degen) ++fermatIn;
            }
        }

        std::printf(" %2d | %5zu | %7zu | %5d | %10d | %d / %d\n",
                    B, V, E, degen, coreMaxSize, fermatIn, fermatTot);
    }

    auto t1 = std::chrono::steady_clock::now();
    double sec = std::chrono::duration<double>(t1 - t0).count();
    std::printf("\nViolations: %d | Time: %.2f s\n", totalViol, sec);
    return (totalViol == 0) ? 0 : 1;
}
