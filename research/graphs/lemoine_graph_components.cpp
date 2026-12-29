// lemoine_graph_components.cpp - Tarjan SCCs, Sink/Source Dichotomy & Degree Extremes
//                                in the Directed Zero-Carry Lemoine Graph L_0->(2^B).
//
// Vertices: odd primes p < 2^B. Directed edge p -> q iff p & (2*q) == 0.
// Proved Sink Theorem:
//   Every prime p == 3 (mod 4) has outdeg(p) = 0 (strict sink), so NO prime == 3 (mod 4)
//   can lie in a non-trivial SCC (|SCC| >= 2).
// Built-in verification:
//   - Checks Sink Theorem on all p < 2^B (0 violations).
//   - Compares Tarjan SCCs against O(V^3) Floyd-Warshall mutual reachability on B = 4..9.
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/graphs/lemoine_graph_components.cpp -o build/lemoine_graph_components
// Usage: build/lemoine_graph_components [B_max=14]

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
    std::vector<u64> odd;
    gb::build_odd_bitset(1ULL << Bmax, odd);

    std::printf("Directed Zero-Carry Lemoine Graph L_0->(2^B) SCCs & Sink Census (B = 4..%d):\n", Bmax);
    std::printf("  B |     V |  V_1m4 |       E | sinks | srcs | iso | |SCCmax| | iso_1m4 | maxOut | maxIn\n");
    std::printf(" ---+-------+--------+---------+-------+------+-----+----------+---------+--------+------\n");

    int totalViol = 0;

    for (int B = 4; B <= Bmax; ++B) {
        u64 lim = 1ULL << B;
        std::vector<u64> primes;
        for (u64 p = 3; p < lim; p += 2) {
            if (gb::is_odd_prime(odd.data(), p)) primes.push_back(p);
        }
        int V = (int)primes.size();
        std::vector<std::vector<int>> adj(V);
        std::vector<int> outdeg(V, 0), indeg(V, 0);
        u64 E = 0;
        int v1m4 = 0;

        for (int u = 0; u < V; ++u) {
            if ((primes[u] & 3ULL) == 1ULL) ++v1m4;
            for (int v = 0; v < V; ++v) {
                if ((primes[u] & (primes[v] << 1)) == 0) {
                    adj[u].push_back(v);
                    ++outdeg[u];
                    ++indeg[v];
                    ++E;
                    if ((primes[u] & 3ULL) == 3ULL) ++totalViol;  // Sink Theorem check
                }
            }
        }

        // Tarjan's SCC algorithm
        std::vector<int> dfn(V, -1), low(V, 0), compId(V, -1), st;
        std::vector<uint8_t> onSt(V, 0);
        std::vector<int> compSizes;
        int timer = 0;

        struct Tarjan {
            const std::vector<std::vector<int>>& adj;
            std::vector<int>& dfn;
            std::vector<int>& low;
            std::vector<int>& compId;
            std::vector<int>& st;
            std::vector<uint8_t>& onSt;
            std::vector<int>& compSizes;
            int& timer;
            void dfs(int u) {
                dfn[u] = low[u] = timer++;
                st.push_back(u);
                onSt[u] = 1;
                for (int v : adj[u]) {
                    if (dfn[v] == -1) {
                        dfs(v);
                        if (low[v] < low[u]) low[u] = low[v];
                    } else if (onSt[v]) {
                        if (dfn[v] < low[u]) low[u] = dfn[v];
                    }
                }
                if (low[u] == dfn[u]) {
                    int cid = (int)compSizes.size();
                    int sz = 0;
                    while (true) {
                        int x = st.back(); st.pop_back();
                        onSt[x] = 0;
                        compId[x] = cid;
                        ++sz;
                        if (x == u) break;
                    }
                    compSizes.push_back(sz);
                }
            }
        } tj{adj, dfn, low, compId, st, onSt, compSizes, timer};

        for (int u = 0; u < V; ++u) {
            if (dfn[u] == -1) tj.dfs(u);
        }

        if (B <= 9) {
            std::vector<uint8_t> reach(V * V, 0);
            for (int u = 0; u < V; ++u) {
                reach[u * V + u] = 1;
                for (int v : adj[u]) reach[u * V + v] = 1;
            }
            for (int k = 0; k < V; ++k)
                for (int i = 0; i < V; ++i)
                    if (reach[i * V + k])
                        for (int j = 0; j < V; ++j)
                            if (reach[k * V + j]) reach[i * V + j] = 1;
            for (int u = 0; u < V; ++u)
                for (int v = 0; v < V; ++v)
                    if ((reach[u * V + v] && reach[v * V + u]) != (compId[u] == compId[v]))
                        ++totalViol;
        }

        int sinks = 0, srcs = 0, iso = 0, iso1m4 = 0, maxOut = 0, maxIn = 0;
        for (int u = 0; u < V; ++u) {
            if (outdeg[u] == 0) ++sinks;
            if (indeg[u] == 0) ++srcs;
            if (outdeg[u] == 0 && indeg[u] == 0) {
                ++iso;
                if ((primes[u] & 3ULL) == 1ULL) ++iso1m4;
            }
            if (outdeg[u] > maxOut) maxOut = outdeg[u];
            if (indeg[u] > maxIn) maxIn = indeg[u];
            if ((primes[u] & 3ULL) == 3ULL && compSizes[compId[u]] > 1) ++totalViol;
        }
        int sccMax = 0;
        for (int sz : compSizes) if (sz > sccMax) sccMax = sz;

        std::printf(" %2d | %5d | %6d | %7llu | %5d | %4d | %3d | %8d | %7d | %6d | %5d\n",
                    B, V, v1m4, (unsigned long long)E, sinks, srcs, iso, sccMax, iso1m4, maxOut, maxIn);
    }

    auto t1 = std::chrono::steady_clock::now();
    double sec = std::chrono::duration<double>(t1 - t0).count();
    std::printf("\nSink-Theorem & Floyd-Warshall (B=4..9) violations: %d | Time: %.2f s\n", totalViol, sec);
    return (totalViol == 0) ? 0 : 1;
}
