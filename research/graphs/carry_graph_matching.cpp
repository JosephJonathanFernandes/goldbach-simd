// carry_graph_matching.cpp - Exact Maximum Cardinality Matching nu(H_0(2^B)) via
//                              Edmonds' Blossom Algorithm (B = 4..12).
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/graphs/carry_graph_matching.cpp -o build/carry_graph_matching
// Usage: build/carry_graph_matching [B_max=12]

#define __USE_MINGW_ANSI_STDIO 1
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <queue>
#include <vector>
#include "sieve.hpp"

typedef uint64_t u64;

static int edmondsBlossom(int V, const std::vector<std::vector<int>>& adj, std::vector<int>& match) {
    match.assign(V, -1);
    std::vector<int> p(V), base(V), q;
    std::vector<uint8_t> used(V), blossom(V);

    auto lca = [&](int a, int b) {
        std::vector<uint8_t> inPath(V, 0);
        while (true) {
            a = base[a];
            inPath[a] = 1;
            if (match[a] == -1) break;
            a = p[match[a]];
        }
        while (true) {
            b = base[b];
            if (inPath[b]) return b;
            b = p[match[b]];
        }
    };

    auto markPath = [&](int v, int b, int children) {
        while (base[v] != b) {
            blossom[base[v]] = blossom[base[match[v]]] = 1;
            p[v] = children;
            children = match[v];
            v = p[match[v]];
        }
    };

    auto findPath = [&](int root) -> int {
        std::fill(used.begin(), used.end(), 0);
        std::fill(p.begin(), p.end(), -1);
        for (int i = 0; i < V; ++i) base[i] = i;
        used[root] = 1;
        q.clear();
        q.push_back(root);
        for (size_t head = 0; head < q.size(); ++head) {
            int v = q[head];
            for (int to : adj[v]) {
                if (base[v] == base[to] || match[v] == to) continue;
                if (to == root || (match[to] != -1 && p[match[to]] != -1)) {
                    int curbase = lca(v, to);
                    std::fill(blossom.begin(), blossom.end(), 0);
                    markPath(v, curbase, to);
                    markPath(to, curbase, v);
                    for (int i = 0; i < V; ++i) {
                        if (blossom[base[i]]) {
                            base[i] = curbase;
                            if (!used[i]) {
                                used[i] = 1;
                                q.push_back(i);
                            }
                        }
                    }
                } else if (p[to] == -1) {
                    p[to] = v;
                    if (match[to] == -1) return to;
                    to = match[to];
                    used[to] = 1;
                    q.push_back(to);
                }
            }
        }
        return -1;
    };

    int total = 0;
    for (int i = 0; i < V; ++i) {
        if (match[i] == -1) {
            int v = findPath(i);
            if (v != -1) {
                ++total;
                while (v != -1) {
                    int pv = p[v], ppv = match[pv];
                    match[v] = pv;
                    match[pv] = v;
                    v = ppv;
                }
            }
        }
    }
    return total;
}

int main(int argc, char** argv) {
    int Bmax = (argc > 1) ? std::atoi(argv[1]) : 12;
    if (Bmax < 4) Bmax = 4;
    if (Bmax > 13) Bmax = 13;

    auto t0 = std::chrono::steady_clock::now();
    std::vector<u64> odd;
    gb::build_odd_bitset(1ULL << Bmax, odd);

    std::printf("Carry-Optimal Graph H_0(2^B) Maximum Matching nu(H_0(2^B)) (B = 4..%d):\n", Bmax);
    std::printf("  B |     V |       E |   nu | 2*nu |   2*nu/V\n");
    std::printf(" ---+-------+---------+------+------+-----------\n");

    int totalViol = 0;

    for (int B = 4; B <= Bmax; ++B) {
        u64 lim = 1ULL << B;
        std::vector<u64> primes;
        for (u64 p = 3; p < lim; p += 2) {
            if (gb::is_odd_prime(odd.data(), p)) primes.push_back(p);
        }
        int V = (int)primes.size();
        std::vector<std::vector<int>> adj(V);
        size_t E = 0;
        for (int u = 0; u < V; ++u) {
            u64 mu = primes[u] - 1ULL;
            for (int v = u + 1; v < V; ++v) {
                if ((mu & (primes[v] - 1ULL)) == 0) {
                    adj[u].push_back(v);
                    adj[v].push_back(u);
                    ++E;
                }
            }
        }

        std::vector<int> match;
        int nu = edmondsBlossom(V, adj, match);

        // Verify matching validity
        int cntM = 0;
        for (int u = 0; u < V; ++u) {
            int v = match[u];
            if (v != -1) {
                if (match[v] != u || ((primes[u] - 1ULL) & (primes[v] - 1ULL)) != 0) ++totalViol;
                if (u < v) ++cntM;
            }
        }
        if (cntM != nu) ++totalViol;

        std::printf(" %2d | %5d | %7zu | %4d | %4d | %8.5f%%\n",
                    B, V, E, nu, 2 * nu, 100.0 * (double)(2 * nu) / (double)V);
    }

    auto t1 = std::chrono::steady_clock::now();
    double sec = std::chrono::duration<double>(t1 - t0).count();
    std::printf("\nMatching validity violations: %d | Time: %.2f s\n", totalViol, sec);
    return (totalViol == 0) ? 0 : 1;
}
