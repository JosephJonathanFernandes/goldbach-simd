// carry_triangle_graph.cpp - Triangles, Clustering & Fermat-Triangle Identity in H_0(2^B).
//
// Vertices: odd primes p < 2^B.
// Edges   : (p, q) iff (p - 1) & (q - 1) == 0 (exact carry-optimal Goldbach compatibility).
// Triangles (p, q, r) correspond 1-to-1 to pairwise bit-disjoint ternary Goldbach triples.
//
// Exact Theorem (Fermat-Triangle Identity):
//   For every Fermat prime p_F = 2^a + 1 < 2^B (a in {1, 2, 4, 8, 16}),
//   the number of triangles containing p_F in H_0(2^B) equals the EXACT number of edges
//   in the induced subgraph of H_0(2^B) on odd primes p with bit a of (p - 1) clear.
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/graphs/carry_triangle_graph.cpp -o build/carry_triangle_graph
// Usage: build/carry_triangle_graph [B_max=17]

#define __USE_MINGW_ANSI_STDIO 1
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include "sieve.hpp"

typedef uint64_t u64;

static void sosDP(std::vector<uint32_t>& f, int bits) {
    size_t n = 1ULL << bits;
    for (int i = 0; i < bits; ++i) {
        size_t step = 1ULL << i;
        for (size_t mask = 0; mask < n; ++mask) {
            if (mask & step) f[mask] += f[mask ^ step];
        }
    }
}

static u64 sosInducedEdgeCount(int B, const std::vector<u64>& oddSieve, u64 forbidMask) {
    int bits = B - 1;
    size_t M = 1ULL << bits;
    size_t fullMask = M - 1;
    std::vector<uint32_t> F(M, 0);
    std::vector<uint32_t> subPrimes;
    for (size_t m = 1; m < M; ++m) {
        if (m & forbidMask) continue;
        u64 p = (m << 1) | 1ULL;
        if (gb::is_odd_prime(oddSieve.data(), p)) {
            F[m] = 1;
            subPrimes.push_back((uint32_t)m);
        }
    }
    sosDP(F, bits);
    u64 sumDeg = 0;
    for (uint32_t m : subPrimes) {
        sumDeg += F[fullMask ^ m];
    }
    return sumDeg / 2;
}

struct TriStats {
    int B;
    u64 V;
    u64 E;
    u64 T;
    double transitivity;
    double avgLocalClust;
    u64 maxTriP;
    u64 maxTri;
    u64 fermatViol;
    u64 bfViol;
    std::vector<std::pair<u64, u64>> fermatTri;  // (p_F, t(p_F))
};

static TriStats analyzeTriangles(int B, const std::vector<u64>& oddSieve, bool doBrute) {
    TriStats st{};
    st.B = B;
    u64 lim = 1ULL << B;
    std::vector<u64> masks;
    std::vector<u64> primes;
    for (u64 p = 3; p < lim; p += 2) {
        if (gb::is_odd_prime(oddSieve.data(), p)) {
            primes.push_back(p);
            masks.push_back(p - 1ULL);
        }
    }
    size_t V = primes.size();
    st.V = V;
    size_t W = (V + 63) / 64;

    std::vector<u64> adj(V * W, 0ULL);
    std::vector<u64> deg(V, 0);
    u64 E = 0;
    for (size_t u = 0; u < V; ++u) {
        u64 mu = masks[u];
        u64* row = &adj[u * W];
        for (size_t v = u + 1; v < V; ++v) {
            if ((mu & masks[v]) == 0) {
                row[v >> 6] |= (1ULL << (v & 63));
                adj[v * W + (u >> 6)] |= (1ULL << (u & 63));
                ++deg[u];
                ++deg[v];
                ++E;
            }
        }
    }
    st.E = E;

    std::vector<u64> triPerVertex(V, 0);
    u64 sumEdgeCommon = 0;
    for (size_t u = 0; u < V; ++u) {
        const u64* rowU = &adj[u * W];
        size_t kStart = u >> 6;
        for (size_t k = kStart; k < W; ++k) {
            u64 word = rowU[k];
            if (k == kStart) {
                int shift = (int)(u & 63);
                word &= (shift == 63) ? 0ULL : (~0ULL << (shift + 1));
            }
            while (word) {
                int bit = __builtin_ctzll(word);
                word &= (word - 1ULL);
                size_t v = (k << 6) + (size_t)bit;
                const u64* rowV = &adj[v * W];
                u64 c = 0;
                for (size_t j = 0; j < W; ++j) {
                    c += (u64)__builtin_popcountll(rowU[j] & rowV[j]);
                }
                triPerVertex[u] += c;
                triPerVertex[v] += c;
                sumEdgeCommon += c;
            }
        }
    }

    st.T = sumEdgeCommon / 3;
    u64 sumWedges = 0;
    double sumLocal = 0.0;
    for (size_t u = 0; u < V; ++u) {
        u64 tu = triPerVertex[u] / 2;
        if (tu > st.maxTri) {
            st.maxTri = tu;
            st.maxTriP = primes[u];
        }
        if (deg[u] >= 2) {
            u64 wedges = deg[u] * (deg[u] - 1ULL) / 2ULL;
            sumWedges += wedges;
            sumLocal += (double)tu / (double)wedges;
        }
    }
    st.transitivity = (sumWedges > 0) ? (3.0 * (double)st.T / (double)sumWedges) : 0.0;
    st.avgLocalClust = (V > 0) ? (sumLocal / (double)V) : 0.0;

    // Verify Fermat-Triangle Identity via independent SOS-DP edge count.
    static const int fermatAs[] = {1, 2, 4, 8, 16};
    for (int a : fermatAs) {
        u64 pF = (1ULL << a) + 1ULL;
        if (pF >= lim) break;
        size_t idx = (size_t)(std::lower_bound(primes.begin(), primes.end(), pF) - primes.begin());
        if (idx >= V || primes[idx] != pF) continue;
        u64 gotTri = triPerVertex[idx] / 2;
        u64 forbidMask = 1ULL << (a - 1);
        u64 expEdges = sosInducedEdgeCount(B, oddSieve, forbidMask);
        st.fermatTri.push_back({pF, gotTri});
        if (gotTri != expEdges) ++st.fermatViol;
    }

    // Independent O(V^3) brute-force check on small B.
    if (doBrute) {
        std::vector<u64> bfTri(V, 0);
        u64 bfT = 0;
        for (size_t i = 0; i < V; ++i) {
            for (size_t j = i + 1; j < V; ++j) {
                if (masks[i] & masks[j]) continue;
                u64 mij = masks[i] | masks[j];
                for (size_t k = j + 1; k < V; ++k) {
                    if ((mij & masks[k]) == 0) {
                        ++bfT;
                        ++bfTri[i];
                        ++bfTri[j];
                        ++bfTri[k];
                    }
                }
            }
        }
        if (bfT != st.T) ++st.bfViol;
        for (size_t i = 0; i < V; ++i) {
            if (bfTri[i] != triPerVertex[i] / 2) ++st.bfViol;
        }
    }

    return st;
}

int main(int argc, char** argv) {
    int Bmax = (argc > 1) ? std::atoi(argv[1]) : 17;
    if (Bmax < 6) Bmax = 6;
    if (Bmax > 18) Bmax = 18;

    auto t0 = std::chrono::steady_clock::now();
    std::vector<u64> oddSieve;
    gb::build_odd_bitset(1ULL << Bmax, oddSieve);

    std::printf("Triangles, Clustering & Fermat-Triangle Identity in H_0(2^B) (B = 6..%d)\n\n", Bmax);
    std::printf("  B |      V |           E |             T | C_trans | C_avg   | maxTri (prime)      | Fermat t(p_F)\n");

    u64 totalFermatViol = 0, totalBfViol = 0;
    for (int B = 6; B <= Bmax; ++B) {
        TriStats st = analyzeTriangles(B, oddSieve, B <= 11);
        totalFermatViol += st.fermatViol;
        totalBfViol += st.bfViol;
        char fbuf[128] = {0};
        size_t off = 0;
        for (size_t i = 0; i < st.fermatTri.size(); ++i) {
            int n = std::snprintf(fbuf + off, sizeof(fbuf) - off, "%s%llu:%llu",
                                  (i > 0) ? " " : "",
                                  (unsigned long long)st.fermatTri[i].first,
                                  (unsigned long long)st.fermatTri[i].second);
            if (n > 0) off += (size_t)n;
        }
        std::printf(" %2d | %6llu | %11llu | %13llu | %7.5f | %7.5f | %9llu (p=%5llu) | %s\n",
                    B, (unsigned long long)st.V, (unsigned long long)st.E,
                    (unsigned long long)st.T, st.transitivity, st.avgLocalClust,
                    (unsigned long long)st.maxTri, (unsigned long long)st.maxTriP, fbuf);
    }

    auto t1 = std::chrono::steady_clock::now();
    std::printf("\nFermat-Triangle Identity violations: %llu | Brute-force O(V^3) mismatches (B=6..11): %llu | Time: %.2f s\n",
                (unsigned long long)totalFermatViol, (unsigned long long)totalBfViol,
                std::chrono::duration<double>(t1 - t0).count());
    return (totalFermatViol == 0 && totalBfViol == 0) ? 0 : 1;
}
