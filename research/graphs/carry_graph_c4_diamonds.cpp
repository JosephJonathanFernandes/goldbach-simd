// carry_graph_c4_diamonds.cpp - Exact 4-Cycles (C_4), Induced C_4, Diamonds (K_4 - e) &
//                               Fermat-Pair Common-Neighbor Identity in H_0(2^B).
//
// Using a single SOS-DP table F[mask] on bits = B - 1, the common-neighbor count of any pair
// (u, v) in H_0(2^B) is cn(u, v) = F[fullMask ^ (m_u | m_v)] in O(1):
//   - C_4     = (1 / 2) * sum_{u < v} C(cn(u, v), 2)
//   - D       = sum_{(u,v) in E} C(cn(u, v), 2) - 6 * K_4   (diamonds = K_4 - e)
//   - C_4_ind = C_4 - D - 3 * K_4                           (chordless 4-cycles)
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/graphs/carry_graph_c4_diamonds.cpp -o build/carry_graph_c4_diamonds
// Usage: build/carry_graph_c4_diamonds [B_max=15]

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

static u64 countK4Fast(const std::vector<u64>& masks) {
    size_t V = masks.size();
    size_t W = (V + 63) / 64;
    std::vector<u64> adj(V * W, 0ULL);
    for (size_t u = 0; u < V; ++u) {
        for (size_t v = u + 1; v < V; ++v) {
            if ((masks[u] & masks[v]) == 0) {
                adj[u * W + (v >> 6)] |= (1ULL << (v & 63));
                adj[v * W + (u >> 6)] |= (1ULL << (u & 63));
            }
        }
    }
    u64 k4 = 0;
    for (size_t u = 0; u < V; ++u) {
        const u64* rU = &adj[u * W];
        size_t ku = u >> 6;
        for (size_t k1 = ku; k1 < W; ++k1) {
            u64 w1 = rU[k1];
            if (k1 == ku) { int sh = (int)(u & 63); w1 &= (sh == 63) ? 0ULL : (~0ULL << (sh + 1)); }
            while (w1) {
                int b1 = __builtin_ctzll(w1);
                w1 &= (w1 - 1ULL);
                size_t v = (k1 << 6) + (size_t)b1;
                const u64* rV = &adj[v * W];
                size_t kv = v >> 6;
                for (size_t k2 = kv; k2 < W; ++k2) {
                    u64 w2 = rU[k2] & rV[k2];
                    if (k2 == kv) { int sh = (int)(v & 63); w2 &= (sh == 63) ? 0ULL : (~0ULL << (sh + 1)); }
                    while (w2) {
                        int b2 = __builtin_ctzll(w2);
                        w2 &= (w2 - 1ULL);
                        size_t w = (k2 << 6) + (size_t)b2;
                        const u64* rW = &adj[w * W];
                        size_t kw = w >> 6;
                        for (size_t k3 = kw; k3 < W; ++k3) {
                            u64 w3 = rU[k3] & rV[k3] & rW[k3];
                            if (k3 == kw) { int sh = (int)(w & 63); w3 &= (sh == 63) ? 0ULL : (~0ULL << (sh + 1)); }
                            k4 += (u64)__builtin_popcountll(w3);
                        }
                    }
                }
            }
        }
    }
    return k4;
}

int main(int argc, char** argv) {
    int Bmax = (argc > 1) ? std::atoi(argv[1]) : 15;
    if (Bmax < 6) Bmax = 6;
    if (Bmax > 16) Bmax = 16;

    auto t0 = std::chrono::steady_clock::now();
    std::vector<u64> oddSieve;
    gb::build_odd_bitset(1ULL << Bmax, oddSieve);

    std::printf("Exact 4-Cycles (C_4), Induced C_4, Diamonds (K_4-e) & K_4 in H_0(2^B) (B = 6..%d)\n\n", Bmax);
    std::printf("  B |     V |              C_4 |        K_4 |           D |        C4_ind | maxCN (pair)\n");

    u64 fermatViol = 0, naiveViol = 0;
    for (int B = 6; B <= Bmax; ++B) {
        int bits = B - 1;
        size_t M = 1ULL << bits;
        size_t fullMask = M - 1;
        std::vector<uint32_t> F(M, 0);
        std::vector<u64> masks, primes;
        for (size_t m = 1; m < M; ++m) {
            u64 p = (m << 1) | 1ULL;
            if (gb::is_odd_prime(oddSieve.data(), p)) {
                F[m] = 1;
                masks.push_back((u64)m);
                primes.push_back(p);
            }
        }
        sosDP(F, bits);
        size_t V = masks.size();

        u64 sumAll = 0, sumEdge = 0, maxCN = 0, maxP1 = 0, maxP2 = 0;
        for (size_t u = 0; u < V; ++u) {
            u64 mu = masks[u];
            for (size_t v = u + 1; v < V; ++v) {
                u64 mv = masks[v];
                u64 cn = F[fullMask ^ (mu | mv)];
                if (cn > maxCN) { maxCN = cn; maxP1 = primes[u]; maxP2 = primes[v]; }
                u64 ch = cn * (cn - 1ULL) / 2ULL;
                sumAll += ch;
                if ((mu & mv) == 0) sumEdge += ch;
            }
        }
        u64 C4 = sumAll / 2ULL;

        // Verify Fermat-Pair Common-Neighbor Identity.
        static const int as[] = {1, 2, 4, 8, 16};
        for (size_t i = 0; i < 5; ++i) {
            u64 p1 = (1ULL << as[i]) + 1ULL;
            if (p1 >= (1ULL << B)) break;
            u64 m1 = 1ULL << (as[i] - 1);
            for (size_t j = i + 1; j < 5; ++j) {
                u64 p2 = (1ULL << as[j]) + 1ULL;
                if (p2 >= (1ULL << B)) break;
                u64 m2 = 1ULL << (as[j] - 1);
                u64 gotCN = F[fullMask ^ (m1 | m2)];
                u64 expCN = 0;
                for (u64 mp : masks) {
                    if ((mp & (m1 | m2)) == 0) ++expCN;
                }
                if (gotCN != expCN) ++fermatViol;
            }
        }

        if (B <= 13) {
            u64 K4 = countK4Fast(masks);
            u64 D = sumEdge - 6ULL * K4;
            u64 C4ind = C4 - D - 3ULL * K4;

            // Independent naive O(V^4) 4-subset classification check on B = 6..10.
            if (B <= 10) {
                u64 nC4ind = 0, nD = 0, nK4 = 0;
                for (size_t i = 0; i < V; ++i) {
                    u64 mi = masks[i];
                    for (size_t j = i + 1; j < V; ++j) {
                        u64 mj = masks[j];
                        int eij = ((mi & mj) == 0);
                        for (size_t k = j + 1; k < V; ++k) {
                            u64 mk = masks[k];
                            int eik = ((mi & mk) == 0);
                            int ejk = ((mj & mk) == 0);
                            int e3 = eij + eik + ejk;
                            if (e3 < 1) continue;
                            for (size_t l = k + 1; l < V; ++l) {
                                u64 ml = masks[l];
                                int eil = ((mi & ml) == 0);
                                int ejl = ((mj & ml) == 0);
                                int ekl = ((mk & ml) == 0);
                                int ecnt = e3 + eil + ejl + ekl;
                                if (ecnt == 6) ++nK4;
                                else if (ecnt == 5) ++nD;
                                else if (ecnt == 4) {
                                    int di = eij + eik + eil;
                                    int dj = eij + ejk + ejl;
                                    int dk = eik + ejk + ekl;
                                    int dl = eil + ejl + ekl;
                                    if (di == 2 && dj == 2 && dk == 2 && dl == 2) ++nC4ind;
                                }
                            }
                        }
                    }
                }
                u64 nC4 = nC4ind + nD + 3ULL * nK4;
                if (nC4 != C4 || nK4 != K4 || nD != D || nC4ind != C4ind) ++naiveViol;
            }
            std::printf(" %2d | %5zu | %16llu | %10llu | %11llu | %13llu | %5llu (%llu,%llu)\n",
                        B, V, (unsigned long long)C4, (unsigned long long)K4,
                        (unsigned long long)D, (unsigned long long)C4ind,
                        (unsigned long long)maxCN, (unsigned long long)maxP1, (unsigned long long)maxP2);
        } else {
            std::printf(" %2d | %5zu | %16llu |          - |           - |             - | %5llu (%llu,%llu)\n",
                        B, V, (unsigned long long)C4,
                        (unsigned long long)maxCN, (unsigned long long)maxP1, (unsigned long long)maxP2);
        }
    }

    auto t1 = std::chrono::steady_clock::now();
    std::printf("\nFermat-Pair CN viol: %llu | Naive O(V^4) viol (B=6..10): %llu | Time: %.2f s\n",
                (unsigned long long)fermatViol, (unsigned long long)naiveViol,
                std::chrono::duration<double>(t1 - t0).count());
    return (fermatViol == 0 && naiveViol == 0) ? 0 : 1;
}
