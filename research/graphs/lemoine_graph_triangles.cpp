// lemoine_graph_triangles.cpp - Directed 3-Cycles, Transitive Triples, Mutual Edges &
//                               Fermat-Mutual Identity in L_0^odd(2^B).
//
// Vertices: odd primes p < 2^B.
// Directed edge p -> q iff p != q and (p & (2 * q)) == 0 (no self-loops).
//
// Proved Theorem (Fermat-Mutual Identity):
//   - mutualDeg(3) == 0 unconditionally.
//   - For every Fermat prime p_F = 2^a + 1 < 2^B (a in {2, 4, 8, 16}),
//     mutualDeg(p_F) equals the EXACT count of odd primes q < 2^B (q != p_F)
//     with bits 1, (a - 1), and (a + 1) of q all equal to 0.
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/graphs/lemoine_graph_triangles.cpp -o build/lemoine_graph_triangles
// Usage: build/lemoine_graph_triangles [B_max=15]

#define __USE_MINGW_ANSI_STDIO 1
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include "sieve.hpp"

typedef uint64_t u64;

struct Stats {
    int B;
    u64 V, Edir, M, C3, TT;
    u64 maxMutDeg, maxMutP;
    u64 fermatViol, naiveViol;
    std::vector<std::pair<u64, u64>> fermatMut;
};

static Stats analyze(int B, const std::vector<u64>& oddSieve, bool doNaive) {
    Stats st{};
    st.B = B;
    u64 lim = 1ULL << B;
    std::vector<u64> primes;
    for (u64 p = 3; p < lim; p += 2) {
        if (gb::is_odd_prime(oddSieve.data(), p)) primes.push_back(p);
    }
    size_t V = primes.size();
    st.V = V;
    size_t W = (V + 63) / 64;

    std::vector<u64> outAdj(V * W, 0ULL);
    std::vector<u64> inAdj(V * W, 0ULL);
    std::vector<u64> mutDeg(V, 0);
    u64 Edir = 0, M2 = 0;

    for (size_t u = 0; u < V; ++u) {
        u64 pu = primes[u];
        u64* oU = &outAdj[u * W];
        for (size_t v = 0; v < V; ++v) {
            if (u == v) continue;
            if ((pu & (primes[v] << 1)) == 0) {
                oU[v >> 6] |= (1ULL << (v & 63));
                inAdj[v * W + (u >> 6)] |= (1ULL << (u & 63));
                ++Edir;
            }
        }
    }
    st.Edir = Edir;

    for (size_t u = 0; u < V; ++u) {
        const u64* oU = &outAdj[u * W];
        const u64* iU = &inAdj[u * W];
        u64 md = 0;
        for (size_t k = 0; k < W; ++k) md += (u64)__builtin_popcountll(oU[k] & iU[k]);
        mutDeg[u] = md;
        M2 += md;
        if (md > st.maxMutDeg) { st.maxMutDeg = md; st.maxMutP = primes[u]; }
    }
    st.M = M2 / 2;

    u64 C3_3 = 0, TT = 0;
    for (size_t u = 0; u < V; ++u) {
        const u64* oU = &outAdj[u * W];
        const u64* iU = &inAdj[u * W];
        for (size_t k = 0; k < W; ++k) {
            u64 word = oU[k];
            while (word) {
                int bit = __builtin_ctzll(word);
                word &= (word - 1ULL);
                size_t v = (k << 6) + (size_t)bit;
                const u64* oV = &outAdj[v * W];
                u64 c3 = 0, tt = 0;
                for (size_t j = 0; j < W; ++j) {
                    c3 += (u64)__builtin_popcountll(oV[j] & iU[j]);
                    tt += (u64)__builtin_popcountll(oU[j] & oV[j]);
                }
                C3_3 += c3;
                TT += tt;
            }
        }
    }
    st.C3 = C3_3 / 3;
    st.TT = TT;

    // Verify Fermat-Mutual Identity.
    if (V > 0 && primes[0] == 3) {
        if (mutDeg[0] != 0) ++st.fermatViol;
        st.fermatMut.push_back({3, mutDeg[0]});
    }
    static const int as[] = {2, 4, 8, 16};
    for (int a : as) {
        u64 pF = (1ULL << a) + 1ULL;
        if (pF >= lim) break;
        size_t idx = (size_t)(std::lower_bound(primes.begin(), primes.end(), pF) - primes.begin());
        if (idx >= V || primes[idx] != pF) continue;
        u64 forbid = (1ULL << 1) | (1ULL << (a - 1)) | (1ULL << (a + 1));
        u64 expCnt = 0;
        for (u64 q : primes) {
            if (q != pF && (q & forbid) == 0) ++expCnt;
        }
        st.fermatMut.push_back({pF, mutDeg[idx]});
        if (mutDeg[idx] != expCnt) ++st.fermatViol;
    }

    // Naive O(V^3) verification for small B.
    if (doNaive) {
        u64 nE = 0, nM = 0, nC3 = 0, nTT = 0;
        for (size_t u = 0; u < V; ++u) {
            u64 pu = primes[u];
            for (size_t v = 0; v < V; ++v) {
                if (u == v) continue;
                u64 pv = primes[v];
                bool uv = ((pu & (pv << 1)) == 0);
                if (!uv) continue;
                ++nE;
                if (u < v && ((pv & (pu << 1)) == 0)) ++nM;
                for (size_t w = 0; w < V; ++w) {
                    if (w == u || w == v) continue;
                    u64 pw = primes[w];
                    bool vw = ((pv & (pw << 1)) == 0);
                    bool wu = ((pw & (pu << 1)) == 0);
                    bool uw = ((pu & (pw << 1)) == 0);
                    if (vw && wu && u < v && u < w) ++nC3;
                    if (vw && uw) ++nTT;
                }
            }
        }
        if (nE != st.Edir || nM != st.M || nC3 != st.C3 || nTT != st.TT) ++st.naiveViol;
    }
    return st;
}

int main(int argc, char** argv) {
    int Bmax = (argc > 1) ? std::atoi(argv[1]) : 15;
    if (Bmax < 6) Bmax = 6;
    if (Bmax > 16) Bmax = 16;

    auto t0 = std::chrono::steady_clock::now();
    std::vector<u64> oddSieve;
    gb::build_odd_bitset(1ULL << Bmax, oddSieve);

    std::printf("Directed 3-Cycles, Transitive Triples & Mutual Edges in L_0^odd(2^B) (B = 6..%d)\n\n", Bmax);
    std::printf("  B |     V |        E_dir |        M |        C_3 |           TT | maxMut (p)     | Fermat mutDeg\n");

    u64 fViol = 0, nViol = 0;
    for (int B = 6; B <= Bmax; ++B) {
        Stats st = analyze(B, oddSieve, B <= 10);
        fViol += st.fermatViol;
        nViol += st.naiveViol;
        char fbuf[128] = {0};
        size_t off = 0;
        for (size_t i = 0; i < st.fermatMut.size(); ++i) {
            int n = std::snprintf(fbuf + off, sizeof(fbuf) - off, "%s%llu:%llu",
                                  (i > 0) ? " " : "",
                                  (unsigned long long)st.fermatMut[i].first,
                                  (unsigned long long)st.fermatMut[i].second);
            if (n > 0) off += (size_t)n;
        }
        std::printf(" %2d | %5llu | %12llu | %8llu | %10llu | %12llu | %6llu (p=%3llu) | %s\n",
                    B, (unsigned long long)st.V, (unsigned long long)st.Edir,
                    (unsigned long long)st.M, (unsigned long long)st.C3,
                    (unsigned long long)st.TT, (unsigned long long)st.maxMutDeg,
                    (unsigned long long)st.maxMutP, fbuf);
    }

    auto t1 = std::chrono::steady_clock::now();
    std::printf("\nFermat-Mutual viol: %llu | Naive O(V^3) viol (B=6..10): %llu | Time: %.2f s\n",
                (unsigned long long)fViol, (unsigned long long)nViol,
                std::chrono::duration<double>(t1 - t0).count());
    return (fViol == 0 && nViol == 0) ? 0 : 1;
}
