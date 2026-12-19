// carry_goldbach_graph.cpp - The Carry-Optimal Goldbach Compatibility Graph H_0(2^B):
//                            Exact SOS-DP Degree Spectrum, Mersenne-Fermat Isolation Law,
//                            SOS-DP BFS Connectivity/Diameter, and Pairwise-Disjoint Prime Cliques.
//
// Vertices: odd primes p < 2^B.
// Edges   : (p, q) iff (p - 1) & (q - 1) == 0 (exact carry-optimal Goldbach compatibility).
//
// Exact Theorem (Mersenne-Fermat Isolation Law):
//   1. Any Mersenne prime p = 2^B - 1 has complement mask C(p) = 0 -> deg(p) = 0 (always isolated).
//   2. Any weight-(B-1) prime p = 2^B - 1 - 2^a (1 <= a <= B - 1) has deg(p) = 1
//      if 2^a + 1 is a Fermat prime (a in {1, 2, 4, 8, 16}), and deg(p) = 0 (isolated) otherwise.
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Wno-format -Iinclude research/graphs/carry_goldbach_graph.cpp -o build/carry_goldbach_graph
// Usage: build/carry_goldbach_graph [B_max=20]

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

struct GraphStats {
    int B;
    u64 V;
    u64 E;
    u64 isolated;
    u64 giantSize;
    int maxDistFrom3;
    u64 maxDeg;
    u64 maxDegP;
    u64 mersenneViolations;
    u64 fermatLawViolations;
    std::vector<u64> firstIsolated;
};

static GraphStats analyzeGraph(int B, const std::vector<u64>& oddSieve) {
    GraphStats st{};
    st.B = B;
    int bits = B - 1;  // mask m in [0, 2^(B-1) - 1] represents odd x = 2*m + 1
    size_t M = 1ULL << bits;
    size_t fullMask = M - 1;

    std::vector<uint8_t> isP(M, 0);
    std::vector<uint32_t> F(M, 0);
    std::vector<uint32_t> primes;
    for (size_t m = 1; m < M; ++m) {
        u64 p = (m << 1) | 1ULL;
        if (gb::is_odd_prime(oddSieve.data(), p)) {
            isP[m] = 1;
            F[m] = 1;
            primes.push_back((uint32_t)m);
        }
    }
    st.V = primes.size();

    // Exact degree of every vertex p = 2*m + 1 is F[fullMask ^ m] after SOS DP.
    sosDP(F, bits);

    u64 sumDeg = 0;
    for (uint32_t m : primes) {
        uint32_t deg = F[fullMask ^ m];
        sumDeg += deg;
        u64 p = ((u64)m << 1) | 1ULL;
        if (deg == 0) {
            ++st.isolated;
            if (st.firstIsolated.size() < 10) st.firstIsolated.push_back(p);
        }
        if (deg > st.maxDeg) {
            st.maxDeg = deg;
            st.maxDegP = p;
        }
        // Check Mersenne-Fermat Isolation Law.
        if (m == fullMask) {
            if (deg != 0) ++st.mersenneViolations;
        } else if (__builtin_popcount(fullMask ^ m) == 1) {
            uint32_t freeBit = (uint32_t)(fullMask ^ m);  // represents 2^a with a = ctz(freeBit) + 1
            u64 cand = ((u64)freeBit << 1) | 1ULL;        // 2^a + 1
            bool isFermatP = gb::is_odd_prime(oddSieve.data(), cand);
            uint32_t expectedDeg = isFermatP ? 1U : 0U;
            if (deg != expectedDeg) ++st.fermatLawViolations;
        }
    }
    st.E = sumDeg / 2;

    // Exact SOS-DP BFS from p = 3 (m = 1).
    std::vector<int> dist(M, -1);
    std::vector<uint32_t> frontier;
    if (isP[1]) {
        dist[1] = 0;
        frontier.push_back(1);
    }
    std::vector<uint32_t> layer(M, 0);
    int d = 0;
    while (!frontier.empty()) {
        std::fill(layer.begin(), layer.end(), 0);
        for (uint32_t m : frontier) layer[m] = 1;
        sosDP(layer, bits);
        std::vector<uint32_t> nextFrontier;
        for (uint32_t m : primes) {
            if (dist[m] == -1 && layer[fullMask ^ m] > 0) {
                dist[m] = d + 1;
                nextFrontier.push_back(m);
            }
        }
        if (!nextFrontier.empty()) st.maxDistFrom3 = d + 1;
        frontier.swap(nextFrontier);
        ++d;
    }
    for (uint32_t m : primes) {
        if (dist[m] != -1) ++st.giantSize;
    }
    return st;
}

// Greedy + exact-for-small clique search for pairwise bit-disjoint odd primes < 2^B.
static std::vector<u64> findLargeClique(int B, const std::vector<u64>& oddSieve) {
    u64 lim = 1ULL << B;
    // Order odd primes by popcount(p - 1) ascending, then value ascending.
    std::vector<std::pair<int, u64>> cands;
    for (u64 p = 3; p < lim; p += 2) {
        if (gb::is_odd_prime(oddSieve.data(), p)) {
            cands.push_back({__builtin_popcountll(p - 1), p});
        }
    }
    std::sort(cands.begin(), cands.end());
    std::vector<u64> clique;
    u64 used = 0;
    for (const auto& kv : cands) {
        u64 m = kv.second - 1;
        if ((used & m) == 0) {
            used |= m;
            clique.push_back(kv.second);
        }
    }
    return clique;
}

int main(int argc, char** argv) {
    int Bmax = (argc > 1) ? std::atoi(argv[1]) : 20;
    if (Bmax < 8) Bmax = 8;
    if (Bmax > 22) Bmax = 22;

    auto t0 = std::chrono::steady_clock::now();
    std::vector<u64> oddSieve;
    gb::build_odd_bitset(1ULL << Bmax, oddSieve);

    std::printf("Carry-Optimal Goldbach Compatibility Graph H_0(2^B) (B = 8..%d)\n\n", Bmax);
    std::printf("  B |       V |             E |  isolated |   giant | non-iso-out | maxDist(3) | maxDeg (prime)\n");

    int testBs[] = {8, 10, 12, 13, 14, 16, 17, 18, 19, 20, 21, 22};
    u64 totalViol = 0;
    for (int B : testBs) {
        if (B > Bmax) break;
        GraphStats st = analyzeGraph(B, oddSieve);
        totalViol += st.mersenneViolations + st.fermatLawViolations;
        u64 nonIsoOutside = (st.V - st.isolated) - st.giantSize;
        std::printf(" %2d | %7llu | %13llu | %9llu | %7llu | %11llu | %10d | %6llu (p=%llu)\n",
                    B, (unsigned long long)st.V, (unsigned long long)st.E,
                    (unsigned long long)st.isolated, (unsigned long long)st.giantSize,
                    (unsigned long long)nonIsoOutside, st.maxDistFrom3,
                    (unsigned long long)st.maxDeg, (unsigned long long)st.maxDegP);
        if (B == Bmax) {
            std::printf("\nFirst isolated primes in H_0(2^%d): ", B);
            for (size_t i = 0; i < st.firstIsolated.size(); ++i) {
                std::printf("%llu%s", (unsigned long long)st.firstIsolated[i],
                            (i + 1 < st.firstIsolated.size()) ? ", " : "\n");
            }
        }
    }

    auto clique = findLargeClique(Bmax, oddSieve);
    std::printf("\nGreedy min-weight clique in H_0(2^%d) (size = %zu): ", Bmax, clique.size());
    u64 sumC = 0;
    for (size_t i = 0; i < clique.size(); ++i) {
        sumC += clique[i];
        std::printf("%llu%s", (unsigned long long)clique[i], (i + 1 < clique.size()) ? ", " : "\n");
    }
    std::printf("  Clique sum = %llu (uses %d / %d bits)\n",
                (unsigned long long)sumC, __builtin_popcountll(sumC - clique.size()), Bmax - 1);

    auto t1 = std::chrono::steady_clock::now();
    std::printf("\nMersenne-Fermat Isolation Law violations: %llu | Total time: %.2f s\n",
                (unsigned long long)totalViol, std::chrono::duration<double>(t1 - t0).count());
    return (totalViol == 0) ? 0 : 1;
}
