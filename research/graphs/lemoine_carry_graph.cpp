// lemoine_carry_graph.cpp - Zero-Carry Lemoine Directed Compatibility Graph L_0->(2^B)
//                           & Mod-8 Out-Degree Dichotomy Theorem via SOS DP.
//
// Vertices: p in {odd primes < 2^B}, q in {2} union {odd primes < 2^(B-1)}.
// Directed edges: p -> q iff (p & (2*q)) == 0.
//
// Key identity (for odd p, q):
//   p & (2*q) == 0  iff  (p >> 1) & q == 0.
//   Since q is odd (bit 0 = 1), this forces p == 1 (mod 4).
// For q = 2 (2*q = 4):
//   p & 4 == 0  iff  p mod 8 in {1, 3}.
//
// Exact Theorem (Mod-8 Out-Degree Dichotomy):
//   - Every prime p == 7 (mod 8) has outDeg(p) == 0.
//   - Every prime p == 3 (mod 8) has outDeg(p) == 1 (unique edge to q = 2).
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/graphs/lemoine_carry_graph.cpp -o build/lemoine_carry_graph
// Usage: build/lemoine_carry_graph [Bmax=20]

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

struct Stats {
    int B;
    u64 Vp, Vq;
    u64 E;
    u64 maxOut, maxOutP;
    u64 maxIn, maxInQ;
    u64 inDeg2;
    u64 mod8Viol;
    u64 bruteMismatch;
    int64_t mutualPairs;  // -1 if skipped
};

static Stats analyze(int B, const std::vector<u64>& oddSieve) {
    Stats st{};
    st.B = B;
    int bits = B - 1;  // mask space [0, 2^(B-1) - 1]
    size_t M = 1ULL << bits;
    size_t fullMask = M - 1;

    std::vector<uint32_t> Q(M, 0), P(M, 0);
    std::vector<uint32_t> oddP, oddQ;
    for (u64 p = 3; p < (1ULL << B); p += 2) {
        if (gb::is_odd_prime(oddSieve.data(), p)) {
            oddP.push_back((uint32_t)p);
            if ((p & 3ULL) == 1ULL) P[p >> 1] = 1;
            if ((p & 4ULL) == 0ULL) ++st.inDeg2;
        }
    }
    for (u64 q = 3; q < (1ULL << bits); q += 2) {
        if (gb::is_odd_prime(oddSieve.data(), q)) {
            oddQ.push_back((uint32_t)q);
            Q[q] = 1;
        }
    }
    st.Vp = oddP.size();
    st.Vq = oddQ.size() + 1;  // includes q = 2

    sosDP(Q, bits);
    sosDP(P, bits);

    u64 sumOut = 0, sumIn = st.inDeg2;
    for (uint32_t p : oddP) {
        uint32_t outD = (((p & 4U) == 0U) ? 1U : 0U) +
                        (((p & 3U) == 1U) ? Q[fullMask ^ (p >> 1)] : 0U);
        sumOut += outD;
        if ((p & 7U) == 7U && outD != 0U) ++st.mod8Viol;
        if ((p & 7U) == 3U && outD != 1U) ++st.mod8Viol;
        if (outD > st.maxOut) {
            st.maxOut = outD;
            st.maxOutP = p;
        }
    }

    st.maxIn = st.inDeg2;
    st.maxInQ = 2;
    for (uint32_t q : oddQ) {
        uint32_t inD = P[fullMask ^ q];
        sumIn += inD;
        if (inD > st.maxIn) {
            st.maxIn = inD;
            st.maxInQ = q;
        }
    }
    st.E = sumOut;
    if (sumOut != sumIn) ++st.bruteMismatch;

    // Independent O(V^2) brute-force check at B <= 10.
    if (B <= 10) {
        u64 bruteE = 0;
        for (uint32_t p : oddP) {
            u64 outD = ((p & 4U) == 0U) ? 1ULL : 0ULL;
            for (uint32_t q : oddQ) {
                if ((p & (2U * q)) == 0U) ++outD;
            }
            u64 sosOut = (((p & 4U) == 0U) ? 1ULL : 0ULL) +
                         (((p & 3U) == 1U) ? Q[fullMask ^ (p >> 1)] : 0ULL);
            if (outD != sosOut) ++st.bruteMismatch;
            bruteE += outD;
        }
        if (bruteE != st.E) ++st.bruteMismatch;
    }

    // Exact mutual (bidirectional) odd pairs p < q < 2^(B-1) for B <= 16.
    if (B <= 16) {
        std::vector<uint32_t> cand;
        for (uint32_t p : oddQ) {
            if ((p & 3U) == 1U) cand.push_back(p);
        }
        u64 mp = 0;
        for (size_t i = 0; i < cand.size(); ++i) {
            uint32_t p = cand[i];
            uint32_t pShift = p >> 1;
            for (size_t j = i + 1; j < cand.size(); ++j) {
                uint32_t q = cand[j];
                if ((pShift & q) == 0U && ((q >> 1) & p) == 0U) ++mp;
            }
        }
        st.mutualPairs = (int64_t)mp;
    } else {
        st.mutualPairs = -1;
    }
    return st;
}

int main(int argc, char** argv) {
    int Bmax = (argc > 1) ? std::atoi(argv[1]) : 20;
    if (Bmax < 8) Bmax = 8;
    if (Bmax > 22) Bmax = 22;

    auto t0 = std::chrono::steady_clock::now();
    std::vector<u64> oddSieve;
    gb::build_odd_bitset(1ULL << Bmax, oddSieve);

    std::printf("Zero-Carry Lemoine Directed Graph L_0->(2^B) (B = 8..%d)\n\n", Bmax);
    std::printf("  B |      Vp |      Vq |             E |   inDeg(2) |  maxOut (p)        |  maxIn (q)         | mutual\n");

    int testBs[] = {8, 10, 12, 14, 16, 18, 20, 21, 22};
    u64 totalViol = 0, totalMismatch = 0;
    for (int B : testBs) {
        if (B > Bmax) break;
        Stats st = analyze(B, oddSieve);
        totalViol += st.mod8Viol;
        totalMismatch += st.bruteMismatch;
        if (st.mutualPairs >= 0) {
            std::printf(" %2d | %7llu | %7llu | %13llu | %10llu | %6llu (p=%-7llu) | %6llu (q=%-7llu) | %lld\n",
                        B, (unsigned long long)st.Vp, (unsigned long long)st.Vq,
                        (unsigned long long)st.E, (unsigned long long)st.inDeg2,
                        (unsigned long long)st.maxOut, (unsigned long long)st.maxOutP,
                        (unsigned long long)st.maxIn, (unsigned long long)st.maxInQ,
                        (long long)st.mutualPairs);
        } else {
            std::printf(" %2d | %7llu | %7llu | %13llu | %10llu | %6llu (p=%-7llu) | %6llu (q=%-7llu) | (skip)\n",
                        B, (unsigned long long)st.Vp, (unsigned long long)st.Vq,
                        (unsigned long long)st.E, (unsigned long long)st.inDeg2,
                        (unsigned long long)st.maxOut, (unsigned long long)st.maxOutP,
                        (unsigned long long)st.maxIn, (unsigned long long)st.maxInQ);
        }
    }

    auto t1 = std::chrono::steady_clock::now();
    std::printf("\nMod-8 Out-Degree Dichotomy violations: %llu | SOS/brute mismatches: %llu | Total time: %.2f s\n",
                (unsigned long long)totalViol, (unsigned long long)totalMismatch,
                std::chrono::duration<double>(t1 - t0).count());
    return (totalViol == 0 && totalMismatch == 0) ? 0 : 1;
}
