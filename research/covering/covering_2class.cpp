// covering_2class.cpp - 2-Class Modular Covering Systems for Carry-Optimal Goldbach
//
// Places w = w0 + w1 bits in TWO residue classes e0, e1 (mod L):
//   M = sum_{i=0}^{w0-1} 2^{k_i L + e0} + sum_{j=0}^{w1-1} 2^{m_j L + e1}.
// Every non-empty proper submask chooses (r0, r1) in [0, w0] x [0, w1] \ {(0,0), (w0,w1)},
// giving p = 1 + s == 1 + 2^{e0}*r0 + 2^{e1}*r1 (mod l) and q == 1 + 2^{e0}*(w0-r0) + 2^{e1}*(w1-r1) (mod l)
// for every odd prime l | (2^L - 1).
//
// Key advantage over 1-class covering: packing bits into 2 classes cuts minimum bit-length
// from ~w*L down to ~max(w0, w1)*L (up to 2x bit-length reduction = square-root reduction in n_w!).
//
// Build: g++ -O3 -march=native -std=c++14 -Wall -Wno-format covering_2class.cpp -o covering_2class
// Usage: covering_2class

#define __USE_MINGW_ANSI_STDIO 1
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

typedef uint64_t u64;
typedef uint32_t u32;

static u32 powMod32(u32 a, u32 e, u32 m) {
    u64 r = 1, base = a % m;
    while (e) {
        if (e & 1) r = (r * base) % m;
        base = (base * base) % m;
        e >>= 1;
    }
    return (u32)r;
}

static u32 ord2(u32 p) {
    u32 d = p - 1, ord = d, tmp = d;
    for (u32 f = 2; f * f <= tmp; ++f) {
        if (tmp % f == 0) {
            while (tmp % f == 0) tmp /= f;
            while (ord % f == 0 && powMod32(2, ord / f, p) == 1) ord /= f;
        }
    }
    if (tmp > 1)
        while (ord % tmp == 0 && powMod32(2, ord / tmp, p) == 1) ord /= tmp;
    return ord;
}

struct Hit {
    u32 L = 0, e0 = 0, e1 = 0;
    int w0 = 0, w1 = 0, bits = 999999;
};

int main() {
    const u32 PLIM = 50000;
    std::vector<uint8_t> isComp(PLIM + 1, 0);
    std::vector<u32> primes, orders;
    for (u32 i = 3; i <= PLIM; i += 2) {
        if (!isComp[i]) {
            primes.push_back(i);
            orders.push_back(ord2(i));
            if ((u64)i * i <= PLIM)
                for (u32 j = i * i; j <= PLIM; j += 2 * i) isComp[j] = 1;
        }
    }

    // Periods L to test for 2-class coverings
    std::vector<u32> Ls = {4, 6, 8, 12, 18, 20, 24, 36, 48, 60};
    const int MAX_W = 40;
    std::vector<Hit> best1(MAX_W + 1), best2(MAX_W + 1);

    for (u32 L : Ls) {
        std::vector<u32> pL;
        for (size_t i = 0; i < primes.size(); ++i)
            if (L % orders[i] == 0) pL.push_back(primes[i]);
        const size_t nP = pL.size();

        // Precompute pow2[e][i] = 2^e mod pL[i]
        std::vector<std::vector<u32>> p2(L, std::vector<u32>(nP));
        for (u32 e = 0; e < L; ++e)
            for (size_t i = 0; i < nP; ++i)
                p2[e][i] = powMod32(2, e, pL[i]);

        // 1-class baseline for bit-length comparison
        for (u32 e0 = 0; e0 < L; ++e0) {
            for (int w = 3; w <= MAX_W; ++w) {
                bool ok = true;
                u32 maxPrimeUsed = 0;
                for (int r = 1; r <= w / 2; ++r) {
                    int wr = w - r;
                    bool hit = false;
                    for (size_t i = 0; i < nP; ++i) {
                        u32 l = pL[i], a = p2[e0][i];
                        if ((1 + a * r) % l == 0 || (1 + a * wr) % l == 0) {
                            hit = true;
                            if (l > maxPrimeUsed) maxPrimeUsed = l;
                            break;
                        }
                    }
                    if (!hit) { ok = false; break; }
                }
                if (ok) {
                    // Minimum k_start so 2^{k_start * L + e0} > maxPrimeUsed (and >= 2)
                    u32 k0 = 0;
                    while (k0 * L + e0 < 20 && (1U << (k0 * L + e0)) <= std::max(maxPrimeUsed, 1U)) ++k0;
                    int bits = (int)((k0 + w - 1) * L + e0 + 1);
                    if (bits < best1[w].bits) best1[w] = {L, e0, e0, w, 0, bits};
                }
            }
        }

        // 2-class search: e0 < e1 in [0, L-1], balanced and near-balanced splits w0 <= w1
        for (u32 e0 = 0; e0 < L; ++e0) {
            for (u32 e1 = e0 + 1; e1 < L; ++e1) {
                for (int w = 4; w <= MAX_W; ++w) {
                    // Quick lower-bound prune: even with k0=0 and balanced split, bits >= ceil(w/2)*L
                    int minPossible = ((w + 1) / 2 - 1) * (int)L + (int)e0 + 1;
                    if (minPossible >= best2[w].bits && minPossible >= best1[w].bits) continue;

                    for (int w0 = 1; w0 <= w / 2; ++w0) {
                        int w1 = w - w0;
                        bool ok = true;
                        u32 maxPrimeUsed = 0;
                        // Check all (r0, r1) in [0, w0] x [0, w1] excluding (0,0) and (w0,w1)
                        // Use symmetry (r0, r1) <-> (w0 - r0, w1 - r1)
                        for (int r0 = 0; r0 <= w0 && ok; ++r0) {
                            for (int r1 = 0; r1 <= w1; ++r1) {
                                if ((r0 == 0 && r1 == 0) || (r0 == w0 && r1 == w1)) continue;
                                // Skip symmetric duplicate
                                int c0 = w0 - r0, c1 = w1 - r1;
                                if (r0 > c0 || (r0 == c0 && r1 > c1)) continue;
                                bool hit = false;
                                for (size_t i = 0; i < nP; ++i) {
                                    u32 l = pL[i], a = p2[e0][i], b = p2[e1][i];
                                    if ((1 + a * r0 + b * r1) % l == 0 || (1 + a * c0 + b * c1) % l == 0) {
                                        hit = true;
                                        if (l > maxPrimeUsed) maxPrimeUsed = l;
                                        break;
                                    }
                                }
                                if (!hit) { ok = false; break; }
                            }
                        }
                        if (ok) {
                            u32 k0 = 0;
                            while (k0 * L + e0 < 20 && (1U << (k0 * L + e0)) <= std::max(maxPrimeUsed, 1U)) ++k0;
                            u32 k1 = 0;
                            while (k1 * L + e1 < 20 && (1U << (k1 * L + e1)) <= std::max(maxPrimeUsed, 1U)) ++k1;
                            int maxExp = std::max((int)((k0 + w0 - 1) * L + e0), (int)((k1 + w1 - 1) * L + e1));
                            int bits = maxExp + 1;
                            if (bits < best2[w].bits) best2[w] = {L, e0, e1, w0, w1, bits};
                        }
                    }
                }
            }
        }
    }

    std::printf("=== 2-Class vs 1-Class Constructive Exception Bit-Length (w = 4..30) ===\n");
    std::printf("  w | 1-Class (L, e0) -> bits | 2-Class (L, {e0,e1}, w0+w1) -> bits | Bit Savings\n");
    std::printf("----+-------------------------+------------------------------------+------------\n");
    for (int w = 4; w <= 30; ++w) {
        if (best1[w].L == 0 && best2[w].L == 0) continue;
        int diff = (best1[w].L && best2[w].L) ? (best1[w].bits - best2[w].bits) : 0;
        std::printf(" %2d | L=%2u e=%2u -> %4d bits  | ", w, best1[w].L, best1[w].e0, best1[w].bits);
        if (best2[w].L)
            std::printf("L=%2u {%2u,%2u} %2d+%2d -> %4d bits    | %+4d bits%s\n",
                        best2[w].L, best2[w].e0, best2[w].e1, best2[w].w0, best2[w].w1, best2[w].bits,
                        diff, diff > 0 ? "  <-- BEATS 1-CLASS!" : "");
        else
            std::printf("%-34s | -\n", "none");
    }
    return 0;
}
