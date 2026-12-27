// carry_chromatic_clique.cpp - Exact Clique Number omega(H_0(2^B)), Fermat Bit-Packing Bound,
//                              and K_4 (4-Clique) Census in H_0(2^B).
//
// Proved Theorem (Fermat Bit-Packing Upper Bound):
//   Let F(B) = |{a in {1, 2, 4, 8, 16} : a < B}|. Because only Fermat primes 2^a + 1 use 1 bit
//   of (p - 1) and all other odd primes use >= 2 bits, every clique in H_0(2^B) has size
//     omega(H_0(2^B)) <= U(B) = floor((B - 1 + F(B)) / 2).
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/graphs/carry_chromatic_clique.cpp -o build/carry_chromatic_clique
// Usage: build/carry_chromatic_clique [B_max=20]

#define __USE_MINGW_ANSI_STDIO 1
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include "sieve.hpp"

typedef uint64_t u64;

static int fermatCount(int B) {
    static const int as[] = {1, 2, 4, 8, 16};
    int c = 0;
    for (int a : as) if (a < B) ++c;
    return c;
}

static u64 fermatBitMask(int B) {
    static const int as[] = {1, 2, 4, 8, 16};
    u64 m = 0;
    for (int a : as) if (a < B) m |= (1ULL << a);
    return m;
}

struct BnB {
    std::vector<u64> masks;
    std::vector<u64> primes;
    int U = 0;
    u64 fermBits = 0;
    int bestSz = 0;
    std::vector<u64> bestClique;
    std::vector<u64> cur;

    void dfs(size_t idx, u64 freeMask) {
        if ((int)cur.size() > bestSz) {
            bestSz = (int)cur.size();
            bestClique = cur;
        }
        if (bestSz == U) return;
        int availFerm = __builtin_popcountll(freeMask & fermBits);
        int availBits = __builtin_popcountll(freeMask);
        int ub = (int)cur.size() + (availBits + availFerm) / 2;
        if (ub <= bestSz) return;

        for (size_t i = idx; i < masks.size(); ++i) {
            u64 m = masks[i];
            if ((m & freeMask) == m) {
                cur.push_back(primes[i]);
                dfs(i + 1, freeMask ^ m);
                cur.pop_back();
                if (bestSz == U) return;
                // Re-check upper bound? Only slightly cheaper at top levels.
            }
        }
    }
};

// Independent naive recursive clique finder on full prime set (used to verify small B).
static void naiveClique(size_t idx, u64 used, int curSz, const std::vector<u64>& masks, int& best) {
    if (curSz > best) best = curSz;
    for (size_t i = idx; i < masks.size(); ++i) {
        if ((used & masks[i]) == 0) {
            naiveClique(i + 1, used | masks[i], curSz + 1, masks, best);
        }
    }
}

static u64 countK4Fast(int B, const std::vector<u64>& oddSieve) {
    u64 lim = 1ULL << B;
    std::vector<u64> masks;
    for (u64 p = 3; p < lim; p += 2) {
        if (gb::is_odd_prime(oddSieve.data(), p)) masks.push_back(p - 1ULL);
    }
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
            if (k1 == ku) {
                int sh = (int)(u & 63);
                w1 &= (sh == 63) ? 0ULL : (~0ULL << (sh + 1));
            }
            while (w1) {
                int b1 = __builtin_ctzll(w1);
                w1 &= (w1 - 1ULL);
                size_t v = (k1 << 6) + (size_t)b1;
                const u64* rV = &adj[v * W];
                size_t kv = v >> 6;
                for (size_t k2 = kv; k2 < W; ++k2) {
                    u64 w2 = rU[k2] & rV[k2];
                    if (k2 == kv) {
                        int sh = (int)(v & 63);
                        w2 &= (sh == 63) ? 0ULL : (~0ULL << (sh + 1));
                    }
                    while (w2) {
                        int b2 = __builtin_ctzll(w2);
                        w2 &= (w2 - 1ULL);
                        size_t w = (k2 << 6) + (size_t)b2;
                        const u64* rW = &adj[w * W];
                        size_t kw = w >> 6;
                        for (size_t k3 = kw; k3 < W; ++k3) {
                            u64 w3 = rU[k3] & rV[k3] & rW[k3];
                            if (k3 == kw) {
                                int sh = (int)(w & 63);
                                w3 &= (sh == 63) ? 0ULL : (~0ULL << (sh + 1));
                            }
                            k4 += (u64)__builtin_popcountll(w3);
                        }
                    }
                }
            }
        }
    }
    return k4;
}

static u64 countK4Naive(int B, const std::vector<u64>& oddSieve) {
    u64 lim = 1ULL << B;
    std::vector<u64> masks;
    for (u64 p = 3; p < lim; p += 2) {
        if (gb::is_odd_prime(oddSieve.data(), p)) masks.push_back(p - 1ULL);
    }
    size_t V = masks.size();
    u64 cnt = 0;
    for (size_t i = 0; i < V; ++i) {
        for (size_t j = i + 1; j < V; ++j) {
            if (masks[i] & masks[j]) continue;
            u64 m2 = masks[i] | masks[j];
            for (size_t k = j + 1; k < V; ++k) {
                if (m2 & masks[k]) continue;
                u64 m3 = m2 | masks[k];
                for (size_t l = k + 1; l < V; ++l) {
                    if ((m3 & masks[l]) == 0) ++cnt;
                }
            }
        }
    }
    return cnt;
}

static bool verifyCliqueWitness(const std::vector<u64>& clique, int B, const std::vector<u64>& oddSieve) {
    u64 lim = 1ULL << B;
    u64 used = 0;
    for (u64 p : clique) {
        if (p < 3 || p >= lim || !(p & 1ULL) || !gb::is_odd_prime(oddSieve.data(), p)) return false;
        u64 m = p - 1ULL;
        if (used & m) return false;
        used |= m;
    }
    return true;
}

int main(int argc, char** argv) {
    int Bmax = (argc > 1) ? std::atoi(argv[1]) : 20;
    if (Bmax < 6) Bmax = 6;
    if (Bmax > 20) Bmax = 20;

    auto t0 = std::chrono::steady_clock::now();
    std::vector<u64> oddSieve;
    gb::build_odd_bitset(1ULL << Bmax, oddSieve);

    std::printf("Exact Clique Number omega(H_0(2^B)), Fermat Bit-Packing Bound & K_4 Census (B = 4..%d)\n\n", Bmax);
    std::printf("  B |   V_full | V_min | F(B) | U(B) | omega | tight | witness clique\n");

    u64 boundViol = 0, witnessViol = 0, naiveViol = 0;
    for (int B = 4; B <= Bmax; ++B) {
        u64 lim = 1ULL << B;
        std::vector<std::pair<int, u64>> allP;
        std::vector<u64> rawMasks;
        for (u64 p = 3; p < lim; p += 2) {
            if (gb::is_odd_prime(oddSieve.data(), p)) {
                allP.push_back({__builtin_popcountll(p - 1ULL), p});
                rawMasks.push_back(p - 1ULL);
            }
        }
        std::sort(allP.begin(), allP.end());

        // Exact subset-domination reduction: drop any prime whose mask strictly contains
        // a smaller-weight prime's mask (preserves omega(H_0(2^B)) identically).
        // First filter out supersets of Fermat primes (fast O(V)), then supersets of 2-bit primes.
        u64 fBits = fermatBitMask(B);
        std::vector<u64> minMasks, minPrimes;
        for (const auto& kv : allP) {
            u64 m = kv.second - 1ULL;
            if (kv.first > 1 && (m & fBits) != 0) continue;
            bool dom = false;
            if (kv.first <= 5) {
                for (u64 prev : minMasks) {
                    if ((m & prev) == prev) { dom = true; break; }
                }
            }
            if (!dom) {
                minMasks.push_back(m);
                minPrimes.push_back(kv.second);
            }
        }

        BnB solver;
        solver.masks = minMasks;
        solver.primes = minPrimes;
        solver.fermBits = fBits;
        int FB = fermatCount(B);
        solver.U = (B - 1 + FB) / 2;
        u64 fullMask = ((1ULL << (B - 1)) - 1ULL) << 1;
        solver.dfs(0, fullMask);

        if (solver.bestSz > solver.U) ++boundViol;
        if (!verifyCliqueWitness(solver.bestClique, B, oddSieve)) ++witnessViol;
        if (B <= 10) {
            int nb = 0;
            naiveClique(0, 0ULL, 0, rawMasks, nb);
            if (nb != solver.bestSz) ++naiveViol;
        }

        std::printf(" %2d | %8zu | %5zu | %4d | %4d | %5d | %-5s |",
                    B, allP.size(), minMasks.size(), FB, solver.U, solver.bestSz,
                    (solver.bestSz == solver.U) ? "YES" : "NO");
        for (size_t i = 0; i < solver.bestClique.size(); ++i) {
            std::printf(" %llu", (unsigned long long)solver.bestClique[i]);
        }
        std::printf("\n");
    }

    std::printf("\nExact K_4 (4-clique) Census in H_0(2^B) (B = 6..13):\n");
    std::printf("  B |           K_4 | naive_check\n");
    u64 k4Viol = 0;
    for (int B = 6; B <= std::min(Bmax, 13); ++B) {
        u64 k4 = countK4Fast(B, oddSieve);
        const char* status = "-";
        if (B <= 10) {
            u64 kn = countK4Naive(B, oddSieve);
            if (kn != k4) { ++k4Viol; status = "FAIL"; }
            else status = "OK";
        }
        std::printf(" %2d | %13llu | %s\n", B, (unsigned long long)k4, status);
    }

    auto t1 = std::chrono::steady_clock::now();
    std::printf("\nBound viol: %llu | Witness viol: %llu | Naive omega viol: %llu | K_4 viol: %llu | Time: %.2f s\n",
                (unsigned long long)boundViol, (unsigned long long)witnessViol,
                (unsigned long long)naiveViol, (unsigned long long)k4Viol,
                std::chrono::duration<double>(t1 - t0).count());
    return (boundViol == 0 && witnessViol == 0 && naiveViol == 0 && k4Viol == 0) ? 0 : 1;
}
