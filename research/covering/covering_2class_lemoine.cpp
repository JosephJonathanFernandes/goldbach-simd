// covering_2class_lemoine.cpp - 2-Class Dual-Residue Covering Optimization for Zero-Carry Lemoine
//                               (n = p + 2q, n == 3 mod 4) & Concrete Sub-64-Bit Exceptions.
//
// Model M = n - 1 = 2 + S where S has:
//   - m_0 >= 1 bits at positions k * L + e_0 >= 2
//   - m_1 >= 1 bits at positions k * L + e_1 >= 2  (0 <= e_0 < e_1 < L, m_0 + m_1 = w - 1)
// For every odd prime l | (2^L - 1), a proper non-empty submask s of S with (r_0, r_1) bits
// from classes (e_0, e_1) gives:
//   2q = 2 + s       == 2 + r_0 * 2^{e_0} + r_1 * 2^{e_1}                 (mod l)
//    p = 1 + (S - s) == 1 + (m_0 - r_0) * 2^{e_0} + (m_1 - r_1) * 2^{e_1} (mod l)
// Since l is odd, l | q iff l | 2q. Excluding (0, 0) (q = 1) and (m_0, m_1) (p = 1),
// the remaining (m_0 + 1)(m_1 + 1) - 2 pairs are covered if some l | (2^L - 1) divides 2q or p.
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/covering/covering_2class_lemoine.cpp -o build/covering_2class_lemoine
// Usage: build/covering_2class_lemoine

#define __USE_MINGW_ANSI_STDIO 1
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <vector>
#include "sieve.hpp"

typedef uint64_t u64;

static u64 powmod32(u64 a, u64 e, u64 m) {
    u64 r = 1 % m;
    a %= m;
    while (e) {
        if (e & 1ULL) r = (r * a) % m;
        a = (a * a) % m;
        e >>= 1;
    }
    return r;
}

static u64 mulmod64(u64 a, u64 b, u64 mod) {
    u64 res = 0;
    a %= mod;
    while (b) {
        if (b & 1ULL) {
            u64 diff = mod - res;
            res = (a >= diff) ? (a - diff) : (res + a);
        }
        u64 diff = mod - a;
        a = (a >= diff) ? (a - diff) : (a + a);
        b >>= 1;
    }
    return res;
}

static u64 powmod64(u64 base, u64 exp, u64 mod) {
    u64 res = 1 % mod;
    base %= mod;
    while (exp) {
        if (exp & 1ULL) res = mulmod64(res, base, mod);
        base = mulmod64(base, base, mod);
        exp >>= 1;
    }
    return res;
}

static bool isPrime64(u64 n) {
    if (n < 2) return false;
    static const u64 small[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    for (u64 p : small) {
        if (n == p) return true;
        if (n % p == 0) return false;
    }
    u64 d = n - 1;
    int s = 0;
    while ((d & 1ULL) == 0) { d >>= 1; ++s; }
    static const u64 bases[] = {2, 325, 9375, 28178, 450775, 9780504, 1795265022};
    for (u64 a : bases) {
        if (a % n == 0) continue;
        u64 x = powmod64(a, d, n);
        if (x == 1 || x == n - 1) continue;
        bool comp = true;
        for (int r = 1; r < s; ++r) {
            x = mulmod64(x, x, n);
            if (x == n - 1) { comp = false; break; }
        }
        if (comp) return false;
    }
    return true;
}

static int firstValidExp(int e, int L, u64 maxUsedL) {
    int exp = e;
    while (exp < 2) exp += L;
    // Guarantee q = 1 + s/2 > maxUsedL (and hence p = 1 + (S - s) > maxUsedL).
    while (exp - 1 < 63 && (1ULL << (exp - 1)) < maxUsedL) exp += L;
    return exp;
}

struct Covering {
    bool ok = false;
    int bits = 1000000;
    int L = 0, e0 = 0, e1 = 0, m0 = 0, m1 = 0;
    int f0 = 0, f1 = 0;
    u64 maxUsedL = 0;
};

static std::vector<u64> gPrimes;

struct PeriodData {
    int L;
    std::vector<u64> ps;
    std::vector<std::vector<u64>> p2;  // p2[e][i] = 2^e mod ps[i]
};

static PeriodData buildPeriodData(int L, u64 maxP = 20000) {
    PeriodData pd;
    pd.L = L;
    for (u64 p : gPrimes) {
        if (p > maxP) break;
        if (powmod32(2, (u64)L, p) == 1) pd.ps.push_back(p);
    }
    pd.p2.assign(L, std::vector<u64>(pd.ps.size(), 0));
    for (int e = 0; e < L; ++e) {
        for (size_t i = 0; i < pd.ps.size(); ++i) {
            pd.p2[e][i] = powmod32(2, (u64)e, pd.ps[i]);
        }
    }
    return pd;
}

static bool test1Class(const PeriodData& pd, int w, int e0, u64& maxUsedL) {
    int m = w - 1;
    if (m < 2) return false;
    std::vector<uint8_t> cov(m, 0);
    int rem = m - 1;  // r in [1, m - 1]
    u64 lastL = 0;
    for (size_t i = 0; i < pd.ps.size() && rem > 0; ++i) {
        u64 l = pd.ps[i];
        u64 be = pd.p2[e0][i];
        bool used = false;
        for (int r = 1; r < m; ++r) {
            if (cov[r]) continue;
            u64 qmod = (2ULL + (u64)r * be) % l;
            u64 pmod = (1ULL + (u64)(m - r) * be) % l;
            if (qmod == 0 || pmod == 0) {
                cov[r] = 1;
                --rem;
                used = true;
            }
        }
        if (used) lastL = l;
    }
    if (rem == 0) {
        maxUsedL = lastL;
        return true;
    }
    return false;
}

static bool test2Class(const PeriodData& pd, int m0, int m1, int e0, int e1, u64& maxUsedL) {
    int rows = m0 + 1;
    int cols = m1 + 1;
    int total = rows * cols - 2;
    if (total <= 0) return false;
    std::vector<uint8_t> cov(rows * cols, 0);
    int rem = total;
    u64 lastL = 0;
    for (size_t i = 0; i < pd.ps.size() && rem > 0; ++i) {
        u64 l = pd.ps[i];
        u64 b0 = pd.p2[e0][i];
        u64 b1 = pd.p2[e1][i];
        bool used = false;
        for (int r0 = 0; r0 <= m0; ++r0) {
            u64 q0 = (2ULL + (u64)r0 * b0) % l;
            u64 p0 = (1ULL + (u64)(m0 - r0) * b0) % l;
            for (int r1 = 0; r1 <= m1; ++r1) {
                if ((r0 == 0 && r1 == 0) || (r0 == m0 && r1 == m1)) continue;
                int idx = r0 * cols + r1;
                if (cov[idx]) continue;
                u64 qmod = (q0 + (u64)r1 * b1) % l;
                u64 pmod = (p0 + (u64)(m1 - r1) * b1) % l;
                if (qmod == 0 || pmod == 0) {
                    cov[idx] = 1;
                    --rem;
                    used = true;
                }
            }
        }
        if (used) lastL = l;
    }
    if (rem == 0) {
        maxUsedL = lastL;
        return true;
    }
    return false;
}

static u64 checkAllSubmasksMR(u64 S, u64& checkedOut) {
    u64 checked = 0, hits = 0;
    for (u64 s = S; s; s = (s - 1ULL) & S) {
        if (s == S) continue;
        ++checked;
        u64 q = 1ULL | (s >> 1);
        u64 p = 1ULL | (S ^ s);
        if (isPrime64(q) && isPrime64(p)) ++hits;
    }
    checkedOut = checked;
    return hits;
}

int main() {
    auto t0 = std::chrono::steady_clock::now();
    std::vector<u64> odd;
    gb::build_odd_bitset(25000, odd);
    for (u64 p = 3; p <= 25000; p += 2) {
        if (gb::is_odd_prime(odd.data(), p)) gPrimes.push_back(p);
    }

    int periods[] = {4, 6, 8, 10, 12, 14, 16, 18, 20, 24, 30, 36};
    std::vector<PeriodData> pds;
    for (int L : periods) pds.push_back(buildPeriodData(L, 20000));

    std::printf("2-Class Dual-Residue Covering Optimization for Zero-Carry Lemoine (n = p + 2q, 3 mod 4)\n\n");
    std::printf("  w | 1-cls bits (L, e0)     | 2-cls bits (L, {e0,e1}, m0+m1, maxL) | saved\n");

    int beats1Class = 0;
    int totalCompared = 0;
    std::vector<Covering> best2List;

    for (int w = 4; w <= 24; ++w) {
        Covering b1, b2;
        int m = w - 1;
        for (const auto& pd : pds) {
            int L = pd.L;
            // 1-class best
            for (int e0 = 0; e0 < L; ++e0) {
                u64 maxL = 0;
                if (test1Class(pd, w, e0, maxL)) {
                    int f0 = firstValidExp(e0, L, maxL);
                    int bits = f0 + (m - 1) * L + 1;
                    if (bits < b1.bits) {
                        b1 = {true, bits, L, e0, -1, m, 0, f0, 0, maxL};
                    }
                }
            }
            // 2-class best
            for (int e0 = 0; e0 < L; ++e0) {
                for (int e1 = e0 + 1; e1 < L; ++e1) {
                    for (int m0 = 1; m0 < m; ++m0) {
                        int m1 = m - m0;
                        u64 maxL = 0;
                        if (test2Class(pd, m0, m1, e0, e1, maxL)) {
                            int f0 = firstValidExp(e0, L, maxL);
                            int f1 = firstValidExp(e1, L, maxL);
                            int top0 = f0 + (m0 - 1) * L;
                            int top1 = f1 + (m1 - 1) * L;
                            int bits = std::max(top0, top1) + 1;
                            if (bits < b2.bits) {
                                b2 = {true, bits, L, e0, e1, m0, m1, f0, f1, maxL};
                            }
                        }
                    }
                }
            }
        }
        if (b1.ok && b2.ok) {
            ++totalCompared;
            if (b2.bits < b1.bits) ++beats1Class;
        }
        char s1[40], s2[64], sv[16];
        if (b1.ok) std::snprintf(s1, sizeof(s1), "%3d (L=%2d, e0=%2d)", b1.bits, b1.L, b1.e0);
        else std::snprintf(s1, sizeof(s1), "none");
        if (b2.ok) std::snprintf(s2, sizeof(s2), "%3d (L=%2d, {%2d,%2d}, %2d+%2d, %3llu)",
                                 b2.bits, b2.L, b2.e0, b2.e1, b2.m0, b2.m1, (unsigned long long)b2.maxUsedL);
        else std::snprintf(s2, sizeof(s2), "none");
        if (b1.ok && b2.ok) std::snprintf(sv, sizeof(sv), "%+d", b1.bits - b2.bits);
        else std::snprintf(sv, sizeof(sv), "-");
        std::printf(" %2d | %-22s | %-36s | %s\n", w, s1, s2, sv);
        if (b2.ok) best2List.push_back(b2);
    }

    std::printf("\n2-class beats 1-class on %d / %d weights (w = 4..24)\n\n", beats1Class, totalCompared);

    // Exhaustive 64-bit deterministic MR verification for all sub-64-bit 2-class concrete exceptions (w <= 18).
    std::printf("Concrete Sub-64-Bit 2-Class Lemoine Exceptions (exhaustive 64-bit MR):\n");
    u64 mrViol = 0;
    int verifiedCount = 0;
    for (const auto& c : best2List) {
        int w = c.m0 + c.m1 + 1;
        if (w > 18 || c.bits > 63) continue;
        // Build concrete S; if any small prime hit occurs (e.g. p = l or q = l), try shifting top exponents?
        // With firstValidExp guaranteeing 2^{f-1} >= maxUsedL, S is unconditionally covered.
        u64 S = 0;
        for (int i = 0; i < c.m0; ++i) S |= (1ULL << (c.f0 + i * c.L));
        for (int i = 0; i < c.m1; ++i) S |= (1ULL << (c.f1 + i * c.L));
        u64 n = 3ULL + S;
        int pop = __builtin_popcountll(n - 1ULL);
        u64 checked = 0;
        u64 hits = checkAllSubmasksMR(S, checked);
        bool modOk = ((n & 3ULL) == 3ULL);
        bool popOk = (pop == w);
        if (hits != 0 || !modOk || !popOk) {
            ++mrViol;
            std::printf("  FAIL w=%2d (%d bits): n=%llu mod4=%llu pop=%d checked=%llu hits=%llu\n",
                        w, c.bits, (unsigned long long)n, (unsigned long long)(n & 3ULL),
                        pop, (unsigned long long)checked, (unsigned long long)hits);
        } else {
            ++verifiedCount;
            std::printf("  w=%2d (%2d bits): n = %llu (0x%llX) | L=%d {%d,%d} %d+%d f=(%d,%d) | %llu submasks, 0 hits\n",
                        w, c.bits, (unsigned long long)n, (unsigned long long)n,
                        c.L, c.e0, c.e1, c.m0, c.m1, c.f0, c.f1, (unsigned long long)checked);
        }
    }

    auto t1 = std::chrono::steady_clock::now();
    std::printf("\nVerified %d concrete sub-64-bit exceptions | Violations: %llu | Done in %.2f s.\n",
                verifiedCount, (unsigned long long)mrViol,
                std::chrono::duration<double>(t1 - t0).count());
    return (mrViol == 0 && verifiedCount > 0) ? 0 : 1;
}
