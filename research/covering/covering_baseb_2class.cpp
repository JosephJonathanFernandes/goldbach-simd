// covering_baseb_2class.cpp - 2-Class Universal Base-b Covering Optimization (b in {3, 4, 6, 10})
//                             & Concrete Sub-64-Bit Exceptions (verified via 64-bit MR).
//
// Model M = n - 2 = sum_{i=0}^{m0-1} b^{f0 + i*L} + sum_{j=0}^{m1-1} b^{f1 + j*L},
// with 0 <= e0 < e1 < L, f_t >= 1, f_t == e_t (mod L), b^{f_t} >= maxUsedL, m0 + m1 = w.
// For every odd prime l | (b^L - 1) (l not dividing b), each subset with (r0, r1) terms gives:
//   p = 1 + s       == 1 + r0 * b^{e0} + r1 * b^{e1}                 (mod l)
//   q = 1 + (M - s) == 1 + (m0 - r0) * b^{e0} + (m1 - r1) * b^{e1}   (mod l)
// Excluding (0, 0) and (m0, m1), all remaining (m0 + 1)(m1 + 1) - 2 pairs are covered if
// some l divides p or q.
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/covering/covering_baseb_2class.cpp -o build/covering_baseb_2class
// Usage: build/covering_baseb_2class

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

static int firstValidExp(int e, int L, u64 b, u64 maxUsedL) {
    int exp = e;
    while (exp < 1) exp += L;
    // Compute b^exp safely until >= maxUsedL (maxUsedL <= 20000).
    for (;;) {
        u64 pw = 1;
        bool ge = false;
        for (int i = 0; i < exp; ++i) {
            if (pw >= maxUsedL) { ge = true; break; }
            if (pw > maxUsedL / b) { ge = true; break; }
            pw *= b;
        }
        if (pw >= maxUsedL) ge = true;
        if (ge) return exp;
        exp += L;
    }
}

static bool powFits(u64 b, int exp, u64 lim, u64& out) {
    u64 pw = 1;
    for (int i = 0; i < exp; ++i) {
        if (pw > lim / b) return false;
        pw *= b;
    }
    out = pw;
    return true;
}

static int digitSum(u64 x, u64 b) {
    int s = 0;
    while (x) { s += (int)(x % b); x /= b; }
    return s;
}

struct PeriodData {
    int L;
    std::vector<u64> ps;
    std::vector<std::vector<u64>> pb;
};

struct Covering {
    bool ok = false;
    int digits = 1000000;
    int L = 0, e0 = 0, e1 = 0, m0 = 0, m1 = 0, f0 = 0, f1 = 0;
    u64 maxUsedL = 0;
};

static std::vector<u64> gPrimes;

static PeriodData buildPD(u64 b, int L, u64 maxP = 20000) {
    PeriodData pd;
    pd.L = L;
    for (u64 p : gPrimes) {
        if (p > maxP) break;
        if (b % p == 0) continue;
        if (powmod32(b, (u64)L, p) == 1) pd.ps.push_back(p);
    }
    pd.pb.assign(L, std::vector<u64>(pd.ps.size(), 0));
    for (int e = 0; e < L; ++e) {
        for (size_t i = 0; i < pd.ps.size(); ++i) {
            pd.pb[e][i] = powmod32(b, (u64)e, pd.ps[i]);
        }
    }
    return pd;
}

static bool test1Class(const PeriodData& pd, u64 b, int w, int e0, int bestDigits, u64& maxUsedL) {
    int L = pd.L;
    uint8_t cov[64] = {0};
    int rem = w - 1;
    u64 lastL = 0;
    for (size_t i = 0; i < pd.ps.size() && rem > 0; ++i) {
        u64 l = pd.ps[i];
        if (firstValidExp(e0, L, b, l) + (w - 1) * L + 1 >= bestDigits) return false;
        u64 be = pd.pb[e0][i];
        bool used = false;
        for (int r = 1; r < w; ++r) {
            if (cov[r]) continue;
            if (((1ULL + (u64)r * be) % l) == 0 || ((1ULL + (u64)(w - r) * be) % l) == 0) {
                cov[r] = 1;
                --rem;
                used = true;
            }
        }
        if (used) lastL = l;
    }
    if (rem == 0) { maxUsedL = lastL; return true; }
    return false;
}

static bool test2Class(const PeriodData& pd, u64 b, int m0, int m1, int e0, int e1, int bestDigits, u64& maxUsedL) {
    int L = pd.L;
    int cols = m1 + 1;
    uint8_t cov[400] = {0};
    int rem = (m0 + 1) * cols - 2;
    u64 lastL = 0;
    for (size_t i = 0; i < pd.ps.size() && rem > 0; ++i) {
        u64 l = pd.ps[i];
        int f0 = firstValidExp(e0, L, b, l);
        int f1 = firstValidExp(e1, L, b, l);
        if (std::max(f0 + (m0 - 1) * L, f1 + (m1 - 1) * L) + 1 >= bestDigits) return false;
        u64 b0 = pd.pb[e0][i], b1 = pd.pb[e1][i];
        bool used = false;
        for (int r0 = 0; r0 <= m0; ++r0) {
            u64 p0 = (1ULL + (u64)r0 * b0) % l;
            u64 q0 = (1ULL + (u64)(m0 - r0) * b0) % l;
            for (int r1 = 0; r1 <= m1; ++r1) {
                if ((r0 == 0 && r1 == 0) || (r0 == m0 && r1 == m1)) continue;
                int idx = r0 * cols + r1;
                if (cov[idx]) continue;
                if (((p0 + (u64)r1 * b1) % l) == 0 || ((q0 + (u64)(m1 - r1) * b1) % l) == 0) {
                    cov[idx] = 1;
                    --rem;
                    used = true;
                }
            }
        }
        if (used) lastL = l;
    }
    if (rem == 0) { maxUsedL = lastL; return true; }
    return false;
}

static bool verifyConcreteBaseB(u64 b, const Covering& c, u64& nOut, u64& checkedOut, u64& hitsOut) {
    int w = c.m0 + c.m1;
    std::vector<u64> weights;
    u64 M = 0;
    const u64 cap = (1ULL << 62);
    for (int i = 0; i < c.m0; ++i) {
        u64 pw = 0;
        if (!powFits(b, c.f0 + i * c.L, cap, pw)) return false;
        if (M > cap - pw) return false;
        M += pw;
        weights.push_back(pw);
    }
    for (int i = 0; i < c.m1; ++i) {
        u64 pw = 0;
        if (!powFits(b, c.f1 + i * c.L, cap, pw)) return false;
        if (M > cap - pw) return false;
        M += pw;
        weights.push_back(pw);
    }
    u64 n = M + 2ULL;
    nOut = n;
    if ((n & 1ULL) != 0 || digitSum(M, b) != w) {
        checkedOut = 0;
        hitsOut = 1;
        return true;
    }
    // Check all proper non-empty subsets (breaking symmetry by fixing top bit in q).
    u64 totalSub = (1ULL << (w - 1)) - 1ULL;
    u64 hits = 0;
    for (u64 mask = 1; mask <= totalSub; ++mask) {
        u64 s = 0;
        for (int i = 0; i < w - 1; ++i) {
            if ((mask >> i) & 1ULL) s += weights[i];
        }
        u64 p = 1ULL + s;
        u64 q = 1ULL + (M - s);
        if (p > b && q > b && isPrime64(p) && isPrime64(q)) ++hits;
    }
    checkedOut = totalSub;
    hitsOut = hits;
    return true;
}

int main() {
    auto t0 = std::chrono::steady_clock::now();
    std::vector<u64> odd;
    gb::build_odd_bitset(25000, odd);
    for (u64 p = 3; p <= 25000; p += 2) {
        if (gb::is_odd_prime(odd.data(), p)) gPrimes.push_back(p);
    }

    int periods[] = {4, 6, 8, 10, 12, 16, 18, 20, 24};
    u64 bases[] = {3, 4, 6, 10};
    u64 mrViol = 0;
    int totalConcrete = 0;

    std::printf("2-Class Universal Base-b Covering Optimization (b in {3, 4, 6, 10}, w = 4..18)\n");

    for (u64 b : bases) {
        std::vector<PeriodData> pds;
        for (int L : periods) pds.push_back(buildPD(b, L, 20000));

        int beats = 0, compared = 0;
        std::vector<Covering> best2s;
        std::printf("\n=== Base %llu ===\n", (unsigned long long)b);
        std::printf("  w | 1-cls dig (L, e0) | 2-cls dig (L, {e0,e1}, m0+m1, maxL) | saved\n");
        for (int w = 4; w <= 18; ++w) {
            if (b == 3 && (w & 1)) continue;
            Covering b1, b2;
            for (const auto& pd : pds) {
                if (pd.ps.empty()) continue;
                int L = pd.L;
                for (int e0 = 0; e0 < L; ++e0) {
                    u64 maxL = 0;
                    if (test1Class(pd, b, w, e0, b1.digits, maxL)) {
                        int d = firstValidExp(e0, L, b, maxL) + (w - 1) * L + 1;
                        if (d < b1.digits) b1 = {true, d, L, e0, -1, w, 0, firstValidExp(e0, L, b, maxL), 0, maxL};
                    }
                }
                for (int e0 = 0; e0 < L; ++e0) {
                    for (int e1 = e0 + 1; e1 < L; ++e1) {
                        for (int m0 = 1; m0 < w; ++m0) {
                            int m1 = w - m0;
                            u64 maxL = 0;
                            if (test2Class(pd, b, m0, m1, e0, e1, b2.digits, maxL)) {
                                int f0 = firstValidExp(e0, L, b, maxL);
                                int f1 = firstValidExp(e1, L, b, maxL);
                                int d = std::max(f0 + (m0 - 1) * L, f1 + (m1 - 1) * L) + 1;
                                if (d < b2.digits) b2 = {true, d, L, e0, e1, m0, m1, f0, f1, maxL};
                            }
                        }
                    }
                }
            }
            if (b1.ok && b2.ok) { ++compared; if (b2.digits < b1.digits) ++beats; }
            char s1[32], s2[48], sv[16];
            if (b1.ok) std::snprintf(s1, sizeof(s1), "%3d (L=%2d, e0=%2d)", b1.digits, b1.L, b1.e0);
            else std::snprintf(s1, sizeof(s1), "none");
            if (b2.ok) std::snprintf(s2, sizeof(s2), "%3d (L=%2d, {%2d,%2d}, %2d+%2d, %3llu)",
                                     b2.digits, b2.L, b2.e0, b2.e1, b2.m0, b2.m1, (unsigned long long)b2.maxUsedL);
            else std::snprintf(s2, sizeof(s2), "none");
            if (b1.ok && b2.ok) std::snprintf(sv, sizeof(sv), "%+d", b1.digits - b2.digits);
            else std::snprintf(sv, sizeof(sv), "-");
            std::printf(" %2d | %-17s | %-36s | %s\n", w, s1, s2, sv);
            if (b2.ok) best2s.push_back(b2);
        }
        std::printf("  2-class beats 1-class on %d / %d weights\n", beats, compared);
        std::printf("  Concrete sub-64-bit MR-verified exceptions (p, q > %llu):\n", (unsigned long long)b);
        for (const auto& c : best2s) {
            int w = c.m0 + c.m1;
            if (w > 16) continue;
            u64 n = 0, checked = 0, hits = 0;
            if (verifyConcreteBaseB(b, c, n, checked, hits)) {
                ++totalConcrete;
                mrViol += hits;
                std::printf("    w=%2d (%2d dig): n = %llu | L=%d {%d,%d} %d+%d f=(%d,%d) | %llu pairs, %llu hits\n",
                            w, c.digits, (unsigned long long)n, c.L, c.e0, c.e1, c.m0, c.m1, c.f0, c.f1,
                            (unsigned long long)checked, (unsigned long long)hits);
            }
        }
    }

    auto t1 = std::chrono::steady_clock::now();
    std::printf("\nVerified %d concrete sub-64-bit base-b exceptions | Violations: %llu | Time: %.2f s\n",
                totalConcrete, (unsigned long long)mrViol,
                std::chrono::duration<double>(t1 - t0).count());
    return (mrViol == 0 && totalConcrete > 0) ? 0 : 1;
}
