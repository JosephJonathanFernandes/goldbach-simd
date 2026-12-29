// covering_baseb_3class.cpp - 3-Class Universal Base-b Covering Optimization (b in {3, 4, 6, 10})
//                             & Concrete Sub-64-Bit Exceptions (verified via 64-bit MR).
//
// Model: M = n - 2 = sum_{t in {0,1,2}} sum_{i=0}^{m_t - 1} b^{f_t + i*L},
// with 0 <= e0 < e1 < e2 < L, f_t >= 1, f_t == e_t (mod L), b^{f_t} >= maxUsedL, m0 + m1 + m2 = w.
// For every odd prime l | (b^L - 1) (l not dividing b), each subset with (r0, r1, r2) terms gives:
//   p = 1 + r0*b^{e0} + r1*b^{e1} + r2*b^{e2}                 (mod l)
//   q = 1 + (m0-r0)*b^{e0} + (m1-r1)*b^{e1} + (m2-r2)*b^{e2}  (mod l)
// Excluding (0,0,0) and (m0,m1,m2), all remaining (m0+1)(m1+1)(m2+1) - 2 pairs are covered if
// some l divides p or q.
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/covering/covering_baseb_3class.cpp -o build/covering_baseb_3class
// Usage: build/covering_baseb_3class

#define __USE_MINGW_ANSI_STDIO 1
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <vector>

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

struct ModPrime { u64 l, be0, be1, be2; int L; };

static std::vector<u64> factorBMinus1(u64 b, int L) {
    u64 val = 1;
    for (int i = 0; i < L; ++i) {
        if (val > (~0ULL) / b) return {};
        val *= b;
    }
    val -= 1;
    std::vector<u64> ps;
    for (u64 d = 2; d * d <= val; ++d) {
        if (val % d == 0) {
            if (d > 2 && (b % d != 0)) ps.push_back(d);
            while (val % d == 0) val /= d;
        }
    }
    if (val > 2 && (b % val != 0)) ps.push_back(val);
    return ps;
}

struct Result3 {
    bool found = false;
    int digits = 0, L = 0, e0 = 0, e1 = 0, e2 = 0, m0 = 0, m1 = 0, m2 = 0, maxUsedL = 0;
    u64 concreteN = 0;
};

static bool tryConstruct64(u64 b, Result3& res) {
    int f[3] = {res.e0, res.e1, res.e2};
    int ms[3] = {res.m0, res.m1, res.m2};
    for (int t = 0; t < 3; ++t) {
        if (f[t] == 0) f[t] += res.L;
        while (true) {
            u64 pwr = 1;
            bool ok = true;
            for (int k = 0; k < f[t]; ++k) {
                if (pwr > (~0ULL) / b) { ok = false; break; }
                pwr *= b;
            }
            if (!ok) return false;
            if (pwr >= (u64)res.maxUsedL) break;
            f[t] += res.L;
        }
    }
    std::vector<u64> t0, t1, t2;
    auto buildTerms = [&](int f0, int cnt, std::vector<u64>& out) -> bool {
        out.clear();
        for (int i = 0; i < cnt; ++i) {
            int exp = f0 + i * res.L;
            u64 pwr = 1;
            for (int k = 0; k < exp; ++k) {
                if (pwr > (~0ULL) / b) return false;
                pwr *= b;
            }
            out.push_back(pwr);
        }
        return true;
    };
    if (!buildTerms(f[0], ms[0], t0) || !buildTerms(f[1], ms[1], t1) || !buildTerms(f[2], ms[2], t2))
        return false;
    u64 M = 0;
    for (u64 x : t0) { if (M > (~0ULL) - x) return false; M += x; }
    for (u64 x : t1) { if (M > (~0ULL) - x) return false; M += x; }
    for (u64 x : t2) { if (M > (~0ULL) - x) return false; M += x; }
    if (M > (~0ULL) - 2ULL) return false;
    u64 n = M + 2ULL;

    std::vector<u64> p0(ms[0] + 1, 0), p1(ms[1] + 1, 0), p2(ms[2] + 1, 0);
    for (int i = 0; i < ms[0]; ++i) p0[i + 1] = p0[i] + t0[i];
    for (int i = 0; i < ms[1]; ++i) p1[i + 1] = p1[i] + t1[i];
    for (int i = 0; i < ms[2]; ++i) p2[i + 1] = p2[i] + t2[i];

    for (int r0 = 0; r0 <= ms[0]; ++r0) {
        for (int r1 = 0; r1 <= ms[1]; ++r1) {
            for (int r2 = 0; r2 <= ms[2]; ++r2) {
                if (r0 == 0 && r1 == 0 && r2 == 0) continue;
                if (r0 == ms[0] && r1 == ms[1] && r2 == ms[2]) continue;
                u64 s = p0[r0] + p1[r1] + p2[r2];
                u64 p = 1ULL + s;
                u64 q = 1ULL + (M - s);
                if (isPrime64(p) && isPrime64(q)) return false;
            }
        }
    }
    res.concreteN = n;
    return true;
}

static bool testTriple(u64 b, int L, int e0, int e1, int e2, int m0, int m1, int m2,
                       const std::vector<u64>& lPrimes, int& maxUsedL) {
    std::vector<ModPrime> mps;
    mps.reserve(lPrimes.size());
    for (u64 l : lPrimes) {
        mps.push_back({l, powmod32(b, (u64)e0, l), powmod32(b, (u64)e1, l), powmod32(b, (u64)e2, l), L});
    }
    maxUsedL = 0;
    for (int r0 = 0; r0 <= m0; ++r0) {
        for (int r1 = 0; r1 <= m1; ++r1) {
            for (int r2 = 0; r2 <= m2; ++r2) {
                if (r0 == 0 && r1 == 0 && r2 == 0) continue;
                if (r0 == m0 && r1 == m1 && r2 == m2) continue;
                bool cov = false;
                for (const auto& mp : mps) {
                    u64 l = mp.l;
                    u64 p = (1ULL + (u64)r0 * mp.be0 + (u64)r1 * mp.be1 + (u64)r2 * mp.be2) % l;
                    u64 q = (1ULL + (u64)(m0 - r0) * mp.be0 + (u64)(m1 - r1) * mp.be1 + (u64)(m2 - r2) * mp.be2) % l;
                    if (p == 0 || q == 0) {
                        if ((int)l > maxUsedL) maxUsedL = (int)l;
                        cov = true;
                        break;
                    }
                }
                if (!cov) return false;
            }
        }
    }
    return true;
}

static int minDigitsFor(u64 b, int L, int e0, int e1, int e2, int m0, int m1, int m2, int maxUsedL) {
    int f[3] = {e0, e1, e2};
    int ms[3] = {m0, m1, m2};
    int maxExp = 0;
    for (int t = 0; t < 3; ++t) {
        if (f[t] == 0) f[t] += L;
        u64 pwr = 1;
        for (int k = 0; k < f[t]; ++k) pwr = (pwr > 1000000000ULL) ? pwr : pwr * b;
        while (pwr < (u64)maxUsedL) {
            f[t] += L;
            for (int k = 0; k < L; ++k) pwr = (pwr > 1000000000ULL) ? pwr : pwr * b;
        }
        int last = f[t] + (ms[t] - 1) * L;
        if (last > maxExp) maxExp = last;
    }
    return maxExp + 1;
}

int main() {
    auto t0 = std::chrono::steady_clock::now();
    const u64 bases[4] = {3, 4, 6, 10};
    const int maxL[4] = {16, 16, 14, 12};
    const int wMax[4] = {12, 16, 14, 14};

    // Baseline 2-class best digits from covering_baseb_2class (for comparison)
    std::printf("3-Class Universal Base-b Coverings (b in {3, 4, 6, 10}):\n");

    int totalConcrete = 0;
    int totalViol = 0;

    for (int bi = 0; bi < 4; ++bi) {
        u64 b = bases[bi];
        int ML = maxL[bi];
        std::vector<std::vector<u64>> primesByL(ML + 1);
        for (int L = 2; L <= ML; ++L) primesByL[L] = factorBMinus1(b, L);

        std::printf("\n=== Base b = %llu (L <= %d, w <= %d) ===\n",
                    (unsigned long long)b, ML, wMax[bi]);
        std::printf("  w  | minDig | L  | (e0,e1,e2) | (m0,m1,m2) | maxL | 64-bit MR concrete n\n");
        std::printf(" ----+--------+----+------------+------------+------+----------------------\n");

        for (int w = 4; w <= wMax[bi]; ++w) {
            Result3 best;
            for (int L = 3; L <= ML; ++L) {
                if (primesByL[L].empty()) continue;
                for (int e0 = 0; e0 < L; ++e0) {
                    for (int e1 = e0 + 1; e1 < L; ++e1) {
                        for (int e2 = e1 + 1; e2 < L; ++e2) {
                            for (int m0 = 1; m0 <= w - 2; ++m0) {
                                for (int m1 = 1; m1 <= w - 1 - m0; ++m1) {
                                    int m2 = w - m0 - m1;
                                    // Quick lower bound on digits before full test
                                    int lb = (std::max({m0, m1, m2}) - 1) * L + 2;
                                    if (best.found && lb >= best.digits) continue;
                                    int maxUsedL = 0;
                                    if (testTriple(b, L, e0, e1, e2, m0, m1, m2, primesByL[L], maxUsedL)) {
                                        int digs = minDigitsFor(b, L, e0, e1, e2, m0, m1, m2, maxUsedL);
                                        if (!best.found || digs < best.digits) {
                                            best.found = true;
                                            best.digits = digs;
                                            best.L = L; best.e0 = e0; best.e1 = e1; best.e2 = e2;
                                            best.m0 = m0; best.m1 = m1; best.m2 = m2;
                                            best.maxUsedL = maxUsedL;
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
            if (best.found) {
                bool mrOk = tryConstruct64(b, best);
                if (mrOk) {
                    ++totalConcrete;
                    std::printf(" %3d | %6d | %2d | (%2d,%2d,%2d) | (%2d,%2d,%2d) | %4d | %llu (0 hits MR)\n",
                                w, best.digits, best.L, best.e0, best.e1, best.e2,
                                best.m0, best.m1, best.m2, best.maxUsedL,
                                (unsigned long long)best.concreteN);
                } else {
                    // Check if it should have fit in 64 bits
                    u64 pwr = 1;
                    bool fits = true;
                    for (int k = 0; k < best.digits; ++k) {
                        if (pwr > (~0ULL) / b) { fits = false; break; }
                        pwr *= b;
                    }
                    if (fits) ++totalViol;
                    std::printf(" %3d | %6d | %2d | (%2d,%2d,%2d) | (%2d,%2d,%2d) | %4d | (> 64 bits)\n",
                                w, best.digits, best.L, best.e0, best.e1, best.e2,
                                best.m0, best.m1, best.m2, best.maxUsedL);
                }
            }
        }
    }

    auto t1 = std::chrono::steady_clock::now();
    double sec = std::chrono::duration<double>(t1 - t0).count();
    std::printf("\nTotal concrete 64-bit MR exceptions verified: %d | Violations: %d | Time: %.2f s\n",
                totalConcrete, totalViol, sec);
    return (totalViol == 0) ? 0 : 1;
}
