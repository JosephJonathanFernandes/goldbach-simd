// covering_3class_lemoine.cpp - 3-Class Dual-Residue Covering Optimization for Zero-Carry Lemoine
//                               (n = p + 2q, n == 3 mod 4) & Concrete Sub-64-Bit Exceptions.
//
// Model M = n - 1 = 2 + S where S has bits in 3 distinct residue classes 0 <= e0 < e1 < e2 < L:
//   - m_0, m_1, m_2 >= 1 bits with m_0 + m_1 + m_2 = w - 1, all bit positions >= 2.
// For every odd prime l | (2^L - 1), a proper non-empty submask s of S with (r0, r1, r2) bits gives:
//   2q = 2 + s       == 2 + r0*2^{e0} + r1*2^{e1} + r2*2^{e2}                   (mod l)
//    p = 1 + (S - s) == 1 + (m0-r0)*2^{e0} + (m1-r1)*2^{e1} + (m2-r2)*2^{e2}    (mod l)
// Excluding (0,0,0) and (m0,m1,m2), the remaining (m0+1)(m1+1)(m2+1) - 2 cells are covered if
// some l | (2^L - 1) divides 2q or p.
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/covering/covering_3class_lemoine.cpp -o build/covering_3class_lemoine
// Usage: build/covering_3class_lemoine

#define __USE_MINGW_ANSI_STDIO 1
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <vector>
#include "sieve.hpp"

typedef uint64_t u64;

#if defined(_WIN32) && defined(__GNUC__) && !defined(_GLIBCXX_HAS_GTHREADS)
#  define GB_WIN32_THREADS 1
#  define WIN32_LEAN_AND_MEAN
#  ifndef NOMINMAX
#    define NOMINMAX
#  endif
#  include <windows.h>
#else
#  include <thread>
#endif

namespace gb {
#ifdef GB_WIN32_THREADS
class Thread {
    HANDLE h_ = nullptr;
    struct Ctx { void (*fn)(void*); void* arg; };
    static DWORD WINAPI tramp(LPVOID p) { Ctx* c = (Ctx*)p; c->fn(c->arg); delete c; return 0; }
public:
    Thread(void (*fn)(void*), void* arg) { h_ = CreateThread(nullptr, 0, tramp, new Ctx{fn, arg}, 0, nullptr); }
    Thread(Thread&& o) noexcept : h_(o.h_) { o.h_ = nullptr; }
    void join() { if (h_) { WaitForSingleObject(h_, INFINITE); CloseHandle(h_); h_ = nullptr; } }
};
inline unsigned hardwareThreads() { SYSTEM_INFO si; GetSystemInfo(&si); return si.dwNumberOfProcessors; }
#else
class Thread {
    std::thread t_;
public:
    Thread(void (*fn)(void*), void* arg) : t_(fn, arg) {}
    void join() { t_.join(); }
};
inline unsigned hardwareThreads() { return std::thread::hardware_concurrency(); }
#endif
}  // namespace gb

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

static inline int firstValidExp(int e, int L, u64 maxUsedL) {
    int exp = e;
    while (exp < 2) exp += L;
    while (exp - 1 < 63 && (1ULL << (exp - 1)) < maxUsedL) exp += L;
    return exp;
}

struct PeriodData {
    int L;
    std::vector<u64> ps;
    std::vector<std::vector<u64>> p2;
};

struct Covering {
    bool ok = false;
    int bits = 1000000;
    int L = 0, e0 = 0, e1 = 0, e2 = 0, m0 = 0, m1 = 0, m2 = 0;
    int f0 = 0, f1 = 0, f2 = 0;
    u64 maxUsedL = 0;
};

static std::vector<u64> gPrimes;
static std::vector<PeriodData> gPds;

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

static bool test2Class(const PeriodData& pd, int m0, int m1, int e0, int e1, int bestBits, u64& maxUsedL) {
    int L = pd.L;
    int cols = m1 + 1;
    uint8_t cov[512] = {0};
    int rem = (m0 + 1) * cols - 2;
    u64 lastL = 0;
    for (size_t i = 0; i < pd.ps.size() && rem > 0; ++i) {
        u64 l = pd.ps[i];
        int f0 = firstValidExp(e0, L, l);
        int f1 = firstValidExp(e1, L, l);
        if (std::max(f0 + (m0 - 1) * L, f1 + (m1 - 1) * L) + 1 >= bestBits) return false;
        u64 b0 = pd.p2[e0][i], b1 = pd.p2[e1][i];
        bool used = false;
        for (int r0 = 0; r0 <= m0; ++r0) {
            u64 q0 = (2ULL + (u64)r0 * b0) % l;
            u64 p0 = (1ULL + (u64)(m0 - r0) * b0) % l;
            for (int r1 = 0; r1 <= m1; ++r1) {
                if ((r0 == 0 && r1 == 0) || (r0 == m0 && r1 == m1)) continue;
                int idx = r0 * cols + r1;
                if (cov[idx]) continue;
                if (((q0 + (u64)r1 * b1) % l) == 0 || ((p0 + (u64)(m1 - r1) * b1) % l) == 0) {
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

static bool test3Class(const PeriodData& pd, int m0, int m1, int m2,
                       int e0, int e1, int e2, int bestBits, u64& maxUsedL) {
    int L = pd.L;
    int s1 = m2 + 1;
    int s0 = (m1 + 1) * s1;
    int total = (m0 + 1) * s0 - 2;
    if (total <= 0) return false;
    uint8_t cov[512] = {0};
    int rem = total;
    u64 lastL = 0;
    for (size_t i = 0; i < pd.ps.size() && rem > 0; ++i) {
        u64 l = pd.ps[i];
        int f0 = firstValidExp(e0, L, l);
        int f1 = firstValidExp(e1, L, l);
        int f2 = firstValidExp(e2, L, l);
        int top = std::max(f0 + (m0 - 1) * L, std::max(f1 + (m1 - 1) * L, f2 + (m2 - 1) * L)) + 1;
        if (top >= bestBits) return false;
        u64 b0 = pd.p2[e0][i], b1 = pd.p2[e1][i], b2 = pd.p2[e2][i];
        bool used = false;
        for (int r0 = 0; r0 <= m0; ++r0) {
            u64 q0 = (2ULL + (u64)r0 * b0) % l;
            u64 p0 = (1ULL + (u64)(m0 - r0) * b0) % l;
            for (int r1 = 0; r1 <= m1; ++r1) {
                u64 q01 = (q0 + (u64)r1 * b1) % l;
                u64 p01 = (p0 + (u64)(m1 - r1) * b1) % l;
                int baseIdx = r0 * s0 + r1 * s1;
                for (int r2 = 0; r2 <= m2; ++r2) {
                    if ((r0 == 0 && r1 == 0 && r2 == 0) || (r0 == m0 && r1 == m1 && r2 == m2)) continue;
                    int idx = baseIdx + r2;
                    if (cov[idx]) continue;
                    if (((q01 + (u64)r2 * b2) % l) == 0 || ((p01 + (u64)(m2 - r2) * b2) % l) == 0) {
                        cov[idx] = 1;
                        --rem;
                        used = true;
                    }
                }
            }
        }
        if (used) lastL = l;
    }
    if (rem == 0) { maxUsedL = lastL; return true; }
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

static const int W_MIN = 5;
static const int W_MAX = 18;
static Covering gBest2[W_MAX + 1];
static Covering gBest3[W_MAX + 1];

struct Job { int w; };

static void runWeight(void* arg) {
    int w = static_cast<Job*>(arg)->w;
    int m = w - 1;
    Covering b2, b3;

    for (const auto& pd : gPds) {
        if (pd.ps.empty()) continue;
        int L = pd.L;
        u64 minP = pd.ps[0];
        // 2-class search
        for (int e0 = 0; e0 < L; ++e0) {
            for (int e1 = e0 + 1; e1 < L; ++e1) {
                int lf0 = firstValidExp(e0, L, minP);
                int lf1 = firstValidExp(e1, L, minP);
                for (int m0 = 1; m0 < m; ++m0) {
                    int m1 = m - m0;
                    int lb = std::max(lf0 + (m0 - 1) * L, lf1 + (m1 - 1) * L) + 1;
                    if (lb >= b2.bits) continue;
                    u64 maxL = 0;
                    if (test2Class(pd, m0, m1, e0, e1, b2.bits, maxL)) {
                        int f0 = firstValidExp(e0, L, maxL);
                        int f1 = firstValidExp(e1, L, maxL);
                        int bits = std::max(f0 + (m0 - 1) * L, f1 + (m1 - 1) * L) + 1;
                        if (bits < b2.bits) {
                            b2 = {true, bits, L, e0, e1, -1, m0, m1, 0, f0, f1, 0, maxL};
                        }
                    }
                }
            }
        }
        // 3-class search (only periods L <= 16 for speed + high density)
        if (L > 16) continue;
        for (int e0 = 0; e0 < L; ++e0) {
            int lf0 = firstValidExp(e0, L, minP);
            for (int e1 = e0 + 1; e1 < L; ++e1) {
                int lf1 = firstValidExp(e1, L, minP);
                for (int e2 = e1 + 1; e2 < L; ++e2) {
                    int lf2 = firstValidExp(e2, L, minP);
                    for (int m0 = 1; m0 <= m - 2; ++m0) {
                        int top0 = lf0 + (m0 - 1) * L + 1;
                        if (top0 >= b3.bits) break;
                        for (int m1 = 1; m0 + m1 <= m - 1; ++m1) {
                            int m2 = m - m0 - m1;
                            int lb = std::max(top0, std::max(lf1 + (m1 - 1) * L + 1, lf2 + (m2 - 1) * L + 1));
                            if (lb >= b3.bits) continue;
                            u64 maxL = 0;
                            if (test3Class(pd, m0, m1, m2, e0, e1, e2, b3.bits, maxL)) {
                                int f0 = firstValidExp(e0, L, maxL);
                                int f1 = firstValidExp(e1, L, maxL);
                                int f2 = firstValidExp(e2, L, maxL);
                                int bits = std::max(f0 + (m0 - 1) * L, std::max(f1 + (m1 - 1) * L, f2 + (m2 - 1) * L)) + 1;
                                if (bits < b3.bits) {
                                    b3 = {true, bits, L, e0, e1, e2, m0, m1, m2, f0, f1, f2, maxL};
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    gBest2[w] = b2;
    gBest3[w] = b3;
}

int main() {
    auto t0 = std::chrono::steady_clock::now();
    std::vector<u64> odd;
    gb::build_odd_bitset(25000, odd);
    for (u64 p = 3; p <= 25000; p += 2) {
        if (gb::is_odd_prime(odd.data(), p)) gPrimes.push_back(p);
    }

    int periods[] = {4, 6, 8, 10, 12, 16, 18, 20, 24};
    for (int L : periods) gPds.push_back(buildPeriodData(L, 20000));

    // Launch one thread per weight in parallel (14 weights on 12T laptop finishes fast).
    std::vector<Job> jobs;
    for (int w = W_MIN; w <= W_MAX; ++w) jobs.push_back({w});
    std::vector<gb::Thread> threads;
    for (size_t i = 0; i < jobs.size(); ++i) {
        threads.emplace_back(runWeight, &jobs[i]);
    }
    for (auto& th : threads) th.join();

    std::printf("3-Class Dual-Residue Covering Optimization for Zero-Carry Lemoine (n = p + 2q, 3 mod 4)\n\n");
    std::printf("  w | 2-cls bits (L, {e0,e1})       | 3-cls bits (L, {e0,e1,e2}, m0+m1+m2, maxL)   | saved\n");
    int beats = 0, compared = 0;
    for (int w = W_MIN; w <= W_MAX; ++w) {
        const auto& b2 = gBest2[w];
        const auto& b3 = gBest3[w];
        if (b2.ok && b3.ok) { ++compared; if (b3.bits < b2.bits) ++beats; }
        char s2[48], s3[64], sv[16];
        if (b2.ok) std::snprintf(s2, sizeof(s2), "%3d (L=%2d, {%2d,%2d})", b2.bits, b2.L, b2.e0, b2.e1);
        else std::snprintf(s2, sizeof(s2), "none");
        if (b3.ok) std::snprintf(s3, sizeof(s3), "%3d (L=%2d, {%2d,%2d,%2d}, %d+%d+%d, %3llu)",
                                 b3.bits, b3.L, b3.e0, b3.e1, b3.e2, b3.m0, b3.m1, b3.m2,
                                 (unsigned long long)b3.maxUsedL);
        else std::snprintf(s3, sizeof(s3), "none");
        if (b2.ok && b3.ok) std::snprintf(sv, sizeof(sv), "%+d", b2.bits - b3.bits);
        else std::snprintf(sv, sizeof(sv), "-");
        std::printf(" %2d | %-29s | %-44s | %s\n", w, s2, s3, sv);
    }
    std::printf("\n3-class beats 2-class on %d / %d weights (w = %d..%d)\n\n", beats, compared, W_MIN, W_MAX);

    std::printf("Concrete Sub-64-Bit 3-Class Lemoine Exceptions (exhaustive 64-bit MR):\n");
    u64 mrViol = 0;
    int verified = 0;
    for (int w = W_MIN; w <= 16; ++w) {
        const auto& c = gBest3[w];
        if (!c.ok || c.bits > 63) continue;
        u64 S = 0;
        for (int i = 0; i < c.m0; ++i) S |= (1ULL << (c.f0 + i * c.L));
        for (int i = 0; i < c.m1; ++i) S |= (1ULL << (c.f1 + i * c.L));
        for (int i = 0; i < c.m2; ++i) S |= (1ULL << (c.f2 + i * c.L));
        u64 n = 3ULL + S;
        int pop = __builtin_popcountll(n - 1ULL);
        u64 checked = 0;
        u64 hits = checkAllSubmasksMR(S, checked);
        if (hits != 0 || (n & 3ULL) != 3ULL || pop != w) {
            ++mrViol;
            std::printf("  FAIL w=%2d (%d bits): n=%llu mod4=%llu pop=%d hits=%llu\n",
                        w, c.bits, (unsigned long long)n, (unsigned long long)(n & 3ULL),
                        pop, (unsigned long long)hits);
        } else {
            ++verified;
            std::printf("  w=%2d (%2d bits): n = %llu (0x%llX) | L=%d {%d,%d,%d} %d+%d+%d f=(%d,%d,%d) | %llu submasks, 0 hits\n",
                        w, c.bits, (unsigned long long)n, (unsigned long long)n,
                        c.L, c.e0, c.e1, c.e2, c.m0, c.m1, c.m2, c.f0, c.f1, c.f2,
                        (unsigned long long)checked);
        }
    }

    auto t1 = std::chrono::steady_clock::now();
    std::printf("\nVerified %d concrete sub-64-bit 3-class exceptions | Violations: %llu | Done in %.2f s.\n",
                verified, (unsigned long long)mrViol,
                std::chrono::duration<double>(t1 - t0).count());
    return (mrViol == 0 && verified > 0) ? 0 : 1;
}
