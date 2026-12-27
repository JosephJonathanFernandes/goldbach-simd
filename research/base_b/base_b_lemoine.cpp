// base_b_lemoine.cpp - Base-b Zero-Carry Lemoine (n = p + b*q for b in {3, 4, 6, 10}),
//                      Units-Digit Obstructions & Base-4 >= Base-2 (m=2) Dominance Theorem.
//
// Zero-carry characterization in base b >= 2:
//   Write n = b*Q + u (0 <= u < b). For primes p, q >= 2, n = p + b*q has zero carries in base b
//   iff q <=_b Q (every base-b digit of q is <= the corresponding digit of Q) and p = n - b*q is prime.
//
// Proved Two-Digit Obstructions & Dominance (Q = floor(n/b), q_0 = Q mod b):
//   - Composite b in {4, 6, 10}: if Q mod b == 0, then q <=_b Q => b | q (0 solutions unconditionally).
//   - Base 3 (even n >= 10):
//       n == 0 mod 9: 0 solutions unconditionally.
//       n == 3 mod 9: forces p = 3, q = 3 => n = 12 is the UNIQUE solution.
//       n == 6 mod 9: forces p = 3, q = (n - 3)/3 prime.
//       n == 1, 2 mod 9 (q_0 = 0): forces q = 3 = (10)_3 => ((Q/3) mod 3 >= 1) and (n - 9) prime.
//   - Base 6 (odd  n >= 15): n == 3 mod 6 forces p = 3, q = (n-3)/6 prime.
//   - Base 10 (odd n >= 23): n == 5 mod 10 forces p = 5, q = (n-5)/10 prime.
//   - Base 4 (odd  n >= 11): Base-4 count >= Base-2 (m=2: p + 4*q, p & 4q == 0) count for all odd n.
//
// Build: g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/base_b/base_b_lemoine.cpp -o build/base_b_lemoine
// Usage: build/base_b_lemoine [N=1e7] [threads]

#define __USE_MINGW_ANSI_STDIO 1
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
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

static std::vector<u64> gOdd;
static u64 gLim = 0;

static inline bool isP(u64 x) {
    if (x == 2) return true;
    if (x < 3 || !(x & 1ULL) || x > gLim) return false;
    u64 i = x >> 1;
    return (gOdd[i >> 6] >> (i & 63)) & 1ULL;
}

static bool hasZeroBaseBCarry(u64 a, u64 b, u64 base) {
    u64 c = 0;
    while (a || b || c) {
        u64 s = (a % base) + (b % base) + c;
        if (s >= base) return false;
        c = 0;
        a /= base;
        b /= base;
    }
    return true;
}

static u64 subDigitVol(u64 Q, u64 base, int* digits, u64* pw, int& len) {
    len = 0;
    u64 vol = 1;
    u64 p = 1;
    if (Q == 0) { digits[0] = 0; pw[0] = 1; len = 1; return 1; }
    while (Q > 0) {
        int d = (int)(Q % base);
        digits[len] = d;
        pw[len] = p;
        vol *= (u64)(d + 1);
        ++len;
        Q /= base;
        p *= base;
    }
    return vol;
}

static bool dfsFind(int pos, u64 qCur, u64 n, u64 base, const int* digits, const u64* pw) {
    if (pos < 0) {
        if (qCur < 2) return false;
        if (base * qCur >= n) return false;
        u64 p = n - base * qCur;
        if (p < 2) return false;
        return isP(qCur) && isP(p);
    }
    int d = digits[pos];
    u64 pwi = pw[pos];
    // Try larger digits first? Either order stops at first hit.
    for (int v = 0; v <= d; ++v) {
        u64 qNext = qCur + (u64)v * pwi;
        if (dfsFind(pos - 1, qNext, n, base, digits, pw)) return true;
    }
    return false;
}

static bool checkBaseBLemoine(u64 n, u64 base, u64& volOut) {
    u64 Q = n / base;
    int digits[32];
    u64 pw[32];
    int len = 0;
    volOut = subDigitVol(Q, base, digits, pw, len);
    // Fast O(1) paths for proved Two-Digit Obstruction Theorem classes.
    if (base == 3) {
        u64 r9 = n % 9ULL;
        if (r9 == 0) return false;
        if (r9 == 3) return (n == 12ULL);
        if (r9 == 6) return isP((n - 3ULL) / 3ULL);
        if (r9 == 1 || r9 == 2) {
            return (((Q / 3ULL) % 3ULL) >= 1ULL) && (n > 9ULL) && isP(n - 9ULL);
        }
    } else {
        if (Q % base == 0) return false;
        if (base == 6 && (n % 6ULL == 3)) return isP((n - 3ULL) / 6ULL);
        if (base == 10 && (n % 10ULL == 5)) return isP((n - 5ULL) / 10ULL);
    }
    return dfsFind(len - 1, 0ULL, n, base, digits, pw);
}

static bool isAdmissible(u64 n, u64 base) {
    if (base == 3) return (n % 3ULL != 0) && (((n / 3ULL) % 3ULL) != 0);
    if (base == 4) return (((n / 4ULL) % 4ULL) != 0);
    if (base == 6) return (n % 6ULL != 3) && (((n / 6ULL) % 6ULL) != 0);
    if (base == 10) return (n % 10ULL != 5) && (((n / 10ULL) % 10ULL) != 0);
    return true;
}

static u64 countBaseBLemoine(u64 n, u64 base) {
    u64 Q = n / base;
    int digits[32];
    u64 pw[32];
    int len = 0;
    subDigitVol(Q, base, digits, pw, len);
    u64 cnt = 0;
    struct Rec {
        static void go(int pos, u64 qCur, u64 n, u64 base, const int* digits, const u64* pw, u64& cnt) {
            if (pos < 0) {
                if (qCur >= 2 && base * qCur < n) {
                    u64 p = n - base * qCur;
                    if (p >= 2 && isP(qCur) && isP(p)) ++cnt;
                }
                return;
            }
            int d = digits[pos];
            u64 pwi = pw[pos];
            for (int v = 0; v <= d; ++v) {
                go(pos - 1, qCur + (u64)v * pwi, n, base, digits, pw, cnt);
            }
        }
    };
    Rec::go(len - 1, 0ULL, n, base, digits, pw, cnt);
    return cnt;
}

static u64 countBase2M2Lemoine(u64 n) {
    u64 cnt = 0;
    for (u64 q = 2; 4ULL * q < n; ++q) {
        if (!isP(q)) continue;
        u64 p = n - 4ULL * q;
        if (isP(p) && ((p & (4ULL * q)) == 0)) ++cnt;
    }
    return cnt;
}

struct Task {
    u64 lo, hi, base, modN;
    u64 tot = 0, ok = 0;
    u64 totR[16] = {0}, okR[16] = {0};
    u64 admTotL[40] = {0}, admOkL[40] = {0};
    u64 admMaxFailVol = 0, admMaxFailN = 0;
};

static void worker(void* arg) {
    Task* t = static_cast<Task*>(arg);
    u64 b = t->base, modN = t->modN;
    for (u64 n = t->lo; n <= t->hi; n += 2) {
        u64 vol = 0;
        bool hit = checkBaseBLemoine(n, b, vol);
        ++t->tot;
        if (hit) ++t->ok;
        u64 r = n % modN;
        ++t->totR[r];
        if (hit) ++t->okR[r];
        if (isAdmissible(n, b)) {
            int lg = (vol > 0) ? (63 - __builtin_clzll(vol)) : 0;
            if (lg >= 40) lg = 39;
            ++t->admTotL[lg];
            if (hit) {
                ++t->admOkL[lg];
            } else if (vol > t->admMaxFailVol) {
                t->admMaxFailVol = vol;
                t->admMaxFailN = n;
            }
        }
    }
}

int main(int argc, char** argv) {
    u64 N = (argc > 1) ? (u64)std::strtod(argv[1], nullptr) : 10000000ULL;
    unsigned nT = (argc > 2) ? (unsigned)std::atoi(argv[2]) : gb::hardwareThreads();
    if (nT < 1) nT = 1;
    N = std::max<u64>(N, 10000ULL);

    auto t0 = std::chrono::steady_clock::now();
    gLim = N;
    gb::build_odd_bitset(gLim, gOdd);
    auto t1 = std::chrono::steady_clock::now();

    static const u64 bases[] = {3, 4, 6, 10};
    u64 totalViol = 0;

    // Built-in brute-force theorem & DFS equivalence checks.
    for (u64 b : bases) {
        u64 startN = (b == 3) ? 10 : (2 * b + 3);
        u64 bfLim = std::min<u64>(gLim, 10000ULL);
        u64 mismatches = 0, obsViol = 0;
        for (u64 n = startN; n <= bfLim; n += 2) {
            u64 vol = 0;
            bool dfsHit = checkBaseBLemoine(n, b, vol);
            bool bfHit = false;
            for (u64 q = 2; b * q < n; ++q) {
                if (!isP(q)) continue;
                u64 p = n - b * q;
                if (!isP(p)) continue;
                if (!hasZeroBaseBCarry(p, b * q, b)) continue;
                bfHit = true;
                u64 Q = n / b;
                if (b != 3 && (Q % b == 0)) ++obsViol;
                if (b == 3) {
                    u64 r9 = n % 9ULL;
                    if (r9 == 0) ++obsViol;
                    if (r9 == 3 && n > 12ULL) ++obsViol;
                    if ((r9 == 1 || r9 == 2) && q != 3) ++obsViol;
                    if (r9 == 6 && p != 3) ++obsViol;
                }
                if (b == 6 && (n % 6ULL == 3) && p != 3) ++obsViol;
                if (b == 10 && (n % 10ULL == 5) && p != 5) ++obsViol;
            }
            if (dfsHit != bfHit) ++mismatches;
        }
        totalViol += mismatches + obsViol;
        std::printf("Self-check base %2llu [..%llu]: DFS mismatches=%llu, obstruction viol=%llu\n",
                    (unsigned long long)b, (unsigned long long)bfLim,
                    (unsigned long long)mismatches, (unsigned long long)obsViol);
    }

    // Check Base-4 >= Base-2 (m=2) dominance on odd n in [11, 20001].
    u64 domLim = std::min<u64>(gLim, 20001ULL);
    u64 domViol = 0;
    for (u64 n = 11; n <= domLim; n += 2) {
        u64 c4 = countBaseBLemoine(n, 4);
        u64 c2 = countBase2M2Lemoine(n);
        if (c4 < c2) ++domViol;
    }
    totalViol += domViol;
    std::printf("Self-check Base-4 >= Base-2(m=2) dominance [11,%llu]: violations=%llu\n\n",
                (unsigned long long)domLim, (unsigned long long)domViol);

    // Parallel censuses at N.
    std::printf("Base-b Zero-Carry Lemoine Censuses (N = %llu, threads = %u)\n",
                (unsigned long long)N, nT);
    for (u64 b : bases) {
        auto tb0 = std::chrono::steady_clock::now();
        u64 startN = (b == 3) ? 10 : (2 * b + 3);
        u64 modN = (b == 3) ? 9 : b;
        u64 endN = N;
        if ((endN & 1ULL) != (startN & 1ULL)) --endN;
        u64 totalCount = (endN >= startN) ? ((endN - startN) / 2 + 1) : 0;
        std::vector<Task> tasks(nT);
        std::vector<gb::Thread> threads;
        for (unsigned i = 0; i < nT; ++i) {
            u64 idx0 = (totalCount * i) / nT;
            u64 idx1 = (i + 1 == nT) ? totalCount : (totalCount * (i + 1)) / nT;
            tasks[i].lo = startN + 2 * idx0;
            tasks[i].hi = (idx1 > idx0) ? (startN + 2 * (idx1 - 1)) : (startN - 2);
            tasks[i].base = b;
            tasks[i].modN = modN;
            threads.emplace_back(worker, &tasks[i]);
        }
        for (auto& th : threads) th.join();
        auto tb1 = std::chrono::steady_clock::now();

        u64 tot = 0, ok = 0, totR[16] = {0}, okR[16] = {0};
        u64 admTotL[40] = {0}, admOkL[40] = {0};
        u64 maxFailVol = 0, maxFailN = 0;
        for (const auto& t : tasks) {
            tot += t.tot; ok += t.ok;
            for (u64 r = 0; r < modN; ++r) { totR[r] += t.totR[r]; okR[r] += t.okR[r]; }
            for (int lg = 0; lg < 40; ++lg) { admTotL[lg] += t.admTotL[lg]; admOkL[lg] += t.admOkL[lg]; }
            if (t.admMaxFailVol > maxFailVol) { maxFailVol = t.admMaxFailVol; maxFailN = t.admMaxFailN; }
        }
        int zeroLg = -1;
        u64 zeroCnt = 0, admTot = 0, admOk = 0;
        for (int lg = 0; lg < 40; ++lg) {
            admTot += admTotL[lg];
            admOk += admOkL[lg];
            if (!admTotL[lg]) continue;
            if (admTotL[lg] == admOkL[lg]) {
                if (zeroLg < 0) zeroLg = lg;
            } else {
                zeroLg = -1;
            }
        }
        if (zeroLg >= 0) {
            for (int lg = zeroLg; lg < 40; ++lg) zeroCnt += admTotL[lg];
        }

        std::printf("\nBase %llu (%s n in [%llu, %llu], %.2f s): %llu / %llu (%.5f%%)\n",
                    (unsigned long long)b, (b == 3) ? "even" : "odd",
                    (unsigned long long)startN, (unsigned long long)endN,
                    std::chrono::duration<double>(tb1 - tb0).count(),
                    (unsigned long long)ok, (unsigned long long)tot,
                    100.0 * (double)ok / (double)tot);
        std::printf("  Admissible: %llu / %llu (%.5f%%) | zero-fail: floor(log2 D_b(Q)) >= %d (0 / %llu) | maxFailVol = %llu (n=%llu)\n",
                    (unsigned long long)admOk, (unsigned long long)admTot,
                    (admTot > 0) ? (100.0 * (double)admOk / (double)admTot) : 0.0,
                    zeroLg, (unsigned long long)zeroCnt,
                    (unsigned long long)maxFailVol, (unsigned long long)maxFailN);
        std::printf("  By n mod %llu:", (unsigned long long)modN);
        for (u64 r = 0; r < modN; ++r) {
            if (!totR[r]) continue;
            std::printf(" %llu:%.5f%%", (unsigned long long)r,
                        100.0 * (double)okR[r] / (double)totR[r]);
        }
        std::printf("\n");
    }

    auto t2 = std::chrono::steady_clock::now();
    std::printf("\nSieve: %.2f s | Total time: %.2f s | Total violations: %llu\n",
                std::chrono::duration<double>(t1 - t0).count(),
                std::chrono::duration<double>(t2 - t0).count(),
                (unsigned long long)totalViol);
    return (totalViol == 0) ? 0 : 1;
}
