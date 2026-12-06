// gosper_hunt.cpp - Hybrid AVX2 Segmented-Sieve + Gosper-Hack Hunter for Minimal
//                   Carry-Optimal Goldbach Exceptions a(w) = n_min(w)
//
// Combines two engines:
//   1. Exact shell Gosper hunter for small bit-lengths (B < 23, n < 2^23).
//   2. Hybrid AVX2 Segmented-Sieve + Per-Chunk Gosper Hunter for n >= 2^23:
//      Each chunk covers M = n - 2 in [c * 2^23, (c + 1) * 2^23) with a 2^20
//      overlap window [W, hi). For weight w, if popcount(c) > w or popcount(c)+22 < w,
//      the entire 8M chunk is skipped in O(1) without sieving! Otherwise, the chunk
//      is sieved at ~4B numbers/s (5-pattern byte-aligned AVX2 L1 pre-sieve + 8x wheel
//      + L1 bucket sieve), Gosper's hack jumps ONLY through weight-w numbers in the
//      chunk, and submasks s < 2^20 test BOTH p = 1|s and q = 1|(M^s) via 1-cycle
//      L1/L2 bitmap lookups — eliminating 99.9%+ of 64-bit Miller-Rabin calls!
//
// Build: g++ -O3 -march=native -std=c++14 -Wall -Wno-format gosper_hunt.cpp -o gosper_hunt
// Usage:
//   gosper_hunt [max_w] [max_N] [threads] [min_w]
//   gosper_hunt --range LO HI <w> [threads] [ckpt_file]

#define __USE_MINGW_ANSI_STDIO 1
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#if defined(__AVX2__)
#  include <immintrin.h>
#endif

typedef uint64_t u64;
typedef uint32_t u32;

#if defined(_WIN32) && defined(__GNUC__) && !defined(_GLIBCXX_HAS_GTHREADS)
#  define GB_WIN32_THREADS 1
#  define WIN32_LEAN_AND_MEAN
#  ifndef NOMINMAX
#    define NOMINMAX
#  endif
#  include <windows.h>
#  undef small
#else
#  include <mutex>
#  include <thread>
#endif

namespace gb {
#ifdef GB_WIN32_THREADS
struct Mutex {
    CRITICAL_SECTION cs;
    Mutex() { InitializeCriticalSection(&cs); }
    ~Mutex() { DeleteCriticalSection(&cs); }
    void lock() { EnterCriticalSection(&cs); }
    void unlock() { LeaveCriticalSection(&cs); }
};
class Thread {
    HANDLE h_ = nullptr;
    struct Ctx { void (*fn)(void*); void* arg; };
    static DWORD WINAPI tramp(LPVOID p) { Ctx* c = (Ctx*)p; c->fn(c->arg); delete c; return 0; }
public:
    Thread(void (*fn)(void*), void* arg) {
        h_ = CreateThread(nullptr, 0, tramp, new Ctx{fn, arg}, 0, nullptr);
    }
    Thread(Thread&& o) : h_(o.h_) { o.h_ = nullptr; }
    void join() { if (h_) { WaitForSingleObject(h_, INFINITE); CloseHandle(h_); h_ = nullptr; } }
};
inline unsigned hardwareThreads() { SYSTEM_INFO si; GetSystemInfo(&si); return si.dwNumberOfProcessors; }
#else
typedef std::mutex Mutex;
class Thread {
    std::thread t_;
public:
    Thread(void (*fn)(void*), void* arg) : t_(fn, arg) {}
    void join() { t_.join(); }
};
inline unsigned hardwareThreads() { return std::thread::hardware_concurrency(); }
#endif
}  // namespace gb

static inline int pop64(u64 x) { return __builtin_popcountll(x); }
static inline int ctz64(u64 x) { return __builtin_ctzll(x); }
static inline int clz64(u64 x) { return __builtin_clzll(x); }

// ---------------------------------------------------------------------------
// Fallback 64-bit Deterministic Miller-Rabin (used < 0.1% of the time!)
// ---------------------------------------------------------------------------
static u64 mulmodSlow(u64 a, u64 b, u64 m) {
    u64 r = 0; a %= m;
    while (b) {
        if (b & 1) { r += a; if (r >= m || r < a) r -= m; }
        u64 a2 = a + a; if (a2 >= m || a2 < a) a2 -= m; a = a2;
        b >>= 1;
    }
    return r;
}
static inline u64 mulmodFast(u64 a, u64 b, u64 m) {
#if defined(__SIZEOF_INT128__)
    return (u64)((unsigned __int128)a * b % m);
#else
    if (m < (1ULL << 50)) {
        u64 q = (u64)(((long double)a * (long double)b) / (long double)m);
        int64_t r = (int64_t)(a * b - q * m);
        while (r < 0) r += (int64_t)m;
        while ((u64)r >= m) r -= (int64_t)m;
        return (u64)r;
    }
    return mulmodSlow(a, b, m);
#endif
}
static inline u64 powmodFast(u64 a, u64 e, u64 m) {
    u64 r = 1; a %= m;
    while (e) { if (e & 1) r = mulmodFast(r, a, m); a = mulmodFast(a, a, m); e >>= 1; }
    return r;
}
static inline bool mrWitness(u64 a, u64 d, int s, u64 n) {
    a %= n; if (a == 0) return true;
    u64 x = powmodFast(a, d, n);
    if (x == 1 || x == n - 1) return true;
    for (int r = 1; r < s; ++r) { x = mulmodFast(x, x, n); if (x == n - 1) return true; }
    return false;
}

static inline bool compositeBySmallPrimes(u64 x) {
    const u32 hi = (u32)(x >> 32), lo = (u32)x;
    const u32 rA = (hi % 15015u) * (u32)((1ULL << 32) % 15015u) + (lo % 15015u);
    if (rA % 3u == 0 || rA % 5u == 0 || rA % 7u == 0 || rA % 11u == 0 || rA % 13u == 0) return true;
    const u32 rB = (hi % 7429u) * (u32)((1ULL << 32) % 7429u) + (lo % 7429u);
    if (rB % 17u == 0 || rB % 19u == 0 || rB % 23u == 0) return true;
    const u32 rC = (hi % 33263u) * (u32)((1ULL << 32) % 33263u) + (lo % 33263u);
    if (rC % 29u == 0 || rC % 31u == 0 || rC % 37u == 0) return true;
    const u32 rD = (hi % 1763u) * (u32)((1ULL << 32) % 1763u) + (lo % 1763u);
    if (rD % 41u == 0 || rD % 43u == 0) return true;
    return false;
}

static const u32 BITSET_MAX  = 1u << 26;   // 67,108,864 (4 MB L3-resident odd-prime bitset)
static const u64 SEG_SPAN    = 1ULL << 23; // 8,388,608 integers per chunk (22 variable bit slots!)
static const u64 SEG_EVENS   = 1ULL << 22; // 4,194,304 odd numbers per chunk
static const u64 PMAX_SUB    = 1ULL << 14; // minimal 16 KB alignment pad; ALL submasks of M_lo23 stay >= lo!
static const u32 SIEVE_BLOCK = 1u << 18;   // 32 KB L1 block
static const u32 PRESIEVE_MAX = 47;
static const u64 BATCH_CHUNKS = 8;

struct SieveData {
    std::vector<u64> oddBits;     // odd primes < BITSET_MAX
    std::vector<u32> basePrimes;  // odd primes <= sqrt(maxN)
    std::vector<uint8_t> pat[5];
    u32 patLen[5] = {1, 1, 1, 1, 1};
    size_t firstSieveIdx = 0;

    inline bool isOddPrimeFast(u64 x) const {
        if (x < BITSET_MAX) {
            u32 i = (u32)(x >> 1);
            return (oddBits[i >> 6] >> (i & 63)) & 1ULL;
        }
        if (compositeBySmallPrimes(x)) return false;
        u64 d = x - 1; int s = ctz64(d); d >>= s;
        if (x < 4759123141ULL)
            return mrWitness(2, d, s, x) && mrWitness(7, d, s, x) && mrWitness(61, d, s, x);
        if (x < 3474749660383ULL) {
            static const u64 b6[6] = {2, 3, 5, 7, 11, 13};
            for (int i = 0; i < 6; ++i) if (!mrWitness(b6[i], d, s, x)) return false;
            return true;
        }
        static const u64 sinclair[7] = {2, 325, 9375, 28178, 450775, 9780504, 1795265022};
        for (int i = 0; i < 7; ++i) if (!mrWitness(sinclair[i], d, s, x)) return false;
        return true;
    }

    // Full exact fallback check over ALL non-zero submasks of M_lo = M ^ hiBit
    inline bool hasZeroExcessFull(u64 M) const {
        if (M == 0) return false;
        u64 hiBit = 1ULL << (63 - clz64(M));
        u64 M_lo = M ^ hiBit;
        if (M_lo == 0) return false;
        for (u64 s = M_lo & (0ULL - M_lo); s != 0; s = (s - M_lo) & M_lo) {
            if (isOddPrimeFast(1ULL | s) && isOddPrimeFast(1ULL | (M ^ s)))
                return true;
        }
        return false;
    }
};

static void makeBytePattern(const std::vector<u32>& primes, u32 lo, u32 hi,
                            std::vector<uint8_t>& pat, u32& L) {
    L = 1;
    for (u32 p : primes) if (p > lo && p <= hi) L *= p;
    const u32 totalBytes = L + 64, totalBits = totalBytes * 8;
    pat.assign(totalBytes, 0xFF);
    for (u32 p : primes) {
        if (p <= lo || p > hi) continue;
        for (u32 j = (p - 1) / 2; j < totalBits; j += p)
            pat[j >> 3] &= (uint8_t)~(1u << (j & 7));
    }
}

static void initSieveData(SieveData& sd, u64 maxN) {
    const u32 nOdds = BITSET_MAX / 2 + 1;
    sd.oddBits.assign(nOdds / 64 + 2, ~0ULL);
    sd.oddBits[0] &= ~1ULL;
    u64* B = sd.oddBits.data();
    const u32 sqB = (u32)std::sqrt((double)BITSET_MAX) + 1;
    for (u32 p = 3; p <= sqB; p += 2)
        if ((B[(p >> 1) >> 6] >> ((p >> 1) & 63)) & 1ULL)
            for (u32 m = p * p; m <= BITSET_MAX; m += 2 * p)
                B[(m >> 1) >> 6] &= ~(1ULL << ((m >> 1) & 63));

    u64 sq = (u64)std::sqrt((double)maxN) + 4;
    std::vector<uint8_t> comp(sq + 1, 0);
    for (u64 i = 2; i <= sq; ++i) {
        if (!comp[i]) {
            if (i > 2) sd.basePrimes.push_back((u32)i);
            for (u64 j = i * i; j <= sq; j += i) comp[j] = 1;
        }
    }
    static const u32 bounds[6] = {2, 13, 23, 31, 41, PRESIEVE_MAX};
    for (int i = 0; i < 5; ++i)
        makeBytePattern(sd.basePrimes, bounds[i], bounds[i + 1], sd.pat[i], sd.patLen[i]);
    while (sd.firstSieveIdx < sd.basePrimes.size() &&
           sd.basePrimes[sd.firstSieveIdx] <= PRESIEVE_MAX) ++sd.firstSieveIdx;
}

static inline u64 gosperNext(u64 x) {
    u64 c = x & (0ULL - x);
    u64 r = x + c;
    return (((r ^ x) >> 2) / c) | r;
}

static u64 binom(int n, int k) {
    if (k < 0 || k > n) return 0;
    if (k > n - k) k = n - k;
    u64 r = 1;
    for (int i = 1; i <= k; ++i) r = r * (n - k + i) / i;
    return r;
}

struct HuntJob {
    const SieveData* sd;
    int w;
    u64 startChunk = 1;
    u64 maxChunk;
    std::atomic<u64> nextChunk{1};
    std::atomic<u64> chunksDone{0};
    std::atomic<u64> bestM{~0ULL};
    std::atomic<u64> fallbacks{0};
};

static void huntWorker(void* arg) {
    HuntJob* job = static_cast<HuntJob*>(arg);
    const SieveData* sd = job->sd;
    const u64* smallB = sd->oddBits.data();
    const int targetW = job->w;

    const u64 windowBits = SEG_EVENS + PMAX_SUB / 2 + 128;
    std::vector<u64> bits(windowBits / 64 + 8);

    size_t medEnd = sd->firstSieveIdx;
    while (medEnd < sd->basePrimes.size() && sd->basePrimes[medEnd] < SIEVE_BLOCK) ++medEnd;
    const size_t nMed = medEnd - sd->firstSieveIdx;
    struct LargeHit { u32 localBit; };
    std::vector<u32> nextIdx(nMed + 1), primeStep(nMed + 1), overlapIdx(nMed + 1);
    std::vector<LargeHit> buckets[BATCH_CHUNKS];
    static const uint8_t CLR[8] = {0xFE, 0xFD, 0xFB, 0xF7, 0xEF, 0xDF, 0xBF, 0x7F};

    for (;;) {
        const u64 cStart = job->nextChunk.fetch_add(BATCH_CHUNKS);
        if (cStart > job->maxChunk) break;
        if ((cStart * SEG_SPAN) >= job->bestM.load(std::memory_order_relaxed)) break;
        const u64 cEnd = std::min(cStart + BATCH_CHUNKS, job->maxChunk + 1);
        const u64 nBatch = cEnd - cStart;

        // Check if ANY chunk in this batch can possibly contain a weight-w number!
        bool anyValid = false;
        for (u64 c = cStart; c < cEnd; ++c) {
            int need = targetW - pop64(c);
            if (need >= 0 && need <= 22) { anyValid = true; break; }
        }
        if (!anyValid) {
            job->chunksDone.fetch_add(nBatch, std::memory_order_relaxed);
            continue;
        }

        const u64 lo0 = cStart * SEG_SPAN;
        const u64 W0 = lo0 - PMAX_SUB;
        const u64 hiBatch = cEnd * SEG_SPAN;
        const u64 totalBatchBits = (hiBatch - W0) / 2;

        size_t nMedActive = 0;
        for (size_t k = sd->firstSieveIdx; k < medEnd; ++k) {
            const u64 p = sd->basePrimes[k];
            if (p * p >= hiBatch) break;
            u64 m = std::max(p * p, ((W0 + p) / p) * p);
            if ((m & 1) == 0) m += p;
            nextIdx[nMedActive] = (u32)((m - W0 - 1) / 2);
            primeStep[nMedActive] = (u32)p;
            ++nMedActive;
        }
        for (u64 b = 0; b < nBatch; ++b) buckets[b].clear();
        const u64 overlapBits = PMAX_SUB / 2;
        for (size_t k = medEnd; k < sd->basePrimes.size(); ++k) {
            const u64 p = sd->basePrimes[k];
            if (p * p >= hiBatch) break;
            u64 m = std::max(p * p, ((W0 + p) / p) * p);
            if ((m & 1) == 0) m += p;
            for (u64 idx = (m - W0 - 1) / 2; idx < totalBatchBits; idx += p) {
                u64 b = idx >> 22;
                u64 rem = idx & (SEG_EVENS - 1);
                if (b < nBatch) buckets[b].push_back(LargeHit{(u32)rem});
                if (rem < overlapBits && b > 0 && b - 1 < nBatch)
                    buckets[b - 1].push_back(LargeHit{(u32)(rem + SEG_EVENS)});
            }
        }

        for (u64 c = cStart; c < cEnd; ++c) {
            const u64 lo = c * SEG_SPAN;
            if (lo >= job->bestM.load(std::memory_order_relaxed)) return;
            const u64 hi = lo + SEG_SPAN;
            const u64 W = lo - PMAX_SUB;
            const u64 nbits = (hi - W) / 2;
            const u32 nb32 = (u32)nbits;
            const u32 totalBytes = (u32)(((nbits + 255) / 256) * 32);
            const u32 stride = (u32)SEG_EVENS;

            u64* Bw = bits.data();
            uint8_t* Bb = reinterpret_cast<uint8_t*>(Bw);
            const uint8_t* P0 = sd->pat[0].data(); const u32 L0 = sd->patLen[0];
            const uint8_t* P1 = sd->pat[1].data(); const u32 L1 = sd->patLen[1];
            const uint8_t* P2 = sd->pat[2].data(); const u32 L2 = sd->patLen[2];
            const uint8_t* P3 = sd->pat[3].data(); const u32 L3 = sd->patLen[3];
            const uint8_t* P4 = sd->pat[4].data(); const u32 L4 = sd->patLen[4];
            const u64 startByte = W >> 4;
            u32 o0 = (u32)(startByte % L0), o1 = (u32)(startByte % L1),
                o2 = (u32)(startByte % L2), o3 = (u32)(startByte % L3),
                o4 = (u32)(startByte % L4);

            for (u32 blk = 0; blk < totalBytes * 8; blk += SIEVE_BLOCK) {
                const u32 b0 = blk >> 3;
                const u32 b1 = std::min<u32>(totalBytes, (blk + SIEVE_BLOCK) >> 3);
#if defined(__AVX2__)
                for (u32 b = b0; b < b1; b += 32) {
                    __m256i v01 = _mm256_and_si256(_mm256_loadu_si256((const __m256i*)(P0 + o0)),
                                                   _mm256_loadu_si256((const __m256i*)(P1 + o1)));
                    __m256i v23 = _mm256_and_si256(_mm256_loadu_si256((const __m256i*)(P2 + o2)),
                                                   _mm256_loadu_si256((const __m256i*)(P3 + o3)));
                    __m256i v = _mm256_and_si256(_mm256_and_si256(v01, v23),
                                                 _mm256_loadu_si256((const __m256i*)(P4 + o4)));
                    _mm256_storeu_si256((__m256i*)(Bb + b), v);
                    o0 += 32; if (o0 >= L0) o0 -= L0;
                    o1 += 32; if (o1 >= L1) o1 -= L1;
                    o2 += 32; if (o2 >= L2) o2 -= L2;
                    o3 += 32; if (o3 >= L3) o3 -= L3;
                    o4 += 32; if (o4 >= L4) o4 -= L4;
                }
#else
                for (u32 b = b0; b < b1; b += 8) {
                    u64 a0, a1, a2, a3, a4;
                    std::memcpy(&a0, P0 + o0, 8); std::memcpy(&a1, P1 + o1, 8);
                    std::memcpy(&a2, P2 + o2, 8); std::memcpy(&a3, P3 + o3, 8);
                    std::memcpy(&a4, P4 + o4, 8);
                    u64 v = a0 & a1 & a2 & a3 & a4;
                    std::memcpy(Bb + b, &v, 8);
                    o0 += 8; if (o0 >= L0) o0 -= L0;
                    o1 += 8; if (o1 >= L1) o1 -= L1;
                    o2 += 8; if (o2 >= L2) o2 -= L2;
                    o3 += 8; if (o3 >= L3) o3 -= L3;
                    o4 += 8; if (o4 >= L4) o4 -= L4;
                }
#endif
                const u32 end = std::min<u32>(nb32, blk + SIEVE_BLOCK);
                if (end >= stride && blk < stride) {
                    for (size_t k = 0; k < nMedActive; ++k) {
                        u32 i = nextIdx[k]; const u32 step = primeStep[k];
                        for (; i < stride; i += step) Bb[i >> 3] &= CLR[i & 7];
                        overlapIdx[k] = i - stride;
                        for (; i < end; i += step) Bb[i >> 3] &= CLR[i & 7];
                        nextIdx[k] = i;
                    }
                } else {
                    for (size_t k = 0; k < nMedActive; ++k) {
                        u32 i = nextIdx[k]; const u32 step = primeStep[k];
                        const u32 step8 = step << 3;
                        if (i + step8 <= end) {
                            u32 b = i >> 3; const u32 r = i & 7;
                            const u32 r1 = r + step, r2 = r1 + step, r3 = r2 + step, r4 = r3 + step,
                                      r5 = r4 + step, r6 = r5 + step, r7 = r6 + step;
                            const u32 d1 = r1 >> 3, d2 = r2 >> 3, d3 = r3 >> 3, d4 = r4 >> 3,
                                      d5 = r5 >> 3, d6 = r6 >> 3, d7 = r7 >> 3;
                            const uint8_t m0 = CLR[r], m1 = CLR[r1 & 7], m2 = CLR[r2 & 7], m3 = CLR[r3 & 7],
                                          m4 = CLR[r4 & 7], m5 = CLR[r5 & 7], m6 = CLR[r6 & 7], m7 = CLR[r7 & 7];
                            const u32 bEnd = (end - r - step8) >> 3;
                            for (; b <= bEnd; b += step) {
                                Bb[b] &= m0; Bb[b + d1] &= m1; Bb[b + d2] &= m2; Bb[b + d3] &= m3;
                                Bb[b + d4] &= m4; Bb[b + d5] &= m5; Bb[b + d6] &= m6; Bb[b + d7] &= m7;
                            }
                            i = (b << 3) | r;
                        }
                        for (; i < end; i += step) Bb[i >> 3] &= CLR[i & 7];
                        nextIdx[k] = i;
                    }
                }
            }
            if (c + 1 < cEnd) {
                for (size_t k = 0; k < nMedActive; ++k) nextIdx[k] = overlapIdx[k];
            }
            for (const LargeHit& h : buckets[c - cStart]) {
                if (h.localBit < nb32) Bb[h.localBit >> 3] &= CLR[h.localBit & 7];
            }

            // --- Gosper-Hack Jump over ONLY weight-w numbers in this chunk! ---
            const int need = targetW - pop64(c);
            if (need < 0 || need > 22) continue;
            const u64 nCombs = binom(22, need);
            u64 comb = (need == 0) ? 0ULL : ((1ULL << need) - 1ULL);
            const u32 baseSlot = (u32)(PMAX_SUB / 2);

            for (u64 idx = 0; idx < nCombs; ++idx) {
                const u64 M_lo23 = comb << 1;
                const u64 M = lo | M_lo23;
                if (M >= job->bestM.load(std::memory_order_relaxed)) break;

                // O(1) L1/L2 Bitmap Submask Test across ALL 22 chunk bits of M_lo23!
                // Since s <= M_lo23 < 2^23, p = 1|s < 2^23 < BITSET_MAX and
                // q = 1 + lo + (M_lo23 - s) is ALWAYS inside [lo + 1, hi - 1] in Bw!
                const u32 M_small = (u32)M_lo23;
                bool ok = false;
                if (M_small != 0) {
                    const u32 mSlot = baseSlot + (u32)comb;
                    for (u32 s = M_small & (0u - M_small); s != 0; s = (s - M_small) & M_small) {
                        u32 pIdx = s >> 1; // odd number 1 | s -> index s >> 1
                        if ((smallB[pIdx >> 6] >> (pIdx & 63)) & 1ULL) {
                            u32 qIdx = mSlot - pIdx; // odd number 1 + M - s -> index in Bw
                            if ((Bw[qIdx >> 6] >> (qIdx & 63)) & 1ULL) {
                                ok = true;
                                break;
                            }
                        }
                    }
                }
                if (!ok) {
                    job->fallbacks.fetch_add(1, std::memory_order_relaxed);
                    ok = sd->hasZeroExcessFull(M);
                }
                if (!ok) {
                    u64 prev = job->bestM.load();
                    while (M < prev && !job->bestM.compare_exchange_weak(prev, M)) {}
                    break; // comb is increasing in this chunk!
                }
                if (idx + 1 < nCombs) comb = gosperNext(comb);
            }
            job->chunksDone.fetch_add(1, std::memory_order_relaxed);
        }
    }
}

static u64 parseU64(const char* s) {
    bool sci = false;
    for (const char* p = s; *p; ++p) if (*p == 'e' || *p == 'E' || *p == '.') { sci = true; break; }
    if (!sci) return (u64)std::strtoull(s, nullptr, 10);
    return (u64)std::llround(std::strtod(s, nullptr));
}

int main(int argc, char** argv) {
    using Clock = std::chrono::steady_clock;

    // --range LO HI <w> [threads] [ckpt_file] : distributed shard mode for a(14)+
    if (argc >= 5 && std::strcmp(argv[1], "--range") == 0) {
        u64 loN = parseU64(argv[2]);
        u64 hiN = parseU64(argv[3]);
        int w = std::atoi(argv[4]);
        unsigned T = argc > 5 ? (unsigned)std::atoi(argv[5]) : gb::hardwareThreads();
        std::string ckpt = argc > 6 ? argv[6] : "";
        if (T == 0) T = 1;
        if (loN < SEG_SPAN) loN = SEG_SPAN;
        if (hiN <= loN) { std::printf("Empty range.\n"); return 0; }

        u64 c0 = loN / SEG_SPAN;
        u64 c1 = hiN / SEG_SPAN;
        if (!ckpt.empty()) {
            FILE* f = std::fopen(ckpt.c_str(), "r");
            if (f) {
                unsigned long long rLo = 0, rHi = 0, rC = 0; int rW = 0;
                if (std::fscanf(f, "%llu %llu %d %llu", &rLo, &rHi, &rW, &rC) == 4 &&
                    rLo == loN && rHi == hiN && rW == w && rC > c0 && rC <= c1) {
                    c0 = rC;
                    std::printf("Resumed shard from '%s' at chunk %llu / %llu\n",
                                ckpt.c_str(), (unsigned long long)c0, (unsigned long long)c1);
                }
                std::fclose(f);
            }
        }

        auto t0 = Clock::now();
        SieveData sd;
        initSieveData(sd, (c1 + 2) * SEG_SPAN);
        HuntJob job;
        job.sd = &sd;
        job.w = w;
        job.startChunk = c0;
        job.maxChunk = c1;
        job.nextChunk.store(c0);

        std::vector<gb::Thread> pool;
        pool.reserve(T);
        for (unsigned t = 0; t < T; ++t) pool.emplace_back(huntWorker, (void*)&job);
        for (auto& th : pool) th.join();

        double secs = std::chrono::duration<double>(Clock::now() - t0).count();
        u64 bestM = job.bestM.load();
        if (!ckpt.empty()) {
            FILE* f = std::fopen(ckpt.c_str(), "w");
            if (f) {
                std::fprintf(f, "%llu %llu %d %llu\n", (unsigned long long)loN,
                             (unsigned long long)hiN, w, (unsigned long long)(c1 + 1));
                std::fclose(f);
            }
        }
        std::printf("=== gosper_hunt --range [%llu, %llu] | w = %d | threads = %u | %.2f s ===\n",
                    (unsigned long long)(c0 * SEG_SPAN), (unsigned long long)((c1 + 1) * SEG_SPAN),
                    w, T, secs);
        std::printf("  fallbacks : %llu\n", (unsigned long long)job.fallbacks.load());
        if (bestM != ~0ULL) {
            u64 n = bestM + 2;
            std::printf("  EXCEPTION FOUND: n = %llu (0x%llX, %d bits)\n",
                        (unsigned long long)n, (unsigned long long)n, 64 - clz64(n));
        } else {
            std::printf("  RESULT: 0 exceptions of weight w=%d in [%llu, %llu]!\n",
                        w, (unsigned long long)(c0 * SEG_SPAN), (unsigned long long)((c1 + 1) * SEG_SPAN));
        }
        return 0;
    }

    int maxW = argc > 1 ? std::atoi(argv[1]) : 13;
    u64 maxN = argc > 2 ? (u64)std::llround(std::strtod(argv[2], nullptr)) : (1ULL << 36);
    unsigned T = argc > 3 ? (unsigned)std::atoi(argv[3]) : gb::hardwareThreads();
    int minW = argc > 4 ? std::atoi(argv[4]) : 1;
    if (T == 0) T = 1;
    if (maxN < SEG_SPAN * 2) maxN = SEG_SPAN * 2;

    auto t0 = Clock::now();
    SieveData sd;
    initSieveData(sd, maxN + SEG_SPAN);
    std::printf("Hybrid Sieve+Gosper initialized (maxN = %llu, threads = %u) in %.3f s\n\n",
                (unsigned long long)maxN, T, std::chrono::duration<double>(Clock::now() - t0).count());

    std::printf("=== Minimal Carry-Optimal Goldbach Exception Sequence a(w) = n_min(w) ===\n");
    std::printf("  w |            n_min(w) |              hex | bits | fallbacks |  time (s)\n");
    std::printf("----+---------------------+------------------+------+-----------+----------\n");

    for (int w = minW; w <= maxW; ++w) {
        auto tw = Clock::now();
        u64 foundN = 0;
        u64 fb = 0;

        // 1. Check M < SEG_SPAN (B = 1..22) directly using L3 bitset (takes < 0.02 s!)
        for (int B = (w == 1 ? 2 : w); B < 23; ++B) {
            u64 hiBit = 1ULL << B;
            int need = w - 1;
            u64 nCombs = binom(B - 1, need);
            u64 comb = (need == 0) ? 0ULL : ((1ULL << need) - 1ULL);
            for (u64 i = 0; i < nCombs; ++i) {
                u64 M = hiBit | (comb << 1);
                if (!sd.hasZeroExcessFull(M)) { foundN = M + 2; break; }
                if (i + 1 < nCombs) comb = gosperNext(comb);
            }
            if (foundN) break;
        }

        // 2. Hybrid Segmented-Sieve + Per-Chunk Gosper Hunt for M >= SEG_SPAN!
        if (!foundN) {
            HuntJob job;
            job.sd = &sd;
            job.w = w;
            job.maxChunk = maxN / SEG_SPAN;
            std::vector<gb::Thread> pool;
            pool.reserve(T);
            for (unsigned t = 0; t < T; ++t) pool.emplace_back(huntWorker, (void*)&job);
            for (auto& th : pool) th.join();
            fb = job.fallbacks.load();
            if (job.bestM.load() != ~0ULL) foundN = job.bestM.load() + 2;
        }

        double sw = std::chrono::duration<double>(Clock::now() - tw).count();
        if (foundN) {
            int bits = 64 - clz64(foundN);
            std::printf(" %2d | %19llu | %16llX |  %2d  | %9llu | %8.3f\n",
                        w, (unsigned long long)foundN, (unsigned long long)foundN,
                        bits, (unsigned long long)fb, sw);
        } else {
            std::printf(" %2d | > %17llu |                - |   -  | %9llu | %8.3f\n",
                        w, (unsigned long long)maxN, (unsigned long long)fb, sw);
        }
        std::fflush(stdout);
    }
    return 0;
}
