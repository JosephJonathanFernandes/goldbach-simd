// goldbach.cpp - fast, multithreaded, segmented Goldbach verifier.
//
// Verifies that every even n in [4, N] (or [LO, HI]) is the sum of two primes.
// Supported range: [4, 2^64 - 16386] (deterministic 64-bit Miller-Rabin fallback).
//
// Key features:
//   1. Runtime CPUID dispatch across AVX2, SSE2, and portable scalar kernels
//      (x86 intrinsics guarded so ARM64 / non-x86 builds use the scalar path).
//   2. Cache-blocked L1 byte-aligned pre-sieve (primes 3..47) + 8x unrolled wheel
//      + L1-threshold bucket sieve + contiguous chunk batching.
//   3. 4-prime fused AVX2 check kernel + SSE2 + scalar fallback paths.
//   4. Deterministic 12-base 64-bit Miller-Rabin fallback (--self-test-mr).
//   5. Exact contiguous-batch atomic checkpoint/resume with FNV-1a checksum.
//   6. Built-in pi(N) self-check.
//
// Build (portable): g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -pthread src/goldbach.cpp -o build/goldbach
// Usage:            goldbach [N] [threads] [checkpoint_file]
//                   goldbach --range LO HI [threads] [checkpoint_file]
//                   goldbach --self-test-mr

#include <algorithm>
#include <atomic>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#if !defined(FORCE_SCALAR) && (defined(__x86_64__) || defined(_M_X64) || defined(__i386__) || defined(_M_IX86))
#  define GB_X86_SIMD 1
#  include <immintrin.h>
#  if defined(__GNUC__) || defined(__clang__)
#    include <cpuid.h>
#    define GB_TARGET(x) __attribute__((target(x), noinline))
#  else
#    define GB_TARGET(x)
#  endif
#endif

typedef uint64_t u64;
typedef uint32_t u32;

// ---------------------------------------------------------------------------
// Minimal threading shim: std::thread where available, otherwise native Win32
// ---------------------------------------------------------------------------
#if defined(_WIN32) && defined(__GNUC__) && !defined(_GLIBCXX_HAS_GTHREADS)
#  define GB_WIN32_THREADS 1
#endif

#ifdef _WIN32
#  define WIN32_LEAN_AND_MEAN
#  ifndef NOMINMAX
#    define NOMINMAX
#  endif
#  include <windows.h>
#  ifdef small
#    undef small
#  endif
#endif

#ifndef GB_WIN32_THREADS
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
    static DWORD WINAPI tramp(LPVOID p) {
        Ctx* c = static_cast<Ctx*>(p);
        c->fn(c->arg);
        delete c;
        return 0;
    }
public:
    Thread(void (*fn)(void*), void* arg) {
        h_ = CreateThread(nullptr, 0, tramp, new Ctx{fn, arg}, 0, nullptr);
    }
    Thread(Thread&& o) noexcept : h_(o.h_) { o.h_ = nullptr; }
    void join() { if (h_) { WaitForSingleObject(h_, INFINITE); CloseHandle(h_); h_ = nullptr; } }
};
inline unsigned hardwareThreads() { SYSTEM_INFO si; GetSystemInfo(&si); return si.dwNumberOfProcessors; }
inline void sleepMs(unsigned ms) { Sleep(ms); }
#else
typedef std::mutex Mutex;
class Thread {
    std::thread t_;
public:
    Thread(void (*fn)(void*), void* arg) : t_(fn, arg) {}
    void join() { t_.join(); }
};
inline unsigned hardwareThreads() { return std::thread::hardware_concurrency(); }
inline void sleepMs(unsigned ms) { std::this_thread::sleep_for(std::chrono::milliseconds(ms)); }
#endif
struct LockGuard {
    Mutex& m;
    explicit LockGuard(Mutex& mm) : m(mm) { m.lock(); }
    ~LockGuard() { m.unlock(); }
};
}  // namespace gb

// ---------------------------------------------------------------------------
// Runtime CPUID & SIMD dispatch
// ---------------------------------------------------------------------------
enum class SimdMode { SCALAR = 0, SSE2 = 1, AVX2 = 2 };

static const char* simdModeName(SimdMode m) {
    switch (m) {
        case SimdMode::AVX2:   return "avx2";
        case SimdMode::SSE2:   return "sse2";
        case SimdMode::SCALAR: return "scalar";
    }
    return "scalar";
}

static bool detectPopcnt() {
#if defined(GB_X86_SIMD) && (defined(__GNUC__) || defined(__clang__))
    unsigned eax = 0, ebx = 0, ecx = 0, edx = 0;
    if (__get_cpuid(1, &eax, &ebx, &ecx, &edx)) {
        return (ecx & (1u << 23)) != 0;
    }
#endif
    return false;
}

static SimdMode detectSimd() {
#if defined(GB_X86_SIMD) && (defined(__GNUC__) || defined(__clang__))
    unsigned eax = 0, ebx = 0, ecx = 0, edx = 0;
    unsigned maxLeaf = __get_cpuid_max(0, nullptr);
    if (maxLeaf < 1) return SimdMode::SCALAR;
    __cpuid(1, eax, ebx, ecx, edx);
    bool hasSSE2 = (edx & (1u << 26)) != 0;
#  if !defined(FORCE_SSE2)
    bool hasOSXSAVE = (ecx & (1u << 27)) != 0;
    bool hasAVX     = (ecx & (1u << 28)) != 0;
    bool osAvx = false;
    if (hasOSXSAVE && hasAVX) {
        unsigned xcr0_lo = 0, xcr0_hi = 0;
        __extension__ __asm__ __volatile__("xgetbv" : "=a"(xcr0_lo), "=d"(xcr0_hi) : "c"(0));
        osAvx = (xcr0_lo & 6u) == 6u;
    }
    if (osAvx && maxLeaf >= 7) {
        __cpuid_count(7, 0, eax, ebx, ecx, edx);
        if ((ebx & (1u << 5)) != 0) return SimdMode::AVX2;
    }
#  endif
    if (hasSSE2) return SimdMode::SSE2;
#endif
    return SimdMode::SCALAR;
}

// ---------------------------------------------------------------------------
// Configuration
// ---------------------------------------------------------------------------
static const u64 PMAX = 1u << 14;           // small primes used for fast path (16384)
static const u64 SEG_EVENS = 1u << 22;      // evens per work chunk (range of 8M numbers)
static const u64 BATCH_CHUNKS = 8;          // contiguous chunks per task (amortizes 64-bit div)
static const u64 DIRECT_LIMIT = 1u << 20;   // below this, verify with a plain sieve
static const u32 PRESIEVE_MAX = 47;         // primes 3..47 from 5 byte-aligned L1 patterns
static const u64 COV_BLOCK = 2048;          // coverage words per sub-block (16 KB, stays in L1)
static const u32 SIEVE_BLOCK = 1u << 18;    // sieve sub-block in bits (32 KB, L1-sized)
static const size_t MAX_DENSE = 96;         // dense-pass primes must stay < 523
static const u64 MAX_SUPPORTED_N = std::numeric_limits<u64>::max() - PMAX - 2;

static u64 isqrt64(u64 n) {
    if (n < 2) return n;
    u64 x = static_cast<u64>(std::sqrt(static_cast<double>(n)));
    if (x == 0) x = 1;
    while (x > n / x) --x;
    while (x + 1 <= n / (x + 1)) ++x;
    return x;
}

// ---------------------------------------------------------------------------
// Deterministic Miller-Rabin for 64-bit (fallback path + --self-test-mr)
// ---------------------------------------------------------------------------
static u64 mulmod(u64 a, u64 b, u64 m) {
#if defined(__SIZEOF_INT128__)
    return static_cast<u64>(__extension__ static_cast<unsigned __int128>(a) * b % m);
#else
    u64 r = 0;
    a %= m;
    while (b) {
        if (b & 1) { r += a; if (r >= m || r < a) r -= m; }
        u64 a2 = a + a; if (a2 >= m || a2 < a) a2 -= m; a = a2;
        b >>= 1;
    }
    return r;
#endif
}

static u64 powmod(u64 a, u64 e, u64 m) {
    u64 r = 1;
    a %= m;
    while (e) {
        if (e & 1) r = mulmod(r, a, m);
        a = mulmod(a, a, m);
        e >>= 1;
    }
    return r;
}

static bool isPrimeMR(u64 n) {
    if (n < 2) return false;
    static const u64 bases[12] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    for (u64 p : bases) {
        if (n % p == 0) return n == p;
    }
    u64 d = n - 1;
    int s = 0;
    while ((d & 1) == 0) { d >>= 1; ++s; }
    for (u64 a : bases) {  // deterministic for all n < 2^64
        u64 x = powmod(a, d, n);
        if (x == 1 || x == n - 1) continue;
        bool comp = true;
        for (int r = 1; r < s; ++r) {
            x = mulmod(x, x, n);
            if (x == n - 1) { comp = false; break; }
        }
        if (comp) return false;
    }
    return true;
}

static int runSelfTestMR() {
    struct Case { u64 n; bool prime; const char* note; };
    static const Case cases[] = {
        {0ULL, false, "zero"},
        {1ULL, false, "one"},
        {2ULL, true,  "two"},
        {3ULL, true,  "three"},
        {4ULL, false, "four"},
        {5ULL, true,  "five"},
        {561ULL, false, "Carmichael 3*11*17"},
        {1105ULL, false, "Carmichael 5*13*17"},
        {1729ULL, false, "Carmichael 7*13*19"},
        {41041ULL, false, "Carmichael 7*11*13*41"},
        {2047ULL, false, "strong pseudoprime base 2"},
        {1373653ULL, false, "strong pseudoprime bases {2,3}"},
        {25326001ULL, false, "strong pseudoprime bases {2,3,5}"},
        {3215031751ULL, false, "strong pseudoprime bases {2,3,5,7}"},
        {2152302898747ULL, false, "strong pseudoprime bases {2..11}"},
        {3474749660383ULL, false, "strong pseudoprime bases {2..13}"},
        {341550071728321ULL, false, "strong pseudoprime bases {2..17}"},
        {3825123056546413051ULL, false, "strong pseudoprime bases {2..23}"},
        {1000000000000037ULL, true, "prime near 10^15"},
        {18446744073709551557ULL, true,  "largest 64-bit prime (2^64 - 59)"},
        {18446744073709551533ULL, true,  "second largest 64-bit prime (2^64 - 83)"},
        {18446744073709551521ULL, true,  "third largest 64-bit prime (2^64 - 95)"},
        {18446743979220271189ULL, false, "64-bit semiprime (4294967291 * 4294967279)"},
        {18446744073709551613ULL, false, "composite 2^64 - 3"},
        {18446744073709551615ULL, false, "UINT64_MAX"}
    };
    int fails = 0;
    for (const auto& tc : cases) {
        bool got = isPrimeMR(tc.n);
        if (got != tc.prime) {
            std::cerr << "MR FAIL: n=" << tc.n << " (" << tc.note << ") expected="
                      << tc.prime << " got=" << got << "\n";
            ++fails;
        }
    }
    if (fails == 0) {
        std::cout << "Miller-Rabin 64-bit self-test PASSED ("
                  << (sizeof(cases) / sizeof(cases[0])) << " cases)\n";
        return 0;
    }
    return 1;
}

// ---------------------------------------------------------------------------
// Simple sieve (base primes up to sqrt(N), small primes, and the direct range)
// ---------------------------------------------------------------------------
static std::vector<u32> simpleSieve(u64 limit, std::vector<uint8_t>* flags = nullptr) {
    std::vector<uint8_t> comp(limit + 1, 0);
    std::vector<u32> primes;
    for (u64 i = 2; i <= limit; ++i) {
        if (!comp[i]) {
            primes.push_back(static_cast<u32>(i));
            for (u64 j = i * i; j <= limit; j += i) comp[j] = 1;
        }
    }
    if (flags) {
        flags->assign(limit + 1, 0);
        for (u32 p : primes) (*flags)[p] = 1;
    }
    return primes;
}

// ---------------------------------------------------------------------------
// Shared state & atomic contiguous-batch checkpointing
// ---------------------------------------------------------------------------
struct BatchResult {
    bool done = false;
    u64 primes = 0;
    u64 recP = 0;
    u64 recN = 0;
    u64 fb = 0;
};

struct Shared {
    u64 N = 0;
    u64 rangeLo = 4;
    u64 start = 0;                   // first even handled by segmented workers (multiple of 16)
    bool rangeMode = false;
    SimdMode simd = SimdMode::SCALAR;
    bool hasPopcnt = false;
    std::vector<u32> basePrimes;     // odd primes up to sqrt(N)
    std::vector<u32> smallPrimes;    // odd primes up to PMAX
    std::vector<u32> smallOff;       // (PMAX - p - 1)/2: bitmap offset of n - p
    std::atomic<u64> nextChunk{0};
    u64 numChunks = 0;
    std::atomic<bool> failed{false};
    std::atomic<u64> counterexample{0};
    std::atomic<u64> fallbackCount{0};
    std::atomic<u64> chunksDone{0};
    gb::Mutex recordMutex;
    u64 recordP = 0, recordN = 0;
    std::vector<uint8_t> pat[5];
    u32 patLen[5] = {1, 1, 1, 1, 1};
    size_t firstSieveIdx = 0;
    size_t densePrimes = 64;
    std::string ckptFile;
    gb::Mutex ckptMutex;
    std::vector<BatchResult> batches;
    u64 committedBatch = 0;
    u64 lastSavedBatch = 0;
    u64 committedPrimes = 0;
    u64 committedRecP = 0;
    u64 committedRecN = 0;
    u64 committedFb = 0;
    std::chrono::steady_clock::time_point lastSaveTime;
    std::atomic<u64> sieveNs{0}, checkNs{0};
    std::atomic<u64> primeCount{0};
};

static u64 fnv1aFields(u64 a, u64 b, u64 c, u64 d, u64 e, u64 f, u64 g) {
    const u64 vals[7] = {a, b, c, d, e, f, g};
    u64 h = 14695981039346656037ULL;
    for (u64 v : vals) {
        for (int k = 0; k < 8; ++k) {
            h ^= (v >> (k * 8)) & 0xFFULL;
            h *= 1099511628211ULL;
        }
    }
    return h;
}

static bool writeCheckpointLocked(const Shared& sh, u64 safeChunk, u64 recP, u64 recN, u64 pi, u64 fb) {
    if (sh.ckptFile.empty()) return true;
    const std::string tmpPath = sh.ckptFile + ".tmp";
    {
        std::ofstream out(tmpPath.c_str(), std::ios::out | std::ios::trunc);
        if (!out) return false;
        u64 csum = fnv1aFields(sh.N, sh.rangeLo, safeChunk, recP, recN, pi, fb);
        out << "GBCKPT1 " << sh.N << ' ' << sh.rangeLo << ' ' << safeChunk << ' '
            << recP << ' ' << recN << ' ' << pi << ' ' << fb << ' ' << csum << '\n';
        out.flush();
        if (!out.good()) return false;
    }
#ifdef _WIN32
    if (!MoveFileExA(tmpPath.c_str(), sh.ckptFile.c_str(), MOVEFILE_REPLACE_EXISTING)) {
        return false;
    }
#else
    if (std::rename(tmpPath.c_str(), sh.ckptFile.c_str()) != 0) {
        return false;
    }
#endif
    return true;
}

// Returns 0 if fresh run (file absent), 1 if resumed, -1 if file exists and is invalid/corrupt.
static int loadCheckpoint(Shared& sh) {
    if (sh.ckptFile.empty()) return 0;
    std::ifstream in(sh.ckptFile.c_str());
    if (!in.is_open()) {
        std::FILE* probe = std::fopen(sh.ckptFile.c_str(), "rb");
        if (!probe) return 0;  // file does not exist yet
        std::fclose(probe);
        std::cerr << "Error: checkpoint file '" << sh.ckptFile << "' cannot be read.\n";
        return -1;
    }
    std::string line;
    if (!std::getline(in, line)) {
        std::cerr << "Error: checkpoint file '" << sh.ckptFile << "' is empty or truncated.\n";
        return -1;
    }
    std::istringstream iss(line);
    std::string magic;
    u64 n = 0, rlo = 0, chunk = 0, recP = 0, recN = 0, pi = 0, fb = 0, csum = 0;
    if (!(iss >> magic >> n >> rlo >> chunk >> recP >> recN >> pi >> fb >> csum)) {
        std::cerr << "Error: checkpoint file '" << sh.ckptFile << "' is malformed or truncated.\n";
        return -1;
    }
    std::string extra;
    if (iss >> extra) {
        std::cerr << "Error: checkpoint file '" << sh.ckptFile << "' has trailing data.\n";
        return -1;
    }
    if (magic != "GBCKPT1") {
        std::cerr << "Error: checkpoint file '" << sh.ckptFile << "' has invalid header.\n";
        return -1;
    }
    if (csum != fnv1aFields(n, rlo, chunk, recP, recN, pi, fb)) {
        std::cerr << "Error: checkpoint file '" << sh.ckptFile << "' failed checksum verification.\n";
        return -1;
    }
    if (n != sh.N || rlo != sh.rangeLo || chunk > sh.numChunks) {
        std::cerr << "Error: checkpoint file '" << sh.ckptFile << "' does not match current run parameters.\n";
        return -1;
    }
    if (chunk != sh.numChunks && (chunk % BATCH_CHUNKS) != 0) {
        std::cerr << "Error: checkpoint chunk offset is unaligned.\n";
        return -1;
    }
    sh.nextChunk.store(chunk);
    sh.chunksDone.store(chunk);
    sh.committedBatch = (chunk == sh.numChunks) ? sh.batches.size() : (chunk / BATCH_CHUNKS);
    sh.lastSavedBatch = sh.committedBatch;
    for (size_t i = 0; i < sh.committedBatch; ++i) sh.batches[i].done = true;
    sh.committedPrimes = pi;
    sh.committedRecP = recP;
    sh.committedRecN = recN;
    sh.committedFb = fb;
    if (recP > sh.recordP) {
        sh.recordP = recP;
        sh.recordN = recN;
    }
    sh.primeCount.store(pi);
    sh.fallbackCount.store(fb);
    return chunk > 0 ? 1 : 0;
}

static inline int popcnt64(u64 x) {
    x -= (x >> 1) & 0x5555555555555555ULL;
    x = (x & 0x3333333333333333ULL) + ((x >> 2) & 0x3333333333333333ULL);
    x = (x + (x >> 4)) & 0x0F0F0F0F0F0F0F0FULL;
    return static_cast<int>((x * 0x0101010101010101ULL) >> 56);
}

#if defined(GB_X86_SIMD) && (defined(__GNUC__) || defined(__clang__))
GB_TARGET("popcnt")
static u64 countBitsPopcnt(const u64* w, u64 a, u64 b) {
    if (a >= b) return 0;
    u64 wa = a >> 6, wb = (b - 1) >> 6;
    u64 ma = ~0ULL << (a & 63);
    u64 mb = ~0ULL >> (63 - ((b - 1) & 63));
    if (wa == wb) return static_cast<u64>(__builtin_popcountll(w[wa] & ma & mb));
    u64 c = static_cast<u64>(__builtin_popcountll(w[wa] & ma) + __builtin_popcountll(w[wb] & mb));
    for (u64 i = wa + 1; i < wb; ++i) c += static_cast<u64>(__builtin_popcountll(w[i]));
    return c;
}
#endif

static u64 countBits(const u64* w, u64 a, u64 b, bool useHwPopcnt) {
#if defined(GB_X86_SIMD) && (defined(__GNUC__) || defined(__clang__))
    if (useHwPopcnt) return countBitsPopcnt(w, a, b);
#else
    (void)useHwPopcnt;
#endif
    if (a >= b) return 0;
    u64 wa = a >> 6, wb = (b - 1) >> 6;
    u64 ma = ~0ULL << (a & 63);
    u64 mb = ~0ULL >> (63 - ((b - 1) & 63));
    if (wa == wb) return static_cast<u64>(popcnt64(w[wa] & ma & mb));
    u64 c = static_cast<u64>(popcnt64(w[wa] & ma) + popcnt64(w[wb] & mb));
    for (u64 i = wa + 1; i < wb; ++i) c += static_cast<u64>(popcnt64(w[i]));
    return c;
}

static void makeBytePattern(const std::vector<u32>& primes, u32 lo, u32 hi,
                            std::vector<uint8_t>& pat, u32& L) {
    L = 1;
    for (u32 p : primes) if (p > lo && p <= hi) L *= p;
    const u32 totalBytes = L + 64;
    const u32 totalBits = totalBytes * 8;
    pat.assign(totalBytes, 0xFF);
    for (u32 p : primes) {
        if (p <= lo || p > hi) continue;
        for (u32 j = (p - 1) / 2; j < totalBits; j += p)
            pat[j >> 3] &= static_cast<uint8_t>(~(1u << (j & 7)));
    }
}

static void buildPattern(Shared& sh) {
    static const u32 bounds[6] = {2, 13, 23, 31, 41, PRESIEVE_MAX};
    for (int i = 0; i < 5; ++i)
        makeBytePattern(sh.basePrimes, bounds[i], bounds[i + 1], sh.pat[i], sh.patLen[i]);
    while (sh.firstSieveIdx < sh.basePrimes.size() &&
           sh.basePrimes[sh.firstSieveIdx] <= PRESIEVE_MAX) ++sh.firstSieveIdx;
}

static inline int ctz64(u64 x) {
#if defined(__GNUC__) || defined(__clang__)
    return __builtin_ctzll(x);
#else
    int n = 0; while (!(x & 1)) { x >>= 1; ++n; } return n;
#endif
}

struct PresieveCursors {
    const uint8_t* P0; const uint8_t* P1; const uint8_t* P2; const uint8_t* P3; const uint8_t* P4;
    u32 L0, L1, L2, L3, L4;
    u32 o0, o1, o2, o3, o4;
};

// ---------------------------------------------------------------------------
// Pre-sieve & Pass-A SIMD / Scalar kernels
// ---------------------------------------------------------------------------
static void presieveScalar(uint8_t* Bb, u32 b0, u32 b1, PresieveCursors& pc) {
    u32 o0 = pc.o0, o1 = pc.o1, o2 = pc.o2, o3 = pc.o3, o4 = pc.o4;
    for (u32 b = b0; b < b1; b += 8) {
        u64 a0, a1, a2, a3, a4;
        std::memcpy(&a0, pc.P0 + o0, 8);
        std::memcpy(&a1, pc.P1 + o1, 8);
        std::memcpy(&a2, pc.P2 + o2, 8);
        std::memcpy(&a3, pc.P3 + o3, 8);
        std::memcpy(&a4, pc.P4 + o4, 8);
        u64 v = a0 & a1 & a2 & a3 & a4;
        std::memcpy(Bb + b, &v, 8);
        o0 += 8; if (o0 >= pc.L0) o0 -= pc.L0;
        o1 += 8; if (o1 >= pc.L1) o1 -= pc.L1;
        o2 += 8; if (o2 >= pc.L2) o2 -= pc.L2;
        o3 += 8; if (o3 >= pc.L3) o3 -= pc.L3;
        o4 += 8; if (o4 >= pc.L4) o4 -= pc.L4;
    }
    pc.o0 = o0; pc.o1 = o1; pc.o2 = o2; pc.o3 = o3; pc.o4 = o4;
}

static void runPassAScalar(u64* C, const u64* B, u64 b0, u64 len, const u32* offs, size_t K) {
    std::fill(C, C + len, 0ULL);
    for (size_t j = 0; j < K; ++j) {
        const u32 off = offs[j];
        const u64* src = B + (off >> 6) + b0;
        const unsigned s = off & 63;
        if (s == 0) {
            for (u64 w = 0; w < len; ++w) C[w] |= src[w];
        } else {
            const unsigned r = 64 - s;
            for (u64 w = 0; w < len; ++w) C[w] |= (src[w] >> s) | (src[w + 1] << r);
        }
    }
}

#if defined(GB_X86_SIMD)
GB_TARGET("sse2")
static void presieveSSE2(uint8_t* Bb, u32 b0, u32 b1, PresieveCursors& pc) {
    u32 o0 = pc.o0, o1 = pc.o1, o2 = pc.o2, o3 = pc.o3, o4 = pc.o4;
    for (u32 b = b0; b < b1; b += 16) {
        __m128i v01 = _mm_and_si128(
            _mm_loadu_si128(reinterpret_cast<const __m128i*>(pc.P0 + o0)),
            _mm_loadu_si128(reinterpret_cast<const __m128i*>(pc.P1 + o1)));
        __m128i v23 = _mm_and_si128(
            _mm_loadu_si128(reinterpret_cast<const __m128i*>(pc.P2 + o2)),
            _mm_loadu_si128(reinterpret_cast<const __m128i*>(pc.P3 + o3)));
        __m128i v = _mm_and_si128(
            _mm_and_si128(v01, v23),
            _mm_loadu_si128(reinterpret_cast<const __m128i*>(pc.P4 + o4)));
        _mm_storeu_si128(reinterpret_cast<__m128i*>(Bb + b), v);
        o0 += 16; if (o0 >= pc.L0) o0 -= pc.L0;
        o1 += 16; if (o1 >= pc.L1) o1 -= pc.L1;
        o2 += 16; if (o2 >= pc.L2) o2 -= pc.L2;
        o3 += 16; if (o3 >= pc.L3) o3 -= pc.L3;
        o4 += 16; if (o4 >= pc.L4) o4 -= pc.L4;
    }
    pc.o0 = o0; pc.o1 = o1; pc.o2 = o2; pc.o3 = o3; pc.o4 = o4;
}

GB_TARGET("sse2")
static void runPassASSE2(u64* C, const u64* B, u64 b0, u64 len, const u32* offs, size_t K) {
    std::fill(C, C + len, 0ULL);
    for (size_t j = 0; j < K; ++j) {
        const u32 off = offs[j];
        const u64* src = B + (off >> 6) + b0;
        const unsigned s = off & 63;
        u64 w = 0;
        if (s == 0) {
            for (; w + 2 <= len; w += 2) {
                __m128i c = _mm_loadu_si128(reinterpret_cast<const __m128i*>(C + w));
                __m128i a = _mm_loadu_si128(reinterpret_cast<const __m128i*>(src + w));
                _mm_storeu_si128(reinterpret_cast<__m128i*>(C + w), _mm_or_si128(c, a));
            }
            for (; w < len; ++w) C[w] |= src[w];
        } else {
            const __m128i sr = _mm_cvtsi32_si128(static_cast<int>(s));
            const __m128i sl = _mm_cvtsi32_si128(static_cast<int>(64 - s));
            for (; w + 2 <= len; w += 2) {
                __m128i c  = _mm_loadu_si128(reinterpret_cast<const __m128i*>(C + w));
                __m128i a0 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(src + w));
                __m128i a1 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(src + w + 1));
                __m128i v  = _mm_or_si128(_mm_srl_epi64(a0, sr), _mm_sll_epi64(a1, sl));
                _mm_storeu_si128(reinterpret_cast<__m128i*>(C + w), _mm_or_si128(c, v));
            }
            const unsigned r = 64 - s;
            for (; w < len; ++w) C[w] |= (src[w] >> s) | (src[w + 1] << r);
        }
    }
}

#  if !defined(FORCE_SSE2)
GB_TARGET("avx2")
static void presieveAVX2(uint8_t* Bb, u32 b0, u32 b1, PresieveCursors& pc) {
    u32 o0 = pc.o0, o1 = pc.o1, o2 = pc.o2, o3 = pc.o3, o4 = pc.o4;
    for (u32 b = b0; b < b1; b += 32) {
        __m256i v01 = _mm256_and_si256(
            _mm256_loadu_si256(reinterpret_cast<const __m256i*>(pc.P0 + o0)),
            _mm256_loadu_si256(reinterpret_cast<const __m256i*>(pc.P1 + o1)));
        __m256i v23 = _mm256_and_si256(
            _mm256_loadu_si256(reinterpret_cast<const __m256i*>(pc.P2 + o2)),
            _mm256_loadu_si256(reinterpret_cast<const __m256i*>(pc.P3 + o3)));
        __m256i v = _mm256_and_si256(
            _mm256_and_si256(v01, v23),
            _mm256_loadu_si256(reinterpret_cast<const __m256i*>(pc.P4 + o4)));
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(Bb + b), v);
        o0 += 32; if (o0 >= pc.L0) o0 -= pc.L0;
        o1 += 32; if (o1 >= pc.L1) o1 -= pc.L1;
        o2 += 32; if (o2 >= pc.L2) o2 -= pc.L2;
        o3 += 32; if (o3 >= pc.L3) o3 -= pc.L3;
        o4 += 32; if (o4 >= pc.L4) o4 -= pc.L4;
    }
    pc.o0 = o0; pc.o1 = o1; pc.o2 = o2; pc.o3 = o3; pc.o4 = o4;
}

GB_TARGET("avx2")
static void runPassAAVX2(u64* C, const u64* B, u64 b0, u64 len, const u32* offs, size_t K) {
    size_t j = 0;
    for (; j + 4 <= K; j += 4) {
        const u32* offs4 = offs + j;
        const bool firstGroup = (j == 0);
        const u64* s0 = B + (offs4[0] >> 6) + b0; const unsigned sh0 = offs4[0] & 63;
        const u64* s1 = B + (offs4[1] >> 6) + b0; const unsigned sh1 = offs4[1] & 63;
        const u64* s2 = B + (offs4[2] >> 6) + b0; const unsigned sh2 = offs4[2] & 63;
        const u64* s3 = B + (offs4[3] >> 6) + b0; const unsigned sh3 = offs4[3] & 63;
        const __m128i sr0 = _mm_cvtsi32_si128(static_cast<int>(sh0));
        const __m128i sl0 = _mm_cvtsi32_si128(static_cast<int>(64 - sh0));
        const __m128i sr1 = _mm_cvtsi32_si128(static_cast<int>(sh1));
        const __m128i sl1 = _mm_cvtsi32_si128(static_cast<int>(64 - sh1));
        const __m128i sr2 = _mm_cvtsi32_si128(static_cast<int>(sh2));
        const __m128i sl2 = _mm_cvtsi32_si128(static_cast<int>(64 - sh2));
        const __m128i sr3 = _mm_cvtsi32_si128(static_cast<int>(sh3));
        const __m128i sl3 = _mm_cvtsi32_si128(static_cast<int>(64 - sh3));
        u64 w = 0;
        for (; w + 4 <= len; w += 4) {
#define GB_LOAD_SHIFTED_256(srcPtr, srReg, slReg, shAmt)                                      \
    ((shAmt) == 0 ? _mm256_loadu_si256(reinterpret_cast<const __m256i*>(srcPtr))            \
                  : _mm256_or_si256(                                                           \
                        _mm256_srl_epi64(                                                      \
                            _mm256_loadu_si256(reinterpret_cast<const __m256i*>(srcPtr)),      \
                            (srReg)),                                                          \
                        _mm256_sll_epi64(                                                      \
                            _mm256_loadu_si256(reinterpret_cast<const __m256i*>((srcPtr) + 1)), \
                            (slReg))))
            __m256i v0 = GB_LOAD_SHIFTED_256(s0 + w, sr0, sl0, sh0);
            __m256i v1 = GB_LOAD_SHIFTED_256(s1 + w, sr1, sl1, sh1);
            __m256i v2 = GB_LOAD_SHIFTED_256(s2 + w, sr2, sl2, sh2);
            __m256i v3 = GB_LOAD_SHIFTED_256(s3 + w, sr3, sl3, sh3);
#undef GB_LOAD_SHIFTED_256
            __m256i v  = _mm256_or_si256(_mm256_or_si256(v0, v1), _mm256_or_si256(v2, v3));
            if (!firstGroup) {
                v = _mm256_or_si256(v, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(C + w)));
            }
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(C + w), v);
        }
        for (; w < len; ++w) {
            u64 v = (sh0 ? (s0[w] >> sh0) | (s0[w + 1] << (64 - sh0)) : s0[w])
                  | (sh1 ? (s1[w] >> sh1) | (s1[w + 1] << (64 - sh1)) : s1[w])
                  | (sh2 ? (s2[w] >> sh2) | (s2[w + 1] << (64 - sh2)) : s2[w])
                  | (sh3 ? (s3[w] >> sh3) | (s3[w + 1] << (64 - sh3)) : s3[w]);
            C[w] = firstGroup ? v : (C[w] | v);
        }
    }
    if (j == 0) std::fill(C, C + len, 0ULL);
    for (; j < K; ++j) {
        const u32 off = offs[j];
        const u64* src = B + (off >> 6) + b0;
        const unsigned s = off & 63;
        u64 w = 0;
        if (s == 0) {
            for (; w + 4 <= len; w += 4) {
                __m256i c = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(C + w));
                __m256i a = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(src + w));
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(C + w), _mm256_or_si256(c, a));
            }
            for (; w < len; ++w) C[w] |= src[w];
        } else {
            const __m128i sr = _mm_cvtsi32_si128(static_cast<int>(s));
            const __m128i sl = _mm_cvtsi32_si128(static_cast<int>(64 - s));
            for (; w + 4 <= len; w += 4) {
                __m256i c  = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(C + w));
                __m256i a0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(src + w));
                __m256i a1 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(src + w + 1));
                __m256i v  = _mm256_or_si256(_mm256_srl_epi64(a0, sr), _mm256_sll_epi64(a1, sl));
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(C + w), _mm256_or_si256(c, v));
            }
            const unsigned r = 64 - s;
            for (; w < len; ++w) C[w] |= (src[w] >> s) | (src[w + 1] << r);
        }
    }
}
#  endif  // !FORCE_SSE2
#endif  // GB_X86_SIMD

static inline u64 extract64(const u64* w, u64 bit) {
    u64 i = bit >> 6, s = bit & 63;
    return s ? (w[i] >> s) | (w[i + 1] << (64 - s)) : w[i];
}

static u64 fullCheck(u64 n) {
    for (u64 p = 3; p <= n / 2; p += 2)
        if (isPrimeMR(p) && isPrimeMR(n - p)) return p;
    return 0;
}

static void recordBatchDone(Shared& sh, u64 batchId, u64 primes, u64 recP, u64 recN, u64 fb) {
    gb::LockGuard lk(sh.ckptMutex);
    if (batchId < sh.batches.size()) {
        BatchResult& br = sh.batches[batchId];
        br.done = true;
        br.primes = primes;
        br.recP = recP;
        br.recN = recN;
        br.fb = fb;
    }
    while (sh.committedBatch < sh.batches.size() && sh.batches[sh.committedBatch].done) {
        const BatchResult& br = sh.batches[sh.committedBatch];
        sh.committedPrimes += br.primes;
        sh.committedFb += br.fb;
        if (br.recP > sh.committedRecP) {
            sh.committedRecP = br.recP;
            sh.committedRecN = br.recN;
        }
        ++sh.committedBatch;
    }
    if (!sh.ckptFile.empty() && sh.committedBatch > sh.lastSavedBatch) {
        auto now = std::chrono::steady_clock::now();
        if (sh.committedBatch == sh.batches.size() ||
            std::chrono::duration_cast<std::chrono::milliseconds>(now - sh.lastSaveTime).count() >= 100) {
            u64 safeChunk = std::min(sh.numChunks, sh.committedBatch * BATCH_CHUNKS);
            if (writeCheckpointLocked(sh, safeChunk, sh.committedRecP, sh.committedRecN,
                                      sh.committedPrimes, sh.committedFb)) {
                sh.lastSavedBatch = sh.committedBatch;
                sh.lastSaveTime = now;
            }
        }
    }
}

static void worker(void* arg) {
    Shared* sh = static_cast<Shared*>(arg);
    const u64 windowBits = (SEG_EVENS + PMAX) + 128;
    std::vector<u64> bits(windowBits / 64 + 8);
    std::vector<u64> cov(COV_BLOCK);

    size_t medEnd = sh->firstSieveIdx;
    while (medEnd < sh->basePrimes.size() && sh->basePrimes[medEnd] < SIEVE_BLOCK) ++medEnd;
    const size_t nMed = medEnd - sh->firstSieveIdx;

    struct LargeHit { u32 localBit; };
    std::vector<u32> nextIdx(nMed + 1), primeStep(nMed + 1), overlapIdx(nMed + 1);
    std::vector<LargeHit> buckets[BATCH_CHUNKS];

    for (;;) {
        if (sh->failed.load(std::memory_order_relaxed)) return;
        const u64 cStart = sh->nextChunk.fetch_add(BATCH_CHUNKS);
        if (cStart >= sh->numChunks) break;
        const u64 cEnd = std::min(cStart + BATCH_CHUNKS, sh->numChunks);
        const u64 nBatchChunks = cEnd - cStart;
        const u64 batchId = cStart / BATCH_CHUNKS;

        const u64 lo0 = sh->start + cStart * 2 * SEG_EVENS;
        const u64 W0 = lo0 - PMAX;
        const u64 hiBatch = (cEnd * 2 * SEG_EVENS <= sh->N + 2 - sh->start)
                          ? (sh->start + cEnd * 2 * SEG_EVENS) : (sh->N + 2);
        const u64 totalBatchBits = (hiBatch - W0) / 2;

        size_t nMedActive = 0;
        for (size_t k = sh->firstSieveIdx; k < medEnd; ++k) {
            const u64 p = sh->basePrimes[k];
            if (p * p >= hiBatch) break;
            u64 m = ((W0 + p) / p) * p;
            if (m < p * p) m = p * p;
            if ((m & 1) == 0) m += p;
            nextIdx[nMedActive] = static_cast<u32>((m - W0 - 1) / 2);
            primeStep[nMedActive] = static_cast<u32>(p);
            ++nMedActive;
        }
        for (u64 b = 0; b < nBatchChunks; ++b) buckets[b].clear();
        const u64 overlapBits = PMAX / 2;
        for (size_t k = medEnd; k < sh->basePrimes.size(); ++k) {
            const u64 p = sh->basePrimes[k];
            if (p * p >= hiBatch) break;
            u64 m = ((W0 + p) / p) * p;
            if (m < p * p) m = p * p;
            if ((m & 1) == 0) m += p;
            for (u64 idx = (m - W0 - 1) / 2; idx < totalBatchBits; idx += p) {
                u64 b = idx >> 22;
                u64 rem = idx & (SEG_EVENS - 1);
                if (b < nBatchChunks)
                    buckets[b].push_back(LargeHit{static_cast<u32>(rem)});
                if (rem < overlapBits && b > 0 && b - 1 < nBatchChunks)
                    buckets[b - 1].push_back(LargeHit{static_cast<u32>(rem + SEG_EVENS)});
            }
        }

        u64 sieveNs = 0, checkNs = 0, batchPrimes = 0, batchRecP = 0, batchRecN = 0, batchFb = 0;

        for (u64 c = cStart; c < cEnd; ++c) {
            if (sh->failed.load(std::memory_order_relaxed)) return;

            const u64 lo = sh->start + c * 2 * SEG_EVENS;
            const u64 hi = std::min(lo + 2 * SEG_EVENS, sh->N + 2);
            const u64 W = lo - PMAX;
            const u64 nbits = (hi - W) / 2;

            auto tS = std::chrono::steady_clock::now();
            u64* Bw = bits.data();
            uint8_t* Bb = reinterpret_cast<uint8_t*>(Bw);
            const u32 nb32 = static_cast<u32>(nbits);
            const u32 totalBytes = static_cast<u32>(((nbits + 255) / 256) * 32);
            const u32 stride = static_cast<u32>(SEG_EVENS);
            const u64 startByte = W >> 4;
            PresieveCursors pc{
                sh->pat[0].data(), sh->pat[1].data(), sh->pat[2].data(), sh->pat[3].data(), sh->pat[4].data(),
                sh->patLen[0], sh->patLen[1], sh->patLen[2], sh->patLen[3], sh->patLen[4],
                static_cast<u32>(startByte % sh->patLen[0]),
                static_cast<u32>(startByte % sh->patLen[1]),
                static_cast<u32>(startByte % sh->patLen[2]),
                static_cast<u32>(startByte % sh->patLen[3]),
                static_cast<u32>(startByte % sh->patLen[4])
            };
            static const uint8_t CLR[8] = {0xFE, 0xFD, 0xFB, 0xF7, 0xEF, 0xDF, 0xBF, 0x7F};

            for (u32 blk = 0; blk < totalBytes * 8; blk += SIEVE_BLOCK) {
                const u32 b0 = blk >> 3;
                const u32 b1 = std::min<u32>(totalBytes, (blk + SIEVE_BLOCK) >> 3);
                switch (sh->simd) {
#if defined(GB_X86_SIMD) && !defined(FORCE_SSE2)
                    case SimdMode::AVX2:
                        presieveAVX2(Bb, b0, b1, pc);
                        break;
#endif
#if defined(GB_X86_SIMD)
                    case SimdMode::SSE2:
                        presieveSSE2(Bb, b0, b1, pc);
                        break;
#endif
                    default:
                        presieveScalar(Bb, b0, b1, pc);
                        break;
                }
                const u32 end = std::min<u32>(nb32, blk + SIEVE_BLOCK);
                if (end >= stride && blk < stride) {
                    for (size_t k = 0; k < nMedActive; ++k) {
                        u32 i = nextIdx[k];
                        const u32 step = primeStep[k];
                        for (; i < stride; i += step) Bb[i >> 3] &= CLR[i & 7];
                        overlapIdx[k] = i - stride;
                        for (; i < end; i += step) Bb[i >> 3] &= CLR[i & 7];
                        nextIdx[k] = i;
                    }
                } else {
                    for (size_t k = 0; k < nMedActive; ++k) {
                        u32 i = nextIdx[k];
                        const u32 step = primeStep[k];
                        const u32 step8 = step << 3;
                        if (i + step8 <= end) {
                            u32 b = i >> 3;
                            const u32 r = i & 7;
                            const u32 r1 = r + step, r2 = r1 + step, r3 = r2 + step, r4 = r3 + step,
                                      r5 = r4 + step, r6 = r5 + step, r7 = r6 + step;
                            const u32 d1 = r1 >> 3, d2 = r2 >> 3, d3 = r3 >> 3, d4 = r4 >> 3,
                                      d5 = r5 >> 3, d6 = r6 >> 3, d7 = r7 >> 3;
                            const uint8_t m0 = CLR[r],      m1 = CLR[r1 & 7], m2 = CLR[r2 & 7], m3 = CLR[r3 & 7],
                                          m4 = CLR[r4 & 7], m5 = CLR[r5 & 7], m6 = CLR[r6 & 7], m7 = CLR[r7 & 7];
                            const u32 bEnd = (end - r - step8) >> 3;
                            for (; b <= bEnd; b += step) {
                                Bb[b]      &= m0;
                                Bb[b + d1] &= m1;
                                Bb[b + d2] &= m2;
                                Bb[b + d3] &= m3;
                                Bb[b + d4] &= m4;
                                Bb[b + d5] &= m5;
                                Bb[b + d6] &= m6;
                                Bb[b + d7] &= m7;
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
                if (h.localBit < nb32)
                    Bb[h.localBit >> 3] &= CLR[h.localBit & 7];
            }
            auto tC = std::chrono::steady_clock::now();
            sieveNs += static_cast<u64>(std::chrono::duration_cast<std::chrono::nanoseconds>(tC - tS).count());

            const u64 primeStartEven = std::max(lo, sh->rangeLo);
            const u64 primeEndEven = std::min(hi, sh->N + 1);
            if (primeStartEven < primeEndEven) {
                batchPrimes += countBits(Bw, (primeStartEven - W) / 2, (primeEndEven - W) / 2, sh->hasPopcnt);
            }

            const u64* B = bits.data();
            const u64 nEven = (hi - lo) / 2;
            const u64 nCov = (nEven + 63) / 64;
            const size_t K = std::min(sh->densePrimes, sh->smallPrimes.size());
            const u32* offs = sh->smallOff.data();
            for (u64 b0 = 0; b0 < nCov; b0 += COV_BLOCK) {
                const u64 b1 = std::min(nCov, b0 + COV_BLOCK);
                u64* C = cov.data();
                const u64 len = b1 - b0;
                switch (sh->simd) {
#if defined(GB_X86_SIMD) && !defined(FORCE_SSE2)
                    case SimdMode::AVX2:
                        runPassAAVX2(C, B, b0, len, offs, K);
                        break;
#endif
#if defined(GB_X86_SIMD)
                    case SimdMode::SSE2:
                        runPassASSE2(C, B, b0, len, offs, K);
                        break;
#endif
                    default:
                        runPassAScalar(C, B, b0, len, offs, K);
                        break;
                }

                for (u64 w = 0; w < len; ++w) {
                    const u64 E = lo + 128 * (b0 + w);
                    const u64 count = std::min<u64>(64, (hi - E) / 2);
                    const u64 want = (count == 64) ? ~0ULL : ((1ULL << count) - 1);
                    u64 found = C[w];
                    if ((found & want) == want) continue;
                    u64 lastP = 0;
                    const u32 wbase = static_cast<u32>(64 * (b0 + w));
                    const size_t nsp = sh->smallPrimes.size();
                    for (size_t j = K; j < nsp; ++j) {
                        found |= extract64(B, wbase + offs[j]);
                        if ((found & want) == want) { lastP = sh->smallPrimes[j]; break; }
                    }
                    if ((found & want) != want) {
                        u64 miss = ~found & want;
                        while (miss) {
                            int k = ctz64(miss);
                            miss &= miss - 1;
                            u64 n = E + 2 * static_cast<u64>(k);
                            if (n < sh->rangeLo) continue;
                            sh->fallbackCount.fetch_add(1);
                            ++batchFb;
                            u64 p = fullCheck(n);
                            if (!p) {
                                sh->failed = true;
                                sh->counterexample = n;
                                return;
                            }
                            if (p > batchRecP) { batchRecP = p; batchRecN = n; }
                        }
                    } else if (lastP > batchRecP) {
                        for (u64 k = 0; k < count; ++k) {
                            u64 n = E + 2 * k;
                            if (n < sh->rangeLo) continue;
                            u64 best = 0;
                            for (u32 q : sh->smallPrimes) {
                                u64 bb = (n - q - W - 1) / 2;
                                if ((B[bb >> 6] >> (bb & 63)) & 1) { best = q; break; }
                            }
                            if (best == lastP) { batchRecP = lastP; batchRecN = n; break; }
                        }
                    }
                }
            }
            checkNs += static_cast<u64>(std::chrono::duration_cast<std::chrono::nanoseconds>(
                                            std::chrono::steady_clock::now() - tC).count());
            sh->chunksDone.fetch_add(1);
        }

        sh->sieveNs.fetch_add(sieveNs);
        sh->checkNs.fetch_add(checkNs);
        sh->primeCount.fetch_add(batchPrimes);
        {
            gb::LockGuard lk(sh->recordMutex);
            if (batchRecP > sh->recordP) {
                sh->recordP = batchRecP;
                sh->recordN = batchRecN;
            }
        }
        recordBatchDone(*sh, batchId, batchPrimes, batchRecP, batchRecN, batchFb);
    }
}

static u64 parseNum(const char* s) {
    bool sci = false;
    for (const char* p = s; *p; ++p)
        if (*p == 'e' || *p == 'E' || *p == '.') { sci = true; break; }
    if (!sci) return static_cast<u64>(std::strtoull(s, nullptr, 10));
    double d = std::strtod(s, nullptr);
    return static_cast<u64>(std::llround(d));
}

int main(int argc, char** argv) {
    using Clock = std::chrono::steady_clock;

    SimdMode hwSimd = detectSimd();
    SimdMode reqSimd = hwSimd;
    bool simdOverridden = false;
    bool rangeMode = false;
    std::vector<const char*> posArgs;

    for (int i = 1; i < argc; ++i) {
        if (std::strcmp(argv[i], "--self-test-mr") == 0) {
            return runSelfTestMR();
        } else if (std::strcmp(argv[i], "--range") == 0) {
            rangeMode = true;
        } else if (std::strcmp(argv[i], "--simd") == 0 && i + 1 < argc) {
            const char* m = argv[++i];
            simdOverridden = true;
            if (std::strcmp(m, "avx2") == 0) reqSimd = SimdMode::AVX2;
            else if (std::strcmp(m, "sse2") == 0) reqSimd = SimdMode::SSE2;
            else if (std::strcmp(m, "scalar") == 0) reqSimd = SimdMode::SCALAR;
            else {
                std::cerr << "Unknown --simd mode: " << m << " (use avx2, sse2, scalar)\n";
                return 2;
            }
        } else {
            posArgs.push_back(argv[i]);
        }
    }

    if (static_cast<int>(reqSimd) > static_cast<int>(hwSimd)) {
        if (simdOverridden) {
            std::cerr << "Requested SIMD mode '" << simdModeName(reqSimd)
                      << "' not supported; falling back to '" << simdModeName(hwSimd) << "'\n";
        }
        reqSimd = hwSimd;
    }

    u64 rangeLo = 4;
    u64 N = 1000000000ULL;
    unsigned T = gb::hardwareThreads();
    Shared sh;
    sh.rangeMode = rangeMode;
    sh.simd = reqSimd;
    sh.hasPopcnt = (reqSimd != SimdMode::SCALAR) && detectPopcnt();

    size_t idx = 0;
    if (rangeMode) {
        if (posArgs.size() < 2) {
            std::cerr << "Usage: goldbach --range LO HI [threads] [checkpoint_file]\n";
            return 2;
        }
        rangeLo = parseNum(posArgs[0]);
        N = parseNum(posArgs[1]);
        idx = 2;
    } else if (!posArgs.empty()) {
        N = parseNum(posArgs[0]);
        idx = 1;
    }
    if (idx < posArgs.size()) {
        T = static_cast<unsigned>(std::atoi(posArgs[idx++]));
    }
    if (idx < posArgs.size()) {
        if (std::isdigit(static_cast<unsigned char>(posArgs[idx][0]))) {
            sh.densePrimes = std::min<size_t>(MAX_DENSE, static_cast<size_t>(std::atoi(posArgs[idx++])));
        } else {
            sh.ckptFile = posArgs[idx++];
        }
    }
    if (idx < posArgs.size()) {
        sh.ckptFile = posArgs[idx++];
    }

    if (T == 0) T = 1;
    if (rangeLo < 4) rangeLo = 4;
    if (rangeLo & 1) ++rangeLo;
    if (N & 1) --N;
    if (N > MAX_SUPPORTED_N) {
        std::cerr << "Error: N exceeds maximum supported bound (" << MAX_SUPPORTED_N << ")\n";
        return 2;
    }
    if (N < rangeLo) {
        std::cout << "Nothing to verify.\n";
        return 0;
    }

    // For short --range slices where recordP < 523 is not yet guaranteed, run Pass B directly.
    if (rangeMode && (N - rangeLo) < 4 * SEG_EVENS) {
        sh.densePrimes = 0;
    }

    auto t0 = Clock::now();
    sh.N = N;
    sh.rangeLo = rangeLo;

    std::vector<u32> directPrimes;
    if (rangeLo < DIRECT_LIMIT) {
        const u64 directEnd = std::min(N + 2, DIRECT_LIMIT);
        std::vector<uint8_t> isP;
        directPrimes = simpleSieve(directEnd, &isP);
        for (u64 n = rangeLo; n < directEnd; n += 2) {
            bool ok = false;
            for (u32 p : directPrimes) {
                if (p > n / 2) break;
                if (isP[n - p]) {
                    ok = true;
                    if (p > sh.recordP) { sh.recordP = p; sh.recordN = n; }
                    break;
                }
            }
            if (!ok) {
                std::cout << "COUNTEREXAMPLE FOUND: " << n << "\n";
                return 1;
            }
        }
    }

    if (N >= DIRECT_LIMIT) {
        u64 segStart = (rangeLo > DIRECT_LIMIT) ? (rangeLo & ~15ULL) : DIRECT_LIMIT;
        if (segStart < DIRECT_LIMIT) segStart = DIRECT_LIMIT;
        u64 sq = isqrt64(N + 2) + 1;
        for (u32 p : simpleSieve(sq)) if (p > 2) sh.basePrimes.push_back(p);
        for (u32 p : simpleSieve(PMAX)) if (p > 2) sh.smallPrimes.push_back(p);
        for (u32 p : sh.smallPrimes) sh.smallOff.push_back(static_cast<u32>((PMAX - p - 1) / 2));
        buildPattern(sh);
        sh.start = segStart;
        sh.numChunks = ((N + 2 - sh.start) / 2 + SEG_EVENS - 1) / SEG_EVENS;
        const size_t nBatches = static_cast<size_t>((sh.numChunks + BATCH_CHUNKS - 1) / BATCH_CHUNKS);
        sh.batches.assign(nBatches, BatchResult{});
        sh.lastSaveTime = Clock::now();

        int ck = loadCheckpoint(sh);
        if (ck < 0) return 3;
        if (ck > 0) {
            std::cout << "Resumed from checkpoint '" << sh.ckptFile << "' at chunk "
                      << sh.chunksDone.load() << " / " << sh.numChunks << " ("
                      << std::fixed << std::setprecision(1)
                      << (100.0 * static_cast<double>(sh.chunksDone.load()) / static_cast<double>(sh.numChunks))
                      << "%)\n";
        }

        std::vector<gb::Thread> pool;
        pool.reserve(T);
        for (unsigned i = 0; i < T; ++i) pool.emplace_back(worker, static_cast<void*>(&sh));

        unsigned ticks = 0;
        while (sh.chunksDone.load() < sh.numChunks && !sh.failed.load()) {
            gb::sleepMs(10);
            if (++ticks % 50) continue;
            double el = std::chrono::duration<double>(Clock::now() - t0).count();
            u64 done = sh.chunksDone.load();
            double frac = static_cast<double>(done) / static_cast<double>(sh.numChunks);
            std::cerr << "\r  " << std::fixed << std::setprecision(1) << std::setw(5)
                      << (100.0 * frac) << "%  " << el << "s elapsed" << std::flush;
        }
        for (auto& th : pool) th.join();
        if (!sh.failed.load() && !sh.ckptFile.empty()) {
            gb::LockGuard lk(sh.ckptMutex);
            writeCheckpointLocked(sh, sh.numChunks, sh.recordP, sh.recordN,
                                  sh.primeCount.load(), sh.fallbackCount.load());
        }
        std::cerr << "\r                                   \r" << std::flush;
    }

    double secs = std::chrono::duration<double>(Clock::now() - t0).count();
    if (sh.failed) {
        std::cout << "COUNTEREXAMPLE FOUND: " << sh.counterexample.load() << "\n";
        return 1;
    }

    u64 piN = sh.primeCount.load();
    for (u32 p : directPrimes) {
        if (p <= N && (!rangeMode || p >= rangeLo)) ++piN;
    }
    u64 evensTested = (N - rangeLo) / 2 + 1;
    std::cout << "Goldbach verified for all even n in [" << rangeLo << ", " << N << "]\n";
    std::cout << "  simd              : " << simdModeName(sh.simd) << "\n";
    std::cout << "  threads           : " << T << "\n";
    std::cout << std::fixed << std::setprecision(3)
              << "  time              : " << secs << " s\n";
    std::cout << std::fixed << std::setprecision(1)
              << "  throughput        : " << (secs > 0.0 ? static_cast<double>(evensTested) / secs / 1e6 : 0.0)
              << " M evens/s\n";
    std::cout << "  largest min p     : " << sh.recordP << "  (n = " << sh.recordN
              << " = " << sh.recordP << " + " << (sh.recordN - sh.recordP) << ")\n";
    std::cout << "  fallback checks   : " << sh.fallbackCount.load() << "\n";
    double s = static_cast<double>(sh.sieveNs.load()) / 1e9;
    double c = static_cast<double>(sh.checkNs.load()) / 1e9;
    if (s + c > 0.0) {
        std::cout << std::fixed << std::setprecision(2)
                  << "  CPU split         : sieve " << s << " s ("
                  << std::setprecision(0) << (100.0 * s / (s + c)) << "%), check "
                  << std::setprecision(2) << c << " s ("
                  << std::setprecision(0) << (100.0 * c / (s + c)) << "%)\n";
    }
    if (!rangeMode) {
        std::cout << "  pi(N)             : " << piN;
        static const struct { u64 n, pi; } known[7] = {
            {1000000ULL, 78498ULL}, {10000000ULL, 664579ULL}, {100000000ULL, 5761455ULL},
            {1000000000ULL, 50847534ULL}, {10000000000ULL, 455052511ULL},
            {100000000000ULL, 4118054813ULL}, {1000000000000ULL, 37607912018ULL}
        };
        for (const auto& k : known) {
            if (k.n == N) {
                std::cout << "  [" << (piN == k.pi ? "OK" : "MISMATCH!") << " vs known " << k.pi << "]";
                if (piN != k.pi) { std::cout << "\n"; return 2; }
            }
        }
        std::cout << "\n";
    } else {
        std::cout << "  primes in range   : " << piN << "\n";
    }
    return 0;
}
