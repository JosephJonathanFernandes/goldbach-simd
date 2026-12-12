// carry_eureka_cubes.cpp - Zero-Carry Gauss Eureka (<=3 Triangular Numbers) & Waring Cubes Mod-8 Law
//
// 1. Zero-Carry Gauss Eureka (pairwise bit-disjoint T_a + T_b + T_c = n, T_m = m(m+1)/2):
//    Unlike squares (10/16 mod 16 obstructed), triangular numbers hit ALL residues mod 8 and mod 16!
//    Exact census up to N = 1,000,000.
//
// 2. Zero-Carry Waring Cubes (pairwise bit-disjoint a^3 + b^3 + c^3 + d^3 = n):
//    Theorem (Mod-8 Cubes Obstruction):
//      Every even cube is == 0 (mod 8) and every odd cube is odd. With zero binary carries,
//      at most ONE cube can be odd (otherwise bit 0 carries). Hence NO integer n == 2, 4, 6 (mod 8)
//      can EVER be written as a zero-carry sum of ANY number of cubes (37.5% obstructed unconditionally!).
//    Exact census up to N = 1,000,000.
//
// Build: g++ -O3 -march=native -std=c++14 -Wall -Wno-format carry_eureka_cubes.cpp -o carry_eureka_cubes
// Usage: carry_eureka_cubes

#define __USE_MINGW_ANSI_STDIO 1
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <vector>

typedef uint32_t u32;

int main() {
    using Clock = std::chrono::steady_clock;
    const u32 N = 1000000U;

    // --- 1. Zero-Carry Gauss Eureka (<= 3 Triangular Numbers) ---
    {
        auto t0 = Clock::now();
        std::vector<u32> tri;
        for (u32 m = 1; m * (m + 1) / 2 <= N; ++m) tri.push_back(m * (m + 1) / 2);

        std::vector<uint8_t> minT(N + 1, 0);
        for (u32 x : tri) minT[x] = 1;

        std::vector<u32> twoT;
        twoT.reserve(350000);
        for (size_t i = 0; i < tri.size(); ++i) {
            u32 a = tri[i];
            for (size_t j = i + 1; j < tri.size(); ++j) {
                u32 b = tri[j];
                if (a + b > N) break;
                if ((a & b) == 0) {
                    u32 s = a | b;
                    if (!minT[s]) { minT[s] = 2; twoT.push_back(s); }
                }
            }
        }
        for (u32 ab : twoT) {
            for (u32 c : tri) {
                if (ab + c > N) break;
                if ((ab & c) == 0) {
                    u32 s = ab | c;
                    if (!minT[s]) minT[s] = 3;
                }
            }
        }

        u32 cnt[4] = {0};
        u32 totM8[8] = {0}, hitM8[8] = {0};
        std::vector<u32> firstMiss;
        for (u32 n = 1; n <= N; ++n) {
            ++cnt[minT[n]];
            ++totM8[n & 7];
            if (minT[n]) ++hitM8[n & 7];
            else if (firstMiss.size() < 20) firstMiss.push_back(n);
        }
        double secs = std::chrono::duration<double>(Clock::now() - t0).count();
        std::printf("=== 1. Zero-Carry Gauss Eureka (<= 3 Triangular Numbers) | N = %u | %.3f s ===\n", N, secs);
        std::printf("  1 tri: %u | 2 tri: %u | 3 tri: %u | total rep: %u (%.4f%%)\n",
                    cnt[1], cnt[2], cnt[3], N - cnt[0], 100.0 * (N - cnt[0]) / N);
        std::printf("  by n mod 8 (rep %%):");
        for (int r = 0; r < 8; ++r) std::printf(" %d:%.1f%%", r, 100.0 * hitM8[r] / totM8[r]);
        std::printf("\n  first 20 non-representable:");
        for (size_t i = 0; i < firstMiss.size(); ++i) std::printf("%s%u", i ? ", " : " ", firstMiss[i]);
        std::printf("\n\n");
    }

    // --- 2. Zero-Carry Waring Cubes (<= 4 Cubes) ---
    {
        auto t0 = Clock::now();
        std::vector<u32> cub;
        for (u32 m = 1; m * m * m <= N; ++m) cub.push_back(m * m * m);

        std::vector<uint8_t> minC(N + 1, 0);
        for (u32 x : cub) minC[x] = 1;

        std::vector<u32> twoC, threeC;
        for (size_t i = 0; i < cub.size(); ++i) {
            u32 a = cub[i];
            for (size_t j = i + 1; j < cub.size(); ++j) {
                u32 b = cub[j];
                if (a + b > N) break;
                if ((a & b) == 0) {
                    u32 s = a | b;
                    if (!minC[s]) { minC[s] = 2; twoC.push_back(s); }
                }
            }
        }
        for (u32 ab : twoC) {
            for (u32 c : cub) {
                if (ab + c > N) break;
                if ((ab & c) == 0) {
                    u32 s = ab | c;
                    if (!minC[s]) { minC[s] = 3; threeC.push_back(s); }
                }
            }
        }
        for (u32 abc : threeC) {
            for (u32 d : cub) {
                if (abc + d > N) break;
                if ((abc & d) == 0) {
                    u32 s = abc | d;
                    if (!minC[s]) minC[s] = 4;
                }
            }
        }

        u32 cnt[5] = {0};
        u32 totM8[8] = {0}, hitM8[8] = {0};
        for (u32 n = 1; n <= N; ++n) {
            ++cnt[minC[n]];
            ++totM8[n & 7];
            if (minC[n]) ++hitM8[n & 7];
        }
        double secs = std::chrono::duration<double>(Clock::now() - t0).count();
        std::printf("=== 2. Zero-Carry Waring Cubes (<= 4 Cubes) | N = %u | %.3f s ===\n", N, secs);
        std::printf("  1 cub: %u | 2 cub: %u | 3 cub: %u | 4 cub: %u | total rep: %u (%.4f%%)\n",
                    cnt[1], cnt[2], cnt[3], cnt[4], N - cnt[0], 100.0 * (N - cnt[0]) / N);
        std::printf("  Exact Mod-8 Cubes Obstruction Law (rep %% by n mod 8):\n    ");
        for (int r = 0; r < 8; ++r) std::printf("%d:%.2f%% ", r, 100.0 * hitM8[r] / totM8[r]);
        std::printf("\n");
    }
    return 0;
}
