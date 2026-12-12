// flip_baseb_graph.cpp - 1-Digit-Flip Prime Graphs G_1^{(b)}(N) in Bases b = 3, 4, 10
//
// Vertices: odd primes p in [3, N].
// Edges: p -- q iff p and q differ in EXACTLY ONE base-b digit (Hamming distance 1 in base b).
// Computes exact giant component %, max BFS distance from p = 3, isolated primes ("digitally delicate"
// primes within [3, N]), and max-degree prime for b = 3, 4, 10 at N = 1,000,000.
//
// Build: g++ -O3 -march=native -std=c++14 -Wall -Wno-format flip_baseb_graph.cpp -o flip_baseb_graph
// Usage: flip_baseb_graph [N=1000000]

#define __USE_MINGW_ANSI_STDIO 1
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

typedef uint64_t u64;
typedef uint32_t u32;

static void runBase(u32 b, u32 N, const std::vector<u32>& primes, const std::vector<int32_t>& idOf) {
    using Clock = std::chrono::steady_clock;
    auto t0 = Clock::now();
    const u32 V = (u32)primes.size();

    std::vector<u64> powB;
    for (u64 pw = 1; pw <= N; pw *= b) powB.push_back(pw);
    const int nDig = (int)powB.size();

    std::vector<int32_t> dist(V, -1);
    std::vector<u32> q;
    q.reserve(V);

    u64 edges2 = 0;
    u32 isoCnt = 0, maxDeg = 0, maxDegP = 0;
    std::vector<u32> firstIso;
    struct Comp { u32 size, minP, maxDist; };
    std::vector<Comp> comps;

    for (u32 start = 0; start < V; ++start) {
        if (dist[start] >= 0) continue;
        size_t qStart = q.size();
        dist[start] = 0;
        q.push_back(start);
        u32 maxD = 0;
        for (size_t head = qStart; head < q.size(); ++head) {
            u32 u = q[head];
            u32 p = primes[u];
            int32_t nd = dist[u] + 1;
            u32 deg = 0;
            u32 tmp = p;
            for (int pos = 0; pos < nDig; ++pos) {
                u32 curD = tmp % b;
                tmp /= b;
                u64 baseVal = (u64)p - (u64)curD * powB[pos];
                for (u32 d = 0; d < b; ++d) {
                    if (d == curD) continue;
                    u64 nb = baseVal + (u64)d * powB[pos];
                    if (nb >= 3 && nb <= N && (nb & 1)) {
                        int32_t v = idOf[(u32)(nb >> 1)];
                        if (v >= 0) {
                            ++deg;
                            if (dist[v] < 0) {
                                dist[v] = nd; q.push_back((u32)v);
                                if ((u32)nd > maxD) maxD = (u32)nd;
                            }
                        }
                    }
                }
            }
            edges2 += deg;
            if (deg == 0) { ++isoCnt; if (firstIso.size() < 15) firstIso.push_back(p); }
            if (deg > maxDeg || (deg == maxDeg && p < maxDegP)) { maxDeg = deg; maxDegP = p; }
        }
        comps.push_back({(u32)(q.size() - qStart), primes[start], maxD});
    }
    std::sort(comps.begin(), comps.end(), [](const Comp& a, const Comp& c) { return a.size > c.size; });
    double secs = std::chrono::duration<double>(Clock::now() - t0).count();

    std::printf("=== Base-%u 1-Digit-Flip Prime Graph G_1^(%u)(N) | N = %u | %.3f s ===\n", b, b, N, secs);
    std::printf("  vertices : %u | edges : %llu (mean deg = %.2f) | comps : %zu | isolated : %u (%.4f%%)\n",
                V, (unsigned long long)(edges2 / 2), (double)edges2 / V, comps.size(), isoCnt, 100.0 * isoCnt / V);
    std::printf("  giant comp : %u / %u (%.4f%%, min p = %u, max dist = %u)\n",
                comps[0].size, V, 100.0 * comps[0].size / V, comps[0].minP, comps[0].maxDist);
    if (comps.size() > 1 && comps[1].size > 1)
        std::printf("  2nd comp   : %u (%.4f%%, min p = %u)\n",
                    comps[1].size, 100.0 * comps[1].size / V, comps[1].minP);
    std::printf("  max degree : deg = %u at p = %u\n", maxDeg, maxDegP);
    if (!firstIso.empty()) {
        std::printf("  first %zu isolated primes:", firstIso.size());
        for (size_t i = 0; i < firstIso.size(); ++i) std::printf("%s%u", i ? ", " : " ", firstIso[i]);
        std::printf("\n");
    }
    std::printf("\n");
}

int main(int argc, char** argv) {
    u32 N = argc > 1 ? (u32)std::llround(std::strtod(argv[1], nullptr)) : 1000000U;
    std::vector<uint8_t> isComp(N / 2 + 1, 0);
    isComp[0] = 1;
    for (u32 p = 3; (u64)p * p <= N; p += 2)
        if (!isComp[p >> 1])
            for (u32 m = p * p; m <= N; m += 2 * p) isComp[m >> 1] = 1;
    std::vector<u32> primes;
    std::vector<int32_t> idOf(N / 2 + 1, -1);
    for (u32 x = 3; x <= N; x += 2) {
        if (!isComp[x >> 1]) { idOf[x >> 1] = (int32_t)primes.size(); primes.push_back(x); }
    }
    for (u32 b : {3u, 4u, 10u}) runBase(b, N, primes, idOf);
    return 0;
}
