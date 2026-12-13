#ifndef GOLDBACH_SIMD_SIEVE_HPP
#define GOLDBACH_SIMD_SIEVE_HPP

#include <cstdint>
#include <vector>

namespace gb {

// Odd-only bitset sieve of Eratosthenes: bit (x >> 1) is 1 iff odd x <= lim is prime.
inline void build_odd_bitset(uint64_t lim, std::vector<uint64_t>& odd) {
    odd.assign((lim >> 7) + 2, ~0ULL);
    odd[0] &= ~1ULL;
    uint64_t* B = odd.data();
    for (uint64_t p = 3; p * p <= lim; p += 2) {
        if ((B[(p >> 1) >> 6] >> ((p >> 1) & 63)) & 1ULL) {
            for (uint64_t m = p * p; m <= lim; m += 2 * p) {
                B[(m >> 1) >> 6] &= ~(1ULL << ((m >> 1) & 63));
            }
        }
    }
}

inline bool is_odd_prime(const uint64_t* B, uint64_t x) {
    uint64_t i = x >> 1;
    return x >= 3 && (x & 1ULL) && ((B[i >> 6] >> (i & 63)) & 1ULL);
}

}  // namespace gb

#endif  // GOLDBACH_SIMD_SIEVE_HPP
