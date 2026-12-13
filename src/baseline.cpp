// baseline.cpp - the straightforward version (full sieve + vector<bool>), timed.
// Build: g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic src/baseline.cpp -o build/baseline
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <vector>

int main(int argc, char** argv) {
    long long N = argc > 1 ? static_cast<long long>(std::llround(std::strtod(argv[1], nullptr))) : 1000000LL;
    if (N & 1) --N;
    if (N < 4) {
        std::cout << "Nothing to verify.\n";
        return 0;
    }
    auto t0 = std::chrono::steady_clock::now();
    std::vector<bool> isPrime(static_cast<size_t>(N + 1), true);
    isPrime[0] = false;
    isPrime[1] = false;
    for (long long i = 2; i * i <= N; ++i) {
        if (isPrime[static_cast<size_t>(i)]) {
            for (long long j = i * i; j <= N; j += i) {
                isPrime[static_cast<size_t>(j)] = false;
            }
        }
    }
    std::vector<long long> primes;
    for (long long i = 2; i <= N; ++i) {
        if (isPrime[static_cast<size_t>(i)]) primes.push_back(i);
    }
    long long recordP = 0, recordN = 0;
    for (long long even = 4; even <= N; even += 2) {
        bool found = false;
        for (long long p : primes) {
            if (p > even / 2) break;
            if (isPrime[static_cast<size_t>(even - p)]) {
                found = true;
                if (p > recordP) {
                    recordP = p;
                    recordN = even;
                }
                break;
            }
        }
        if (!found) {
            std::cout << "Counterexample found: " << even << "\n";
            return 1;
        }
    }
    double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "Goldbach verified up to " << N << " in " << std::fixed << std::setprecision(3) << s
              << " s (pi=" << primes.size() << ", largest min p=" << recordP
              << " at n=" << recordN << ")\n";
    return 0;
}
