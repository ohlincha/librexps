// Random numbers for the tests, the same with every compiler: std::mt19937 gives the same bits everywhere, the distributions of <random> do not.
#pragma once
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <random>

namespace noise {
// LIBREXPS_NOISE=1, 2, ...: every test with other noise, to see what depends on chance
inline std::uint32_t other() { static const std::uint32_t x = [] { const char *e = std::getenv("LIBREXPS_NOISE"); return std::uint32_t(e ? std::atoi(e) : 0) * 2654435761u; }(); return x; }
inline double uniform(std::mt19937 &g, double lo = 0, double hi = 1) { return lo + (hi - lo) * ((double(std::uint32_t(g()) ^ other()) + 0.5) / 4294967296.0); }   // never 0, never 1
inline double normal(std::mt19937 &g, double mean = 0, double sd = 1) {   // the polar method, one number of each pair
    for (;;) {
        const double x = uniform(g, -1, 1), y = uniform(g, -1, 1), s = x * x + y * y;
        if (s < 1 && s > 0) return mean + sd * x * std::sqrt(-2 * std::log(s) / s);
    }
}
inline double logFactorial(double k) {
    if (k < 10) {
        double f = 1;
        for (int i = 2; i <= int(k); ++i) f *= i;
        return std::log(f);
    }
    const double x = k + 1, q = 1 / (x * x);   // Stirling's series: off by less than 1e-10 from k = 10
    return (x - 0.5) * std::log(x) - x + 0.91893853320467274 + (1 - q * (1 / 30. - q * (1 / 105. - q / 140))) / (12 * x);
}
inline double poisson(std::mt19937 &g, double mean) {
    if (!(mean > 0)) return 0;
    if (mean < 12) {   // multiply until the product falls below e^-mean
        const double end = std::exp(-mean);
        double k = 0;
        for (double p = uniform(g); p > end; p *= uniform(g)) ++k;
        return k;
    }
    // Rejection from a Lorentzian curve of the width s about the mean. The probability of k over that curve is largest near the mean; there it is at most 1 / sqrt(2 pi mean).
    // With s = sqrt(2 mean + 1), 1.07 times that covers the probability for every mean from 12 to 1e7.
    const double s = std::sqrt(2 * mean + 1), top = 1.1 / std::sqrt(6.283185307179586 * mean), lm = std::log(mean);
    for (;;) {
        const double t = std::tan(3.141592653589793 * (uniform(g) - 0.5)), x = mean + s * t, k = std::floor(x);
        const double v = uniform(g) * top / (1 + t * t);
        if (k >= 0 && std::log(v) <= k * lm - mean - logFactorial(k)) return k;
    }
}
}
