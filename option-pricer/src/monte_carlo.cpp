#include "monte_carlo.hpp"
#include <algorithm>
#include <cmath>
#include <random>

namespace mc {

namespace {

inline double payoff(OptionType t, double S, double K) {
    return t == OptionType::Call ? std::max(S - K, 0.0) : std::max(K - S, 0.0);
}

// Welford's online algorithm: numerically stable running mean/variance.
struct RunningStats {
    std::size_t n = 0;
    double mean = 0.0, m2 = 0.0;
    void add(double x) {
        ++n;
        const double d = x - mean;
        mean += d / static_cast<double>(n);
        m2 += d * (x - mean);
    }
    Result result() const {
        const double var = (n > 1) ? m2 / static_cast<double>(n - 1) : 0.0;
        return {mean, std::sqrt(var / static_cast<double>(n))};
    }
};

}  // namespace

Result european_price(const Option& o, std::size_t n_paths, std::uint64_t seed, bool antithetic) {
    std::mt19937_64 rng(seed);
    std::normal_distribution<double> normal(0.0, 1.0);

    const double drift = (o.r - 0.5 * o.sigma * o.sigma) * o.T;
    const double vol = o.sigma * std::sqrt(o.T);
    const double disc = std::exp(-o.r * o.T);

    RunningStats stats;
    for (std::size_t i = 0; i < n_paths; ++i) {
        const double z = normal(rng);
        double sample = payoff(o.type, o.S * std::exp(drift + vol * z), o.K);
        if (antithetic) {
            // Average the pair first: the pair is one independent sample.
            const double sample2 = payoff(o.type, o.S * std::exp(drift - vol * z), o.K);
            sample = 0.5 * (sample + sample2);
        }
        stats.add(disc * sample);
    }
    return stats.result();
}

Result european_delta(const Option& o, std::size_t n_paths, std::uint64_t seed) {
    std::mt19937_64 rng(seed);
    std::normal_distribution<double> normal(0.0, 1.0);

    const double drift = (o.r - 0.5 * o.sigma * o.sigma) * o.T;
    const double vol = o.sigma * std::sqrt(o.T);
    const double disc = std::exp(-o.r * o.T);

    RunningStats stats;
    for (std::size_t i = 0; i < n_paths; ++i) {
        const double ST = o.S * std::exp(drift + vol * normal(rng));
        // d(payoff)/dS0 = 1{in the money} * S_T / S0 (sign flips for puts)
        double d = 0.0;
        if (o.type == OptionType::Call && ST > o.K) d = ST / o.S;
        if (o.type == OptionType::Put && ST < o.K) d = -ST / o.S;
        stats.add(disc * d);
    }
    return stats.result();
}

Result asian_price(const Option& o, std::size_t n_paths, std::size_t n_steps, std::uint64_t seed) {
    std::mt19937_64 rng(seed);
    std::normal_distribution<double> normal(0.0, 1.0);

    const double dt = o.T / static_cast<double>(n_steps);
    const double drift = (o.r - 0.5 * o.sigma * o.sigma) * dt;
    const double vol = o.sigma * std::sqrt(dt);
    const double disc = std::exp(-o.r * o.T);

    RunningStats stats;
    for (std::size_t i = 0; i < n_paths; ++i) {
        double S = o.S, sum = 0.0;
        for (std::size_t j = 0; j < n_steps; ++j) {
            S *= std::exp(drift + vol * normal(rng));
            sum += S;
        }
        stats.add(disc * payoff(o.type, sum / static_cast<double>(n_steps), o.K));
    }
    return stats.result();
}

}  // namespace mc
