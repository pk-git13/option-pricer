#include "black_scholes.hpp"
#include <cmath>

namespace bs {

namespace {
constexpr double kInvSqrt2Pi = 0.3989422804014327;  // 1 / sqrt(2*pi)

struct D12 { double d1, d2; };

D12 d_terms(const Option& o) {
    const double vol_sqrt_t = o.sigma * std::sqrt(o.T);
    const double d1 = (std::log(o.S / o.K) + (o.r + 0.5 * o.sigma * o.sigma) * o.T) / vol_sqrt_t;
    return {d1, d1 - vol_sqrt_t};
}
}  // namespace

double norm_pdf(double x) { return kInvSqrt2Pi * std::exp(-0.5 * x * x); }

// Phi(x) = 0.5 * erfc(-x / sqrt(2)); erfc keeps precision in the tails.
double norm_cdf(double x) { return 0.5 * std::erfc(-x / std::sqrt(2.0)); }

double price(const Option& o) {
    const auto [d1, d2] = d_terms(o);
    const double disc_k = o.K * std::exp(-o.r * o.T);
    if (o.type == OptionType::Call)
        return o.S * norm_cdf(d1) - disc_k * norm_cdf(d2);
    return disc_k * norm_cdf(-d2) - o.S * norm_cdf(-d1);
}

Greeks greeks(const Option& o) {
    const auto [d1, d2] = d_terms(o);
    const double sqrt_t = std::sqrt(o.T);
    const double disc = std::exp(-o.r * o.T);
    const double pdf1 = norm_pdf(d1);

    Greeks g{};
    g.gamma = pdf1 / (o.S * o.sigma * sqrt_t);
    g.vega = o.S * pdf1 * sqrt_t;
    if (o.type == OptionType::Call) {
        g.delta = norm_cdf(d1);
        g.theta = -o.S * pdf1 * o.sigma / (2 * sqrt_t) - o.r * o.K * disc * norm_cdf(d2);
        g.rho = o.K * o.T * disc * norm_cdf(d2);
    } else {
        g.delta = norm_cdf(d1) - 1.0;
        g.theta = -o.S * pdf1 * o.sigma / (2 * sqrt_t) + o.r * o.K * disc * norm_cdf(-d2);
        g.rho = -o.K * o.T * disc * norm_cdf(-d2);
    }
    return g;
}

double implied_vol(const Option& base, double market_price) {
    Option o = base;
    double lo = 1e-6, hi = 5.0;
    // No-arbitrage check: price must lie within the model's range.
    o.sigma = lo; const double p_lo = price(o);
    o.sigma = hi; const double p_hi = price(o);
    if (market_price < p_lo || market_price > p_hi) return -1.0;

    double sigma = 0.2;
    for (int i = 0; i < 50; ++i) {
        o.sigma = sigma;
        const double diff = price(o) - market_price;
        if (std::fabs(diff) < 1e-10) return sigma;
        const double vega = greeks(o).vega;
        if (diff > 0) hi = sigma; else lo = sigma;   // maintain bracket
        double next = (vega > 1e-12) ? sigma - diff / vega : 0.5 * (lo + hi);
        if (next <= lo || next >= hi) next = 0.5 * (lo + hi);  // bisection fallback
        sigma = next;
    }
    return sigma;
}

}  // namespace bs
