#pragma once
#include "option.hpp"

namespace bs {

double norm_pdf(double x);
double norm_cdf(double x);

// Closed-form Black-Scholes price for a European option.
double price(const Option& opt);

// Closed-form Greeks.
Greeks greeks(const Option& opt);

// Implied volatility via Newton-Raphson (falls back to bisection if Newton
// leaves the valid range). Returns negative value if no solution exists.
double implied_vol(const Option& opt, double market_price);

}  // namespace bs
