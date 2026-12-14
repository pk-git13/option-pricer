#pragma once
#include "option.hpp"
#include <cstddef>
#include <cstdint>

namespace mc {

struct Result {
    double value;      // estimate
    double std_error;  // standard error of the estimate
    // 95% confidence interval is value +/- 1.96 * std_error
};

// European option: simulates terminal price using the exact GBM solution
//   S_T = S0 * exp((r - sigma^2/2) T + sigma sqrt(T) Z),  Z ~ N(0,1)
// Uses antithetic variates (Z and -Z) to reduce variance.
Result european_price(const Option& opt, std::size_t n_paths, std::uint64_t seed,
                      bool antithetic = true);

// Pathwise (likelihood-free) delta estimator: much lower variance than
// bumping the spot and re-pricing.
Result european_delta(const Option& opt, std::size_t n_paths, std::uint64_t seed);

// Arithmetic-average Asian option (no closed form -> the reason MC exists).
// Averages over n_steps equally spaced monitoring dates.
Result asian_price(const Option& opt, std::size_t n_paths, std::size_t n_steps,
                   std::uint64_t seed);

}  // namespace mc
