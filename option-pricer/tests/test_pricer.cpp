// Dependency-free tests. Build target: `pricer_tests`; run with `ctest`.
#include "black_scholes.hpp"
#include "monte_carlo.hpp"
#include <cmath>
#include <cstdio>
#include <initializer_list>

static int failures = 0;
#define CHECK(cond, msg) do { if (!(cond)) { std::printf("FAIL: %s\n", msg); ++failures; } } while (0)
static bool near(double a, double b, double tol) { return std::fabs(a - b) < tol; }

int main() {
    Option call{100, 100, 0.05, 0.20, 1.0, OptionType::Call};
    Option put = call; put.type = OptionType::Put;

    // Known reference values (Hull-style example)
    CHECK(near(bs::price(call), 10.4506, 1e-3), "BS call reference value");
    CHECK(near(bs::price(put), 5.5735, 1e-3), "BS put reference value");

    // Put-call parity: C - P = S - K e^{-rT}
    CHECK(near(bs::price(call) - bs::price(put), call.S - call.K * std::exp(-call.r * call.T), 1e-9),
          "put-call parity");

    // Analytic Greeks vs central finite differences
    const double h = 1e-3;
    Option up = call, dn = call;
    up.S += h; dn.S -= h;
    const double fd_delta = (bs::price(up) - bs::price(dn)) / (2 * h);
    const double fd_gamma = (bs::price(up) - 2 * bs::price(call) + bs::price(dn)) / (h * h);
    CHECK(near(bs::greeks(call).delta, fd_delta, 1e-5), "delta vs finite difference");
    CHECK(near(bs::greeks(call).gamma, fd_gamma, 1e-4), "gamma vs finite difference");
    up = call; dn = call; up.sigma += h; dn.sigma -= h;
    CHECK(near(bs::greeks(call).vega, (bs::price(up) - bs::price(dn)) / (2 * h), 1e-4),
          "vega vs finite difference");

    // Monte Carlo agrees with closed form within 4 standard errors
    for (const Option& o : {call, put}) {
        auto r = mc::european_price(o, 500000, 123);
        CHECK(std::fabs(r.value - bs::price(o)) < 4 * r.std_error, "MC price within 4 SE of BS");
    }
    auto d = mc::european_delta(call, 500000, 5);
    CHECK(std::fabs(d.value - bs::greeks(call).delta) < 4 * d.std_error, "MC delta within 4 SE");

    // Antithetic variates should reduce standard error
    auto plain = mc::european_price(call, 200000, 1, false);
    auto anti = mc::european_price(call, 200000, 1, true);
    CHECK(anti.std_error < plain.std_error, "antithetic reduces std error");

    // Implied vol round-trip for several vols and moneyness levels
    for (double sig : {0.05, 0.2, 0.6, 1.2})
        for (double K : {80.0, 100.0, 130.0}) {
            Option o = call; o.sigma = sig; o.K = K;
            CHECK(near(bs::implied_vol(o, bs::price(o)), sig, 1e-6), "implied vol round-trip");
        }
    CHECK(bs::implied_vol(call, 0.0001) < 0, "implied vol rejects impossible price");

    // Asian call must be cheaper than the European call (averaging reduces variance)
    auto asian = mc::asian_price(call, 100000, 64, 9);
    CHECK(asian.value < bs::price(call), "Asian < European");

    if (failures == 0) std::printf("All tests passed.\n");
    return failures == 0 ? 0 : 1;
}
