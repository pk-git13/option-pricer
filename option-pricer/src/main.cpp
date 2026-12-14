#include "black_scholes.hpp"
#include "monte_carlo.hpp"
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <initializer_list>

int main(int argc, char** argv) {
    std::size_t n_paths = (argc > 1) ? std::strtoull(argv[1], nullptr, 10) : 1'000'000;

    Option call{100.0, 100.0, 0.05, 0.20, 1.0, OptionType::Call};
    Option put = call; put.type = OptionType::Put;

    std::printf("Option: S=%.2f K=%.2f r=%.3f sigma=%.2f T=%.2f  | paths=%zu\n\n",
                call.S, call.K, call.r, call.sigma, call.T, n_paths);

    // 1. Closed form vs Monte Carlo
    for (const Option* o : {&call, &put}) {
        const char* name = (o->type == OptionType::Call) ? "Call" : "Put ";
        const double exact = bs::price(*o);

        auto t0 = std::chrono::steady_clock::now();
        auto est = mc::european_price(*o, n_paths, 42);
        auto t1 = std::chrono::steady_clock::now();
        const double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();

        std::printf("%s  BS = %.5f | MC = %.5f +/- %.5f (95%% CI) | err = %+.5f | %.1f ms (%.1f M paths/s)\n",
                    name, exact, est.value, 1.96 * est.std_error, est.value - exact, ms,
                    n_paths / ms / 1e3);
    }

    // 2. Greeks
    const Greeks g = bs::greeks(call);
    const auto d_mc = mc::european_delta(call, n_paths, 7);
    std::printf("\nCall Greeks (analytic): delta=%.4f gamma=%.4f vega=%.4f theta=%.4f rho=%.4f\n",
                g.delta, g.gamma, g.vega, g.theta, g.rho);
    std::printf("Call delta (MC pathwise): %.4f +/- %.4f\n", d_mc.value, 1.96 * d_mc.std_error);

    // 3. Implied volatility round-trip
    const double iv = bs::implied_vol(call, bs::price(call));
    std::printf("Implied vol recovered from BS price: %.6f (true 0.200000)\n", iv);

    // 4. Asian option: no closed form, so MC is the tool
    auto asian = mc::asian_price(call, n_paths / 10, 252, 99);
    std::printf("\nAsian call (daily avg, 252 steps): %.5f +/- %.5f\n", asian.value, 1.96 * asian.std_error);
    return 0;
}
