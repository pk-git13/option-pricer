#pragma once
// Shared option contract definition.

enum class OptionType { Call, Put };

struct Option {
    double S;      // spot price
    double K;      // strike
    double r;      // continuously compounded risk-free rate
    double sigma;  // volatility (annualised)
    double T;      // time to expiry in years
    OptionType type;
};

struct Greeks {
    double delta;  // dV/dS
    double gamma;  // d2V/dS2
    double vega;   // dV/dsigma (per 1.00 change in vol, not per 1%)
    double theta;  // dV/dt (per year)
    double rho;    // dV/dr
};
