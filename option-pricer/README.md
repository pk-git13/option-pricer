# Option Pricing Engine (C++17)

Pricing library for European and Asian options, built to compare **closed-form**
and **Monte Carlo** methods and to benchmark C++ against a pure-Python baseline.

## Features
- **Black-Scholes** closed-form price and Greeks (delta, gamma, vega, theta, rho)
- **Implied volatility** solver (Newton-Raphson with bisection fallback, bracket-safe)
- **Monte Carlo** European pricer using exact GBM terminal sampling
  - **Antithetic variates** for variance reduction
  - Online (Welford) variance -> standard error and 95% confidence intervals
  - **Pathwise delta** estimator (low-variance alternative to bump-and-reprice)
- **Asian (arithmetic average) option** pricer: no closed form, so MC is required
- Dependency-free unit tests: reference values, put-call parity, Greeks vs finite
  differences, MC vs analytic within 4 SE, implied-vol round trips

## Build & run
```bash
cmake -B build && cmake --build build
./build/pricer_demo 1000000     # demo + timing (argument = number of paths)
ctest --test-dir build          # run tests
python3 python/baseline.py      # Python baseline
```
No CMake? `g++ -std=c++17 -O2 -Iinclude src/*.cpp -o pricer_demo`

## Results (S=K=100, r=5%, sigma=20%, T=1y, 1M paths)
| Quantity | Black-Scholes | Monte Carlo (95% CI) |
|---|---|---|
| Call | 10.4506 | 10.4518 +/- 0.0144 |
| Put | 5.5735 | 5.5732 +/- 0.0092 |
| Call delta | 0.6368 | 0.6363 +/- 0.0011 |

| Implementation | Time (1M paths) |
|---|---|
| Python loop (`python/baseline.py`) | ~477 ms |
| C++ (this repo, -O2, antithetic) | ~35 ms (~13x faster) |

(Measured on one machine; your numbers will differ. Note the C++ run evaluates
2 payoffs per path via antithetic pairs, so the comparison is conservative.)

## Math notes
- GBM: dS = r S dt + sigma S dW, so S_T = S_0 exp((r - sigma^2/2)T + sigma sqrt(T) Z)
- MC error shrinks as 1/sqrt(N); antithetic pairing reduces the constant
- Pathwise delta: d/dS0 of discounted payoff = e^{-rT} 1{S_T>K} S_T/S_0 (call)

## Possible extensions
Multithreading (OpenMP), Quasi-Monte Carlo (Sobol), barrier options, Heston model.
