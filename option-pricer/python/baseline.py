"""Pure-Python Monte Carlo baseline (loop-based) for benchmarking against the C++ engine.
Usage: python baseline.py [n_paths]
"""
import math, random, sys, time

def mc_call(S, K, r, sigma, T, n, seed=42):
    random.seed(seed)
    drift = (r - 0.5 * sigma**2) * T
    vol = sigma * math.sqrt(T)
    total = 0.0
    for _ in range(n):
        z = random.gauss(0.0, 1.0)
        total += max(S * math.exp(drift + vol * z) - K, 0.0)
    return math.exp(-r * T) * total / n

if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 1_000_000
    t0 = time.perf_counter()
    price = mc_call(100, 100, 0.05, 0.2, 1.0, n)
    dt = time.perf_counter() - t0
    print(f"Python MC call = {price:.5f} | {dt*1000:.1f} ms | {n/dt/1e6:.2f} M paths/s")
