# Crude and Stratified Monte Carlo Integration (C++)

This project implements basic Monte Carlo techniques for numerical integration in C++, with a focus on variance reduction.

The example problem is the computation of π via the integral

∫₀¹ 4√(1 − x²) dx = π

---

## Implemented Methods

The code provides two Monte Carlo estimators inside the `MonteCarlo` namespace.

### 1. Simple (Crude) Monte Carlo Integration

Uniform samples are drawn from the interval [a, b], and the integral is estimated as

I ≈ (b − a) · (1/N) Σ h(Xᵢ)

This method is unbiased but typically exhibits high variance.

### 2. Stratified Monte Carlo Integration

The interval [a, b] is divided into `k` equal subintervals (strata).
Each stratum is sampled uniformly and independently, and the total integral
is computed as the sum of the local averages.

Stratification reduces variance by controlling local fluctuations, since
local variance ≤ global variance.

---

## Implementation Notes

- Random number generation uses `std::mt19937`, seeded once and passed by reference.
- The integrand is provided as a callable object (lambda / function object).
- The example integrand is  
  h(x) = 4√(1 − x²), whose integral over [0,1] equals π.
- Errors are reported as |π − estimate| using `std::numbers::pi`.

---

## Build and Run

A C++20-compatible compiler is required (for `std::numbers::pi`).

Example with `g++`:

```bash
g++ -std=c++20 MCM_Integrator.cpp -O2 -o mcm
./mcm
