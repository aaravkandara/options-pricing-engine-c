# Options Pricing Engine (C)

A from-scratch options pricing engine in C, built to understand the mechanics behind derivatives pricing rather than relying on a library.

## Current status

- [x] Black-Scholes closed-form pricer (European calls and puts)
- [x] Greeks: Delta, Gamma, Vega, Theta, Rho
- [ ] Monte Carlo pricer
- [ ] Implied volatility solver (Newton-Raphson)
- [ ] American option pricing (binomial/CRR tree)

## Files

- `bs_pricer.c` — Black-Scholes pricing and Greeks, with a built-in correctness check against known reference values and a finite-difference sanity check on Delta.

## Build and run

```bash
gcc -o bs_pricer bs_pricer.c -lm
./bs_pricer
```

`-lm` links the math library — required for `exp`, `log`, `erf`, `sqrt`.

## Sample output

```
Call price: 10.4506 (expected ~10.4506)
Put price:  5.5735 (expected ~5.5735)

Call Greeks:
  Delta: 0.6368
  Gamma: 0.0188
  Vega:  37.5240 (per 1.00 vol, i.e. divide by 100 for per-1%)
  Theta: -6.4140 per year (-0.0176 per day)
  Rho:   53.2325

Finite-difference delta check: 0.6368 (should match closed-form Delta above)
```

## Method notes

- Pricing uses the standard Black-Scholes closed-form solution under the risk-neutral measure, assuming constant volatility and a lognormal underlying.
- The normal CDF is computed via `erf`, not a hand-rolled approximation.
- Delta is cross-checked with a central finite-difference on the price with respect to spot, confirming the closed-form derivative matches numerically rather than just algebraically.

## Roadmap

Monte Carlo pricing, implied volatility calibration against real option chain data, and American-style early exercise via a binomial tree are in progress. Each will be added as a separate module with its own test/validation section.