// bs_pricer.c
// Black-Scholes European option pricer with Greeks
#include <stdio.h>
#include <math.h>

// Standard normal PDF
double norm_pdf(double x) {
    return (1.0 / sqrt(2.0 * M_PI)) * exp(-0.5 * x * x);
}

// Standard normal CDF (via erf, which is standard/defensible — no need to hand-roll this)
double norm_cdf(double x) {
    return 0.5 * (1.0 + erf(x / sqrt(2.0)));
}

// d1 and d2 from the Black-Scholes formula
double d1(double S, double K, double T, double r, double sigma) {
    return (log(S / K) + (r + 0.5 * sigma * sigma) * T) / (sigma * sqrt(T));
}

double d2(double S, double K, double T, double r, double sigma) {
    return d1(S, K, T, r, sigma) - sigma * sqrt(T);
}

// Price of a European call or put
// S = spot price, K = strike, T = time to expiry (years), r = risk-free rate, sigma = volatility
double bs_price(double S, double K, double T, double r, double sigma, int is_call) {
    double D1 = d1(S, K, T, r, sigma);
    double D2 = d2(S, K, T, r, sigma);
    if (is_call) {
        return S * norm_cdf(D1) - K * exp(-r * T) * norm_cdf(D2);
    } else {
        return K * exp(-r * T) * norm_cdf(-D2) - S * norm_cdf(-D1);
    }
}

// --- Greeks ---

// Delta: sensitivity of price to spot price
double bs_delta(double S, double K, double T, double r, double sigma, int is_call) {
    double D1 = d1(S, K, T, r, sigma);
    return is_call ? norm_cdf(D1) : norm_cdf(D1) - 1.0;
}

// Gamma: sensitivity of delta to spot price (same for calls and puts)
double bs_gamma(double S, double K, double T, double r, double sigma) {
    double D1 = d1(S, K, T, r, sigma);
    return norm_pdf(D1) / (S * sigma * sqrt(T));
}

// Vega: sensitivity of price to volatility (same for calls and puts)
// NOTE: returned per 1.00 change in sigma (i.e. per 100 vol points). Divide by 100 for "per 1% vol" convention.
double bs_vega(double S, double K, double T, double r, double sigma) {
    double D1 = d1(S, K, T, r, sigma);
    return S * norm_pdf(D1) * sqrt(T);
}

// Theta: sensitivity of price to time decay (returned per year; divide by 365 for per-day)
double bs_theta(double S, double K, double T, double r, double sigma, int is_call) {
    double D1 = d1(S, K, T, r, sigma);
    double D2 = d2(S, K, T, r, sigma);
    double term1 = -(S * norm_pdf(D1) * sigma) / (2.0 * sqrt(T));
    if (is_call) {
        double term2 = -r * K * exp(-r * T) * norm_cdf(D2);
        return term1 + term2;
    } else {
        double term2 = r * K * exp(-r * T) * norm_cdf(-D2);
        return term1 + term2;
    }
}

// Rho: sensitivity of price to interest rate (per 1.00 change in r)
double bs_rho(double S, double K, double T, double r, double sigma, int is_call) {
    double D2 = d2(S, K, T, r, sigma);
    if (is_call) {
        return K * T * exp(-r * T) * norm_cdf(D2);
    } else {
        return -K * T * exp(-r * T) * norm_cdf(-D2);
    }
}

int main() {
    // Known test case: S=100, K=100, T=1, r=0.05, sigma=0.2
    // Reference call price ≈ 10.4506, put price ≈ 5.5735 (standard textbook values)
    double S = 100.0, K = 100.0, T = 1.0, r = 0.05, sigma = 0.2;

    double call_price = bs_price(S, K, T, r, sigma, 1);
    double put_price  = bs_price(S, K, T, r, sigma, 0);

    printf("Call price: %.4f (expected ~10.4506)\n", call_price);
    printf("Put price:  %.4f (expected ~5.5735)\n", put_price);

    printf("\nCall Greeks:\n");
    printf("  Delta: %.4f\n", bs_delta(S, K, T, r, sigma, 1));
    printf("  Gamma: %.4f\n", bs_gamma(S, K, T, r, sigma));
    printf("  Vega:  %.4f (per 1.00 vol, i.e. divide by 100 for per-1%%)\n", bs_vega(S, K, T, r, sigma));
    printf("  Theta: %.4f per year (%.4f per day)\n", bs_theta(S, K, T, r, sigma, 1), bs_theta(S, K, T, r, sigma, 1) / 365.0);
    printf("  Rho:   %.4f\n", bs_rho(S, K, T, r, sigma, 1));

    // Sanity check: finite-difference delta vs closed-form delta
    double h = 0.01;
    double fd_delta = (bs_price(S + h, K, T, r, sigma, 1) - bs_price(S - h, K, T, r, sigma, 1)) / (2 * h);
    printf("\nFinite-difference delta check: %.4f (should match closed-form Delta above)\n", fd_delta);

    return 0;
}