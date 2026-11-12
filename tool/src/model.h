// Substitution models: GTR (DNA), LG (protein), discrete Gamma rates.
#pragma once
#include <vector>
#include <cmath>
#include <algorithm>

// LG exchangeabilities (lower triangle, order ARNDCQEGHILKMFPSTWYV) and frequencies
static const double LG_EXCH[190] = {
0.425093,
0.276818,0.751878,
0.395144,0.123954,5.076149,
2.489084,0.534551,0.528768,0.062556,
0.969894,2.807908,1.695752,0.523386,0.084808,
1.038545,0.363970,0.541712,5.243870,0.003499,4.128591,
2.066040,0.390192,1.437645,0.844926,0.569265,0.267959,0.348847,
0.358858,2.426601,4.509238,0.927114,0.640543,4.813505,0.423881,0.311484,
0.149830,0.126991,0.191503,0.010690,0.320627,0.072854,0.044265,0.008705,0.108882,
0.395337,0.301848,0.068427,0.015076,0.594007,0.582457,0.069673,0.044261,0.366317,4.145067,
0.536518,6.326067,2.145078,0.282959,0.013266,3.234294,1.807177,0.296636,0.697264,0.159069,0.137500,
1.124035,0.484133,0.371004,0.025548,0.893680,1.672569,0.173735,0.139538,0.442472,4.273607,6.312358,0.656604,
0.253701,0.052722,0.089525,0.017416,1.105251,0.035855,0.018811,0.089586,0.682139,1.112727,2.592692,0.023918,1.798853,
1.177651,0.332533,0.161787,0.394456,0.075382,0.624294,0.419409,0.196961,0.508851,0.078281,0.249060,0.390322,0.099849,0.094464,
4.727182,0.858151,4.008358,1.240275,2.784478,1.223828,0.611973,1.739990,0.990012,0.064105,0.182287,0.748683,0.346960,0.361819,1.338132,
2.139501,0.578987,2.000679,0.425860,1.143480,1.080136,0.604545,0.129836,0.584262,1.033739,0.302936,1.136863,2.020366,0.165001,0.571468,6.472279,
0.180717,0.593607,0.045376,0.029890,0.670128,0.236199,0.077852,0.268491,0.597054,0.111660,0.619632,0.049906,0.696175,2.457121,0.095131,0.248862,0.140825,
0.218959,0.314440,0.612025,0.135107,1.165532,0.257336,0.120037,0.054679,5.306834,0.232523,0.299648,0.131932,0.481306,7.803902,0.089613,0.400547,0.245841,3.151815,
2.547870,0.170887,0.083688,0.037967,1.959291,0.210332,0.245034,0.076701,0.119013,10.649107,1.702745,0.185202,1.898718,0.654683,0.296501,0.098369,2.188158,0.189510,0.249313};
static const double LG_FREQ[20] = {0.079066,0.055941,0.041977,0.053052,0.012937,0.040767,0.071586,0.057337,0.022355,0.062157,
0.099081,0.064600,0.022951,0.042302,0.044040,0.061197,0.053287,0.012066,0.034155,0.069147};

// Jacobi eigen decomposition of symmetric matrix a (n x n, row-major). Returns eigenvalues d, eigenvectors in columns of v.
static void jacobiEigen(int n, std::vector<double> a, std::vector<double>& d, std::vector<double>& v) {
    v.assign(n * n, 0.0);
    for (int i = 0; i < n; i++) v[i * n + i] = 1.0;
    d.resize(n);
    for (int sweep = 0; sweep < 100; sweep++) {
        double off = 0;
        for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) off += a[i * n + j] * a[i * n + j];
        if (off < 1e-30) break;
        for (int p = 0; p < n; p++) for (int q = p + 1; q < n; q++) {
            double apq = a[p * n + q];
            if (std::fabs(apq) < 1e-300) continue;
            double app = a[p * n + p], aqq = a[q * n + q];
            double theta = (aqq - app) / (2 * apq);
            double t = (theta >= 0 ? 1.0 : -1.0) / (std::fabs(theta) + std::sqrt(theta * theta + 1));
            double c = 1 / std::sqrt(t * t + 1), s = t * c;
            for (int k = 0; k < n; k++) {
                double akp = a[k * n + p], akq = a[k * n + q];
                a[k * n + p] = c * akp - s * akq;
                a[k * n + q] = s * akp + c * akq;
            }
            for (int k = 0; k < n; k++) {
                double apk = a[p * n + k], aqk = a[q * n + k];
                a[p * n + k] = c * apk - s * aqk;
                a[q * n + k] = s * apk + c * aqk;
            }
            for (int k = 0; k < n; k++) {
                double vkp = v[k * n + p], vkq = v[k * n + q];
                v[k * n + p] = c * vkp - s * vkq;
                v[k * n + q] = s * vkp + c * vkq;
            }
        }
    }
    for (int i = 0; i < n; i++) d[i] = a[i * n + i];
}

// Regularized lower incomplete gamma P(a,x)
static double incGammaP(double a, double x) {
    if (x <= 0) return 0;
    double gln = std::lgamma(a);
    if (x < a + 1) {
        double ap = a, sum = 1.0 / a, del = sum;
        for (int n = 0; n < 1000; n++) {
            ap += 1; del *= x / ap; sum += del;
            if (std::fabs(del) < std::fabs(sum) * 1e-15) break;
        }
        return sum * std::exp(-x + a * std::log(x) - gln);
    } else {
        double b = x + 1 - a, c = 1e300, d = 1 / b, h = d;
        for (int i = 1; i < 1000; i++) {
            double an = -i * (i - a);
            b += 2; d = an * d + b; if (std::fabs(d) < 1e-300) d = 1e-300;
            c = b + an / c; if (std::fabs(c) < 1e-300) c = 1e-300;
            d = 1 / d; double del = d * c; h *= del;
            if (std::fabs(del - 1) < 1e-15) break;
        }
        return 1.0 - std::exp(-x + a * std::log(x) - gln) * h;
    }
}

// Discrete gamma (mean of each category), shape alpha, rate alpha (mean 1)
static std::vector<double> gammaRates(double alpha, int k) {
    std::vector<double> r(k);
    if (k == 1) { r[0] = 1; return r; }
    std::vector<double> cut(k + 1);
    cut[0] = 0; cut[k] = 1e300;
    for (int i = 1; i < k; i++) {
        double p = (double)i / k, lo = 0, hi = 1;
        while (incGammaP(alpha, hi * alpha) < p) hi *= 2;
        for (int it = 0; it < 200; it++) {
            double mid = 0.5 * (lo + hi);
            if (incGammaP(alpha, mid * alpha) < p) lo = mid; else hi = mid;
        }
        cut[i] = 0.5 * (lo + hi);
    }
    double sum = 0;
    std::vector<double> P1(k + 1);
    for (int i = 0; i <= k; i++) P1[i] = (i == k) ? 1.0 : incGammaP(alpha + 1, cut[i] * alpha);
    for (int i = 0; i < k; i++) { r[i] = (P1[i + 1] - P1[i]) * k; sum += r[i]; }
    for (int i = 0; i < k; i++) r[i] *= k / sum;
    return r;
}

struct Model {
    int S;
    std::vector<double> pi, exch;  // exch: S*S symmetric
    std::vector<double> lambda, U, Uinv; // Q = U diag(lambda) Uinv
    double alpha = 1.0;
    int ncat = 4;
    std::vector<double> rates;
    void update() {
        std::vector<double> Q(S * S, 0.0);
        for (int i = 0; i < S; i++) {
            double row = 0;
            for (int j = 0; j < S; j++) if (i != j) { Q[i * S + j] = exch[i * S + j] * pi[j]; row += Q[i * S + j]; }
            Q[i * S + i] = -row;
        }
        double mu = 0;
        for (int i = 0; i < S; i++) mu -= pi[i] * Q[i * S + i];
        for (auto& q : Q) q /= mu;
        std::vector<double> B(S * S), sq(S);
        for (int i = 0; i < S; i++) sq[i] = std::sqrt(pi[i]);
        for (int i = 0; i < S; i++) for (int j = 0; j < S; j++) B[i * S + j] = Q[i * S + j] * sq[i] / sq[j];
        for (int i = 0; i < S; i++) for (int j = i + 1; j < S; j++) { double m = 0.5 * (B[i * S + j] + B[j * S + i]); B[i * S + j] = B[j * S + i] = m; }
        std::vector<double> V;
        jacobiEigen(S, B, lambda, V);
        U.assign(S * S, 0); Uinv.assign(S * S, 0);
        for (int i = 0; i < S; i++) for (int k = 0; k < S; k++) {
            U[i * S + k] = V[i * S + k] / sq[i];
            Uinv[k * S + i] = V[i * S + k] * sq[i];
        }
        rates = gammaRates(alpha, ncat);
    }
    // P matrix for branch length t, category c, into float array S*S
    void pmatrix(double t, int c, float* P) const {
        double e[32];
        for (int k = 0; k < S; k++) e[k] = std::exp(lambda[k] * rates[c] * t);
        for (int i = 0; i < S; i++) for (int j = 0; j < S; j++) {
            double s = 0;
            for (int k = 0; k < S; k++) s += U[i * S + k] * e[k] * Uinv[k * S + j];
            P[i * S + j] = (float)std::max(s, 0.0);
        }
    }
};
