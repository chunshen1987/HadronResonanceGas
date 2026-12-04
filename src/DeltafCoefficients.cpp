// Copyright 2026 Chun Shen
#include "DeltafCoefficients.h"

#include <gsl/gsl_errno.h>
#include <gsl/gsl_integration.h>
#include <gsl/gsl_sf_bessel.h>
#include <gsl/gsl_sf_gamma.h>
#include <gsl/gsl_spline.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>

namespace {

const double kHBARC = 0.19733;   // GeV fm, as in the EoS code

//! The CE coefficients need, for each term of the series,
//!   S_k(x) = int_0^inf sinh^k(chi)/cosh(chi) exp(-x cosh(chi)) dchi
//! for k = 2 (Ktilde(x) = x S_2(x) = x (K_1(x) - Ki_1(x)), with Ki_1 the
//! Bickley function) and k = 6 (the shear integral: (4 K_2/x^2
//! + Ktilde4/3)/5 = x S_6(x)/15, where ThermoCoeff_HIC's Ktilde4 =
//! K_1/x - K_0 + Ktilde). S_6 has a positive integrand, so it avoids the
//! cancellation in Ktilde4 at large x.
//! We tabulate the smooth scaled functions
//!   G_k(x) = e^x x^{(k+1)/2} S_k(x)
//!          = int_0^inf t^{(k-1)/2} (t/x + 2)^{(k-1)/2}/(1 + t/x) e^{-t} dt,
//! which tend to 2^{(k-1)/2} Gamma((k+1)/2) as x -> inf, as cubic splines
//! of ln G_k in ln x.
class ScaledSinhIntegrals {
 public:
    ScaledSinhIntegrals() {
        const int n = 3001;
        const double y0 = std::log(kXmin), y1 = std::log(kXmax);
        std::vector<double> y(n), g2(n), g6(n);
        gsl_integration_workspace *w = gsl_integration_workspace_alloc(2000);
        gsl_error_handler_t *old = gsl_set_error_handler_off();
        for (int i = 0; i < n; i++) {
            y[i] = y0 + (y1 - y0)*i/(n - 1.);
            const double x = std::exp(y[i]);
            g2[i] = std::log(integrate(2, x, w));
            g6[i] = std::log(integrate(6, x, w));
        }
        gsl_set_error_handler(old);
        gsl_integration_workspace_free(w);
        spline2_ = gsl_spline_alloc(gsl_interp_cspline, n);
        spline6_ = gsl_spline_alloc(gsl_interp_cspline, n);
        gsl_spline_init(spline2_, y.data(), g2.data(), n);
        gsl_spline_init(spline6_, y.data(), g6.data(), n);
    }
    ~ScaledSinhIntegrals() {
        gsl_spline_free(spline2_);
        gsl_spline_free(spline6_);
    }

    //! G_2(x) and G_6(x); thread-safe (no accelerator)
    double G2(double x) const {return eval(spline2_, 2, x);}
    double G6(double x) const {return eval(spline6_, 6, x);}

 private:
    static constexpr double kXmin = 1e-4, kXmax = 1e5;
    gsl_spline *spline2_, *spline6_;

    struct Params {int k; double x;};
    static double integrand(double t, void *p) {
        const Params *par = static_cast<Params*>(p);
        const double h = 0.5*(par->k - 1);
        return(std::pow(t, h)*std::pow(t/par->x + 2., h)/(1. + t/par->x)
               *std::exp(-t));
    }
    static double integrate(int k, double x, gsl_integration_workspace *w) {
        Params par = {k, x};
        gsl_function F;
        F.function = &integrand;
        F.params = &par;
        double result, error;
        int status = gsl_integration_qagiu(&F, 0., 0., 1e-12, 2000, w,
                                           &result, &error);
        if (status != GSL_SUCCESS && error > 1e-10*std::abs(result)) {
            std::fprintf(stderr, "DeltafCoefficients: S_%d(%g) integral "
                         "did not converge (%s)\n", k, x,
                         gsl_strerror(status));
            std::exit(1);
        }
        return(result);
    }
    double eval(const gsl_spline *s, int k, double x) const {
        if (x >= kXmax) {
            // large-x limit with its first correction
            const double h = 0.5*(k - 1);
            return(std::pow(2., h)*gsl_sf_gamma(h + 1.)
                   *(1. + (0.25*h*(h + 1.) - (h + 1.))/x));
        }
        const double y = std::log(std::max(x, kXmin));
        return(std::exp(gsl_spline_eval(s, y, nullptr)));
    }
};

const ScaledSinhIntegrals &sinhIntegrals() {
    static const ScaledSinhIntegrals table;   // built once, thread-safe
    return(table);
}

//! solve the n x n system A x = b by Gaussian elimination with partial
//! pivoting; returns false if A is singular
bool solveLinear(int n, double A[5][5], double b[5], double x[5]) {
    for (int col = 0; col < n; col++) {
        int piv = col;
        for (int r = col + 1; r < n; r++)
            if (std::abs(A[r][col]) > std::abs(A[piv][col])) piv = r;
        if (A[piv][col] == 0.) return(false);
        if (piv != col) {
            for (int c = 0; c < n; c++) std::swap(A[col][c], A[piv][c]);
            std::swap(b[col], b[piv]);
        }
        for (int r = col + 1; r < n; r++) {
            const double f = A[r][col]/A[col][col];
            for (int c = col; c < n; c++) A[r][c] -= f*A[col][c];
            b[r] -= f*b[col];
        }
    }
    for (int r = n - 1; r >= 0; r--) {
        double s = b[r];
        for (int c = r + 1; c < n; c++) s -= A[r][c]*x[c];
        x[r] = s/A[r][r];
    }
    return(true);
}

}  // namespace


DeltafCoefficientCalculator::DeltafCoefficientCalculator(
        const std::vector<HadronSpecies> &species, int nTermsMax)
    : species_(species), nTermsMax_(nTermsMax) {
    sinhIntegrals();   // build the tables now, outside parallel regions
}


DeltafCoefficients DeltafCoefficientCalculator::compute(
        double T, const double mu[3]) const {
    const ScaledSinhIntegrals &G = sinhIntegrals();
    // J_nq for the charge weights {1, B, S, Q, BB, BS, BQ, SS, SQ, QQ}
    // (the order of ThermoCoeff_HIC), components {10, 20, 21, 30, 31, 40,
    // 41, 42}; J21, J31, J41 carry 1/3 and J42 1/15 of the Ical's.
    enum {J10, J20, J21, J30, J31, J40, J41, J42, NJ};
    double J[NJ][10] = {{0.}};
    double P = 0., e = 0., eta = 0., zetaKt = 0., zetaK2 = 0.;
    const double hbarc3 = kHBARC*kHBARC*kHBARC;

    for (const auto &h : species_) {
        const double m = h.mass;
        if (m <= 0.) continue;
        const double mu_i = h.B*mu[0] + h.Q*mu[1] + h.S*mu[2];
        const double alpha = (mu_i - m)/T;
        if (h.sign == -1 && std::abs(mu_i) >= m) {
            std::fprintf(stderr, "DeltafCoefficients: |mu| = %g GeV >= m = "
                         "%g GeV for a boson (T = %g GeV)\n",
                         std::abs(mu_i), m, T);
            std::exit(1);
        }
        const int nTerms = (h.sign == 1 && std::abs(mu_i) > m) ? 1 : nTermsMax_;
        double j[NJ] = {0.};
        double p = 0., en = 0., et = 0., zKt = 0., zK2 = 0.;
        const double m2 = m*m, m3 = m2*m, m4 = m2*m2, m5 = m4*m, m6 = m3*m3;
        double c = 1.;   // (-sign)^{l-1}: alternating for fermions
        for (int l = 1; l <= nTerms; l++) {
            const double f = std::exp(l*alpha);   // e^{l mu/T} e^{-x}
            if (l > 1 && f < 1e-15*std::exp(alpha)) break;
            const double x = l*m/T;
            const double K0s = gsl_sf_bessel_K0_scaled(x);
            const double K1s = gsl_sf_bessel_K1_scaled(x);
            const double K2s = K0s + 2.*K1s/x;
            const double K3s = K1s + 4.*K2s/x;
            const double x2 = x*x, x3 = x2*x;
            const double wl = c*l*f;   // J_nq carry f0 (1 +- f0): a factor l
            j[J10] += wl*m3*K2s/x;
            j[J20] += wl*m4*(K1s/x + 3.*K2s/x2);
            j[J21] += wl*m4*K2s/x2;
            j[J30] += wl*m5*(K2s/x + 3.*K3s/x2);
            j[J31] += wl*m5*K3s/x2;
            j[J40] += wl*m6*(2.*K2s/x2 + K3s*(1./x + 15./x3));
            j[J41] += wl*m6*(K2s/x2 + 5.*K3s/x3);
            j[J42] += wl*m6*K3s/x3;
            const double w0 = c*f;
            p += w0*m4*K2s/x2;
            en += w0*m4*(K1s/x + 3.*K2s/x2);
            et += w0*m4*G.G6(x)/(15.*std::pow(x, 2.5));   // x S_6(x)/15
            zKt += w0*m4*G.G2(x)/(9.*std::sqrt(x));       // Ktilde/9
            zK2 += w0*m4*K2s/3.;
            c *= -h.sign;
        }
        const double pref = h.g/(2.*M_PI*M_PI*hbarc3);
        const double B = h.B, S = h.S, Q = h.Q;
        const double q[10] = {1., B, S, Q, B*B, B*S, B*Q, S*S, S*Q, Q*Q};
        for (int a = 0; a < 10; a++) {
            if (q[a] == 0.) continue;
            for (int n = 0; n < NJ; n++) J[n][a] += pref*q[a]*j[n];
        }
        P += pref*p;
        e += pref*en;
        eta += pref*et;
        zetaKt += pref*zKt;
        zetaK2 += pref*zK2;
    }

    DeltafCoefficients res;
    res.P = P;
    res.e = e;
    res.c2_hat = J[J31][0]/J[J30][0];
    res.zeta_hat = zetaKt - (1./3. - res.c2_hat)*zetaK2;
    res.eta_hat = eta;

    // 22 moments (ThermoCoeff::make_mom22_deltaf): the longitudinal
    // moment matrix in the basis {E^2, -Delta p p, B E, S E, Q E}
    res.eps_shear = 0.5/J[J42][0];
    double A[5][5];
    A[0][0] = J[J40][0];
    A[0][1] = -J[J41][0];
    A[0][2] = J[J30][1];
    A[0][3] = J[J30][2];
    A[0][4] = J[J30][3];
    A[1][1] = 5.*J[J42][0]/3.;
    A[1][2] = -J[J31][1];
    A[1][3] = -J[J31][2];
    A[1][4] = -J[J31][3];
    A[2][2] = J[J20][4];
    A[2][3] = J[J20][5];
    A[2][4] = J[J20][6];
    A[3][3] = J[J20][7];
    A[3][4] = J[J20][8];
    A[4][4] = J[J20][9];
    for (int r = 0; r < 5; r++)
        for (int c = 0; c < r; c++) A[r][c] = A[c][r];
    // only the second column of A^{-1} enters
    double b[5] = {0., 1., 0., 0., 0.}, col[5];
    if (!solveLinear(5, A, b, col)) {
        std::fprintf(stderr, "DeltafCoefficients: singular 22-moment "
                     "matrix at T = %g GeV\n", T);
        std::exit(1);
    }
    res.eps_Pi_uu = -col[0];
    res.eps_Pi_tr = -col[1]/3.;
    res.eps_Pi_B = -col[2];
    res.eps_Pi_S = -col[3];
    res.eps_Pi_Q = -col[4];
    return(res);
}
