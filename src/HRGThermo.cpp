// Copyright 2026 Chun Shen
#include "HRGThermo.h"

#include <gsl/gsl_sf_bessel.h>

#include <algorithm>
#include <cmath>

HRGThermo::HRGThermo(const std::vector<HadronSpecies> &species, int nTerms)
    : species_(species), nTerms_(nTerms), T_(0.) {
    K1s_.resize(species_.size()*nTerms_, 0.);
    K2s_.resize(species_.size()*nTerms_, 0.);
}


void HRGThermo::setTemperature(double T) {
    T_ = T;
    for (std::size_t i = 0; i < species_.size(); i++) {
        for (int k = 1; k <= nTerms_; k++) {
            double x = k*species_[i].mass/T;
            double K0s = gsl_sf_bessel_K0_scaled(x);
            double K1s = gsl_sf_bessel_K1_scaled(x);
            K1s_[i*nTerms_ + k - 1] = K1s;
            K2s_[i*nTerms_ + k - 1] = K0s + 2./x*K1s;  // K_2 = K_0 + 2 K_1/x
        }
    }
}


bool HRGThermo::isValid(const double mu[3], double margin) const {
    for (const auto &h : species_) {
        double mu_i = h.B*mu[0] + h.Q*mu[1] + h.S*mu[2];
        if (std::abs(mu_i) > h.mass - margin) return(false);
    }
    return(true);
}


void HRGThermo::evaluate(const double mu[3], State &state,
                         bool withSusceptibility) const {
    state.e = 0.;
    state.P = 0.;
    for (int a = 0; a < 3; a++) {
        state.n[a] = 0.;
        for (int b = 0; b < 3; b++) state.chi[a][b] = 0.;
    }
    const double T = T_;
    for (std::size_t i = 0; i < species_.size(); i++) {
        const HadronSpecies &h = species_[i];
        const double m = h.mass;
        const double mu_i = h.B*mu[0] + h.Q*mu[1] + h.S*mu[2];
        // same truncation rule as particle::calculateChemicalpotential
        const int nTerms = (h.sign == 1 && std::abs(mu_i) > m) ? 1 : nTerms_;
        const double f1 = std::exp((mu_i - m)/T);  // fugacity times e^{-m/T}
        double f = 1.;
        double c = 1.;                               // (-sign)^{k-1}
        double sum_n = 0., sum_P = 0., sum_e = 0., sum_dn = 0.;
        for (int k = 1; k <= nTerms; k++) {
            f *= f1;
            const double x = k*m/T;
            const double K1 = K1s_[i*nTerms_ + k - 1];
            const double K2 = K2s_[i*nTerms_ + k - 1];
            sum_n += c/k*f*K2;
            sum_P += c/(k*k)*f*K2;
            sum_e += c*f*(3.*K2/(x*x) + K1/x);
            sum_dn += c*f*K2;
            c *= -h.sign;
        }
        const double pref = h.g/(2.*M_PI*M_PI);
        const double n_i = pref*m*m*T*sum_n;
        state.P += pref*m*m*T*T*sum_P;
        state.e += pref*m*m*m*m*sum_e;
        const int q[3] = {h.B, h.Q, h.S};
        for (int a = 0; a < 3; a++) state.n[a] += q[a]*n_i;
        if (withSusceptibility) {
            const double dn_i = pref*m*m*sum_dn;     // d n_i / d mu_i
            for (int a = 0; a < 3; a++)
                for (int b = 0; b < 3; b++)
                    state.chi[a][b] += q[a]*q[b]*dn_i;
        }
    }
}


HRGInverter::HRGInverter(const std::vector<HadronSpecies> &species,
                         double muMargin, double Tmin, double Tmax)
    : thermo_(species), muMargin_(muMargin), Tmin_(Tmin), Tmax_(Tmax) {}


namespace {

//! solve the symmetric positive definite 3x3 system A x = b (Cholesky);
//! returns false if A is not positive definite
bool solveSPD3(const double A[3][3], const double b[3], double x[3]) {
    double L[3][3] = {{0.}};
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j <= i; j++) {
            double s = A[i][j];
            for (int k = 0; k < j; k++) s -= L[i][k]*L[j][k];
            if (i == j) {
                if (!(s > 0.)) return(false);
                L[i][i] = std::sqrt(s);
            } else {
                L[i][j] = s/L[j][j];
            }
        }
    }
    double y[3];
    for (int i = 0; i < 3; i++) {
        double s = b[i];
        for (int k = 0; k < i; k++) s -= L[i][k]*y[k];
        y[i] = s/L[i][i];
    }
    for (int i = 2; i >= 0; i--) {
        double s = y[i];
        for (int k = i + 1; k < 3; k++) s -= L[k][i]*x[k];
        x[i] = s/L[i][i];
    }
    return(true);
}

}  // namespace


double HRGInverter::objective(const double n[3], const double mu[3]) const {
    HRGThermo::State st;
    thermo_.evaluate(mu, st);
    return(st.P - (mu[0]*n[0] + mu[1]*n[1] + mu[2]*n[2]));
}


bool HRGInverter::solveMu(const double n[3], double mu[3]) {
    const double start[3] = {mu[0], mu[1], mu[2]};
    if (newtonMu(n, mu)) return(true);
    if (start[0] == 0. && start[1] == 0. && start[2] == 0.) return(false);
    // A warm start on the edge of the allowed region can get stuck there
    // when the Newton step points outwards; retry from mu = 0, which is
    // always inside, and keep the better of the two.
    double mu0[3] = {0., 0., 0.};
    bool ok0 = newtonMu(n, mu0);
    if (ok0 || objective(n, mu0) < objective(n, mu)) {
        for (int a = 0; a < 3; a++) mu[a] = mu0[a];
    }
    return(ok0);
}


bool HRGInverter::newtonMu(const double n[3], double mu[3]) {
    // n(mu) = dP/dmu and P is convex in mu, so the solution minimizes
    // G(mu) = P(mu) - mu.n; G's Hessian is the susceptibility matrix.
    const int maxIter = 200;
    const double T = thermo_.temperature();
    HRGThermo::State st;
    thermo_.evaluate(mu, st, true);
    double G = st.P - (mu[0]*n[0] + mu[1]*n[1] + mu[2]*n[2]);
    double tol[3];
    auto converged = [&](const HRGThermo::State &s) {
        bool ok = true;
        for (int a = 0; a < 3; a++) {
            tol[a] = 1e-10*(std::abs(n[a]) + T*s.chi[a][a]) + 1e-300;
            ok = ok && std::abs(s.n[a] - n[a]) <= tol[a];
        }
        return(ok);
    };
    int nStalled = 0;
    for (int iter = 0; iter < maxIter; iter++) {
        if (converged(st)) return(true);
        double grad[3], d[3];
        for (int a = 0; a < 3; a++) grad[a] = st.n[a] - n[a];
        // Newton direction; add a small ridge if chi is numerically singular
        double H[3][3];
        double ridge = 0.;
        double trace = st.chi[0][0] + st.chi[1][1] + st.chi[2][2];
        bool solved = false;
        for (int attempt = 0; attempt < 20 && !solved; attempt++) {
            for (int a = 0; a < 3; a++)
                for (int b = 0; b < 3; b++)
                    H[a][b] = st.chi[a][b] + (a == b ? ridge : 0.);
            double minus_grad[3] = {-grad[0], -grad[1], -grad[2]};
            solved = solveSPD3(H, minus_grad, d);
            ridge = (ridge == 0. ? 1e-14*trace + 1e-300 : ridge*10.);
        }
        if (!solved) return(false);
        const double slope = grad[0]*d[0] + grad[1]*d[1] + grad[2]*d[2];
        // backtracking line search inside the allowed region
        double alpha = 1.;
        bool accepted = false;
        HRGThermo::State trial_state;
        double trial[3];
        for (int ls = 0; ls < 60; ls++) {
            for (int a = 0; a < 3; a++) trial[a] = mu[a] + alpha*d[a];
            if (thermo_.isValid(trial, muMargin_)) {
                thermo_.evaluate(trial, trial_state, true);
                double G_trial = (trial_state.P
                    - (trial[0]*n[0] + trial[1]*n[1] + trial[2]*n[2]));
                // Armijo condition, with slack for round-off near the
                // minimum; G's round-off scales with |P| + |mu.n|
                double scale = (std::abs(st.P)
                    + std::abs(mu[0]*n[0]) + std::abs(mu[1]*n[1])
                    + std::abs(mu[2]*n[2]));
                if (G_trial <= G + 1e-4*alpha*slope + 1e-13*scale) {
                    accepted = true;
                    G = G_trial;
                    break;
                }
            }
            alpha *= 0.5;
        }
        if (!accepted) return(converged(st));
        for (int a = 0; a < 3; a++) mu[a] = trial[a];
        st = trial_state;
        // a step cut many times means the target lies outside the region
        if (alpha < 1e-6) {
            nStalled++;
            if (nStalled > 3) return(converged(st));
        } else {
            nStalled = 0;
        }
    }
    return(converged(st));
}


double HRGInverter::energyAt(double T, const double n[3], double mu[3],
                             bool &muConverged) {
    thermo_.setTemperature(T);
    muConverged = solveMu(n, mu);
    HRGThermo::State st;
    thermo_.evaluate(mu, st);
    return(st.e);
}


HRGInversionResult HRGInverter::solve(double e, const double n[3],
                                      const double mu_guess[3]) {
    double mu[3] = {mu_guess[0], mu_guess[1], mu_guess[2]};
    if (!thermo_.isValid(mu, muMargin_)) mu[0] = mu[1] = mu[2] = 0.;

    bool muOK = false;
    bool T_clamped = false;
    double T_sol;
    // e(T) at fixed n increases with T: bracket the root in [Tmin, Tmax]
    double a = Tmin_, b = Tmax_;
    double fa = energyAt(a, n, mu, muOK) - e;
    double mu_a[3] = {mu[0], mu[1], mu[2]};
    if (fa >= 0.) {
        T_sol = a;
        T_clamped = (fa > 1e-10*e);
    } else {
        double fb = energyAt(b, n, mu, muOK) - e;
        if (fb <= 0.) {
            T_sol = b;
            T_clamped = (fb < -1e-10*e);
        } else {
            // Brent's method (Numerical Recipes zbrent)
            for (int i = 0; i < 3; i++) mu[i] = mu_a[i];
            double c = b, fc = fb, d = 0., ee = 0.;
            const double eps = 1e-15, xtol = 1e-12;
            for (int iter = 0; iter < 200; iter++) {
                if ((fb > 0. && fc > 0.) || (fb < 0. && fc < 0.)) {
                    c = a; fc = fa; d = b - a; ee = d;
                }
                if (std::abs(fc) < std::abs(fb)) {
                    a = b; b = c; c = a;
                    fa = fb; fb = fc; fc = fa;
                }
                double tol1 = 2.*eps*std::abs(b) + 0.5*xtol;
                double xm = 0.5*(c - b);
                if (std::abs(xm) <= tol1 || std::abs(fb) <= 1e-12*e) break;
                if (std::abs(ee) >= tol1 && std::abs(fa) > std::abs(fb)) {
                    double s = fb/fa, p, q;
                    if (a == c) {
                        p = 2.*xm*s;
                        q = 1. - s;
                    } else {
                        double qq = fa/fc, r = fb/fc;
                        p = s*(2.*xm*qq*(qq - r) - (b - a)*(r - 1.));
                        q = (qq - 1.)*(r - 1.)*(s - 1.);
                    }
                    if (p > 0.) q = -q;
                    p = std::abs(p);
                    double min1 = 3.*xm*q - std::abs(tol1*q);
                    double min2 = std::abs(ee*q);
                    if (2.*p < std::min(min1, min2)) {
                        ee = d;
                        d = p/q;
                    } else {
                        d = xm; ee = d;
                    }
                } else {
                    d = xm; ee = d;
                }
                a = b; fa = fb;
                b += (std::abs(d) > tol1 ? d : (xm >= 0. ? tol1 : -tol1));
                fb = energyAt(b, n, mu, muOK) - e;
            }
            T_sol = b;
        }
    }

    HRGInversionResult res;
    energyAt(T_sol, n, mu, muOK);
    HRGThermo::State st;
    thermo_.evaluate(mu, st);
    res.T = T_sol;
    for (int i = 0; i < 3; i++) {
        res.mu[i] = mu[i];
        res.n[i] = st.n[i];
    }
    res.P = st.P;
    res.e = st.e;
    res.converged = (muOK && !T_clamped
                     && std::abs(st.e - e) <= 1e-8*std::abs(e));
    return(res);
}
