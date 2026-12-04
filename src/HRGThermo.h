// Copyright 2026 Chun Shen
// A thread-safe evaluator of hadron resonance gas thermodynamics and a
// solver for (T, muB, muQ, muS) at given (e, nB, nQ, nS).
#ifndef SRC_HRGTHERMO_H_
#define SRC_HRGTHERMO_H_

#include <vector>

//! the properties of one hadron species that enter the thermodynamics
struct HadronSpecies {
    double mass;    // GeV
    double g;       // spin degeneracy
    int sign;       // -1 for bosons, +1 for fermions
    int B, Q, S;    // baryon number, electric charge, strangeness
};

//! the number of terms of the quantum-statistics series. 20 terms are
//! converged to 1e-4 in every density for e <= 1 GeV/fm^3 and every species
//! at least 30 MeV (bosons) or 10 MeV (fermions) below its mass
//! (doc/2026-12-04-hrg4d-fibered-grid-and-series.md). iSS sums the same
//! number of terms for the particle yields.
constexpr int kHRGSeriesTerms = 20;

//! Thermodynamics of a non-interacting hadron gas with the same series as
//! particle.cpp (up to nTerms terms; one term for a fermion with |mu| > m).
//! A species stops early once its terms fall below 1e-16 of its first.
//! All quantities are in natural units: T, mu [GeV], e, P [GeV^4],
//! n [GeV^3]. Charges are ordered (B, Q, S). An object caches the Bessel
//! functions of one temperature, so use one object per thread.
class HRGThermo {
 public:
    struct State {
        double e;           // energy density
        double P;           // pressure
        double n[3];        // net (B, Q, S) densities
        double chi[3][3];   // susceptibilities d n_a / d mu_b
    };

    explicit HRGThermo(const std::vector<HadronSpecies> &species,
                       int nTerms = kHRGSeriesTerms);

    //! cache the Bessel functions K_1, K_2 (scaled by exp(x)) at T
    void setTemperature(double T);
    double temperature() const {return(T_);}

    //! true if every species has |mu_i| <= m_i - margin, where the series
    //! converges and no boson condenses
    bool isValid(const double mu[3], double margin) const;

    //! evaluate the thermodynamics at the cached T and mu = (muB, muQ, muS)
    void evaluate(const double mu[3], State &state,
                  bool withSusceptibility = false) const;

 private:
    std::vector<HadronSpecies> species_;
    int nTerms_;
    double T_;
    std::vector<double> K1s_, K2s_;   // [species*nTerms + (k - 1)]
};


//! Solve for (T, muB, muQ, muS) that reproduce (e, nB, nQ, nS).
//! The chemical potentials stay inside the region where every hadron has
//! |mu_i| <= m_i - muMargin. If the target cannot be reached there, or
//! needs T outside [Tmin, Tmax], the result is the closest allowed point
//! and converged is false.
struct HRGInversionResult {
    double T;
    double mu[3];       // (muB, muQ, muS) [GeV]
    double P;           // [GeV^4]
    double e, n[3];     // the values reached at the solution
    bool muReached;     // n is reproduced at T
    bool converged;
};

class HRGInverter {
 public:
    HRGInverter(const std::vector<HadronSpecies> &species,
                double muMargin = 0.01, double Tmin = 0.005,
                double Tmax = 0.5);

    //! e [GeV^4] and n = (nB, nQ, nS) [GeV^3]. mu_guess is used as the
    //! starting point for the free chemical potentials; the fixed ones
    //! (see setFreeCharges) are held at their mu_guess values, and their
    //! entries in n are ignored.
    HRGInversionResult solve(double e, const double n[3],
                             const double mu_guess[3]);

    //! choose which of (muB, muQ, muS) are solved for; the default is all
    //! three. With none free, solve only finds T at the given mu.
    void setFreeCharges(bool B, bool Q, bool S) {
        free_[0] = B; free_[1] = Q; free_[2] = S;
    }

 private:
    //! minimize P(mu) - mu.n at the cached T; true if n is reproduced
    bool solveMu(const double n[3], double mu[3]);
    //! damped Newton iterations from the given mu
    bool newtonMu(const double n[3], double mu[3]);
    double objective(const double n[3], const double mu[3]) const;
    //! sum over the free charges of mu_a n_a
    double freeDot(const double mu[3], const double n[3]) const;
    double energyAt(double T, const double n[3], double mu[3],
                    bool &muConverged);
    //! Brent's method on T in [Tlow, Tmax]; with needReachable,
    //! temperatures where n is out of reach count as too low
    HRGInversionResult solveT(double e, const double n[3],
                              const double mu_guess[3], bool needReachable,
                              double Tlow);

    HRGThermo thermo_;
    double muMargin_;
    double Tmin_, Tmax_;
    bool free_[3] = {true, true, true};
};

#endif  // SRC_HRGTHERMO_H_
