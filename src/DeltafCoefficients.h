// Copyright 2026 Chun Shen
// Coefficients of the viscous corrections delta f used by iSS for the
// NEoS-BQS and 4D equations of state: the Chapman-Enskog (CE, RTA)
// coefficients and the WSU 22-moment coefficients. This is a port of
// ThermoCoeff::make, make_mom22_deltaf of ThermoCoeff_HIC (pole masses,
// mode_mass_sample = 0, ratio_min_mass_mu_T = 0).
#ifndef SRC_DELTAFCOEFFICIENTS_H_
#define SRC_DELTAFCOEFFICIENTS_H_

#include <vector>

#include "HRGThermo.h"

//! delta f coefficients at one (T, muB, muQ, muS). Units follow
//! ThermoCoeff_HIC and iSS: GeV and fm.
struct DeltafCoefficients {
    // Chapman-Enskog: delta f_bulk = Pi f0 (1 +- f0) ((1/3 - c2_hat) E^2
    //   - m^2/3)/(zeta_hat E T), delta f_shear = pi^{mu nu} p_mu p_nu
    //   f0 (1 +- f0)/(2 eta_hat E T)
    double c2_hat;      // J31/J30
    double zeta_hat;    // GeV/fm^3
    double eta_hat;     // GeV/fm^3 (beta_pi)
    // 22 moments: delta f_shear = pi^{mu nu} p_mu p_nu f0 (1 +- f0) eps_shear,
    //   delta f_bulk = Pi f0 (1 +- f0) ((eps_Pi_uu - eps_Pi_tr) E^2
    //   + eps_Pi_tr m^2 + (eps_Pi_B B + eps_Pi_S S + eps_Pi_Q Q) E)
    double eps_shear;
    double eps_Pi_uu;
    double eps_Pi_tr;
    double eps_Pi_B;
    double eps_Pi_S;
    double eps_Pi_Q;
    // pressure and energy density of the same series, GeV/fm^3 (checks)
    double P, e;
};

class DeltafCoefficientCalculator {
 public:
    //! nTermsMax: the most terms of the quantum-statistics series. A
    //! series stops once e^{l(mu - m)/T} is below 1e-15 of its first
    //! term, so the coefficients are for exact Bose/Fermi statistics.
    //! (ThermoCoeff_HIC stops after 20 terms; the EoS tables use 5. Both
    //! cut a boson near mu = m short: for a kaon at mu = m - 0.01 GeV and
    //! T = 0.07 GeV, 20 terms leave zeta_hat 1.7% off and 5 terms 21%.)
    //! A fermion with |mu| > m gets one term, as in the EoS.
    explicit DeltafCoefficientCalculator(
        const std::vector<HadronSpecies> &species, int nTermsMax = 1000);

    //! mu = (muB, muQ, muS) [GeV], with |mu_i| < m_i for every species.
    //! Thread-safe.
    DeltafCoefficients compute(double T, const double mu[3]) const;

 private:
    std::vector<HadronSpecies> species_;
    int nTermsMax_;
};

#endif  // SRC_DELTAFCOEFFICIENTS_H_
