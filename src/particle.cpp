// Copyright 2016 Chun Shen
#include <gsl/gsl_sf_bessel.h>
#include <gsl/gsl_sf_expint.h>

#include <iostream>
#include <string>
#include <cstdlib>
#include <cmath>

#include "./particle.h"

using namespace std;

particle::particle(int monval_in, string name_in, double mass_in,
                   double width_in, int gspin_in, int baryon_in,
                   int strange_in, int charm_in, int bottom_in,
                   int gisospin_in, int charge_in, int NdecayChannel_in) {
    hbarC = 0.19733;
    trunOrder_ = 5;
    nTerms_ = trunOrder_;
    monval = monval_in;
    name = name_in;
    mass = mass_in;
    width = width_in;
    gspin = gspin_in;
    baryon = baryon_in;
    strange = strange_in;
    charm = charm_in;
    bottom = bottom_in;
    gisospin = gisospin_in;
    charge = charge_in;
    NdecayChannel = NdecayChannel_in;
    stable = 0;
    stable_yield = 0.0;
    yieldCached.resize(trunOrder_, 0.);

    // determine Bose/Fermi statistic for particle
    if (baryon == 0) {
       sign = -1;
    } else {
       sign = 1;
    }

    decays_branchratio.resize(NdecayChannel, 0.);
    decays_Npart.resize(NdecayChannel, 0);
    channelIdx_ = 0;
}


void particle::addResonancedecays(double branchratio, int Npart,
                                  int* decayChannelparts) {
// add resonance decay channel for particle
    if (channelIdx_ > NdecayChannel-1) {
        cout << "Warning: channelidx exceed number of decay channels! "
             << "Please check" << endl;
        exit(1);
    }
    decays_branchratio[channelIdx_] = branchratio;
    decays_Npart[channelIdx_] = Npart;

    std::vector<int> decayPart(Npart, 0);
    for (int i = 0; i < Npart; i++) {
       decayPart[i] = decayChannelparts[i];
    }
    decays_part.push_back(decayPart);
    channelIdx_++;

    if (NdecayChannel == 1 && decays_Npart[0] == 1
        && decays_part[0][0] == monval
        && fabs(branchratio - 1.0) < 1e-15) {
        // particle is stable
        stable = 1;
    }
}


int particle::getAntiparticleMonval() {
// return the corresponding anti-particle' Monte-Carlo value
    if (baryon == 0 && charge == 0 && strange == 0)
        return(monval);
    else
        return(-monval);
}


void particle::calculateChemicalpotential(double mu_B, double mu_S,
                                          double mu_Q) {
    mu_ = mu_B*baryon + mu_S*strange + mu_Q*charge;
    // The quantum-statistics series sum_n lambda^n K_2(n m/T) converges only
    // for |mu| < m. Re-evaluate the number of terms on every call so that a
    // single large-mu point does not affect later points.
    nTerms_ = trunOrder_;
    if (std::abs(mu_) > mass) {
        cout << "Warning: |mu| > mass for " << name << ": mu = " << mu_
             << " GeV, mass = " << mass << " GeV (muB = " << mu_B
             << " GeV, muS = " << mu_S << " GeV, muQ = " << mu_Q
             << " GeV). ";
        if (sign == 1) {
            // fermion: fall back to the Boltzmann (first-order) term
            nTerms_ = 1;
            cout << "Using the Boltzmann approximation." << endl;
        } else {
            cout << "Bose series diverges; results are unphysical." << endl;
        }
    }
}


//! this function compute particle thermal yield at given T, mu
void particle::calculateParticleYield(double Temperature, double mu_B,
                                      double mu_S, double mu_Q) {
    double beta = 1./Temperature;
    double prefactor = gspin/(2*M_PI*M_PI)/hbarC/hbarC/hbarC;
    double mbeta = mass*beta;
    double prefactor_Neq = mass*mass*Temperature;

    // cache all mu-independent terms, so that
    // calculateParticleYieldFugacity works for any mu at this temperature.
    // The scaled Bessel functions exp(x) K_n(x) are combined with
    // exp(n (mu - m)/T) instead of computing lambda^n and K_n(n m/T)
    // separately, which overflows/underflows to inf*0 = NaN at low T.
    for (int n = 1; n <= trunOrder_; n++) {
        double arg = n*mbeta;  // argument inside bessel functions
        double theta = pow(-sign, n-1);
        double K_2 = gsl_sf_bessel_Kn_scaled(2, arg);
        yieldCached[n-1] = prefactor*prefactor_Neq*theta/n*K_2;
    }
    calculateParticleYieldFugacity(Temperature, mu_B, mu_S, mu_Q);
}


//! compute the particle yield using the cached terms from the last call
//! to calculateParticleYield (must be at the same temperature)
void particle::calculateParticleYieldFugacity(double T, double muB, double muS,
                                              double muQ) {
    double N_eq = 0.0;                  // equilibrium contribution
    calculateChemicalpotential(muB, muS, muQ);
    double lambda = exp((mu_ - mass)/T);  // fugacity times exp(-m/T)
    double fugacity = 1;
    for (int n = 1; n <= nTerms_; n++) {
        fugacity *= lambda;
        N_eq += fugacity*yieldCached[n-1];
    }
    yield = N_eq;
}


double particle::calculateEnergydensity(double Temperature) {
    double results;
    results = 0.0;
    double prefactor = gspin/(2*M_PI*M_PI)*pow(mass, 4);
    for (int j = 0; j < nTerms_; j++) {
        double arg = (j+1)*mass/Temperature;
        double boltz = exp((j+1)*(mu_ - mass)/Temperature);
        results += (pow((-1.0)*sign, j)*boltz
                    *(3.*gsl_sf_bessel_Kn_scaled(2, arg)/(arg*arg)
                      + gsl_sf_bessel_Kn_scaled(1, arg)/arg));
    }
    results = results*prefactor;
    ed = results/pow(hbarC, 3);    // unit: GeV/fm^3
    return(ed);
}


double particle::calculatePressure(double Temperature) {
    double results;
    results = 0.0;
    double prefactor = gspin/(2*M_PI*M_PI)*pow(mass, 2)*pow(Temperature, 2);
    for (int j = 0; j < nTerms_; j++) {
        double arg = (j+1)*mass/Temperature;
        double boltz = exp((j+1)*(mu_ - mass)/Temperature);
        results += (pow((-1.0)*sign, j)/pow(j+1., 2)
                    *boltz*gsl_sf_bessel_Kn_scaled(2, arg));
    }
    results = results*prefactor;
    pressure = results/pow(hbarC, 3);    // unit : GeV/fm^3
    return(pressure);
}


//! calculate the entropy density using the first law of thermodynamics
//! at give T and mu
double particle::calculateEntropydensity(double Temperature) {
    sd = (ed + pressure - mu_*yield)/Temperature;    // unit : 1/fm^3
    return(sd);
}


// The mu-derivatives below are taken at fixed T and use the chemical
// potential mu_ and the number of terms nTerms_ from the last call to
// calculateChemicalpotential (e.g. via calculateParticleYield).

//! calculate the first order derivative dn/dmu [1/(GeV fm^3)]
double particle::calculate_dndmu(double Temperature) {
    double results;
    results = 0.0;
    double prefactor = gspin/(2*M_PI*M_PI)*mass*mass;
    for (int j = 0; j < nTerms_; j++) {
        double arg = (j+1)*mass/Temperature;
        double boltz = exp((j+1)*(mu_ - mass)/Temperature);
        results +=
            pow((-1.0)*sign, j)*boltz*gsl_sf_bessel_Kn_scaled(2, arg);
    }
    results = results*prefactor/pow(hbarC, 3);
    return(results);
}


//! calculate the first order derivative d(P/T)/dmu = n/T [1/(GeV fm^3)]
double particle::calculate_dPoverTdmu(double Temperature) {
    double results;
    results = 0.0;
    double prefactor = gspin/(2*M_PI*M_PI)*mass*mass;
    for (int j = 0; j < nTerms_; j++) {
        double arg = (j+1)*mass/Temperature;
        double boltz = exp((j+1)*(mu_ - mass)/Temperature);
        results += (pow((-1.0)*sign, j)*boltz/(j+1)
                    *gsl_sf_bessel_Kn_scaled(2, arg));
    }
    results = results*prefactor/pow(hbarC, 3);
    return(results);
}


//! calculate the first order derivative d(e/T)/dmu [1/(GeV fm^3)]
double particle::calculate_deoverTdmu(double Temperature) {
    double results;
    results = 0.0;
    double prefactor = (gspin/(2*M_PI*M_PI)*pow(mass, 4)
                        /(Temperature*Temperature));
    for (int j = 0; j < nTerms_; j++) {
        double arg = (j+1)*mass/Temperature;
        double boltz = exp((j+1)*(mu_ - mass)/Temperature);
        results += (pow((-1.0)*sign, j)*boltz*(j+1)
                    *(3*gsl_sf_bessel_Kn_scaled(2, arg)/(arg*arg)
                      + gsl_sf_bessel_Kn_scaled(1, arg)/arg));
    }
    results = results*prefactor/pow(hbarC, 3);
    return(results);
}


//! calculate the first order derivative ds/dmu [1/(GeV fm^3)]
//! s = (e + P - mu n)/T and dP/dmu = n give
//! ds/dmu = d(e/T)/dmu - (mu/T) dn/dmu
double particle::calculate_dsdmu(double Temperature) {
    double deoverTdmu = calculate_deoverTdmu(Temperature);
    double dndmu = calculate_dndmu(Temperature);
    double dsdmu = deoverTdmu - mu_/Temperature*dndmu;
    return(dsdmu);
}
