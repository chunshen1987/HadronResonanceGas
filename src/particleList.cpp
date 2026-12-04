// Copyright 2016 Chun Shen

#include <iostream>
#include <sstream>
#include <string>
#include <fstream>
#include <cmath>
#include <iomanip>

#include <sys/stat.h>
#include <algorithm>
#include <array>

#include "particleList.h"
#include "DeltafCoefficients.h"

using namespace std;

particleList::particleList(string particleTableName) {
    particleListFilename = particleTableName;  // filename of pdg data file
    readParticlelistTable(particleListFilename);
    sort_particle_list_in_particle_mass();
    calculate_particle_decay_probability();
}

particleList::~particleList() {
    // stable_particle_list only holds pointers that are also in partList
    for (auto p : partList)
        delete p;
    partList.clear();
    stable_particle_list.clear();
}

void particleList::readParticlelistTable(string tableName) {
// read in particle information from pdg data file
    cout << "Reading in particle resonance decay table...";
    ifstream resofile(tableName.c_str());
    if (!resofile.is_open()) {
        cout << endl << "Error: can not open the particle table file: "
             << tableName << " (run from the repository root?)" << endl;
        exit(1);
    }
    int monval;
    string name;
    double mass, width;
    int gspin, gisospin;
    int baryon, strange, charm, bottom, charge;
    int decays, decayNpart;
    double decayBranchratio;
    int decayPart[5] = {0, 0, 0, 0, 0};

    int dummy_int;
    while (resofile >> monval) {
        resofile >> name >> mass >> width >> gspin >> baryon >> strange
                 >> charm >> bottom >> gisospin >> charge >> decays;
        if (!resofile) {
            cout << endl << "Error: malformed particle entry for monval = "
                 << monval << " in " << tableName << endl;
            exit(1);
        }
        partList.push_back(
            new particle(monval, name, mass, width, gspin, baryon, strange,
                         charm, bottom, gisospin, charge, decays));
        if (baryon == 1) {
            ostringstream antiname;
            antiname << "Anti-" << name;
            partList.push_back(
                new particle(-monval, antiname.str(), mass, width, gspin,
                             -baryon, -strange, -charm, -bottom, gisospin,
                             -charge, decays));
        }
        for (int j = 0; j < decays; j++) {
            resofile >> dummy_int;
            resofile >> decayNpart;
            resofile >> decayBranchratio;
            resofile >> decayPart[0];
            resofile >> decayPart[1];
            resofile >> decayPart[2];
            resofile >> decayPart[3];
            resofile >> decayPart[4];
            if (!resofile) {
                cout << endl << "Error: malformed decay channel " << j
                     << " for monval = " << monval << " in " << tableName
                     << endl;
                exit(1);
            }
            decayNpart = abs(decayNpart);

            int* tempptr = new int[decayNpart];
            for (int ipart = 0; ipart < decayNpart; ipart++)
                tempptr[ipart] = decayPart[ipart];

            if (baryon == 0) {
                partList.back()->addResonancedecays(decayBranchratio,
                                                    decayNpart, tempptr);
            } else {
                partList.at(partList.size()-2)->addResonancedecays(
                                        decayBranchratio, decayNpart, tempptr);
                for (int ipart = 0; ipart < decayNpart; ipart++) {
                    int particleId = get_particle_idx(tempptr[ipart]);
                    tempptr[ipart] =
                            partList[particleId]->getAntiparticleMonval();
                }
                partList.back()->addResonancedecays(decayBranchratio,
                                                    decayNpart, tempptr);
            }
            delete [] tempptr;
        }
    }
    if (!resofile.eof()) {
        cout << endl << "Error: failed to read " << tableName
             << " after monval = " << monval << endl;
        exit(1);
    }
    resofile.close();
    delete partList.front();           // delete gamma
    partList.erase(partList.begin());
    cout << "done! Antiparticles are added!" << endl;
    cout << "There are totally " << partList.size() << " particles." << endl;
    return;
}

void particleList::sort_particle_list_in_particle_mass() {
    for (int i = 1; i < partList.size(); i++) {
        int k = i;
        int j = i - 1;
        while (j >= 0 && partList[k]->getMass() < partList[j]->getMass()) {
            particle* temp = partList[j];
            partList[j] = partList[k];
            partList[k] = temp;
            k--;
            j--;
        }
    }
    // for (int i = 0; i < partList.size(); i++) {
    //     cout << partList[i]->getMass() << endl;
    // }
    // exit(0);
}

void particleList::calculate_particle_decay_probability() {
    for (int i = 0; i < partList.size(); i++) {
        if (partList[i]->getStable() == 1) {
            stable_particle_list.push_back(partList[i]);
        }
    }
    int Nstable = stable_particle_list.size();
    // cout << "there are " << Nstable << " stable particles." << endl;
    // for (int i = 0; i < Nstable; i++) {
    //     cout << "stable particle name: " << stable_particle_list[i]->getName()
    //          << endl;
    // }

    for (int i = 0; i < partList.size(); i++) {
        partList[i]->create_decay_probability_array(Nstable);
        for (int j = 0; j < Nstable; j++) {
            if (partList[i]->getMonval()
                == stable_particle_list[j]->getMonval()) {
                partList[i]->setStable(1);
                partList[i]->set_decay_probability(j, 1.0);
                break;
            }
        }
    }

    for (int i = 0; i < partList.size(); i++) {
        if (partList[i]->getStable() == 0) {  // unstable resonances
            double* temp = new double[Nstable];
            for (int j = 0; j < Nstable; j++)
                temp[j] = 0.0;
            for (int j = 0; j < partList[i]->getNdecayChannel(); j++) {
                for (int k = 0; k < abs(partList[i]->getdecaysNpart(j)); k++) {
                    if (partList[i]->getdecays_part(j, k) == 22)
                        continue;
                    for (int l = 0; l < partList.size(); l++) {
                        if (partList[i]->getdecays_part(j, k)
                                   == partList[l]->getMonval()) {
                            for (int m = 0; m < Nstable; m++)
                                temp[m] += (
                                    partList[i]->getdecays_branchratio(j)
                                    *partList[l]->getdecay_probability(m));
                            break;
                        }
                        if (l > i) {
                                cout << "decay: " << partList[l]->getMonval()
                                     << "   " << partList[i]->getMonval()
                                     << "   "
                                     << partList[i]->getdecays_part(j, k)
                                     << endl;
                        }
                    }
                }
            }
            for (int j = 0; j < Nstable; j++)
                partList[i]->set_decay_probability(j, temp[j]);
            delete [] temp;
        }
    }
}

void particleList::calculate_particle_decays() {
    for (int j = 0; j < stable_particle_list.size(); j++) {
        double stable_yield = 0.;
        for (int k = 0; k < partList.size(); k++) {
            stable_yield += (partList[k]->getdecay_probability(j)
                             *partList[k]->getParticleYield());
        }
        stable_particle_list[j]->set_particle_stable_yield(stable_yield);
    }
    //for (int i = 0; i < stable_particle_list.size(); i++) {
    //    cout << "stable particle name: " << stable_particle_list[i]->getName()
    //         << ", yield: "
    //         << stable_particle_list[i]->get_particle_stable_yield()
    //         << ", thermal yield:" 
    //         << stable_particle_list[i]-> getParticleYield()
    //         << endl;
    //}
}

void particleList::output_particle_chemical_potentials(
                                                Chemical_potential* mu_tb) {
    ofstream particle_mu_table("chemical_potentials.dat");
    // output names
    particle_mu_table << scientific << setw(18) << setprecision(8)
                      << 0.0 << "    ";
    for (int i = 0; i < partList.size(); i++) {
        particle_mu_table << scientific << setw(18) << setprecision(8)
                         << partList[i]->getName() << "    ";
    }
    particle_mu_table << endl;
    // output mass
    particle_mu_table << scientific << setw(18) << setprecision(8)
                      << 0.0 << "    ";
    for (int i = 0; i < partList.size(); i++) {
        particle_mu_table << scientific << setw(18) << setprecision(8)
                          << partList[i]->getMass() << "    ";
    }
    particle_mu_table << endl;
    // output baryon number
    particle_mu_table << scientific << setw(18) << setprecision(8)
                      << 0.0 << "    ";
    for (int i = 0; i < partList.size(); i++) {
        particle_mu_table << scientific << setw(18) << setprecision(8)
                          << partList[i]->getBaryon() << "    ";
    }
    particle_mu_table << endl;

    double Ti = 0.1;
    double Tf = 0.2;
    double dT = 0.001;
    int nT = (Tf - Ti)/dT + 1;
    for (int i = 0 ; i < nT; i++) {
        double T_local = Ti + i*dT;
        calculate_particle_chemical_potential(T_local, mu_tb);
        // calculate_particle_chemical_potential2(T_local, mu_tb);
        particle_mu_table << scientific << setw(18) << setprecision(8)
                          << T_local << "    ";
        for (int j = 0; j < partList.size(); j++)
            particle_mu_table << scientific << setw(18) << setprecision(8)
                              << partList[j]->getMu() << "    ";
        particle_mu_table << endl;
    }
    particle_mu_table.close();
}

void particleList::calculate_particle_chemical_potential2(
                            double Temperature, Chemical_potential* mu_tb) {
    int Nstable = mu_tb->get_Nstable();
    double *mu_stable = new double[Nstable];
    mu_tb->output_stable_mu(Temperature, mu_stable);
    for (int i = 0; i < partList.size() ; i++) {
        double mu_temp = 0.0;
        for (int j = 0; j < Nstable; j++)
            mu_temp += partList[i]->getdecay_probability(j)*mu_stable[j];
        partList[i]->setMu(mu_temp);
    }
    delete [] mu_stable;
}

void particleList::calculate_particle_chemical_potential(
                        double Temperature, Chemical_potential* mu_tb) {
    int N_mu = mu_tb->get_Nstable();
    double *mu_stable = new double[N_mu];
    mu_tb->output_stable_mu(Temperature, mu_stable);

    int Nstable_particle;
    int Idummy;
    char cdummy[256];
    ifstream particletable("EOS/EOS_particletable.dat");
    particletable >> Nstable_particle;
    if (N_mu != Nstable_particle) {
       cout << "chemical potential table is not compatible with "
            << "EOS_particletable.dat" << endl;
       exit(1);
    }
    double *stable_particle_monval = new double[Nstable_particle];
    for (int i = 0; i < Nstable_particle; i++) {
        particletable >> Idummy >> stable_particle_monval[i];
        particletable.getline(cdummy, 256);
    }
    particletable.close();

    for (int i = 0; i < Nstable_particle; i++)
        for (int j = 0; j < partList.size(); j++)
            if (partList[j]->getMonval() == stable_particle_monval[i]) {
                partList[j]->setStable(1);
                partList[j]->setMu(mu_stable[i]);
                break;
            }
    for (int i = 0; i < partList.size() ; i++) {
        double mu_temp = 0.0;
        if (partList[i]->getStable() == 0) {
            for (int j=0; j < partList[i]->getNdecayChannel(); j++) {
                for (int k=0; k < abs(partList[i]->getdecaysNpart(j)); k++) {
                    for (int l=0; l < partList.size(); l++) {
                        if (partList[i]->getdecays_part(j, k)
                            == partList[l]->getMonval()) {
                            mu_temp += (
                                    partList[i]->getdecays_branchratio(j)
                                    *partList[l]->getMu());
                            break;
                        }
                    if (l == (partList.size() - 1)
                                   && partList[i]->getdecays_part(j, k) != 22)
                        cout << "warning: can not find particle "
                             << partList[i]->getdecays_part(j, k) << endl;
                    }
                }
            }
            partList[i]->setMu(mu_temp);
        }
    }

    delete [] stable_particle_monval;
    delete [] mu_stable;
}

int particleList::get_particle_idx(int particle_monval) {
// return the idx in particleList for given particle Monte-Carlo number
    for (int i = 0; i < partList.size(); i++)
        if (partList[i]->getMonval() == particle_monval)
            return(i);
    cout << "Warning: can not find particle " << particle_monval << endl;
    exit(1);
}


//! calculate particle chemical potentials
//! need to add support for partial chemical equilibrium
void particleList::calculate_particle_mu(double mu_B, double mu_S,
                                         double mu_Q) {
    #pragma omp parallel for
    for (int i = 0; i < partList.size(); i++)
        partList[i]->calculateChemicalpotential(mu_B, mu_S, mu_Q);
}


//! calculate particle yield
void particleList::calculate_particle_yield(double Temperature, double mu_B,
                                            double mu_S, double mu_Q) {
    #pragma omp parallel for
    for (int i = 0; i < partList.size(); i++)
        partList[i]->calculateParticleYield(Temperature, mu_B, mu_S, mu_Q);
}


//! calculate particle yield when only mu changed
void particleList::calculate_particle_yieldFugacity(
        double Temperature, double mu_B, double mu_S, double mu_Q) {
    #pragma omp parallel for
    for (int i = 0; i < partList.size(); i++) {
        partList[i]->calculateParticleYieldFugacity(Temperature, mu_B,
                                                    mu_S, mu_Q);
    }
}


double particleList::calculateSystemNetbaryonDensity() {
    double result = 0.0;
    #pragma omp parallel for reduction(+:result)
    for (int i = 0; i < partList.size(); i++) {
        result += partList[i]->getBaryon()*partList[i]->getParticleYield();
    }
    return(result);
}


double particleList::calculateSystemNetStrangenessDensity() {
    double result = 0.0;
    #pragma omp parallel for reduction(+:result)
    for (int i = 0; i < partList.size(); i++) {
        result += (partList[i]->getStrangeness()
                   *partList[i]->getParticleYield());
    }
    return(result);
}


double particleList::calculateSystemNetElectricChargeDensity() {
    double result = 0.0;
    #pragma omp parallel for reduction(+:result)
    for (int i = 0; i < partList.size(); i++) {
        result += (partList[i]->getElectricCharge()
                   *partList[i]->getParticleYield());
    }
    return(result);
}


//! calculate the energy density of the system at given T and mu
double particleList::calculateSystemenergyDensity(double Temperature) {
    double result = 0.0e0;
    #pragma omp parallel for reduction(+:result)
    for (int i = 0; i < partList.size(); i++) {
        result += partList[i]->calculateEnergydensity(Temperature);
    }
    return(result);
}


//! calculate the pressure of the system at given T and mu
double particleList::calculateSystemPressure(double Temperature) {
    double result = 0.0e0;
    #pragma omp parallel for reduction(+:result)
    for (int i = 0; i < partList.size(); i++) {
        result += partList[i]->calculatePressure(Temperature);
    }
    return(result);
}


//! calculate the entropy density of the system at given T and mu
double particleList::calculateSystementropyDensity(double Temperature) {
    double result = 0.0e0;
    #pragma omp parallel for reduction(+:result)
    for (int i = 0; i < partList.size(); i++) {
        result += partList[i]->calculateEntropydensity(Temperature);
    }
    return(result);
}


//! Find muS such that the net strangeness density equals nS at the given
//! (T, muB, muQ). Requires calculate_particle_yield() at temperature T
//! beforehand. Returns false (and sets muS to the closer search bound) if
//! there is no solution inside the search window.
bool particleList::findMuSFromNS(double T, double muB, double muQ,
                                 double nS, double &muS) {
    // the limit was set by Lambda mass = 1.116 GeV
    // muS + muB < m_Lambda and muB_max = 0.8 GeV
    const double muS_low = -0.15;
    const double muS_high = 0.35;
    const int maxIter = 200;
    double muS_min = muS_low;
    double muS_max = muS_high;
    calculate_particle_yieldFugacity(T, muB, muS_min, muQ);
    double nS_min = calculateSystemNetStrangenessDensity();
    calculate_particle_yieldFugacity(T, muB, muS_max, muQ);
    double nS_max = calculateSystemNetStrangenessDensity();
    if ((nS - nS_min)*(nS - nS_max) > 0) {
        cout << "Warning: no solution for nS = " << nS << " 1/fm^3, with T = "
             << T << " GeV, muB = " << muB << " GeV, muQ = " << muQ
             << " GeV. nS_min(muS=" << muS_low << "GeV) = " << nS_min
             << " 1/fm^3, nS_max(muS=" << muS_high << "GeV) = " << nS_max
             << " 1/fm^3." << endl;
        muS = (std::abs(nS - nS_min) < std::abs(nS - nS_max)
               ? muS_low : muS_high);
        return false;
    }
    double muS_mid = 0;
    double nS_mid = 0;
    double nB_mid = 0;
    int iter = 0;
    do {
        muS_mid = (muS_min + muS_max)/2.;
        calculate_particle_yieldFugacity(T, muB, muS_mid, muQ);
        nS_mid = calculateSystemNetStrangenessDensity();
        nB_mid = std::abs(calculateSystemNetbaryonDensity());
        if ((nS - nS_mid)*(nS - nS_max) > 0) {
            muS_max = muS_mid;
            nS_max = nS_mid;
        } else {
            muS_min = muS_mid;
            nS_min = nS_mid;
        }
        iter++;
    } while (std::abs(muS_max - muS_min) > 1e-10 && iter < maxIter
             && (std::abs(nS_mid - nS) > 1e-8
                 || std::abs((nS_mid - nS)/(nB_mid + 1e-16)) > 1e-4));
    muS = muS_mid;
    return true;
}


//! Find (muS, muQ) such that the net strangeness density equals nS and
//! nQ/nB equals nQovernBRatio at the given (T, muB). Requires
//! calculate_particle_yield() at temperature T beforehand. Returns false
//! if no solution is found; muS and muQ then hold the best estimate.
bool particleList::findMuSMuQFromNSNQ(double T, double muB, double nS,
                                      double nQovernBRatio,
                                      double &muS, double &muQ) {
    if (std::abs(muB) < 1e-4) {
        muS = 0.;
        muQ = 0.;
        return true;
    }
    const double muQ_low = -0.1;
    const double muQ_high = 0.1;
    const int maxIter = 200;
    double muQ_min = muQ_low;
    double muQ_max = muQ_high;
    double muS_min = 0.;
    double muS_max = 0.;
    bool ok_min = findMuSFromNS(T, muB, muQ_min, nS, muS_min);
    bool ok_max = findMuSFromNS(T, muB, muQ_max, nS, muS_max);
    calculate_particle_yieldFugacity(T, muB, muS_min, muQ_min);
    double nQ_min = calculateSystemNetElectricChargeDensity();
    double nB_min = std::abs(calculateSystemNetbaryonDensity());
    calculate_particle_yieldFugacity(T, muB, muS_max, muQ_max);
    double nQ_max = calculateSystemNetElectricChargeDensity();
    double nB_max = std::abs(calculateSystemNetbaryonDensity());

    double r_min = nQ_min/(nB_min + 1e-16);
    double r_max = nQ_max/(nB_max + 1e-16);
    if ((nQovernBRatio - r_min)*(nQovernBRatio - r_max) > 0) {
        cout << "Warning: no solution for nS = " << nS << " 1/fm^3, nQ/nB = "
             << nQovernBRatio << ", with T = "
             << T << " GeV, muB = " << muB << " GeV. "
             << "nQ/nB(muQ=" << muQ_low << "GeV) = " << r_min
             << ", nQ = " << nQ_min << ", nB = " << nB_min
             << ", nQ/nB(muQ=" << muQ_high << "GeV) = " << r_max
             << ", nQ = " << nQ_max << ", nB = " << nB_max
             << endl;
        if (std::abs(nQovernBRatio - r_min) < std::abs(nQovernBRatio - r_max)) {
            muQ = muQ_min;
            muS = muS_min;
        } else {
            muQ = muQ_max;
            muS = muS_max;
        }
        return false;
    }
    double muQ_mid = 0;
    double muS_mid = 0;
    double r_mid = 0;
    bool ok_mid = true;
    int iter = 0;
    do {
        muQ_mid = (muQ_min + muQ_max)/2.;
        ok_mid = findMuSFromNS(T, muB, muQ_mid, nS, muS_mid);
        calculate_particle_yieldFugacity(T, muB, muS_mid, muQ_mid);
        double nQ_mid = calculateSystemNetElectricChargeDensity();
        double nB_mid = std::abs(calculateSystemNetbaryonDensity());
        r_mid = nQ_mid/(nB_mid + 1e-16);
        if ((nQovernBRatio - r_mid)*(nQovernBRatio - r_max) > 0) {
            muQ_max = muQ_mid;
            r_max = r_mid;
        } else {
            muQ_min = muQ_mid;
            r_min = r_mid;
        }
        iter++;
    } while (std::abs(r_mid - nQovernBRatio) > 1e-4
             && std::abs(muQ_max - muQ_min) > 1e-10 && iter < maxIter);
    muS = muS_mid;
    muQ = muQ_mid;
    bool converged = std::abs(r_mid - nQovernBRatio) <= 1e-4;
    if (!converged) {
        cout << "Warning: nQ/nB did not converge at T = " << T
             << " GeV, muB = " << muB << " GeV: nQ/nB = " << r_mid
             << " (target " << nQovernBRatio << "), muQ = " << muQ
             << " GeV, muS = " << muS << " GeV." << endl;
    }
    return converged && ok_mid;
}


void particleList::calculateSystemEOS(double mu_B, double mu_S, double mu_Q) {
// calculate the EOS of given system, e,p,s as functions of T
// at given mu_B and mu_S and mu_Q
    cout << "calculate the EOS of the system with muB = " << mu_B
         << " GeV and mu_S = " << mu_S << " GeV .... " << endl;

    int nT = 181;
    double T_i = 0.01;         // unit: (GeV)
    double T_f = 0.19;          // unit: (GeV)
    double dT = (T_f - T_i)/(nT - 1);
    std::vector<double> temp_ptr(nT, 0.);
    std::vector<double> ed_ptr(nT, 0.);
    std::vector<double> sd_ptr(nT, 0.);
    std::vector<double> pressure_ptr(nT, 0.);
    std::vector<double> net_baryon_ptr(nT, 0.);
    std::vector<double> cs2_ptr(nT, 0.);
    for (int i = 0; i < nT; i++) {
        temp_ptr[i] = T_i + i*dT;
        calculate_particle_yield(temp_ptr[i], mu_B, mu_S, mu_Q);
        net_baryon_ptr[i] = calculateSystemNetbaryonDensity();
        ed_ptr[i] = calculateSystemenergyDensity(temp_ptr[i]);
        pressure_ptr[i] = calculateSystemPressure(temp_ptr[i]);
        sd_ptr[i] = calculateSystementropyDensity(temp_ptr[i]);
    }
    // calculate speed of sound cs^2 = dP/de
    for (int i = 0; i < nT - 1; i++)
        cs2_ptr[i] = ((pressure_ptr[i+1] - pressure_ptr[i])
                      /(ed_ptr[i+1] - ed_ptr[i] + 1e-30));
    cs2_ptr[nT-1] = cs2_ptr[nT-2];

    // output EOS table
    ostringstream EOSfilename;
    EOSfilename << "./EOS_muB_" << mu_B << "_muS_" << mu_S << ".dat";
    ofstream output(EOSfilename.str().c_str());
    output << "# T [GeV]  e [GeV/fm^3]  nB [1/fm^3]  s [1/fm^3]  P [GeV/fm^3]"
           << "  cs^2" << endl;
    for (int i = 0; i < nT; i++)
        output << scientific << setw(20) << setprecision(8)
               << temp_ptr[i] << "   "
               << ed_ptr[i] << "   " << net_baryon_ptr[i] << "  "
               << sd_ptr[i] << "   " << pressure_ptr[i] << "   "
               << cs2_ptr[i] << endl;
    output.close();
}


void particleList::calculateSystemEOSfromTable(
    std::vector<std::vector<double>> &points) {
    // calculate the EOS of given system, e, p, s
    // at given T, mu_B, mu_Q, and mu_S
    cout << "calculate the EOS of the system from table ... " << endl;

    int nPoints = points.size();
    std::vector<double> temp_ptr(nPoints, 0.);
    std::vector<double> ed_ptr(nPoints, 0.);
    std::vector<double> sd_ptr(nPoints, 0.);
    std::vector<double> pressure_ptr(nPoints, 0.);
    std::vector<double> net_baryon_ptr(nPoints, 0.);
    std::vector<double> net_electric_ptr(nPoints, 0.);
    std::vector<double> net_strangeness_ptr(nPoints, 0.);
    for (int i = 0; i < nPoints; i++) {
        double T_local = points[i][0];
        double muB_local = points[i][1];
        double muQ_local = points[i][2];
        double muS_local = points[i][3];
        calculate_particle_yield(T_local, muB_local, muS_local, muQ_local);
        net_baryon_ptr[i] = calculateSystemNetbaryonDensity();
        ed_ptr[i] = calculateSystemenergyDensity(T_local);
        pressure_ptr[i] = calculateSystemPressure(T_local);
        sd_ptr[i] = calculateSystementropyDensity(T_local);
        net_electric_ptr[i] = calculateSystemNetElectricChargeDensity();
        net_strangeness_ptr[i] = calculateSystemNetStrangenessDensity();
    }

    // output EOS table
    const double HBARC = 0.19733;
    const double unitFac = HBARC*HBARC*HBARC;
    ostringstream EOSfilename;
    EOSfilename << "./EOS_table.dat";
    ofstream output(EOSfilename.str().c_str());
    output << "# T [GeV]  muB [GeV]  muQ [GeV]  muS [GeV] "
           << "e/T^4  nB/T^3  nQ/T^3  nS/T^3  P/T^4  s/T^3" << endl;
    for (int i = 0; i < nPoints; i++) {
        double T_local = points[i][0];
        double T4 = pow(T_local, 4);
        double T3 = pow(T_local, 3);
        double muB_local = points[i][1];
        double muQ_local = points[i][2];
        double muS_local = points[i][3];
        output << scientific << setw(20) << setprecision(8)
               << T_local << "   " << muB_local << "  " << muQ_local << "  "
               << muS_local << "   "
               << ed_ptr[i]/T4*unitFac << "   "
               << net_baryon_ptr[i]/T3*unitFac << "  "
               << net_electric_ptr[i]/T3*unitFac << "  "
               << net_strangeness_ptr[i]/T3*unitFac << "  "
               << pressure_ptr[i]/T4*unitFac << "   "
               << sd_ptr[i]/T3*unitFac
               << endl;
    }
    output.close();
}


//! Compute the EoS on a 4D grid of (T, muB, muQ, muS), all in GeV, and
//! write it to filename. Columns:
//!   T  muB  muQ  muS  e/T^4  nB/T^3  nQ/T^3  nS/T^3  P/T^4  s/T^3
//! (the same as calculateSystemEOSfromTable). Rows are ordered with T
//! slowest and muS fastest: row index = ((iT*nmuB + iB)*nmuQ + iQ)*nmuS + iS.
//! Rows are written as they are computed, so large grids need little memory.
void particleList::calculateSystemEOS4D(const GridAxis &T, const GridAxis &muB,
                                        const GridAxis &muQ,
                                        const GridAxis &muS,
                                        string filename) {
    const GridAxis* axes[4] = {&T, &muB, &muQ, &muS};
    const char* names[4] = {"T", "muB", "muQ", "muS"};
    for (int i = 0; i < 4; i++) {
        if (axes[i]->n < 1) {
            cout << "Error: calculateSystemEOS4D: the " << names[i]
                 << " grid needs at least one point." << endl;
            exit(1);
        }
    }
    if (T.min <= 0. || T.max <= 0.) {
        cout << "Error: calculateSystemEOS4D: the temperature grid must be "
             << "positive." << endl;
        exit(1);
    }

    long nPoints = static_cast<long>(T.n)*muB.n*muQ.n*muS.n;
    cout << "calculate the 4D EOS of the system on " << T.n << " x " << muB.n
         << " x " << muQ.n << " x " << muS.n << " = " << nPoints
         << " points (T, muB, muQ, muS) ..." << endl;

    ofstream output(filename.c_str());
    if (!output.is_open()) {
        cout << "Error: can not open the output file: " << filename << endl;
        exit(1);
    }
    output << "# T [GeV]  muB [GeV]  muQ [GeV]  muS [GeV]  "
           << "e/T^4  nB/T^3  nQ/T^3  nS/T^3  P/T^4  s/T^3" << endl;
    output << "# grid: nT = " << T.n << ", nmuB = " << muB.n
           << ", nmuQ = " << muQ.n << ", nmuS = " << muS.n
           << " (T slowest, muS fastest)" << endl;

    const double HBARC = 0.19733;
    const double unitFac = HBARC*HBARC*HBARC;
    for (int iT = 0; iT < T.n; iT++) {
        double T_local = T.value(iT);
        double T3 = T_local*T_local*T_local;
        double T4 = T3*T_local;
        cout << "computing for T = " << T_local << " GeV ..." << endl;
        // cache the mu-independent terms at this temperature
        calculate_particle_yield(T_local, 0., 0., 0.);
        for (int iB = 0; iB < muB.n; iB++) {
            double muB_local = muB.value(iB);
            for (int iQ = 0; iQ < muQ.n; iQ++) {
                double muQ_local = muQ.value(iQ);
                for (int iS = 0; iS < muS.n; iS++) {
                    double muS_local = muS.value(iS);
                    calculate_particle_yieldFugacity(T_local, muB_local,
                                                     muS_local, muQ_local);
                    double nB = calculateSystemNetbaryonDensity();
                    double nQ = calculateSystemNetElectricChargeDensity();
                    double nS = calculateSystemNetStrangenessDensity();
                    // e and P must be computed before s
                    double ed = calculateSystemenergyDensity(T_local);
                    double P = calculateSystemPressure(T_local);
                    double sd = calculateSystementropyDensity(T_local);
                    output << scientific << setw(20) << setprecision(8)
                           << T_local << "  " << muB_local << "  "
                           << muQ_local << "  " << muS_local << "  "
                           << ed/T4*unitFac << "  "
                           << nB/T3*unitFac << "  "
                           << nQ/T3*unitFac << "  "
                           << nS/T3*unitFac << "  "
                           << P/T4*unitFac << "  "
                           << sd/T3*unitFac << endl;
                }
            }
        }
    }
    output.close();
}


std::vector<HadronSpecies> particleList::getHadronSpecies() const {
    std::vector<HadronSpecies> species;
    for (auto p : partList) {
        species.push_back({p->getMass(),
                           static_cast<double>(p->getSpinfactor()),
                           p->getSign(), p->getBaryon(),
                           p->getElectricCharge(), p->getStrangeness()});
    }
    return(species);
}


namespace {

//! The HRG4D table format (version 3), read by iSS's EOS_4D class
//! (EOS_to_use = 20). A file holds, all in float32:
//!   a 16-value header {version = 3, m_N [GeV], Nx, number of blocks,
//!                      x0, zB0, zQ0, zS0, dx, dzB, dzQ, dzS,
//!                      Nx, NzB, NzQ, NzS},
//!   Nx 3x3 matrices G (row-major, one per x node),
//!   then the blocks, one value per grid node.
//! The grid is uniform in x = ln(e/(GeV/fm^3)) and in
//!   z_b = sum_a y_a G_ab(x),   y = m_N (nB, nQ, nS)/e,
//! with e in GeV/fm^3, n in 1/fm^3, and G(x) linear in x between the x
//! nodes. G(x) maps the scaled densities of the chemical-potential box
//! onto about [-1, 1]^3 at each e. Within a block zB varies fastest and
//! x slowest: index = ((ix*NzS + iS)*NzQ + iQ)*NzB + iB.
const float kHRG4DVersion = 3.f;
const int kHRG4DHeaderSize = 16;
const double kNucleonMass = 0.938;   // GeV, the m_N of y

bool invert3x3(const double m[3][3], double inv[3][3]) {
    const double det =
        m[0][0]*(m[1][1]*m[2][2] - m[1][2]*m[2][1])
        - m[0][1]*(m[1][0]*m[2][2] - m[1][2]*m[2][0])
        + m[0][2]*(m[1][0]*m[2][1] - m[1][1]*m[2][0]);
    if (!(std::abs(det) > 0.)) return(false);
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            const int i1 = (j + 1)%3, i2 = (j + 2)%3;
            const int j1 = (i + 1)%3, j2 = (i + 2)%3;
            inv[i][j] = (m[i1][j1]*m[i2][j2] - m[i1][j2]*m[i2][j1])/det;
        }
    }
    return(true);
}

struct HRG4DGrid {
    float header[kHRG4DHeaderSize];
    std::vector<float> G;   // Nx*9

    int count(int axis) const {return(static_cast<int>(header[12 + axis]));}
    long size() const {
        return static_cast<long>(count(0))*count(1)*count(2)*count(3);
    }
    //! (e [GeV/fm^3], nB, nQ, nS [1/fm^3]) at a node
    void node(long idx, double &e, double n[3]) const {
        int i[4];
        i[1] = idx % count(1);  idx /= count(1);
        i[2] = idx % count(2);  idx /= count(2);
        i[3] = idx % count(3);
        i[0] = static_cast<int>(idx / count(3));
        double u[4];
        for (int a = 0; a < 4; a++) u[a] = header[4 + a] + i[a]*header[8 + a];
        e = std::exp(u[0]);
        double g[3][3], ginv[3][3];
        for (int a = 0; a < 3; a++)
            for (int b = 0; b < 3; b++) g[a][b] = G[9*i[0] + 3*a + b];
        invert3x3(g, ginv);
        // y_a = sum_b z_b Ginv_ba
        for (int a = 0; a < 3; a++) {
            const double y = u[1]*ginv[0][a] + u[2]*ginv[1][a]
                             + u[3]*ginv[2][a];
            n[a] = y*e/header[1];
        }
    }
};

void writeHRG4DFile(const string &filename, const HRG4DGrid &grid,
                    const std::vector<const std::vector<float>*> &blocks) {
    float header[kHRG4DHeaderSize];
    std::copy(grid.header, grid.header + kHRG4DHeaderSize, header);
    header[3] = static_cast<float>(blocks.size());
    ofstream out(filename.c_str(), ios::binary);
    if (!out.is_open()) {
        cout << "Error: can not open the output file: " << filename << endl;
        exit(1);
    }
    out.write(reinterpret_cast<const char*>(header), sizeof(header));
    out.write(reinterpret_cast<const char*>(grid.G.data()),
              grid.G.size()*sizeof(float));
    for (const auto block : blocks) {
        out.write(reinterpret_cast<const char*>(block->data()),
                  block->size()*sizeof(float));
    }
    if (!out.good()) {
        cout << "Error: can not write " << filename << endl;
        exit(1);
    }
}

//! G at energy density eNode [GeV^4]: a least-squares linear map from mu
//! to y over a regular sample of the box |mu_a| <= muMax_a (each point at
//! the T with e(T, mu) = eNode), inverted and scaled so that the sample
//! spans [-1/pad, 1/pad] on each axis
void fitChargeMap(const std::vector<HadronSpecies> &species, double eNode,
                  const double muMax[3], double muMargin, double pad,
                  float G[9]) {
    const int nSample[3] = {9, 7, 9};
    std::vector<std::array<double, 6>> samples;   // mu, y
    HRGThermo thermo(species);
    for (int iB = 0; iB < nSample[0]; iB++)
    for (int iQ = 0; iQ < nSample[1]; iQ++)
    for (int iS = 0; iS < nSample[2]; iS++) {
        const double mu[3] = {
            muMax[0]*(2.*iB/(nSample[0] - 1) - 1.),
            muMax[1]*(2.*iQ/(nSample[1] - 1) - 1.),
            muMax[2]*(2.*iS/(nSample[2] - 1) - 1.)};
        if (!thermo.isValid(mu, muMargin)) continue;
        // e(T) at fixed mu increases with T: bisect in ln T
        double lnLo = std::log(0.005), lnHi = std::log(0.6);
        HRGThermo::State st;
        thermo.setTemperature(std::exp(lnHi));
        thermo.evaluate(mu, st);
        if (st.e < eNode) continue;
        for (int it = 0; it < 45; it++) {
            const double mid = 0.5*(lnLo + lnHi);
            thermo.setTemperature(std::exp(mid));
            thermo.evaluate(mu, st);
            if (st.e > eNode) lnHi = mid; else lnLo = mid;
        }
        thermo.setTemperature(std::exp(0.5*(lnLo + lnHi)));
        thermo.evaluate(mu, st);
        std::array<double, 6> s;
        for (int a = 0; a < 3; a++) {
            s[a] = mu[a];
            s[3 + a] = kNucleonMass*st.n[a]/st.e;
        }
        samples.push_back(s);
    }
    // y = mu A: A = (mu^T mu)^-1 mu^T y
    double mm[3][3] = {}, my[3][3] = {}, mmInv[3][3], A[3][3], Ainv[3][3];
    for (const auto &s : samples) {
        for (int a = 0; a < 3; a++) {
            for (int b = 0; b < 3; b++) {
                mm[a][b] += s[a]*s[b];
                my[a][b] += s[a]*s[3 + b];
            }
        }
    }
    if (samples.size() < 10 || !invert3x3(mm, mmInv)) {
        cout << "Error: invertSystemEOS4D: can not fit the charge map at e = "
             << eNode << " GeV^4." << endl;
        exit(1);
    }
    for (int a = 0; a < 3; a++)
        for (int b = 0; b < 3; b++)
            A[a][b] = mmInv[a][0]*my[0][b] + mmInv[a][1]*my[1][b]
                      + mmInv[a][2]*my[2][b];
    invert3x3(A, Ainv);
    double range[3] = {0., 0., 0.};
    for (const auto &s : samples) {
        for (int b = 0; b < 3; b++) {
            const double w = s[3]*Ainv[0][b] + s[4]*Ainv[1][b]
                             + s[5]*Ainv[2][b];
            range[b] = std::max(range[b], std::abs(w));
        }
    }
    for (int a = 0; a < 3; a++)
        for (int b = 0; b < 3; b++)
            G[3*a + b] = static_cast<float>(Ainv[a][b]/(pad*range[b]));
}

}  // namespace


//! Invert the EoS on the grid of iSS's 4D table (EOS_to_use = 20) and
//! write it in the HRG4D format above, with the blocks
//! {T [GeV], P/e, muB, muQ, muS [GeV]}.
//!
//! e = {min, max, n} in GeV/fm^3 is spaced logarithmically. At each e the
//! charge axes cover the chemical-potential box |muB| <= muMax[0],
//! |muQ| <= muMax[1], |muS| <= muMax[2] (GeV) with nB, nQ, nS points in
//! z in [-1, 1]; pad > 1 leaves a margin around the box.
//!
//! Nodes whose densities no hadron gas reaches with every |mu_i| <=
//! m_i - muMargin get the closest allowed solution; their number is
//! reported. See doc/2026-12-04-hrg4d-grid-scheme.md.
void particleList::invertSystemEOS4D(const GridAxis &e, int nB, int nQ,
                                     int nS, const double muMax[3],
                                     string outputFile, double muMargin,
                                     double pad) {
    if (e.n < 2 || !(e.max > e.min) || e.min <= 0. || nB < 2 || nQ < 2
        || nS < 2 || !(muMax[0] > 0.) || !(muMax[1] > 0.)
        || !(muMax[2] > 0.) || !(pad >= 1.)) {
        cout << "Error: invertSystemEOS4D: needs 0 < e.min < e.max, at "
             << "least two points per axis, positive muMax and pad >= 1."
             << endl;
        exit(1);
    }
    const std::vector<HadronSpecies> species = getHadronSpecies();
    const double HBARC3 = 0.19733*0.19733*0.19733;

    // the nodes are computed from the float header and G, as iSS reads them
    HRG4DGrid grid;
    const int N[4] = {e.n, nB, nQ, nS};
    const double lo[4] = {std::log(e.min), -1., -1., -1.};
    const double hi[4] = {std::log(e.max), 1., 1., 1.};
    grid.header[0] = kHRG4DVersion;
    grid.header[1] = static_cast<float>(kNucleonMass);
    grid.header[2] = static_cast<float>(e.n);
    grid.header[3] = 5.f;
    for (int a = 0; a < 4; a++) {
        grid.header[4 + a] = static_cast<float>(lo[a]);
        grid.header[8 + a] = static_cast<float>((hi[a] - lo[a])/(N[a] - 1));
        grid.header[12 + a] = static_cast<float>(N[a]);
    }
    grid.G.resize(9*e.n);
    #pragma omp parallel for schedule(dynamic, 1)
    for (int ix = 0; ix < e.n; ix++) {
        const double eNode = std::exp(grid.header[4] + ix*grid.header[8]);
        fitChargeMap(species, eNode*HBARC3, muMax, muMargin, pad,
                     &grid.G[9*ix]);
    }

    const long nNodes = grid.size();
    cout << "invert the 4D EOS on " << e.n << " x " << nB << " x " << nQ
         << " x " << nS << " = " << nNodes << " nodes (ln e, zB, zQ, zS)"
         << " ..." << endl;
    std::vector<float> T_out(nNodes), Poe_out(nNodes), muB_out(nNodes);
    std::vector<float> muQ_out(nNodes), muS_out(nNodes);
    long nUnreached = 0;
    #pragma omp parallel reduction(+:nUnreached)
    {
        HRGInverter inverter(species, muMargin);
        double mu_guess[3] = {0., 0., 0.};
        #pragma omp for schedule(dynamic, 16)
        for (long idx = 0; idx < nNodes; idx++) {
            double eNode, n[3];
            grid.node(idx, eNode, n);
            const double nNat[3] = {n[0]*HBARC3, n[1]*HBARC3, n[2]*HBARC3};
            HRGInversionResult res = inverter.solve(eNode*HBARC3, nNat,
                                                    mu_guess);
            if (!res.converged) {
                // a warm start from a distant node can fail; retry from 0
                const double zero[3] = {0., 0., 0.};
                HRGInversionResult res0 = inverter.solve(eNode*HBARC3, nNat,
                                                         zero);
                if (res0.converged) res = res0;
            }
            if (!res.converged) nUnreached++;
            for (int a = 0; a < 3; a++) {
                mu_guess[a] = res.converged ? res.mu[a] : 0.;
            }
            T_out[idx] = static_cast<float>(res.T);
            Poe_out[idx] = static_cast<float>(res.P/(eNode*HBARC3));
            muB_out[idx] = static_cast<float>(res.mu[0]);
            muQ_out[idx] = static_cast<float>(res.mu[1]);
            muS_out[idx] = static_cast<float>(res.mu[2]);
        }
    }
    writeHRG4DFile(outputFile, grid,
                   {&T_out, &Poe_out, &muB_out, &muQ_out, &muS_out});
    cout << "Wrote " << outputFile << ". " << nUnreached << " of " << nNodes
         << " nodes (" << 100.*nUnreached/nNodes << "%) lie outside the "
         << "reachable region and use the closest allowed solution." << endl;
}

namespace {

const double kHBARC = 0.19733;
const double kHBARC3 = kHBARC*kHBARC*kHBARC;

//! iSS needs at least two points on each axis and a positive spacing
void checkAxis(const char* func, const char* name, const GridAxis &axis,
               bool positive) {
    if (axis.n < 2 || !(axis.max > axis.min) || (positive && axis.min <= 0.)) {
        cout << "Error: " << func << ": the " << name << " grid needs at "
             << "least two points, max > min" << (positive ? " and min > 0" : "")
             << "." << endl;
        exit(1);
    }
}

void writeTextRows(const string &filename, const string &header,
                   const std::vector<std::vector<double>> &rows) {
    ofstream out(filename.c_str());
    if (!out.is_open()) {
        cout << "Error: can not open the output file: " << filename << endl;
        exit(1);
    }
    out << "# " << header << endl;
    out << std::scientific << std::setprecision(6);
    for (const auto &row : rows) {
        for (std::size_t i = 0; i < row.size(); i++)
            out << (i == 0 ? "" : "  ") << row[i];
        out << endl;
    }
}

}  // namespace


//! iSS's HRGEOS_PST table (mu = 0): rows of e [GeV/fm^3], P [GeV/fm^3],
//! s [1/fm^3], T [GeV], cs^2 on a uniform e grid. iSS reads the first
//! four columns.
void particleList::invertSystemEOS_PST(GridAxis ed, string filename) {
    checkAxis("invertSystemEOS_PST", "e", ed, true);
    cout << "invert the EOS at mu = 0 on " << ed.n << " e points ..." << endl;
    const std::vector<HadronSpecies> species = getHadronSpecies();
    std::vector<std::vector<double>> rows(ed.n);
    long nUnreached = 0;
    #pragma omp parallel reduction(+:nUnreached)
    {
        HRGInverter inverter(species);
        inverter.setFreeCharges(false, false, false);
        HRGThermo thermo(species);
        const double mu0[3] = {0., 0., 0.}, n0[3] = {0., 0., 0.};
        #pragma omp for schedule(dynamic, 8)
        for (int i = 0; i < ed.n; i++) {
            const double e = ed.value(i);
            HRGInversionResult res = inverter.solve(e*kHBARC3, n0, mu0);
            if (!res.converged) nUnreached++;
            const double T = res.T, P = res.P/kHBARC3;
            // cs^2 = dP/de at mu = 0, by a central difference in T
            const double h = 1e-4*T;
            HRGThermo::State up, dn;
            thermo.setTemperature(T + h);
            thermo.evaluate(mu0, up);
            thermo.setTemperature(T - h);
            thermo.evaluate(mu0, dn);
            const double cs2 = (up.P - dn.P)/(up.e - dn.e);
            rows[i] = {e, P, (e + P)/T, T, cs2};
        }
    }
    writeTextRows(filename, "e [GeV/fm^3]  P [GeV/fm^3]  s [1/fm^3]  "
                  "T [GeV]  cs^2", rows);
    cout << "Wrote " << filename << ". " << nUnreached << " of " << ed.n
         << " points need T outside the solver's range." << endl;
}


//! iSS's HRGNEOS_{B,BQS} tables (EOS_to_use 12 and 14). For each of the
//! ed.n uniform e values, NnB rows with nB uniform in [0, nBmax(e)],
//! where nBmax(e) is the nB at which muB = muBmax. Columns: e [GeV/fm^3],
//! nB [1/fm^3], P [GeV/fm^3], T [GeV], muB, muS, muQ [GeV].
//! The constraints are
//!   mode 0 (NEoS-B):   muQ = muS = 0
//!   mode 1 (NEoS-BS):  muQ = 0, nS = 0
//!   mode 2 (NEoS-BQS): nS = 0, nQ = nQovernB*nB
void particleList::invertSystemEOS_NEoS2D(int mode, GridAxis ed, int NnB,
                                          double muBmax, double nQovernB,
                                          string filename) {
    const char* func = "invertSystemEOS_NEoS2D";
    checkAxis(func, "e", ed, true);
    if (mode < 0 || mode > 2 || NnB < 2 || !(muBmax > 0.)) {
        cout << "Error: " << func << ": needs mode 0, 1 or 2, NnB >= 2 and "
             << "muBmax > 0." << endl;
        exit(1);
    }
    const char* names[3] = {"NEoS-B", "NEoS-BS", "NEoS-BQS"};
    cout << "invert the " << names[mode] << " EOS on " << ed.n << " x "
         << NnB << " (e, nB) points, nB up to muB = " << muBmax << " GeV ..."
         << endl;
    const std::vector<HadronSpecies> species = getHadronSpecies();
    std::vector<std::vector<double>> rows(static_cast<long>(ed.n)*NnB);
    long nUnreached = 0;
    #pragma omp parallel reduction(+:nUnreached)
    {
        HRGInverter inverter(species);
        inverter.setFreeCharges(true, mode == 2, mode >= 1);
        // densities in GeV^3 for a given nB [1/fm^3]
        auto target = [&](double nB, double n[3]) {
            n[0] = nB*kHBARC3;
            n[1] = (mode == 2 ? nQovernB*nB*kHBARC3 : 0.);
            n[2] = 0.;
        };
        #pragma omp for schedule(dynamic, 1)
        for (int i = 0; i < ed.n; i++) {
            const double e = ed.value(i);
            const double eNat = e*kHBARC3;
            // nBmax: muB grows with nB at fixed e; bisect for muB = muBmax.
            // e >= m_N nB bounds nB, so muB(e/m_N) is at the mu limit.
            double lo = 0., hi = e/0.938;
            for (int it = 0; it < 60; it++) {
                double mid = 0.5*(lo + hi), n[3], guess[3] = {0., 0., 0.};
                target(mid, n);
                HRGInversionResult r = inverter.solve(eNat, n, guess);
                if (r.mu[0] < muBmax) lo = mid; else hi = mid;
            }
            const double nBmax = 0.5*(lo + hi);
            double guess[3] = {0., 0., 0.};
            for (int j = 0; j < NnB; j++) {
                const double nB = nBmax*j/(NnB - 1.);
                double n[3];
                target(nB, n);
                HRGInversionResult r = inverter.solve(eNat, n, guess);
                if (!r.converged) nUnreached++;
                for (int a = 0; a < 3; a++) guess[a] = r.mu[a];
                rows[static_cast<long>(i)*NnB + j] = {
                    e, nB, r.P/kHBARC3, r.T, r.mu[0], r.mu[2], r.mu[1]};
            }
        }
    }
    writeTextRows(filename, "e[GeV/fm^3]  nB[1/fm^3]  P[GeV/fm^3]  T[GeV]  "
                  "muB[GeV]  muS[GeV]  muQ[GeV]", rows);
    cout << "Wrote " << filename << ". " << nUnreached << " of "
         << rows.size() << " points were not reached." << endl;
}


//! iSS's NEOS3D_StrangNeutral table (nS = 0), read by
//! read_FOdata::read_in_HRG_EOS_binary: float32 records {e [GeV/fm^3],
//! nB [1/fm^3], nQ [1/fm^3], P [GeV/fm^3], T, muB, muS, muQ [GeV]}, with
//! e slowest and nQ fastest. For each e, nB runs uniformly over
//! [0, nBmax(e)], where nBmax(e) is the largest nB at muB = muBmax for
//! muQ in {-muQmax, 0, muQmax}. For each (e, nB), nQ runs uniformly
//! between its values at muQ = -muQmax and +muQmax. iSS hard-codes
//! NnB = NnQ = 40. muQmax must stay below m_pi - 0.01 GeV, where the
//! solver stops.
void particleList::invertSystemEOS3D_StrangeNeutral(
        GridAxis ed, int NnB, int NnQ, double muBmax, double muQmax,
        string filename) {
    const char* func = "invertSystemEOS3D_StrangeNeutral";
    checkAxis(func, "e", ed, true);
    if (NnB < 2 || NnQ < 2 || !(muBmax > 0.) || !(muQmax > 0.)) {
        cout << "Error: " << func << ": needs NnB, NnQ >= 2 and positive "
             << "muBmax, muQmax." << endl;
        exit(1);
    }
    if (NnB != 40 || NnQ != 40) {
        cout << "Warning: " << func << ": iSS reads this table with "
             << "NnB = NnQ = 40." << endl;
    }
    cout << "invert the strangeness-neutral 3D EOS on " << ed.n << " x "
         << NnB << " x " << NnQ << " (e, nB, nQ) points ..." << endl;
    const std::vector<HadronSpecies> species = getHadronSpecies();
    const long nRows = static_cast<long>(ed.n)*NnB;
    std::vector<float> out(nRows*NnQ*8);
    std::vector<double> nBmax(ed.n, 0.);
    long nUnreached = 0;
    #pragma omp parallel reduction(+:nUnreached)
    {
        HRGInverter full(species), muFixed(species);
        // nBmax(e): only muS is solved for, at fixed muB and muQ
        muFixed.setFreeCharges(false, false, true);
        #pragma omp for schedule(dynamic, 1)
        for (int i = 0; i < ed.n; i++) {
            const double eNat = ed.value(i)*kHBARC3;
            const double n[3] = {0., 0., 0.};
            for (double q : {-muQmax, 0., muQmax}) {
                const double guess[3] = {muBmax, q, 0.};
                HRGInversionResult r = muFixed.solve(eNat, n, guess);
                if (!r.converged) nUnreached++;
                nBmax[i] = std::max(nBmax[i], r.n[0]/kHBARC3);
            }
        }
        // nQ range: muB and muS solved for, at fixed muQ
        muFixed.setFreeCharges(true, false, true);
        #pragma omp for schedule(dynamic, 1)
        for (long row = 0; row < nRows; row++) {
            const int i = row/NnB, j = row % NnB;
            const double e = ed.value(i), eNat = e*kHBARC3;
            const double nB = nBmax[i]*j/(NnB - 1.);
            const double n[3] = {nB*kHBARC3, 0., 0.};
            double nQrange[2];
            double guess[3] = {0., 0., 0.};
            for (int k = 0; k < 2; k++) {
                const double g[3] = {0., (k == 0 ? -muQmax : muQmax), 0.};
                HRGInversionResult r = muFixed.solve(eNat, n, g);
                if (!r.converged) nUnreached++;
                nQrange[k] = r.n[1]/kHBARC3;
                if (k == 0) for (int a = 0; a < 3; a++) guess[a] = r.mu[a];
            }
            for (int k = 0; k < NnQ; k++) {
                const double nQ = (nQrange[0]
                    + (nQrange[1] - nQrange[0])*k/(NnQ - 1.));
                const double nt[3] = {nB*kHBARC3, nQ*kHBARC3, 0.};
                HRGInversionResult r = full.solve(eNat, nt, guess);
                if (!r.converged) nUnreached++;
                for (int a = 0; a < 3; a++) guess[a] = r.mu[a];
                const float rec[8] = {
                    static_cast<float>(e), static_cast<float>(nB),
                    static_cast<float>(nQ),
                    static_cast<float>(r.P/kHBARC3), static_cast<float>(r.T),
                    static_cast<float>(r.mu[0]), static_cast<float>(r.mu[2]),
                    static_cast<float>(r.mu[1])};
                std::copy(rec, rec + 8, out.begin() + (row*NnQ + k)*8);
            }
        }
    }
    ofstream outFile(filename.c_str(), ios::binary);
    if (!outFile.is_open()) {
        cout << "Error: can not open the output file: " << filename << endl;
        exit(1);
    }
    outFile.write(reinterpret_cast<const char*>(out.data()),
                  out.size()*sizeof(float));
    outFile.close();
    cout << "Wrote " << filename << ". " << nUnreached << " solves did not "
         << "reach their target." << endl;
}


void particleList::calculateSystemEOS2D(double mu_S, double mu_Q) {
    // calculate the EOS of given system, e, p, s as functions of T and mu_B
    // at given mu_S and mu_Q
    cout << "calculate the EOS of the system with mu_S = " << mu_S
         << " GeV and mu_Q = " << mu_Q << " GeV .... " << endl;

    int nT = 181;
    double T_i = 0.01;         // unit: (GeV)
    double T_f = 0.19;          // unit: (GeV)
    double dT = (T_f - T_i)/(nT - 1);

    int nmuB = 801;
    double muB_i = 0.;
    double muB_f = 0.8;
    double dmuB = (muB_f - muB_i)/(nmuB - 1);

    double HBARC = 0.19733;
    double unitFac = HBARC*HBARC*HBARC;

    std::vector<double> temp_ptr(nT, 0.);
    std::vector<double> muB_ptr(nmuB, 0.);
    for (int i = 0; i < nT; i++) {
        temp_ptr[i] = T_i + i*dT;
    }
    for (int i = 0; i < nmuB; i++) {
        muB_ptr[i] = muB_i + i*dmuB;
    }

    std::vector<double> ed_ptr(nT*nmuB, 0.);
    std::vector<double> sd_ptr(nT*nmuB, 0.);
    std::vector<double> pressure_ptr(nT*nmuB, 0.);
    std::vector<double> net_baryon_ptr(nT*nmuB, 0.);
    std::vector<double> net_strangeness_ptr(nT*nmuB, 0.);
    std::vector<double> net_electric_ptr(nT*nmuB, 0.);
    for (int i = 0; i < nT; i++) {
        calculate_particle_yield(temp_ptr[i], 0., 0., 0.);
        for (int j = 0; j < nmuB; j++) {
            int idx = i*nmuB + j;
            calculate_particle_yieldFugacity(temp_ptr[i], muB_ptr[j],
                                             mu_S, mu_Q);
            net_baryon_ptr[idx] = calculateSystemNetbaryonDensity();
            ed_ptr[idx] = calculateSystemenergyDensity(temp_ptr[i]);
            pressure_ptr[idx] = calculateSystemPressure(temp_ptr[i]);
            sd_ptr[idx] = calculateSystementropyDensity(temp_ptr[i]);
            net_strangeness_ptr[idx] = calculateSystemNetStrangenessDensity();
            net_electric_ptr[idx] = calculateSystemNetElectricChargeDensity();
        }
    }

    // output EOS table
    ostringstream EOSfilename;
    EOSfilename << "./EOS2D_muS_" << mu_S << "_muQ_" << mu_Q << ".dat";
    ofstream output(EOSfilename.str().c_str());
    output << "# T [GeV]  muB [GeV]  e/T^4  nB/T^3  s/T^3  P/T^4  "
           << "nS/T^3  nQ/T^3" << endl;
    for (int i = 0; i < nT; i++) {
        double T3 = pow(temp_ptr[i], 3);
        double T4 = pow(temp_ptr[i], 4);
        for (int j = 0; j < nmuB; j++) {
            int idx = i*nmuB + j;
            output << scientific << setw(20) << setprecision(8)
                   << temp_ptr[i] << "  " << muB_ptr[j] << "  "
                   << ed_ptr[idx]/T4*unitFac << "  "
                   << net_baryon_ptr[idx]/T3*unitFac << "  "
                   << sd_ptr[idx]/T3*unitFac << "  "
                   << pressure_ptr[idx]/T4*unitFac << "  "
                   << net_strangeness_ptr[idx]/T3*unitFac << "  "
                   << net_electric_ptr[idx]/T3*unitFac << endl;
        }
    }
    output.close();
}


void particleList::calculateSystemEOS2DNS(double n_S, double mu_Q) {
    // calculate the EOS of given system, e, p, s as functions of T and mu_B
    // at given n_S and mu_Q
    cout << "calculate the EOS of the system with n_S = " << n_S
         << " GeV and mu_Q = " << mu_Q << " GeV .... " << endl;

    int nT = 181;
    double T_i = 0.01;         // unit: (GeV)
    double T_f = 0.19;          // unit: (GeV)
    double dT = (T_f - T_i)/(nT - 1);

    int nmuB = 801;
    double muB_i = 0.;
    double muB_f = 0.8;
    double dmuB = (muB_f - muB_i)/(nmuB - 1);

    const double HBARC = 0.19733;
    const double unitFac = HBARC*HBARC*HBARC;

    std::vector<double> temp_ptr(nT, 0.);
    std::vector<double> muB_ptr(nmuB, 0.);
    int nFailed = 0;
    for (int i = 0; i < nT; i++) {
        temp_ptr[i] = T_i + i*dT;
    }
    for (int i = 0; i < nmuB; i++) {
        muB_ptr[i] = muB_i + i*dmuB;
    }

    std::vector<double> ed_ptr(nT*nmuB, 0.);
    std::vector<double> sd_ptr(nT*nmuB, 0.);
    std::vector<double> pressure_ptr(nT*nmuB, 0.);
    std::vector<double> net_baryon_ptr(nT*nmuB, 0.);
    std::vector<double> muS_ptr(nT*nmuB, 0.);
    std::vector<double> net_electric_ptr(nT*nmuB, 0.);
    for (int i = 0; i < nT; i++) {
        calculate_particle_yield(temp_ptr[i], 0., 0., 0.);
        for (int j = 0; j < nmuB; j++) {
            int idx = i*nmuB + j;
            double mu_S = 0.;
            if (!findMuSFromNS(temp_ptr[i], muB_ptr[j], mu_Q, n_S, mu_S))
                nFailed++;
            calculate_particle_yieldFugacity(temp_ptr[i], muB_ptr[j],
                                             mu_S, mu_Q);
            net_baryon_ptr[idx] = calculateSystemNetbaryonDensity();
            ed_ptr[idx] = calculateSystemenergyDensity(temp_ptr[i]);
            pressure_ptr[idx] = calculateSystemPressure(temp_ptr[i]);
            sd_ptr[idx] = calculateSystementropyDensity(temp_ptr[i]);
            muS_ptr[idx] = mu_S;
            net_electric_ptr[idx] = calculateSystemNetElectricChargeDensity();
            //double nS = calculateSystemNetStrangenessDensity();
            //cout << "check: T = " << temp_ptr[i] << " GeV, muB = "
            //     << muB_ptr[j] << " GeV, muS = " << muS_ptr[idx] << " GeV, "
            //     << "nS = " << nS << endl;
        }
    }

    if (nFailed > 0) {
        cout << "Warning: the chemical potential search failed at "
             << nFailed << " grid points; they use the closest bound."
             << endl;
    }

    // output EOS table
    ostringstream EOSfilename;
    EOSfilename << "./EOS2D_nS_" << n_S << "_muQ_" << mu_Q << ".dat";
    ofstream output(EOSfilename.str().c_str());
    output << "# T [GeV]  muB [GeV]  e/T^4  nB/T^3  s/T^3  P/T^4  "
           << "muS [GeV]  nQ/T^3" << endl;
    for (int i = 0; i < nT; i++) {
        double T3 = pow(temp_ptr[i], 3);
        double T4 = pow(temp_ptr[i], 4);
        for (int j = 0; j < nmuB; j++) {
            int idx = i*nmuB + j;
            output << scientific << setw(20) << setprecision(8)
                   << temp_ptr[i] << "  " << muB_ptr[j] << "  "
                   << ed_ptr[idx]/T4*unitFac << "  "
                   << net_baryon_ptr[idx]/T3*unitFac << "  "
                   << sd_ptr[idx]/T3*unitFac << "  "
                   << pressure_ptr[idx]/T4*unitFac << "  "
                   << muS_ptr[idx] << "  "
                   << net_electric_ptr[idx]/T3*unitFac << endl;
        }
    }
    output.close();
}


void particleList::calculateSystemEOS2DNSNQ(double n_S, double nQovernB) {
    // calculate the EOS of given system, e, p, s as functions of T and mu_B
    // at given n_S and nQ/nB ratio
    cout << "calculate the EOS of the system with n_S = " << n_S
         << " GeV and nQ/nB = " << nQovernB << " .... " << endl;

    int nT = 181;
    double T_i = 0.01;         // unit: (GeV)
    double T_f = 0.19;          // unit: (GeV)
    double dT = (T_f - T_i)/(nT - 1);

    int nmuB = 801;
    double muB_i = 0.;
    double muB_f = 0.8;
    double dmuB = (muB_f - muB_i)/(nmuB - 1);

    double HBARC = 0.19733;
    double unitFac = HBARC*HBARC*HBARC;

    std::vector<double> temp_ptr(nT, 0.);
    std::vector<double> muB_ptr(nmuB, 0.);
    int nFailed = 0;
    for (int i = 0; i < nT; i++) {
        temp_ptr[i] = T_i + i*dT;
    }
    for (int i = 0; i < nmuB; i++) {
        muB_ptr[i] = muB_i + i*dmuB;
    }

    std::vector<double> ed_ptr(nT*nmuB, 0.);
    std::vector<double> sd_ptr(nT*nmuB, 0.);
    std::vector<double> pressure_ptr(nT*nmuB, 0.);
    std::vector<double> net_baryon_ptr(nT*nmuB, 0.);
    std::vector<double> muS_ptr(nT*nmuB, 0.);
    std::vector<double> muQ_ptr(nT*nmuB, 0.);
    for (int i = 0; i < nT; i++) {
        calculate_particle_yield(temp_ptr[i], 0, 0, 0);
        cout << "computing for T = " << temp_ptr[i] << " GeV ..." << endl;
        for (int j = 0; j < nmuB; j++) {
            int idx = i*nmuB + j;
            double mu_S = 0.;
            double mu_Q = 0.;
            if (!findMuSMuQFromNSNQ(temp_ptr[i], muB_ptr[j], n_S, nQovernB,
                                    mu_S, mu_Q))
                nFailed++;
            calculate_particle_yieldFugacity(temp_ptr[i], muB_ptr[j],
                                             mu_S, mu_Q);
            net_baryon_ptr[idx] = calculateSystemNetbaryonDensity();
            ed_ptr[idx] = calculateSystemenergyDensity(temp_ptr[i]);
            pressure_ptr[idx] = calculateSystemPressure(temp_ptr[i]);
            sd_ptr[idx] = calculateSystementropyDensity(temp_ptr[i]);
            muS_ptr[idx] = mu_S;
            muQ_ptr[idx] = mu_Q;
            //double nS = calculateSystemNetStrangenessDensity();
            //double nQ = calculateSystemNetElectricChargeDensity();
            //cout << "check: T = " << temp_ptr[i] << " GeV, muB = "
            //     << muB_ptr[j] << " GeV, muS = " << muS_ptr[idx] << " GeV, "
            //     << "muQ = " << muQ_ptr[idx] << " GeV. nB = "
            //     << net_baryon_ptr[idx] << ", nS = " << nS << ", nQ = "
            //     << nQ << ", nQ/nB = " << nQ/(net_baryon_ptr[idx] + 1e-16)
            //     << endl;
        }
    }

    if (nFailed > 0) {
        cout << "Warning: the chemical potential search failed at "
             << nFailed << " grid points; they use the closest bound."
             << endl;
    }

    // output EOS table
    ostringstream EOSfilename;
    EOSfilename << "./EOS2D_nS_" << n_S << "_nQovernB_" << nQovernB << ".dat";
    ofstream output(EOSfilename.str().c_str());
    output << "# T [GeV]  muB [GeV]  e/T^4  nB/T^3  s/T^3  P/T^4  "
           << "muS [GeV]  muQ [GeV]" << endl;
    for (int i = 0; i < nT; i++) {
        double T3 = pow(temp_ptr[i], 3);
        double T4 = pow(temp_ptr[i], 4);
        for (int j = 0; j < nmuB; j++) {
            int idx = i*nmuB + j;
            output << scientific << setw(20) << setprecision(8)
                   << temp_ptr[i] << "  " << muB_ptr[j] << "  "
                   << ed_ptr[idx]/T4*unitFac << "  "
                   << net_baryon_ptr[idx]/T3*unitFac << "  "
                   << sd_ptr[idx]/T3*unitFac << "  "
                   << pressure_ptr[idx]/T4*unitFac << "  "
                   << muS_ptr[idx] << "  " << muQ_ptr[idx] << endl;
        }
    }
    output.close();
}


void particleList::calculateSystemEOS3DNS(double n_S) {
    // calculate the EOS of given system, e, p, s as functions of T, muB, muQ
    // at given n_S
    cout << "calculate the EOS of the system with n_S = " << n_S
         << " fm^-3 ..." << endl;

    int nT = 33;
    double T_i = 0.01;          // unit: (GeV)
    double T_f = 0.17;          // unit: (GeV)
    double dT = (T_f - T_i)/(nT - 1);

    int nmuB = 161;
    double muB_i = 0.;         // unit: GeV
    double muB_f = 0.8;        // unit: GeV
    double dmuB = (muB_f - muB_i)/(nmuB - 1);

    int nmuQ = 53;
    double muQ_i = -0.13;    // unit: GeV
    double muQ_f = 0.13;     // unit: GeV
    double dmuQ = (muQ_f - muQ_i)/(nmuQ - 1);

    const double HBARC = 0.19733;
    const double unitFac = HBARC*HBARC*HBARC;

    std::vector<double> temp_ptr(nT, 0.);
    std::vector<double> muB_ptr(nmuB, 0.);
    std::vector<double> muQ_ptr(nmuQ, 0.);
    int nFailed = 0;
    for (int i = 0; i < nT; i++) {
        temp_ptr[i] = T_i + i*dT;
    }
    for (int i = 0; i < nmuB; i++) {
        muB_ptr[i] = muB_i + i*dmuB;
    }
    for (int i = 0; i < nmuQ; i++) {
        muQ_ptr[i] = muQ_i + i*dmuQ;
    }

    std::vector<double> ed_ptr(nT*nmuB*nmuQ, 0.);
    std::vector<double> sd_ptr(nT*nmuB*nmuQ, 0.);
    std::vector<double> pressure_ptr(nT*nmuB*nmuQ, 0.);
    std::vector<double> net_baryon_ptr(nT*nmuB*nmuQ, 0.);
    std::vector<double> muS_ptr(nT*nmuB*nmuQ, 0.);
    std::vector<double> net_electric_ptr(nT*nmuB*nmuQ, 0.);
    for (int i = 0; i < nT; i++) {
        cout << "computing for T = " << temp_ptr[i] << " GeV ..." << endl;
        calculate_particle_yield(temp_ptr[i], 0., 0., 0.);
        for (int j = 0; j < nmuB; j++) {
            for (int k = 0; k < nmuQ; k++) {
                int idx = i*nmuB*nmuQ + j*nmuQ + k;
                double mu_S = 0.;
                if (!findMuSFromNS(temp_ptr[i], muB_ptr[j], muQ_ptr[k], n_S,
                                   mu_S))
                    nFailed++;
                calculate_particle_yieldFugacity(temp_ptr[i], muB_ptr[j],
                                                 mu_S, muQ_ptr[k]);
                net_baryon_ptr[idx] = calculateSystemNetbaryonDensity();
                ed_ptr[idx] = calculateSystemenergyDensity(temp_ptr[i]);
                pressure_ptr[idx] = calculateSystemPressure(temp_ptr[i]);
                sd_ptr[idx] = calculateSystementropyDensity(temp_ptr[i]);
                muS_ptr[idx] = mu_S;
                net_electric_ptr[idx] = (
                        calculateSystemNetElectricChargeDensity());
                //double nS = calculateSystemNetStrangenessDensity();
                //cout << "check: T = " << temp_ptr[i] << " GeV, muB = "
                //     << muB_ptr[j] << " GeV, muQ = " << muQ_ptr[k]
                //     << " GeV, muS = " << muS_ptr[idx]
                //     << " GeV, " << "nS = " << nS << endl;
            }
        }
    }

    if (nFailed > 0) {
        cout << "Warning: the chemical potential search failed at "
             << nFailed << " grid points; they use the closest bound."
             << endl;
    }

    // output EOS table
    ostringstream EOSfilename;
    EOSfilename << "./EOS3D_nS_" << n_S << ".dat";
    ofstream output(EOSfilename.str().c_str());
    output << "# T [GeV]  muB [GeV]  muQ [GeV] e/T^4  nB/T^3  s/T^3  P/T^4  "
           << "muS [GeV]  nQ/T^3" << endl;
    for (int i = 0; i < nT; i++) {
        double T3 = pow(temp_ptr[i], 3);
        double T4 = pow(temp_ptr[i], 4);
        for (int j = 0; j < nmuB; j++) {
            for (int k = 0; k < nmuQ; k++) {
                int idx = i*nmuB*nmuQ + j*nmuQ + k;
                output << scientific << setw(20) << setprecision(8)
                       << temp_ptr[i] << "  " << muB_ptr[j] << "  "
                       << muQ_ptr[k] << "  "
                       << ed_ptr[idx]/T4*unitFac << "  "
                       << net_baryon_ptr[idx]/T3*unitFac << "  "
                       << sd_ptr[idx]/T3*unitFac << "  "
                       << pressure_ptr[idx]/T4*unitFac << "  "
                       << muS_ptr[idx] << "  "
                       << net_electric_ptr[idx]/T3*unitFac << endl;
            }
        }
    }
    output.close();
}


void particleList::printParticleContributions() {
    for (unsigned int i = 0; i < partList.size(); i++) {
        cout << "particle " << partList[i]->getMonval() << ": "
             << partList[i]->getParticleYield() << "  "
             << partList[i]->getEnergyDensity() << endl;
    }
}


//! The delta f coefficients at each row (e, nB, P, T, muB, muS, muQ) of a
//! NEoS 2D table (invertSystemEOS_NEoS2D), as iSS's FSSW reads them:
//!   ceFile:    e, nB, c2_hat, zeta_hat [GeV/fm^3], eta_hat [GeV/fm^3]
//!   mom22File: e, nB, eps_shear, eps_Pi_uu, eps_Pi_tr, eps_Pi_Bu,
//!              eps_Pi_Su, eps_Pi_Qu
//! iSS reads them for EOS_to_use = 14, so pass the HRGNEOS_BQS table.
//! The coefficients use the converged quantum-statistics series and the
//! EoS tables a 5-term one, so their P can differ where a boson's mu is
//! close to its mass; the program prints the largest difference.
void particleList::writeDeltafCoefficients2D(string eosTable, string ceFile,
                                             string mom22File) {
    ifstream in(eosTable.c_str());
    if (!in.is_open()) {
        cout << "Error: writeDeltafCoefficients2D: can not open "
             << eosTable << endl;
        exit(1);
    }
    std::vector<std::vector<double>> eos;
    string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream ss(line);
        std::vector<double> row(7);
        for (auto &x : row) ss >> x;
        if (ss.fail()) {
            cout << "Error: writeDeltafCoefficients2D: " << eosTable
                 << " needs 7 columns (e nB P T muB muS muQ)" << endl;
            exit(1);
        }
        eos.push_back(row);
    }
    const long n = eos.size();
    DeltafCoefficientCalculator calc(getHadronSpecies());
    std::vector<std::vector<double>> ce(n), mom22(n);
    double maxRelDP = 0.;
    #pragma omp parallel for schedule(dynamic, 64) reduction(max:maxRelDP)
    for (long i = 0; i < n; i++) {
        const auto &r = eos[i];
        const double mu[3] = {r[4], r[6], r[5]};   // (muB, muQ, muS)
        const DeltafCoefficients c = calc.compute(r[3], mu);
        ce[i] = {r[0], r[1], c.c2_hat, c.zeta_hat, c.eta_hat};
        mom22[i] = {r[0], r[1], c.eps_shear, c.eps_Pi_uu, c.eps_Pi_tr,
                    c.eps_Pi_B, c.eps_Pi_S, c.eps_Pi_Q};
        maxRelDP = std::max(maxRelDP, std::abs(c.P/r[2] - 1.));
    }
    writeTextRows(ceFile, "e(GeV/fm^3)  rho_B(1/fm^3)  c2_hat  "
                  "zeta_hat(GeV/fm^3)  eta_hat(GeV/fm^3)", ce);
    writeTextRows(mom22File, "e(GeV/fm^3)  rho_B(1/fm^3)  eps_shear  "
                  "eps_Pi_uu  eps_Pi_tr  eps_Pi_Bu  eps_Pi_Su  eps_Pi_Qu",
                  mom22);
    cout << "Wrote " << ceFile << " and " << mom22File << " (" << n
         << " points). P from the converged series differs from the "
         << "table's P by at most " << 100.*maxRelDP << "%." << endl;
}


//! The delta f coefficients at each node of a 4D table written by
//! invertSystemEOS4D, for iSS's EOS_4D class: HRG4D files with the
//! table's header and G, and the blocks {c2_hat, zeta_hat, eta_hat}
//! (ceFile) and {eps_shear, eps_Pi_uu, eps_Pi_tr, eps_Pi_Bu, eps_Pi_Su,
//! eps_Pi_Qu} (mom22File).
void particleList::writeDeltafCoefficients4D(string eosFile, string ceFile,
                                             string mom22File) {
    ifstream in(eosFile.c_str(), ios::binary);
    if (!in.is_open()) {
        cout << "Error: writeDeltafCoefficients4D: can not open " << eosFile
             << endl;
        exit(1);
    }
    HRG4DGrid grid;
    in.read(reinterpret_cast<char*>(grid.header), sizeof(grid.header));
    if (!in || grid.header[0] != kHRG4DVersion || grid.header[3] != 5.f
        || grid.header[2] != grid.header[12] || grid.header[12] < 2.f) {
        cout << "Error: writeDeltafCoefficients4D: " << eosFile
             << " is not an HRG4D EoS table (version 3, 5 blocks)." << endl;
        exit(1);
    }
    grid.G.resize(9*grid.count(0));
    in.read(reinterpret_cast<char*>(grid.G.data()),
            grid.G.size()*sizeof(float));
    const long n = grid.size();
    std::vector<float> table[5];   // T, P/e, muB, muQ, muS
    for (auto &block : table) {
        block.resize(n);
        in.read(reinterpret_cast<char*>(block.data()), n*sizeof(float));
    }
    if (!in || in.peek() != EOF) {
        cout << "Error: writeDeltafCoefficients4D: " << eosFile
             << " does not hold 5 x " << n << " values." << endl;
        exit(1);
    }

    DeltafCoefficientCalculator calc(getHadronSpecies());
    std::vector<std::vector<float>> ce(3, std::vector<float>(n));
    std::vector<std::vector<float>> mom22(6, std::vector<float>(n));
    double maxRelDP = 0.;
    #pragma omp parallel for schedule(dynamic, 256) reduction(max:maxRelDP)
    for (long i = 0; i < n; i++) {
        const double mu[3] = {table[2][i], table[3][i], table[4][i]};
        const DeltafCoefficients c = calc.compute(table[0][i], mu);
        const double cev[3] = {c.c2_hat, c.zeta_hat, c.eta_hat};
        const double mv[6] = {c.eps_shear, c.eps_Pi_uu, c.eps_Pi_tr,
                              c.eps_Pi_B, c.eps_Pi_S, c.eps_Pi_Q};
        for (int k = 0; k < 3; k++) ce[k][i] = static_cast<float>(cev[k]);
        for (int k = 0; k < 6; k++) mom22[k][i] = static_cast<float>(mv[k]);
        double eNode, nNode[3];
        grid.node(i, eNode, nNode);
        maxRelDP = std::max(maxRelDP,
                            std::abs(c.P/(table[1][i]*eNode) - 1.));
    }
    writeHRG4DFile(ceFile, grid, {&ce[0], &ce[1], &ce[2]});
    writeHRG4DFile(mom22File, grid, {&mom22[0], &mom22[1], &mom22[2],
                                     &mom22[3], &mom22[4], &mom22[5]});
    cout << "Wrote " << ceFile << " and " << mom22File << " (" << n
         << " nodes). P from the converged series differs from the "
         << "table's P by at most " << 100.*maxRelDP << "%." << endl;
}
