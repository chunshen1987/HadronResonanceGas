// Copyright 2016 Chun Shen
#ifndef SRC_PARTICLELIST_H_
#define SRC_PARTICLELIST_H_

#include <string>
#include <fstream>
#include <vector>

#include "./particle.h"
#include "./Chemical_potential.h"
#include "./HRGThermo.h"

using namespace std;

//! a uniform grid of n points from min to max (n = 1 gives just min)
struct GridAxis {
    double min;
    double max;
    int n;
    double value(int i) const {
        return (n > 1 ? min + i*(max - min)/(n - 1) : min);
    }
};

class particleList {
 private:
    string particleListFilename;
    vector<particle*> partList;
    vector<particle*> stable_particle_list;
    double edSystem, sdSystem, pressureSys;

 public:
    particleList(string particleTableName);
    ~particleList();
    // owns the particle objects: forbid copies to avoid double deletion
    particleList(const particleList&) = delete;
    particleList& operator=(const particleList&) = delete;
    int getParticlelistSize() {return(partList.size());}
    void readParticlelistTable(string tableName);
    void sort_particle_list_in_particle_mass();
    void calculate_particle_decay_probability();
    void calculate_particle_decays();
    void calculate_particle_chemical_potential2(
                    double Temperature, Chemical_potential* mu_tb);
    void calculateSystemEOS(double mu_B=0., double mu_S=0., double mu_Q=0.);
    void calculateSystemEOS2D(double mu_S=0., double mu_Q=0.);
    void calculate_particle_mu(double mu_B, double mu_S, double mu_Q);
    void calculate_particle_yield(double Temperature, double mu_B=0.0,
                                  double mu_S=0.0, double mu_Q=0.0);
    void calculate_particle_yieldFugacity(
        double Temperature, double mu_B, double mu_S, double mu_Q);

    double calculateSystemenergyDensity(double Temperature);
    double calculateSystemPressure(double Temperature);
    double calculateSystementropyDensity(double Temperature);
    double calculateSystemNetbaryonDensity();
    double calculateSystemNetStrangenessDensity();
    double calculateSystemNetElectricChargeDensity();

    bool findMuSFromNS(double T, double muB, double muQ, double nS,
                       double &muS);
    bool findMuSMuQFromNSNQ(double T, double muB, double nS,
                            double nQovernBRatio, double &muS, double &muQ);
    void calculateSystemEOS2DNS(double n_S, double mu_Q);
    void calculateSystemEOS2DNSNQ(double n_S, double nQovernB);

    void calculateSystemEOS3DNS(double n_S);

    void calculateSystemEOSfromTable(std::vector<std::vector<double>> &points);

    void calculateSystemEOS4D(const GridAxis &T, const GridAxis &muB,
                              const GridAxis &muQ, const GridAxis &muS,
                              string filename = "EOS4D.dat");

    //! the species in the list, for HRGThermo
    std::vector<HadronSpecies> getHadronSpecies() const;

    void invertSystemEOS4D(const GridAxis &T_tilde, const GridAxis &muB_tilde,
                           const GridAxis &muQ_tilde,
                           const GridAxis &muS_tilde,
                           string outputDir = "HRG4D",
                           double muMargin = 0.01);

    int get_particle_idx(int particle_monval);
    void calculate_particle_chemical_potential(
                    double Temperature, Chemical_potential* mu_tb);
    void output_particle_chemical_potentials(Chemical_potential* mu_tb);
    void printParticleContributions();
};


#endif  // SRC_PARTICLELIST_H_
