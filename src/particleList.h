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
//! the default chemical-potential box (muB, muQ, muS) of the 4D table [GeV].
//! muQ and muQ + muS stay 40 and 94 MeV below the pi+ and K+ masses, where
//! the bosons would condense.
constexpr double kHRG4DMuMax[3] = {0.8, 0.10, 0.30};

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

    //! iSS's 4D table (EOS_to_use = 20): uniform in ln e (e = {min, max,
    //! n} in GeV/fm^3) and in charge coordinates z in [-1, 1]^3 that map
    //! the chemical-potential box |mu_a| <= muMax_a [GeV] at each e; nB,
    //! nQ, nS points on the z axes. The defaults are the grid of the
    //! iSS tables (see particleList.cpp).
    void invertSystemEOS4D(const GridAxis &e = {0.01, 1.0, 30},
                           int nB = 45, int nQ = 17, int nS = 37,
                           const double muMax[3] = kHRG4DMuMax,
                           string outputFile = "HRG4D.bin",
                           double muMargin = 0.01, double pad = 1.02);

    //! iSS's lower-dimensional HRG tables (iSS_tables/EOS_tables/); see
    //! the comments in particleList.cpp for the grids and columns.
    void invertSystemEOS_PST(GridAxis ed = {1e-3, 2.0, 2000},
                             string filename = "HRGEOS_PST.dat");
    //! mode 0: NEoS-B (muQ = muS = 0), 1: NEoS-BS (muQ = 0, nS = 0),
    //! 2: NEoS-BQS (nS = 0, nQ = nQovernB*nB)
    void invertSystemEOS_NEoS2D(int mode, GridAxis ed = {1e-2, 2.0, 200},
                                int NnB = 200, double muBmax = 0.8,
                                double nQovernB = 0.4,
                                string filename = "HRGNEOS.dat");
    void invertSystemEOS3D_StrangeNeutral(
        GridAxis ed = {1e-2, 0.6, 60}, int NnB = 40, int NnQ = 40,
        double muBmax = 0.8, double muQmax = 0.12,
        string filename = "NEOS3D_StrangNeutral.bin");

    //! iSS's delta f coefficient tables (iSS_tables/deltaf_tables/),
    //! computed at the (T, mu) of an EoS table written above, so the two
    //! share a grid. 2D: reads a HRGNEOS_* text table and writes the
    //! NEoSBQS_{CE,22mom}_deltafCoeff.dat text tables. 4D: reads an
    //! invertSystemEOS4D table and writes the
    //! HRG4D_{CE,22mom}_deltafCoeff.bin tables on its grid.
    void writeDeltafCoefficients2D(
        string eosTable, string ceFile = "NEoSBQS_CE_deltafCoeff.dat",
        string mom22File = "NEoSBQS_22mom_deltafCoeff.dat");
    void writeDeltafCoefficients4D(
        string eosFile = "HRG4D.bin",
        string ceFile = "HRG4D_CE_deltafCoeff.bin",
        string mom22File = "HRG4D_22mom_deltafCoeff.bin");

    int get_particle_idx(int particle_monval);
    void calculate_particle_chemical_potential(
                    double Temperature, Chemical_potential* mu_tb);
    void output_particle_chemical_potentials(Chemical_potential* mu_tb);
    void printParticleContributions();
};


#endif  // SRC_PARTICLELIST_H_
