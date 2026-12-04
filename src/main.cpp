//==============================================================================
//  calculate the thermodynamic quantities of hadron resonance gas
//
//  Copyright 2016 Chun Shen
//  Email: shen.201@asc.ohio-state.edu
//==============================================================================

#include<sys/time.h>
#include<gsl/gsl_sf_bessel.h>

#include<iostream>
#include<iomanip>
#include<fstream>
#include<string>
#include<sstream>
#include<cmath>

#include "./Stopwatch.h"
#include "./particle.h"
#include "./particleList.h"
#include "./Chemical_potential.h"

int main() {
    Stopwatch sw;
    sw.tic();

    //particleList hadronList("EOS/pdg.dat");
    particleList hadronList("EOS/pdg-urqmd_v3.3+.dat");

    //hadronList.calculateSystemEOS(0., 0., 0.);
    //hadronList.calculateSystemEOS2D(0., 0.);
    //hadronList.calculateSystemEOS2DNS(0., 0.);
    //hadronList.calculateSystemEOS2DNSNQ(0., 0.4);
    //hadronList.calculateSystemEOS3DNS(0.);
    // 4D grid in (T, muB, muQ, muS), each axis {min, max, n} in GeV
    //hadronList.calculateSystemEOS4D({0.01, 0.19, 19}, {-0.8, 0.8, 33},
    //                                {-0.1, 0.1, 11}, {-0.2, 0.2, 11});
    // 4D inversion to (e, nB, nQ, nS): the table for iSS (EOS_to_use = 20,
    // iSS_tables/EOS_tables/HRG4D-<list>.bin), on a grid in ln e and charge
    // coordinates that cover |muB| <= 0.8, |muQ| <= 0.10, |muS| <= 0.30 GeV
    // at each e; the defaults are e in [0.01, 1] GeV/fm^3 and
    // 30 x 45 x 17 x 37 nodes (about 25 min on 10 cores; see
    // doc/2026-12-04-hrg4d-grid-scheme.md)
    //hadronList.invertSystemEOS4D();
    // the lower-dimensional HRG tables in iSS_tables/EOS_tables/ (name
    // them HRGEOS_PST-<list>.dat etc. for iSS); defaults match iSS's grids
    //hadronList.invertSystemEOS_PST({1e-3, 2.0, 2000}, "HRGEOS_PST.dat");
    //hadronList.invertSystemEOS_NEoS2D(0, {1e-2, 2.0, 200}, 200, 0.8, 0.4,
    //                                  "HRGNEOS_B.dat");
    //hadronList.invertSystemEOS_NEoS2D(2, {1e-2, 2.0, 200}, 200, 0.8, 0.4,
    //                                  "HRGNEOS_BQS.dat");
    //hadronList.invertSystemEOS3D_StrangeNeutral({1e-2, 0.6, 60}, 40, 40,
    //                                  0.8, 0.12, "NEOS3D_StrangNeutral.bin");
    // delta f coefficients (Chapman-Enskog and 22-moment) on the grid of
    // an EoS table above, for iSS_tables/deltaf_tables/<afterburner>/
    //hadronList.writeDeltafCoefficients2D("HRGNEOS_BQS.dat",
    //    "NEoSBQS_CE_deltafCoeff.dat", "NEoSBQS_22mom_deltafCoeff.dat");
    //hadronList.writeDeltafCoefficients4D("HRG4D.bin",
    //    "HRG4D_CE_deltafCoeff.bin", "HRG4D_22mom_deltafCoeff.bin");

    // read in external tables
    string filename = "Latin_HPC_points4D.txt";
    std::ifstream filein(filename.c_str());
    if (!filein.good()) {
        std::cout << "Error: can not find the file: " << filename << std::endl;
        exit(1);
    }
    std::vector<std::vector<double>> points;
    double T, muB, muQ, muS;
    while (filein >> T >> muB >> muQ >> muS) {
        points.push_back({T, muB, muQ, muS});
    }
    if (!filein.eof()) {
        std::cout << "Error: malformed line in " << filename << " after "
                  << points.size() << " points." << std::endl;
        exit(1);
    }
    std::cout << "size = " << points.size() << std::endl;
    hadronList.calculateSystemEOSfromTable(points);

    sw.toc();
    std::cout << "Program totally finished in " << sw.takeTime() << " sec."
              << std::endl;
    return 0;
}
