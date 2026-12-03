#!/usr/bin/env python3
# Copyright Chun Shen @ 2018

import numpy as np
import sys
from os import path
from scipy import interpolate


try:
    EOS_table_file = str(sys.argv[1])
    mode = int(sys.argv[2])
except:
    print("Usage: python3 {} EOS_table_file mode".format(sys.argv[0]))
    print("       mode = 0: NEoS-B")
    print("       mode = 1: NEoS-BS")
    print("       mode = 2: NEoS-BQS")
    exit(1)

ACCURACY = 1e-6
MAXITER  = 100


def beyond(x, bound):
    """
        return True if x differs from the table boundary value by more
        than the search tolerance, i.e. x really lies outside the table
    """
    return abs(x - bound) > max(ACCURACY*1e-2, ACCURACY*abs(x))

hbarC    = 0.19733

eos_table = np.loadtxt(EOS_table_file)

# grid dimensions and ranges are read from the table (T-major, then muB)
Tarr   = np.unique(eos_table[:, 0])
muBarr = np.unique(eos_table[:, 1])
n_T    = len(Tarr)
n_muB  = len(muBarr)
TMIN, TMAX = Tarr[0], Tarr[-1]
muBMIN, muBMAX = muBarr[0], muBarr[-1]

T_table   = eos_table[:, 0].reshape(n_T, n_muB)
muB_table = eos_table[:, 1].reshape(n_T, n_muB)
ed_table  = eos_table[:, 2].reshape(n_T, n_muB)*(T_table**4.)/(hbarC**3.)        # GeV/fm^3
nB_table  = eos_table[:, 3].reshape(n_T, n_muB)*(T_table**3.)/(hbarC**3.)        # 1/fm^3
s_table   = eos_table[:, 4].reshape(n_T, n_muB)*(T_table**3.)/(hbarC**3.)         # 1/fm^3
P_table   = eos_table[:, 5].reshape(n_T, n_muB)*(T_table**4.)/(hbarC**3.)        # GeV/fm^3
muS_table = np.zeros([n_T, n_muB])
muQ_table = np.zeros([n_T, n_muB])

if mode == 1:
    muS_table = eos_table[:, 6].reshape(n_T, n_muB)
elif mode == 2:
    muS_table = eos_table[:, 6].reshape(n_T, n_muB)
    muQ_table = eos_table[:, 7].reshape(n_T, n_muB)

f_p   = interpolate.RectBivariateSpline(Tarr, muBarr, P_table )
f_e   = interpolate.RectBivariateSpline(Tarr, muBarr, ed_table)
f_nB  = interpolate.RectBivariateSpline(Tarr, muBarr, nB_table)
f_muS = interpolate.RectBivariateSpline(Tarr, muBarr, muS_table)
f_muQ = interpolate.RectBivariateSpline(Tarr, muBarr, muQ_table)


def binary_search_1d(ed_local, muB_local):
    """
        return (T, clamped) at a given (e, muB); clamped is True if e lies
        outside the table and T was set to the table boundary
    """
    iteration = 0
    T_min = TMIN; T_max = TMAX
    e_low = f_e.ev(T_min, muB_local)
    e_up  = f_e.ev(T_max, muB_local)
    if (ed_local < e_low):
        return(T_min, beyond(ed_local, e_low))
    elif (ed_local > e_up):
        return(T_max, beyond(ed_local, e_up))
    else:
        T_mid = (T_max + T_min)/2.
        e_mid = f_e.ev(T_mid, muB_local)
        abs_err = abs(e_mid - ed_local)
        rel_err = abs_err/abs(e_mid + ed_local + 1e-15)
        while (rel_err > ACCURACY and abs_err > ACCURACY*1e-2
                and iteration < MAXITER):
            if (ed_local < e_mid):
                T_max = T_mid
            else:
                T_min = T_mid
            T_mid = (T_max + T_min)/2.
            e_mid = f_e.ev(T_mid, muB_local)
            abs_err = abs(e_mid - ed_local)
            rel_err = abs_err/abs(e_mid + ed_local + 1e-15)
            iteration += 1
        return(T_mid, False)


def binary_search_2d(ed_local, nB_local):
    """
        return (T, muB, clamped) at a given (e, nB); clamped is True if
        (e, nB) lies outside the table and was set to its boundary
    """
    iteration = 0
    muB_min = muBMIN; muB_max = muBMAX
    T_max, clamped_low = binary_search_1d(ed_local, muB_min)
    nB_min = f_nB.ev(T_max, muB_min)
    T_min, clamped_up = binary_search_1d(ed_local, muB_max)
    nB_max = f_nB.ev(T_min, muB_max)
    if (nB_local < nB_min):
        return(T_max, muB_min, clamped_low or beyond(nB_local, nB_min))
    elif (nB_local > nB_max):
        return(T_min, muB_max, clamped_up or beyond(nB_local, nB_max))
    else:
        muB_mid = (muB_min + muB_max)/2.
        T_mid, clamped = binary_search_1d(ed_local, muB_mid)
        nB_mid = f_nB.ev(T_mid, muB_mid)
        abs_err = abs(nB_mid - nB_local)
        rel_err = abs_err/abs(nB_mid + nB_local + 1e-15)
        while (rel_err > ACCURACY and abs_err > ACCURACY*1e-2
                and iteration < MAXITER):
            if (nB_local < nB_mid):
                muB_max = muB_mid
            else:
                muB_min = muB_mid
            muB_mid = (muB_max + muB_min)/2.
            T_mid, clamped = binary_search_1d(ed_local, muB_mid)
            nB_mid = f_nB.ev(T_mid, muB_mid)
            abs_err = abs(nB_mid - nB_local)
            rel_err = abs_err/abs(nB_mid + nB_local + 1e-15)
            iteration += 1
        return(T_mid, muB_mid, clamped)


def invert_EOS_tables(ed_local, nB_local):
    T_local, muB_local, clamped = binary_search_2d(ed_local, nB_local)
    P_local            = float(f_p.ev(T_local, muB_local))
    muS_local          = float(f_muS.ev(T_local, muB_local))
    muQ_local          = float(f_muQ.ev(T_local, muB_local))
    return((ed_local, nB_local, P_local, T_local,
            muB_local, muS_local, muQ_local), clamped)

#T_local, muB_local = binary_search_2d(1.0, 0.02)
#print(T_local, muB_local, f_e(T_local, muB_local), f_nB(T_local, muB_local))

# the e grid stops at the largest e the table covers at nB = 0,
# e(T_max, muB_min); above it, small nB would need T > T_max
Ne = 200
ED_MAX = float(f_e.ev(TMAX, muBMIN))
print("e grid: [1e-2, {:.4f}] GeV/fm^3 (table T range: [{}, {}] GeV)".format(
      ED_MAX, TMIN, TMAX))
ed_list = np.linspace(1e-2, ED_MAX, Ne)
# largest nB at each e is reached at muB_max; evaluate it with the same
# interpolator the search uses so the top grid point stays inside the table
nBmax_list = np.array([f_nB.ev(binary_search_1d(e_i, muBMAX)[0], muBMAX)
                       for e_i in ed_list])
NnB = 200

# generate tables
print("Generating table ... ")

# generate the grid arrays
output = []
n_clamped = 0
for i, e_i in enumerate(ed_list):
    nB_list = np.linspace(0.0, nBmax_list[i], NnB)
    for j, nB_j in enumerate(nB_list):
        row, clamped = invert_EOS_tables(e_i, nB_j)
        output.append(row)
        n_clamped += clamped
if n_clamped > 0:
    print("Warning: {} of {} points lie outside the table and were set to "
          "its boundary.".format(n_clamped, len(output)))

# save to files
np.savetxt("NEOS_converted.dat", output, fmt='%.6e', delimiter="  ",
           header=("e[GeV/fm^3]  nB[1/fm^3]  P[GeV/fm^3]  T[GeV]  "
                   + "muB[GeV]  muS[GeV]  muQ[GeV]"))
