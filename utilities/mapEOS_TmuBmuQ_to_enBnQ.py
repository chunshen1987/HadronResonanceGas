#!/usr/bin/env python3
# Copyright Chun Shen @ 2018

import numpy as np
import sys
from os import path
from scipy import interpolate
from joblib import Parallel, delayed
import array


try:
    EOS_table_file = str(sys.argv[1])
except:
    print("Usage: python3 {} EOS_table_file".format(sys.argv[0]))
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

# grid dimensions and ranges are read from the table (T, then muB, then muQ)
Tarr   = np.unique(eos_table[:, 0])
muBarr = np.unique(eos_table[:, 1])
muQarr = np.unique(eos_table[:, 2])
n_T, n_muB, n_muQ = len(Tarr), len(muBarr), len(muQarr)
TMIN, TMAX = Tarr[0], Tarr[-1]
muBMIN, muBMAX = muBarr[0], muBarr[-1]
muQMIN, muQMAX = muQarr[0], muQarr[-1]

T_table   = eos_table[:, 0].reshape(n_T, n_muB, n_muQ)
muB_table = eos_table[:, 1].reshape(n_T, n_muB, n_muQ)
muQ_table = eos_table[:, 2].reshape(n_T, n_muB, n_muQ)
ed_table  = eos_table[:, 3].reshape(n_T, n_muB, n_muQ)*(T_table**4.)/(hbarC**3.)        # GeV/fm^3
nB_table  = eos_table[:, 4].reshape(n_T, n_muB, n_muQ)*(T_table**3.)/(hbarC**3.)        # 1/fm^3
s_table   = eos_table[:, 5].reshape(n_T, n_muB, n_muQ)*(T_table**3.)/(hbarC**3.)        # 1/fm^3
P_table   = eos_table[:, 6].reshape(n_T, n_muB, n_muQ)*(T_table**4.)/(hbarC**3.)        # GeV/fm^3
muS_table = eos_table[:, 7].reshape(n_T, n_muB, n_muQ)
nQ_table  = eos_table[:, -1].reshape(n_T, n_muB, n_muQ)*(T_table**3.)/(hbarC**3.)       # 1/fm^3

f_p   = interpolate.RegularGridInterpolator((Tarr, muBarr, muQarr), P_table, bounds_error=False, fill_value=None)
f_e   = interpolate.RegularGridInterpolator((Tarr, muBarr, muQarr), ed_table, bounds_error=False, fill_value=None)
f_nB  = interpolate.RegularGridInterpolator((Tarr, muBarr, muQarr), nB_table, bounds_error=False, fill_value=None)
f_muS = interpolate.RegularGridInterpolator((Tarr, muBarr, muQarr), muS_table, bounds_error=False, fill_value=None)
f_nQ  = interpolate.RegularGridInterpolator((Tarr, muBarr, muQarr), nQ_table, bounds_error=False, fill_value=None)


def getDe(T_local, muB_local, muQ_local):
    """
        return (de/dT, de/dmuB, de/dmuQ) at a given (T, muB, muQ)
    """
    dT = max(1e-3, T_local*0.02);
    T1 = T_local - dT; T2 = T_local + dT
    dmuB = max(1e-3, muB_local*0.02);
    muB1 = muB_local - dmuB; muB2 = muB_local + dmuB
    dmuQ = max(1e-3, abs(muQ_local)*0.02);
    muQ1 = muQ_local - dmuQ; muQ2 = muQ_local + dmuQ
    e1 = f_e(np.array([T1, muB_local, muQ_local]))[0]
    e2 = f_e(np.array([T2, muB_local, muQ_local]))[0]
    dedT = (e2 - e1)/(2*dT)
    e1 = f_e(np.array([T_local, muB1, muQ_local]))[0]
    e2 = f_e(np.array([T_local, muB2, muQ_local]))[0]
    dedmuB = (e2 - e1)/(2*dmuB)
    e1 = f_e(np.array([T_local, muB_local, muQ1]))[0]
    e2 = f_e(np.array([T_local, muB_local, muQ2]))[0]
    dedmuQ = (e2 - e1)/(2*dmuQ)
    return [dedT, dedmuB, dedmuQ]


def getDnB(T_local, muB_local, muQ_local):
    """
        return (dnB/dT, dnB/dmuB, dnB/dmuQ) at a given (T, muB, muQ)
    """
    dT = max(1e-3, T_local*0.02);
    T1 = T_local - dT; T2 = T_local + dT
    dmuB = max(1e-3, muB_local*0.02);
    muB1 = muB_local - dmuB; muB2 = muB_local + dmuB
    dmuQ = max(1e-3, abs(muQ_local)*0.02);
    muQ1 = muQ_local - dmuQ; muQ2 = muQ_local + dmuQ
    nB1 = f_nB(np.array([T1, muB_local, muQ_local]))[0]
    nB2 = f_nB(np.array([T2, muB_local, muQ_local]))[0]
    dnBdT = (nB2 - nB1)/(2*dT)
    nB1 = f_nB(np.array([T_local, muB1, muQ_local]))[0]
    nB2 = f_nB(np.array([T_local, muB2, muQ_local]))[0]
    dnBdmuB = (nB2 - nB1)/(2*dmuB)
    nB1 = f_nB(np.array([T_local, muB_local, muQ1]))[0]
    nB2 = f_nB(np.array([T_local, muB_local, muQ2]))[0]
    dnBdmuQ = (nB2 - nB1)/(2*dmuQ)
    return [dnBdT, dnBdmuB, dnBdmuQ]


def getDnQ(T_local, muB_local, muQ_local):
    """
        return (dnQ/dT, dnQ/dmuB, dnQ/dmuQ) at a given (T, muB, muQ)
    """
    dT = max(1e-3, T_local*0.02);
    T1 = T_local - dT; T2 = T_local + dT
    dmuB = max(1e-3, muB_local*0.02);
    muB1 = muB_local - dmuB; muB2 = muB_local + dmuB
    dmuQ = max(1e-3, abs(muQ_local)*0.02);
    muQ1 = muQ_local - dmuQ; muQ2 = muQ_local + dmuQ
    nQ1 = f_nQ(np.array([T1, muB_local, muQ_local]))[0]
    nQ2 = f_nQ(np.array([T2, muB_local, muQ_local]))[0]
    dnQdT = (nQ2 - nQ1)/(2*dT)
    nQ1 = f_nQ(np.array([T_local, muB1, muQ_local]))[0]
    nQ2 = f_nQ(np.array([T_local, muB2, muQ_local]))[0]
    dnQdmuB = (nQ2 - nQ1)/(2*dmuB)
    nQ1 = f_nQ(np.array([T_local, muB_local, muQ1]))[0]
    nQ2 = f_nQ(np.array([T_local, muB_local, muQ2]))[0]
    dnQdmuQ = (nQ2 - nQ1)/(2*dmuQ)
    return [dnQdT, dnQdmuB, dnQdmuQ]


def inside_table(T_local, muB_local, muQ_local):
    """
        return True if (T, muB, muQ) lies inside the table grid
    """
    return (TMIN <= T_local <= TMAX and muBMIN <= muB_local <= muBMAX
            and muQMIN <= muQ_local <= muQMAX)


def Newton3D(ed_local, nB_local, nQ_local, guessSol):
    """
        return (T, muB, muQ) at a given (e, nB, nQ)
    """
    iterations = 0
    T_sol = guessSol[0]
    muB_sol = guessSol[1]
    muQ_sol = guessSol[2]

    e = f_e(np.array([T_sol, muB_sol, muQ_sol]))[0]
    nB = f_nB(np.array([T_sol, muB_sol, muQ_sol]))[0]
    nQ = f_nQ(np.array([T_sol, muB_sol, muQ_sol]))[0]
    status = True
    while (abs(e - ed_local) > ACCURACY or abs(nB - nB_local) > ACCURACY
           or abs(nQ - nQ_local) > ACCURACY):
        de = getDe(T_sol, muB_sol, muQ_sol)
        dnB = getDnB(T_sol, muB_sol, muQ_sol)
        dnQ = getDnQ(T_sol, muB_sol, muQ_sol)
        # solve A x = b
        A = np.array([de, dnB, dnQ])
        b = np.array([e - ed_local, nB - nB_local, nQ - nQ_local])
        x = np.dot(np.linalg.inv(A), b)

        T_sol -= x[0]
        muB_sol -= x[1]
        muQ_sol -= x[2]
        if not inside_table(T_sol, muB_sol, muQ_sol):
            # the interpolators extrapolate outside the table, so a
            # solution there is not trustworthy; let the caller fall back
            status = False
            break

        e = f_e(np.array([T_sol, muB_sol, muQ_sol]))[0]
        nB = f_nB(np.array([T_sol, muB_sol, muQ_sol]))[0]
        nQ = f_nQ(np.array([T_sol, muB_sol, muQ_sol]))[0]
        iterations += 1
        if iterations > MAXITER:
            status = False
            break
    return status, T_sol, muB_sol, muQ_sol




def binary_search_1d(ed_local, muB_local, muQ_local):
    """
        return (T, clamped) at a given (e, muB, muQ); clamped is True if
        e lies outside the table and T was set to the table boundary
    """
    iteration = 0
    T_min = TMIN; T_max = TMAX
    e_low = f_e(np.array([T_min, muB_local, muQ_local]))[0]
    e_up  = f_e(np.array([T_max, muB_local, muQ_local]))[0]
    if (ed_local < e_low):
        return(T_min, beyond(ed_local, e_low))
    elif (ed_local > e_up):
        return(T_max, beyond(ed_local, e_up))
    else:
        T_mid = (T_max + T_min)/2.
        e_mid = f_e(np.array([T_mid, muB_local, muQ_local]))[0]
        abs_err = abs(e_mid - ed_local)
        rel_err = abs_err/abs(e_mid + ed_local + 1e-15)
        while (rel_err > ACCURACY and abs_err > ACCURACY*1e-2
                and iteration < MAXITER):
            if (ed_local < e_mid):
                T_max = T_mid
            else:
                T_min = T_mid
            T_mid = (T_max + T_min)/2.
            e_mid = f_e(np.array([T_mid, muB_local, muQ_local]))[0]
            abs_err = abs(e_mid - ed_local)
            rel_err = abs_err/abs(e_mid + ed_local + 1e-15)
            iteration += 1
        return T_mid, False


def binary_search_2d(ed_local, nB_local, muQ_local):
    """
        return (T, muB, clamped) at a given (e, nB, muQ)
    """
    iteration = 0
    muB_min = muBMIN; muB_max = muBMAX
    T_max, clamped_low = binary_search_1d(ed_local, muB_min, muQ_local)
    nB_min = f_nB(np.array([T_max, muB_min, muQ_local]))[0]
    T_min, clamped_up = binary_search_1d(ed_local, muB_max, muQ_local)
    nB_max = f_nB(np.array([T_min, muB_max, muQ_local]))[0]
    if (nB_local < nB_min):
        return T_max, muB_min, clamped_low or beyond(nB_local, nB_min)
    elif (nB_local > nB_max):
        return T_min, muB_max, clamped_up or beyond(nB_local, nB_max)
    else:
        muB_mid = (muB_min + muB_max)/2.
        T_mid, clamped = binary_search_1d(ed_local, muB_mid, muQ_local)
        nB_mid = f_nB(np.array([T_mid, muB_mid, muQ_local]))[0]
        abs_err = abs(nB_mid - nB_local)
        rel_err = abs_err/max(1e-15, abs(nB_mid + nB_local))
        while (rel_err > ACCURACY and abs_err > ACCURACY*1e-2
                and iteration < MAXITER):
            if (nB_local < nB_mid):
                muB_max = muB_mid
            else:
                muB_min = muB_mid
            muB_mid = (muB_max + muB_min)/2.
            T_mid, clamped = binary_search_1d(ed_local, muB_mid, muQ_local)
            nB_mid = f_nB(np.array([T_mid, muB_mid, muQ_local]))[0]
            abs_err = abs(nB_mid - nB_local)
            rel_err = abs_err/max(1e-15, abs(nB_mid + nB_local))
            iteration += 1
        return T_mid, muB_mid, clamped


def binary_search_3d(ed_local, nB_local, nQ_local):
    """
        return (T, muB, muQ, clamped) at a given (e, nB, nQ)
    """
    iteration = 0
    muQ_min = muQMIN; muQ_max = muQMAX
    T1, muB1, clamped1 = binary_search_2d(ed_local, nB_local, muQ_min)
    nQ_min = f_nQ(np.array([T1, muB1, muQ_min]))[0]
    T2, muB2, clamped2 = binary_search_2d(ed_local, nB_local, muQ_max)
    nQ_max = f_nQ(np.array([T2, muB2, muQ_max]))[0]
    if (nQ_local < nQ_min):
        return(T1, muB1, muQ_min, clamped1 or beyond(nQ_local, nQ_min))
    elif (nQ_local > nQ_max):
        return(T2, muB2, muQ_max, clamped2 or beyond(nQ_local, nQ_max))
    else:
        muQ_mid = (muQ_min + muQ_max)/2.
        T_mid, muB_mid, clamped = binary_search_2d(ed_local, nB_local, muQ_mid)
        nQ_mid = f_nQ(np.array([T_mid, muB_mid, muQ_mid]))[0]
        abs_err = abs(nQ_mid - nQ_local)
        rel_err = abs_err/max(1e-15, abs(nQ_mid + nQ_local))
        while (rel_err > ACCURACY and abs_err > ACCURACY*1e-2
                and iteration < MAXITER):
            if (nQ_local < nQ_mid):
                muQ_max = muQ_mid
            else:
                muQ_min = muQ_mid
            muQ_mid = (muQ_max + muQ_min)/2.
            T_mid, muB_mid, clamped = binary_search_2d(ed_local, nB_local, muQ_mid)
            nQ_mid = f_nQ(np.array([T_mid, muB_mid, muQ_mid]))[0]
            abs_err = abs(nQ_mid - nQ_local)
            rel_err = abs_err/max(1e-15, abs(nQ_mid + nQ_local))
            iteration += 1
        return T_mid, muB_mid, muQ_mid, clamped


def invert_EOS_tables(ed_local, nB_local, nQ_local):
    """
        return ([e, nB, nQ, P, T, muB, muS, muQ], clamped); clamped is True
        if the point lies outside the table and was set to its boundary
    """
    success = False
    clamped = False
    try:
        guessSol = [0.15, 0.02, 0.01]
        success, T_local, muB_local, muQ_local = Newton3D(
                        ed_local, nB_local, nQ_local, guessSol)
    except Exception:
        success = False
    if not success:
        T_local, muB_local, muQ_local, clamped = binary_search_3d(
                                        ed_local, nB_local, nQ_local)
    P_local = f_p(np.array([T_local, muB_local, muQ_local]))[0]
    muS_local = f_muS(np.array([T_local, muB_local, muQ_local]))[0]
    return [ed_local, nB_local, nQ_local, P_local, T_local,
            muB_local, muS_local, muQ_local], clamped

e_check = 0.6; nB_check = 0.4; nQ_check = 0.0
print(f"check e = {e_check}, nB = {nB_check}, nQ = {nQ_check}")
guessSol = [0.15, 0.02, 0.01]
success, T_local, muB_local, muQ_local = Newton3D(
                            e_check, nB_check, nQ_check, guessSol)
print(f"Newton success = {success}: T = {T_local:.3e}, muB = {muB_local:.3e}, muQ = {muQ_local:.3e},"
      + f"e0 = {f_e(np.array([T_local, muB_local, muQ_local]))[0]:.3f},"
      + f"nB = {f_nB(np.array([T_local, muB_local, muQ_local]))[0]:.3f},"
      + f"nQ = {f_nQ(np.array([T_local, muB_local, muQ_local]))[0]:.3f}")
T_local, muB_local, muQ_local, _ = binary_search_3d(
    e_check, nB_check, nQ_check)
print(f"T = {T_local:.3e}, muB = {muB_local:.3e}, muQ = {muQ_local:.3e},"
      + f"e0 = {f_e(np.array([T_local, muB_local, muQ_local]))[0]:.3f},"
      + f"nB = {f_nB(np.array([T_local, muB_local, muQ_local]))[0]:.3f},"
      + f"nQ = {f_nQ(np.array([T_local, muB_local, muQ_local]))[0]:.3f}")

Ne = 60
NnB = 40
NnQ = 40
# keep the e grid inside the table: at nB = 0 the largest reachable e is
# min over muQ of e(T_max, muB_min, muQ)
ED_MAX = min(0.6, float(np.min(ed_table[-1, 0, :])))
print(f"e grid: [1e-2, {ED_MAX:.4f}] GeV/fm^3 "
      + f"(table T range: [{TMIN}, {TMAX}] GeV)")
ed_list = np.linspace(1e-2, ED_MAX, Ne)

# generate tables
print(f"Generating table ... ")

# generate the grid arrays
output = []
n_clamped = 0
for i, e_i in enumerate(ed_list):
    print(f"e = {e_i:.3f} GeV/fm^3 ...")
    nBmax = 0.0
    for k in range(n_muQ):
        T_k, _ = binary_search_1d(e_i, muBMAX, muQarr[k])
        nBmax_tmp = f_nB(np.array([T_k, muBMAX, muQarr[k]]))[0]
        if nBmax < nBmax_tmp:
            nBmax = nBmax_tmp
    nB_list = np.linspace(0.0, nBmax, NnB)
    for j, nB_j in enumerate(nB_list):
        print(f"nB = {nB_j:.3e} fm^{-3} ...")
        T1, muB1, _ = binary_search_2d(e_i, nB_j, muQMIN)
        nQmin = f_nQ(np.array([T1, muB1, muQMIN]))[0]
        T2, muB2, _ = binary_search_2d(e_i, nB_j, muQMAX)
        nQmax = f_nQ(np.array([T2, muB2, muQMAX]))[0]
        nQ_list = np.linspace(nQmin, nQmax, NnQ)
        print(f"  nQmin = {nQmin:.3e} fm^{-3}, nQmax = {nQmax:.3e} fm^{-3}")
        num_jobs = -1           # Set to -1 to use all available cores
        results = Parallel(n_jobs=num_jobs)(
            delayed(invert_EOS_tables)(e_i, nB_j, nQ_k) for nQ_k in nQ_list)
        n_clamped += sum(clamped for _, clamped in results)
        results = np.array([row for row, _ in results])
        sorted_indices = np.argsort(results[:, 2])
        sorted_results = results[sorted_indices]
        output.append(sorted_results)
output = np.array(output).reshape(-1, 8)
if n_clamped > 0:
    print(f"Warning: {n_clamped} of {len(output)} points lie outside the "
          + "table and were set to its boundary.")

# save to files
outputFile = open("NEOS3D.bin", "wb")
for data_i in output:
    float_array = array.array('f', data_i)
    float_array.tofile(outputFile)
outputFile.close()
