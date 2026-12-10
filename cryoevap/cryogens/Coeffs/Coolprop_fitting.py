"""Fit vapour-property polynomials used by the JAX tools in cryoevap.optimize.

Writes three CSV files next to this script, one column per fluid, one row per
coefficient (highest power first, as numpy.polyval expects):

    coeffs_cpV.csv   cp_V(T)  [J/kg/K], degree 6 in T
    coeffs_kV.csv    k_V(T)   [W/m/K],  degree 4 in T
    coeffs_rhoV.csv  rho_V(T) [kg/m3],  degree 4 in x = 1/T

The fits are isobaric: they are valid only at the pressure used here, from
just above the saturation temperature up to T_MAX. Density is fitted in 1/T
because the vapour is close to an ideal gas (rho ~ P M / R T); this keeps the
fit accurate and positive over the whole range.

Usage (CoolProp required):
    python Coolprop_fitting.py              # 101325 Pa
    python Coolprop_fitting.py 300000       # fit at 3 bar

The fit errors are printed. ParameterFittingJAX.check_property_coefficients compares the fitted density
with CoolProp at T_sat and with the ideal gas at 300 K before every run, so a
fit made at the wrong pressure is refused rather than used.
"""
import os
import sys

import numpy as np
import pandas as pd
import CoolProp.CoolProp as CP

FLUIDS = ["ammonia", "hydrogen", "methane", "nitrogen"]
T_MAX = 350.0          # K, upper end of every fit
N_POINTS = 400
DEG = {"cpV": 6, "kV": 4, "rhoV": 4}
MAX_REL_ERR = 0.02     # warn when a fit is worse than 2% anywhere


def fit(x, y, deg):
    """Least-squares polynomial, well conditioned, returned highest power first."""
    poly = np.polynomial.Polynomial.fit(x, y, deg)
    coef = np.zeros(deg + 1)
    c = poly.convert().coef          # lowest power first; may be trimmed
    coef[:len(c)] = c
    return coef[::-1]


def main(pressure):
    out_dir = os.path.dirname(os.path.abspath(__file__))
    coeffs = {key: {} for key in DEG}
    for fluid in FLUIDS:
        T_sat = CP.PropsSI("T", "P", pressure, "Q", 1, fluid)
        # Cluster points near saturation, where properties change fastest
        T = T_sat + np.geomspace(0.05, T_MAX - T_sat, N_POINTS)
        rho = np.array([CP.PropsSI("D", "P", pressure, "T", t, fluid) for t in T])
        cp = np.array([CP.PropsSI("C", "P", pressure, "T", t, fluid) for t in T])
        k = np.array([CP.PropsSI("L", "P", pressure, "T", t, fluid) for t in T])

        data = {"cpV": (T, cp), "kV": (T, k), "rhoV": (1.0 / T, rho)}
        for key, (x, y) in data.items():
            c = fit(x, y, DEG[key])
            err = np.max(np.abs(np.polyval(c, x) - y) / np.abs(y))
            print(f"{fluid:9s} {key:5s} T = {T_sat:6.2f}-{T_MAX:.0f} K  max rel. error {100 * err:.3f}%")
            if err > MAX_REL_ERR:
                print(f"  WARNING: {fluid} {key} error exceeds {100 * MAX_REL_ERR:.0f}%; "
                      "consider a higher degree or a narrower range.")
            coeffs[key][fluid] = c

    for key, cols in coeffs.items():
        df = pd.DataFrame(cols)
        df.index = [f"x^{i}" for i in range(DEG[key], -1, -1)]
        path = os.path.join(out_dir, f"coeffs_{key}.csv")
        df.to_csv(path)
        print(f"wrote {path}")


if __name__ == "__main__":
    main(float(sys.argv[1]) if len(sys.argv) > 1 else 101325.0)
