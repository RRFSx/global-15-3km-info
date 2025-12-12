#!/usr/bin/env python

import math

def pressure_to_height(p):
    """
    Convert pressure (Pa) to geometric height (m)
    using the U.S. Standard Atmosphere (1976).
    """

    # Constants
    g0 = 9.80665           # m/s^2
    R = 287.05287          # J/(kg·K)
    Re = 6371000.0         # mean Earth radius (m)

    # Layer base data for the Standard Atmosphere
    # Height (m), temperature (K), lapse rate (K/m), pressure (Pa)
    layers = [
        (0,      288.15,  -0.0065, 101325.0),
        (11000,  216.65,   0.0,     22632.06),
        (20000,  216.65,   0.001,    5474.889),
        (32000,  228.65,   0.0028,    868.019),
        (47000,  270.65,   0.0,      110.906),
        (51000,  270.65,  -0.0028,    66.9389),
        (71000,  214.65,  -0.002,     3.95642),
        (84852,  186.946,  0.0,       0.3734),
    ]

    # Iterate through layers
    h = - 99999.0
    for i in range(len(layers) - 1):
        h_base, T_base, L, p_base = layers[i]
        h_next, _, _, _ = layers[i+1]

        # Is pressure in this layer?
        if p <= p_base and p > layers[i+1][3]:
            if L == 0.0:
                # Isothermal layer
                h = h_base + (R * T_base / g0) * math.log(p_base / p)
            else:
                # Non-isothermal (linear temperature) layer
                h = h_base + (T_base / L) * ( (p / p_base)**(-L * R / g0) - 1 )
            break

    if h <= -99999.0:
        # If pressure is below the lowest tabulated layer (~0.37 Pa)
        # Use exponential isothermal extrapolation
        h_base, T_base, L, p_base = layers[-1]
        h = h_base + (R * T_base / g0) * math.log(p_base / p)

    # ---- Convert geopotential -> geometric height ----
    z = (Re * h) / (Re - h)
    return z

# ==========
with open("gfs_p_L128.txt", 'r') as infile:
    pressures = infile.readlines()

for pres in pressures:
    p = float(pres.strip()) * 100.0
    print(pressure_to_height(p))
