"""Estimate forsterite saturation pressure from local NIST-JANAF tables.

This independent ideal-gas comparison assumes congruent evaporation.
See EOS/rocky/analytic/README.md for data sources and limitations.
"""

import argparse
import math
from pathlib import Path


def gibbs(directory, table, temperature):
    """Interpolate standard formation Gibbs energy and return G/(RT)."""
    path = directory / f"{table}.txt"
    values = {}
    for line in path.read_text(encoding="utf-8").splitlines()[2:]:
        fields = line.split()
        if len(fields) != 8 or "<-->" in line or "INFINITE" in line:
            continue
        # Use log10(Kf) throughout. The 2200 K row in Mg-028.txt
        # has inconsistent signs in the printed formation energies.
        t = float(fields[0])
        values[t] = -t * math.log(10) * float(fields[-1])

    lo = max(t for t in values if t <= temperature)
    hi = min(t for t in values if t >= temperature)
    if lo == hi:
        return values[lo] / temperature
    weight = (temperature - lo) / (hi - lo)
    return ((1 - weight) * values[lo] + weight * values[hi]) / temperature


def partial_pressures(directory, temperature):
    """Return gas pressures in bar at equilibrium with pure forsterite."""
    condensed = "Mg-028" if temperature <= 2163 else "Mg-029"
    tables = [condensed, "Mg-005", "Mg-011", "Si-005", "O-012", "O-040", "O-001"]
    solid_or_liquid, mg, mgo, si, sio, sio2, oxygen = (
        gibbs(directory, name, temperature) for name in tables
    )

    # x, y and z are the Mg, Si and O chemical potentials in units
    # of RT relative to their standard states. O2 is the reference.
    # For a given z solve Mg:Si = 2:1 and 2x + y + 4z = G_condensed/RT.
    # Bisect on z to satisfy the remaining O:Si = 4:1 constraint.
    lo, hi = -500.0, 0.0
    for _ in range(100):
        z = (lo + hi) / 2
        mg_sum = math.exp(-mg) + math.exp(z - mgo)
        si_sum = math.exp(-si) + math.exp(z - sio) + math.exp(2*z - sio2)
        difference = math.log(2 * si_sum / mg_sum)
        y = (solid_or_liquid - 4*z - 2*difference) / 3
        x = y + difference
        p = {
            "Mg": math.exp(x - mg),
            "MgO": math.exp(x + z - mgo),
            "Si": math.exp(y - si),
            "SiO": math.exp(y + z - sio),
            "SiO2": math.exp(y + 2*z - sio2),
            "O": math.exp(z - oxygen),
            "O2": math.exp(2*z),
        }
        n_si = p["Si"] + p["SiO"] + p["SiO2"]
        n_mg = p["Mg"] + p["MgO"]
        n_o = p["MgO"] + p["SiO"] + 2*p["SiO2"] + p["O"] + 2*p["O2"]
        if max(abs(n_o - 4*n_si), abs(n_mg - 2*n_si)) < 1.e-11 * n_si:
            return p
        if n_o > 4*n_si:
            hi = z
        else:
            lo = z
    raise RuntimeError(f"Element balance failed at {temperature} K")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="Directory containing JANAF .txt files")
    args = parser.parse_args()
    print("T_K,P_dyn_cm2,Mg,MgO,Si,SiO,SiO2,O,O2")
    for temp in (300, 1000, 1700, 1800, 1900, 2000, 2100, 2163, 2300, 2500, 3000):
        pressures = partial_pressures(args.directory, temp)
        total = sum(pressures.values())
        fractions = ",".join(f"{v/total:.6g}" for v in pressures.values())
        print(f"{temp},{1.e6*total:.6g},{fractions}")
