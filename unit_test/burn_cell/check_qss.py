"""Check QSS against tighter VODE runs with the same output times.

To regenerate the reference with a VODE build, use the inputs below and
integrator.rtol_spec=1.e-8 integrator.atol_spec=1.e-12 integrator.rtol_enuc=1.e-8.
"""
import json
import math
from pathlib import Path
import re
import subprocess
import sys


def endpoint(output):
    table = output.split("new mass fractions:")[1].split("species creation rates:")[0]
    abundances = {name: float(x) for name, x in re.findall(r"^(\w+) +(\S+)", table, re.M)}
    return {"X": abundances,
            "energy": float(re.search(r"added e = +(\S+)", output)[1]),
            "T": float(re.search(r"final T = +(\S+)", output)[1])}


def check(executable, args, reference, max_calls, energy_tol=0.02):
    command = [executable, *args, "integrator.burner_verbose=1",
               "amrex.fpe_trap_invalid=1", "amrex.fpe_trap_zero=1", "amrex.fpe_trap_overflow=1"]
    output = subprocess.check_output(command, text=True)
    result = endpoint(output)
    x = result["X"]
    if (set(x) != set(reference["X"]) or min(x.values()) < 0 or
            not math.isclose(sum(x.values()), 1., abs_tol=1.e-8)):
        raise ValueError(f"Invalid mass fractions {x}")
    distance = sum(abs(x[k] - v) for k, v in reference["X"].items()) / 2
    calls = sum(map(int, re.findall(r"number of f evaluations: +(\d+)", output)))
    print(args, result, "half L1", distance, "RHS calls", calls)
    if not distance < 0.02 or not 0 < calls <= max_calls:
        raise ValueError("Composition or work outside the QSS regression limits")
    for key in ("T", "energy"):
        if not math.isclose(result[key], reference[key], rel_tol=energy_tol if key == "energy" else 0.02):
            raise ValueError(f"{key} outside the reference tolerance")


def check_aprox13(executable):
    data = json.loads(Path("ci-benchmarks/aprox13_QSS_unit_test.json").read_text())
    check(executable, ["inputs_aprox13"], data["helium"], 50000)
    check(executable, ["inputs_aprox13_mott", "unit_test.tmax=0.01", "unit_test.nsteps=1"],
          data["mott"], 100000)
    # Follow the same burn through relaxation to a nickel-rich composition.
    check(executable, ["inputs_aprox13_mott", "integrator.ode_max_steps=3000"],
          data["relax"], 150000)
    # A single pair is sufficient for a microsecond. A longer step from
    # the same state must resolve burning through newly formed species.
    check(executable, ["inputs_aprox13", "unit_test.nsteps=1", "unit_test.tmax=1.e-6",
                        "integrator.ode_max_steps=1"], data["helium_step"], 2)
    check(executable, ["inputs_aprox13", "unit_test.nsteps=1", "unit_test.tmax=1.e-4"],
          data["helium_step100"], 5000)


if __name__ == "__main__":
    executable = sys.argv[1]
    network = sys.argv[2] if len(sys.argv) > 2 else "aprox13"
    if network == "aprox13":
        check_aprox13(executable)
    elif network in ("rprox", "subch_simple"):
        reference = json.loads(Path(f"ci-benchmarks/{network}_QSS_unit_test.json").read_text())
        check(executable, [f"inputs_{network}", "unit_test.nsteps=1"], reference,
              max_calls=500000, energy_tol=0.06)
    elif network == "powerlaw":
        # With the reference T and rho held fixed, dX/dt = -X**2.
        # Do not floor the initially absent ash before calling the solver.
        fuel = 0.8 / (1.0 + 0.8)
        expected = {"X": {"fuel": fuel, "ash": 0.8 - fuel, "inert": 0.2},
                    "T": 1.e9, "energy": (0.8 - fuel) * 1.e17}
        check(executable, ["inputs_powerlaw"], expected, max_calls=1000)
    else:
        raise ValueError(f"No QSS test defined for {network}")
