# run.py
# =========================================================
# STEP 10: Final execution and output
# =========================================================

import math
from inputs import read_inputs
from elastic import compute_lame_constants
from geometry import compute_interfaces
from option_hybrid import compute_response


def contact_radius(P, p, wheel_type=1):
    """Compute contact radius with dual wheel correction"""
    # For dual wheels, effective pressure is higher
    p_effective = p * (2.0 if wheel_type == 2 else 1.0)
    return math.sqrt(P / (math.pi * p_effective))


def main():
    print("run.py started successfully...\n")

    # Read inputs
    inputs = read_inputs()

    # Material & geometry processing
    layers = compute_lame_constants(inputs["layers"])
    interfaces = compute_interfaces(layers)

    # Load parameters
    P = inputs["load"]["wheel_load"]
    p = inputs["load"]["tyre_pressure"]
    wheel_type = inputs["load"]["wheel_type"]

    # Compute contact radius with wheel type correction
    a = contact_radius(P, p, wheel_type)
    # For dual wheels, also scale pressure
    p_analysis = p * (2.0 if wheel_type == 2 else 1.0)

    print("===== ANALYSIS RESULTS =====\n")

    for i, pt in enumerate(inputs["points"], start=1):
        r = pt["r"]
        z = pt["z"]

        # compute_response now returns a DICTIONARY
        resp = compute_response(
            r=r,
            z=z,
            layers=layers,
            interfaces=interfaces,
            a=a,
            p=p_analysis,
            n_quadrature=250
        )

        print(f"\nPoint {i}")
        print(f"Depth z (mm)              : {z}")
        print(f"Radial distance r (mm)    : {r}")
        
        # Check if response has required fields
        if 'DispZ' in resp:
            print(f"Vertical deflection (mm)  : {resp['DispZ']:.6e}")
        if 'SigmaZ' in resp:
            print(f"Vertical stress σz (MPa)  : {resp['SigmaZ']:.6f}")
        if 'StrainZ' in resp:
            print(f"Vertical strain εz        : {resp['StrainZ']:.6e}")
        if 'SigmaR' in resp:
            print(f"Radial stress σr (MPa)    : {resp['SigmaR']:.6f}")
        if 'SigmaT' in resp:
            print(f"Tangential stress σt (MPa): {resp['SigmaT']:.6f}")
        if 'TauRZ' in resp:
            print(f"Shear stress τrz (MPa)    : {resp['TauRZ']:.6f}")
        
        print("----------------------------------")


# ---------------------------------------------------------
# ENTRY POINT
# ---------------------------------------------------------
if __name__ == "__main__":
    main()
