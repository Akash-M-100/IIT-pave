#!/usr/bin/env python3
"""
Test IITPAVE-compatible multilayer solver
"""

import math
from elastic import compute_lame_constants
from geometry import compute_interfaces
from multilayer_solver import compute_response

print("\n" + "="*75)
print("IITPAVE-COMPATIBLE MULTILAYER ELASTIC THEORY SOLVER")
print("="*75 + "\n")

# Test case: 2-layer system (identical materials)
layers_data = [
    {'E': 300, 'nu': 0.35, 'h': 150},
    {'E': 300, 'nu': 0.35, 'h': None}
]

layers = compute_lame_constants(layers_data)
interfaces = compute_interfaces(layers)

# Load parameters
P = 40000  # N
p = 0.56   # MPa
a = math.sqrt(P / (math.pi * p))

print(f"Configuration:")
print(f"  Layer 1: E = 300 MPa, ν = 0.35, h = 150 mm")
print(f"  Layer 2: E = 300 MPa, ν = 0.35 (infinite)")
print(f"  Load: P = {P/1000} kN, p = {p} MPa")
print(f"  Contact radius: a = {a:.2f} mm")
print()

# Test points
test_cases = [
    (0, 0, "Surface, center (under load)"),
    (0, 50, "Depth 50 mm, center"),
    (0, 100, "Depth 100 mm, center [IITPAVE ref: 0.3775 mm]"),
    (0, 150, "At interface (150 mm)"),
    (50, 100, "Radius 50 mm, depth 100 mm"),
]

print(f"{'Case':<35} {'DispZ (mm)':<15} {'SigmaZ (MPa)':<15} {'Error %':<10}")
print("-" * 80)

for r, z, description in test_cases:
    resp = compute_response(
        r=r, z=z,
        layers=layers,
        interfaces=interfaces,
        a=a, p=p,
        n_quadrature=250
    )
    
    dispz = resp['DispZ']
    sigmaz = resp['SigmaZ']
    
    # Check against reference for z=100, r=0
    if z == 100 and r == 0:
        ref_val = 0.3775
        error = abs(dispz - ref_val) / ref_val * 100 if dispz != 0 else 0
        status = "✓" if error < 5 else "✗"
        print(f"{description:<35} {dispz:>14.6f} {sigmaz:>14.6f} {error:>9.2f}% {status}")
    else:
        print(f"{description:<35} {dispz:>14.6f} {sigmaz:>14.6f}")

print("\n" + "="*75)
print("Solver execution completed.")
print("="*75 + "\n")
