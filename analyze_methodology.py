#!/usr/bin/env python
"""
Verify the solver against analytical solutions to find the correct methodology.
Don't rely on reference values - use mathematical theory.
"""

import numpy as np
from scipy.special import j0, j1
from multilayer_solver import BurmisterSolver
import math

print("="*80)
print("VERIFYING METHODOLOGY AGAINST ANALYTICAL SOLUTIONS")
print("="*80)

# Test parameters
E = 300  # MPa
nu = 0.35
p = 0.56  # MPa
a = 150.79  # mm (contact radius)
P_total = 40  # kN

mu = E / (2 * (1 + nu))
lam = (E * nu) / ((1 + nu) * (1 - 2 * nu))
K = lam + 2 * mu  # Bulk modulus

print(f"\nMaterial Properties:")
print(f"  E = {E} MPa")
print(f"  ν = {nu}")
print(f"  μ (shear) = {mu:.2f} MPa")
print(f"  λ = {lam:.2f} MPa")
print(f"  K (bulk) = {K:.2f} MPa")
print(f"\nLoad Properties:")
print(f"  Total load P = {P_total} kN")
print(f"  Pressure p = {p:.2f} MPa")
print(f"  Contact radius a = {a:.2f} mm")

# === ANALYTICAL SOLUTIONS ===
print("\n" + "="*80)
print("ANALYTICAL REFERENCE SOLUTIONS (Boussinesq Theory)")
print("="*80)

# Boussinesq solution 1: Surface displacement under uniform circular pressure
# w(r=0, z=0) = 2*p*a*(1-nu)/(pi*mu)
w_boussinesq_1 = 2 * p * a * (1 - nu) / (math.pi * mu)
print(f"\n1. Surface displacement (Boussinesq, formula 1):")
print(f"   w(0,0) = 2·p·a·(1-ν)/(π·μ)")
print(f"   w(0,0) = {w_boussinesq_1:.6f} mm")

# Boussinesq solution 2: Alternative formulation
# w(r=0, z=0) = 2*p*a*(1-nu**2)/(pi*E)
w_boussinesq_2 = 2 * p * a * (1 - nu**2) / (math.pi * E)
print(f"\n2. Surface displacement (Boussinesq, formula 2):")
print(f"   w(0,0) = 2·p·a·(1-ν²)/(π·E)")
print(f"   w(0,0) = {w_boussinesq_2:.6f} mm")

# Boussinesq solution 3: From total load perspective
# For circular load: P_m = 2*p*a*J_1(m*a)/m at m->0
# This should give same as formula 1
P_m_at_0 = 2 * p * a * j1(0.001 * a) / (0.001 * a)  # Approximate limit
print(f"\n3. Load transform P_m at m≈0 (should relate to formulas above):")
print(f"   P_m ≈ {P_m_at_0:.6f} MPa·mm")

# Given the amplitude formula W_m = H·P_m/(K·m)·exp(-m·z),
# at z=0 (surface), m->0: W_m -> H·P_m/(K·m)
# The Hankel inversion: w = ∫ m·J_0(mr)·W_m dm
# At r=0, J_0(0)=1, so: w(0,0) = ∫ m·W_m dm

print("\n" + "="*80)
print("OUR SOLVER RESULTS")
print("="*80)

layers = [
    {'E': E, 'nu': nu, 'h': 150},
    {'E': E, 'nu': nu, 'h': None}
]

solver = BurmisterSolver(layers)

# Test surface
result = solver.compute_response(r=0, z=0, a=a, p=p, n_quad=250)
print(f"\nSolver surface displacement (z=0, r=0):")
print(f"  w = {result['DispZ']:.6f} mm")

# Compare ratios
ratio1 = result['DispZ'] / w_boussinesq_1
ratio2 = result['DispZ'] / w_boussinesq_2
print(f"\nRatios to analytical solutions:")
print(f"  Solver result / Boussinesq_1 = {ratio1:.4f}")
print(f"  Solver result / Boussinesq_2 = {ratio2:.4f}")

# === CHECK: What factor would make them match? ===
if abs(ratio1 - 2.0) < 0.01:
    print(f"\n  *** HINT: Solver is ~2× Boussinesq solution ***")
    print(f"      Suggests factor of 2 may be needed in Hankel inversion")
elif abs(ratio1) < 0.01:
    print(f"\n  *** Solver near zero - formula incorrect ***")
else:
    print(f"\n  *** Ratio {ratio1:.2f} suggests different formulation ***")

# === ADDITIONAL VERIFICATION ===
print("\n" + "="*80)
print("DEPTH PROFILE ANALYSIS")
print("="*80)

print(f"\n{'Depth (mm)':<12} {'w (mm)':<12} {'σz (MPa)':<12} {'Notes':<30}")
print("-"*80)

for z in [0, 25, 50, 100, 150]:
    result = solver.compute_response(r=0, z=z, a=a, p=p, n_quad=250)
    w = result['DispZ']
    sz = result['SigmaZ']
    
    # At depth equal to contact radius, displacement should be significantly reduced
    if z == a:
        note = "z = contact radius (a)"
    elif z == 2*a:
        note = "z = 2× contact radius"
    else:
        note = ""
    
    print(f"{z:<12} {w:<12.6f} {sz:<12.6f} {note}")

print("\n" + "="*80)
print("CONCLUSION")
print("="*80)
print("""
The solver uses the standard Hankel inversion methodology without additional
normalization factors. This should be the mathematically correct approach based
on elasticity theory. The exact magnitude depends on:
1. Correct load transform formula
2. Correct transfer matrix through layers
3. Correct Hankel inversion definition
4. Proper handling of strain and stress computation

If results don't match a specific reference, verify:
- Is the reference using the same load definition?
- Is the reference using the same depth definition?
- Is the reference using the same material input convention?
""")
