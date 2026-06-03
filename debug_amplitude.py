#!/usr/bin/env python3
"""
Debug the displacement calculation
"""

import math
import numpy as np
from scipy.special import j0, j1
from elastic import compute_lame_constants

# Setup
layers_data = [
    {'E': 300, 'nu': 0.35, 'h': 150},
    {'E': 300, 'nu': 0.35, 'h': None}
]
layers = compute_lame_constants(layers_data)

P = 40000
p = 0.56
a = math.sqrt(P / (math.pi * p))

print("="*70)
print("DEBUG: Amplitude Calculation")
print("="*70)

# Material properties
K1 = layers[0]['lambda'] + 2 * layers[0]['mu']
K2 = layers[1]['lambda'] + 2 * layers[1]['mu']

print(f"\nMaterial Properties:")
print(f"  K1 (layer 1) = {K1:.2f} MPa")
print(f"  K2 (layer 2) = {K2:.2f} MPa")
print(f"  Equal materials: {K1 == K2}")

# Test wavenumbers
test_m_values = [0.001, 0.01, 0.05, 0.1, 0.5, 1.0]

print(f"\nLoad transform: P_m = 2*p*a*J_1(m*a)/m")
print(f"  a = {a:.2f} mm")
print(f"  p = {p} MPa")
print()

z = 100  # Analysis depth
print(f"Analysis depth: z = {z} mm")
print(f"Layer 1 thickness: h1 = 150 mm")
print()

print(f"{'m':<10} {'P_m':<15} {'R':<10} {'H(m)':<12} {'exp(-mz)':<12} {'W_m':<15}")
print("-" * 85)

for m in test_m_values:
    P_m = 2 * p * a * j1(m * a) / m
    
    # For identical materials
    Z1 = K1 * m
    Z2 = K2 * m
    R = (Z2 - Z1) / (Z2 + Z1)
    
    h1 = 150
    exp_mh1 = np.exp(-m * h1)
    exp_2mh1 = exp_mh1 * exp_mh1
    
    denom = 1.0 - R * exp_2mh1
    if abs(denom) < 1e-14:
        denom = 1e-14
    
    H = (1.0 + R * exp_2mh1) / denom
    
    z_in_layer = z
    exp_mz = np.exp(-m * z_in_layer)
    
    W_m = H * P_m / (K1 * m) * exp_mz
    
    print(f"{m:<10.3f} {P_m:<15.6f} {R:<10.6f} {H:<12.6f} {exp_mz:<12.6e} {W_m:<15.6f}")

print("\n" + "="*70)

# Compare halfspace formula
print("\nHalfspace verification (all layers identical):")
print(f"For single halfspace with E=300, ν=0.35:")

# Boussinesq-like formula for surface displacement
mu = layers[0]['mu']
lam = layers[0]['lambda']
K = lam + 2 * mu

# For uniform circular load, surface displacement
w_surface_formula = (1 - layers[0]['nu']**2) * p * a / (math.pi * layers[0]['E'])
print(f"  Boussinesq surface displacement = {w_surface_formula:.6f} mm")

# At depth using exponential
m_eff = 1.0 / a  # Characteristic wavenumber ~ 1/a
w_at_depth_estimate = w_surface_formula * np.exp(-m_eff * z)
print(f"  Estimated at z=100 with exp(-m*z): {w_at_depth_estimate:.6f} mm")

print("\n" + "="*70)
