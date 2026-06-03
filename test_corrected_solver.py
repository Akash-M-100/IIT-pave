#!/usr/bin/env python
"""
Test the existing corrected solver
"""

from multilayer_solver_corrected import compute_response
import numpy as np

layers = [
    {'E': 300, 'nu': 0.35, 'h': 150},
    {'E': 250, 'nu': 0.35, 'h': 150},
    {'E': 300, 'nu': 0.4, 'h': None}
]

P = 40000
p = 0.56
a = np.sqrt(P / (np.pi * p))
z, r = 100, 20

result = compute_response(r, z, layers, [0, 150, 300, float('inf')], a, p)

iitpave = {
    'DispZ': 0.3996,
    'SigmaZ': -0.4541,
    'SigmaT': -0.09049,
    'SigmaR': -0.09087,
    'TaoRZ': -0.02075,
    'StrainZ': -0.001302,
    'StrainT': 0.0003341,
    'StrainR': 0.0003326,
}

print("="*80)
print("CORRECTED SOLVER VS IITPAVE")
print("="*80)
print(f"{'Output':<15} {'Our Value':>15} {'IITPAVE':>15} {'Error %':>12}")
print("-"*65)

for key in ['DispZ', 'SigmaZ', 'SigmaT', 'SigmaR', 'TaoRZ', 'StrainZ', 'StrainT', 'StrainR']:
    if key in result:
        v = result[key]
        ref = iitpave[key]
        e = abs((v - ref) / ref * 100) if ref != 0 else 0
        status = "✓" if e < 10 else "✗"
        print(f"{key:<15} {v:>15.6f} {ref:>15.6f} {e:>11.2f}% {status}")
    else:
        print(f"{key:<15} {'NOT IMPL':>15} {iitpave[key]:>15.6f}")
