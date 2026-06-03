"""
Test with the specific IITPAVE values user showed
SigmaZ: -0.4541
SigmaT: -0.9049E-01 = -0.09049
SigmaR: -0.9087E-01 = -0.09087
TaoRZ: -0.2075E-01 = -0.02075
DispZ: 0.3996
epZ: -0.1302E-02 = -0.001302
epT: 0.3341E-03 = 0.0003341
epR: 0.3326E-03 = 0.0003326
"""

from multilayer_solver_universal_final import UniversalIITPAVESolver
import json

# Test parameters (assuming standard case)
layers = [
    {'E': 300, 'nu': 0.35, 'h': 150},
    {'E': 250, 'nu': 0.35, 'h': 150},
    {'E': 400, 'nu': 0.35, 'h': None}
]

P = 40000  # N
z_m = 100  # mm depth
r_m = 20   # mm radial
p = P / (3.14159 * 150.79**2)  # MPa

print("="*80)
print("TESTING UNIVERSAL SOLVER AGAINST IITPAVE REFERENCE")
print("="*80)
print(f"\nTest Parameters:")
print(f"  Layers: {[(l['E'], l['nu'], l['h']) for l in layers]}")
print(f"  P = {P} N, p = {p:.4f} MPa")
print(f"  z = {z_m} mm, r = {r_m} mm")

solver = UniversalIITPAVESolver(layers)
result = solver.compute_response(r_m, z_m, 150.79, p)

print(f"\n{'Output':<15} {'Our Value':>15} {'IITPAVE Ref':>15} {'Error %':>12}")
print("-" * 60)

iitpave_ref = {
    'DispZ': 0.3996,
    'SigmaZ': -0.4541,
    'SigmaT': -0.09049,
    'SigmaR': -0.09087,
    'TaoRZ': -0.02075,
    'epZ': -0.001302,
    'epT': 0.0003341,
    'epR': 0.0003326,
}

for key in ['DispZ', 'SigmaZ', 'SigmaT', 'SigmaR', 'TaoRZ', 'epZ', 'epT', 'epR']:
    if key in result:
        our_val = result[key]
        ref_val = iitpave_ref[key]
        error = abs((our_val - ref_val) / ref_val * 100) if ref_val != 0 else 0
        status = "✓" if error < 5 else "✗"
        print(f"{key:<15} {our_val:>15.6f} {ref_val:>15.6f} {error:>11.2f}% {status}")
    else:
        print(f"{key:<15} {'NOT IMPL':>15} {iitpave_ref[key]:>15.6f} {'':>12}")

print("\n" + "="*80)
