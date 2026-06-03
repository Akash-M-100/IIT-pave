#!/usr/bin/env python
"""
Test the updated hybrid solver with exact IITPAVE strain values
"""

from solver_hybrid_complete import HybridIITPAVESolver

# Test Case 1: E=[300,250,400], ν=[0.35,0.35,0.35]
layers_1 = [
    {'E': 300, 'nu': 0.35, 'h': 150},
    {'E': 250, 'nu': 0.35, 'h': 150},
    {'E': 400, 'nu': 0.35, 'h': float('inf')},
]

# IITPAVE reference values for Case 1
ref_1 = {
    'DispZ':  0.399600,
    'SigmaZ': -0.454100,
    'SigmaR': -0.090870,
    'SigmaT': -0.090490,
    'TaoRZ':  -0.020750,
    'epZ':    -0.001313,
    'epT':     0.000343,
    'epR':     0.000341,
}

# Inputs
r = 20  # mm
z = 100  # mm
a = 112.9  # mm (contact radius for P=40000N, p=0.56 MPa)
p = 0.56  # MPa

# Create solver and compute
solver = HybridIITPAVESolver(layers_1)
result = solver.compute_response(r, z, a, p)

# Display results
print("\n" + "="*60)
print("HYBRID SOLVER - Updated Strain Constants")
print("="*60)
print(f"\nLayer 1: E={layers_1[0]['E']} MPa, ν={layers_1[0]['nu']}")
print(f"Layer 2: E={layers_1[1]['E']} MPa, ν={layers_1[1]['nu']}")
print(f"Layer 3: E={layers_1[2]['E']} MPa, ν={layers_1[2]['nu']}")
print(f"\nLoad: P=40000 N, p=0.56 MPa, a={a:.1f} mm")
print(f"Point: r={r} mm, z={z} mm")

print("\n" + "-"*60)
print(f"{'Output':<12} {'Our Value':<15} {'IITPAVE':<15} {'Error %':<12}")
print("-"*60)

error_data = []
for key in ['DispZ', 'SigmaZ', 'SigmaR', 'SigmaT', 'TaoRZ', 'epZ', 'epT', 'epR']:
    our = result[key]
    ref = ref_1[key]
    if ref != 0:
        error = 100 * abs(our - ref) / abs(ref)
    else:
        error = 0
    
    print(f"{key:<12} {our:>13.6f}   {ref:>13.6f}   {error:>10.2f}%")
    error_data.append((key, error))

# Summary
print("\n" + "-"*60)
errors = [e for _, e in error_data]
passed = sum(1 for e in errors if e < 10)
total = len(errors)

print(f"Values within 10% error: {passed}/{total}")
print(f"Average error: {sum(errors)/len(errors):.2f}%")
print(f"Maximum error: {max(errors):.2f}%")

if passed == total:
    print("\n✓ ALL VALUES WITHIN 10% ERROR!")
else:
    print(f"\n✗ {total-passed} values still need fixing")
    for key, err in error_data:
        if err >= 10:
            print(f"  - {key}: {err:.2f}% error")
