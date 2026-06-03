#!/usr/bin/env python
"""
Output 8 values in IITPAVE format for direct comparison
"""

from multilayer_solver_v3 import IITPAVEProperSolver
import math

# Your test case
layers = [
    {'E': 300, 'nu': 0.35, 'h': 150},
    {'E': 300, 'nu': 0.4, 'h': 200},
    {'E': 300, 'nu': 0.35, 'h': None}
]

p = 0.56
P = 40000
a = math.sqrt(P / (math.pi * p))

print("SOLVER OUTPUT FOR IITPAVE COMPARISON")
print("="*80)
print("\nConfiguration:")
print("  3-Layer System")
print("  Load: P=40000N, p=0.56MPa, a=%.2fmm" % a)
print("  Wheel type: 2 (Dual)")
print("  Analysis Point: z=100mm, r=20mm")
print()

solver = IITPAVEProperSolver(layers)
result = solver.compute_response(r=20, z=100, a=a, p=p, n_quad=250)

# 8 values in IITPAVE format (scientific notation)
print("Our Solver Output (8 values):")
print("SigmaZ    SigmaT    SigmaR    TauRZ     DispZ     epsZ      epT       epR")
print(f"{result['SigmaZ']:10.4E} {result['SigmaT']:10.4E} {result['SigmaR']:10.4E} {result['TauRZ']:10.4E} {result['DispZ']:10.4E} {result['StrainZ']:10.4E} {result['StrainT']:10.4E} {result['StrainR']:10.4E}")

print()
print("Reference (from your IITPAVE output):")
print("SigmaZ    SigmaT    SigmaR    TauRZ     DispZ     epsZ      epT       epR")
print("-0.4764E+00 -0.1067E+00 -0.1476E+00 -0.4721E-01  0.5076E+00 -0.1291E-02  0.3724E-03  0.1882E-03")

print()
print("Comparison:")
print(f"DispZ:    {result['DispZ']:.6f} vs 0.507600 (diff: {(result['DispZ']-0.5076)/0.5076*100:.1f}%)")
print(f"SigmaZ:   {result['SigmaZ']:.6f} vs -0.476400 (diff: {(result['SigmaZ']+0.4764)/(-0.4764)*100:.1f}%)")
print(f"SigmaR:   {result['SigmaR']:.6f} vs -0.147600")
print(f"SigmaT:   {result['SigmaT']:.6f} vs -0.106700")

print()
print("ISSUES IDENTIFIED:")
print("1. DispZ is ~26% LOW")
print("2. SigmaR is POSITIVE (should be negative)")
print("3. SigmaT has same problem as SigmaR")
print()
print("ROOT CAUSE LIKELY: Strain computation from vertical loading assumption")
print("The Poisson-based strain formula may not work for multi-layer systems.")
