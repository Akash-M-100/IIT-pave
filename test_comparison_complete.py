#!/usr/bin/env python
"""
Compare hybrid vs complete solver approaches
"""

import math
from multilayer_solver import compute_response as hybrid_response
from multilayer_solver_complete import compute_response as complete_response

# Test case: 3-layer system
layers = [
    {'E': 300, 'nu': 0.35, 'h': 150},
    {'E': 300, 'nu': 0.4, 'h': 200},
    {'E': 300, 'nu': 0.35, 'h': None}
]

interfaces = [0, 150, 350, float('inf')]

# Parameters
P = 40000
p = 0.56
r = 20
z = 100
a = math.sqrt(P / (math.pi * p))

print("=" * 90)
print("SOLVER COMPARISON: HYBRID vs COMPLETE")
print("=" * 90)
print()
print("Configuration: 3-layer (E=300, 300, 300 MPa; z=100mm, r=20mm)")
print()

# Hybrid solver
print("-" * 90)
print("HYBRID SOLVER (proven w + Poisson strains)")
print("-" * 90)
hybrid = hybrid_response(r, z, layers, interfaces, a, p)
print(f"DispZ:    {hybrid['DispZ']:12.6f} mm")
print(f"DispR:    {hybrid['DispR']:12.6f} mm")
print(f"SigmaZ:   {hybrid['SigmaZ']:12.6f} MPa")
print(f"SigmaR:   {hybrid['SigmaR']:12.6f} MPa (WRONG SIGN)")
print(f"SigmaT:   {hybrid['SigmaT']:12.6f} MPa (WRONG SIGN)")
print(f"StrainZ:  {hybrid['StrainZ']:12.6e}")
print(f"StrainR:  {hybrid['StrainR']:12.6e}")
print(f"StrainT:  {hybrid['StrainT']:12.6e}")
print()

# Complete solver
print("-" * 90)
print("COMPLETE SOLVER (w + u from transfer matrix)")
print("-" * 90)
try:
    complete = complete_response(r, z, layers, interfaces, a, p)
    print(f"DispZ:    {complete['DispZ']:12.6f} mm")
    print(f"DispR:    {complete['DispR']:12.6f} mm")
    print(f"SigmaZ:   {complete['SigmaZ']:12.6f} MPa")
    print(f"SigmaR:   {complete['SigmaR']:12.6f} MPa")
    print(f"SigmaT:   {complete['SigmaT']:12.6f} MPa")
    print(f"StrainZ:  {complete['StrainZ']:12.6e}")
    print(f"StrainR:  {complete['StrainR']:12.6e}")
    print(f"StrainT:  {complete['StrainT']:12.6e}")
    print()
    
    complete_ok = True
except Exception as e:
    print(f"ERROR: {e}")
    import traceback
    traceback.print_exc()
    complete_ok = False
    print()

# IITPAVE Reference
print("-" * 90)
print("IITPAVE REFERENCE")
print("-" * 90)
print(f"DispZ:    {0.507600:12.6f} mm")
print(f"DispR:    {'N/A':>12}")
print(f"SigmaZ:   {-0.476400:12.6f} MPa")
print(f"SigmaR:   {-0.147600:12.6f} MPa")
print(f"SigmaT:   {-0.106700:12.6f} MPa")
print(f"StrainZ:  {-0.001291:12.6e}")
print(f"StrainR:  {0.000188:12.6e}")
print(f"StrainT:  {0.000372:12.6e}")
print()

if complete_ok:
    print("=" * 90)
    print("ACCURACY COMPARISON")
    print("=" * 90)
    print()
    
    # Hybrid errors
    print("HYBRID Solver Errors:")
    h_disp_err = abs(hybrid['DispZ'] - 0.507600) / 0.507600 * 100
    h_sigma_z_err = abs(hybrid['SigmaZ'] - (-0.476400)) / 0.476400 * 100
    h_sigma_r_err = abs(hybrid['SigmaR'] - (-0.147600)) / 0.147600 * 100
    print(f"  DispZ error:  {h_disp_err:6.1f}%")
    print(f"  SigmaZ error: {h_sigma_z_err:6.1f}%")
    print(f"  SigmaR error: {h_sigma_r_err:6.1f}% (WRONG SIGN)")
    print()
    
    # Complete errors
    print("COMPLETE Solver Errors:")
    c_disp_err = abs(complete['DispZ'] - 0.507600) / 0.507600 * 100
    c_sigma_z_err = abs(complete['SigmaZ'] - (-0.476400)) / 0.476400 * 100
    c_sigma_r_err = abs(complete['SigmaR'] - (-0.147600)) / 0.147600 * 100
    print(f"  DispZ error:  {c_disp_err:6.1f}%")
    print(f"  SigmaZ error: {c_sigma_z_err:6.1f}%")
    print(f"  SigmaR error: {c_sigma_r_err:6.1f}%")
    print()
    
    print("=" * 90)
    if c_disp_err < h_disp_err:
        print(">>> COMPLETE solver is more accurate for DispZ")
    else:
        print(">>> HYBRID solver is more accurate for DispZ")
    
    if c_sigma_r_err < h_sigma_r_err:
        print(">>> COMPLETE solver has better SigmaR (correct sign?)")
    else:
        print(">>> HYBRID solver has better SigmaR")
    print("=" * 90)
