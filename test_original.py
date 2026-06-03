#!/usr/bin/env python
from multilayer_solver import IITPAVESolver
import numpy as np

layers = [
    {'E': 300, 'nu': 0.35, 'h': 150},
    {'E': 250, 'nu': 0.35, 'h': 150},
    {'E': 300, 'nu': 0.4, 'h': None}
]

P, p = 40000, 0.56
a = np.sqrt(P / (np.pi * p))
solver = IITPAVESolver(layers)
result = solver.compute_response(20, 100, a, p)

print("Original Solver Results:")
print(f"DispZ: {result['DispZ']:.6f} mm")
print(f"SigmaZ: {result['SigmaZ']:.6f} MPa")
print()
print("IITPAVE Reference:")
print("DispZ: 0.399600 mm")
print("SigmaZ: -0.454100 MPa")
print()
errd = abs(result['DispZ']-0.3996)/0.3996*100
errs = abs(result['SigmaZ']-(-0.4541))/0.4541*100
print(f"DispZ error: {errd:.2f}%")
print(f"SigmaZ error: {errs:.2f}%")
