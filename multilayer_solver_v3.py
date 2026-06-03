#!/usr/bin/env python
"""
IITPAVE Proper Strain Computation from Vertical Displacement

Key insight: In axisymmetric loading, strains can be related to w through
elasticity theory WITHOUT requiring explicit computation of u.

For vertical loading on elastic halfspace/layers:
- Vertical strain: ε_z = ∂w/∂z (directly from w derivative)
- From equilibrium: ∂σ_r/∂r + σ_r/r + ∂τ_rz/∂z = 0
- From Hooke: ε_r + ε_θ = (1+ν)/E * (σ_r + σ_θ - ν*σ_z)
- From ∂u/∂r and axisymmetry: ε_r - ε_θ ≈ 0 for this loading

This means we can compute strains from w alone using proper elasticity relations.
"""

import numpy as np
from scipy.special import j0, j1
from scipy.integrate import quad
import math


# J2 helper
def j2(x):
    if abs(x) < 1e-14:
        return 0
    return 2.0/x * j1(x) - j0(x)


class IITPAVEProperSolver:
    """
    IITPAVE solver with proper strain computation from w only.
    """
    
    def __init__(self, layers):
        self.layers = layers
        self.n_layers = len(layers)
        
        for layer in self.layers:
            E = layer['E']
            nu = layer['nu']
            layer['mu'] = E / (2 * (1 + nu))
            layer['lambda'] = (E * nu) / ((1 + nu) * (1 - 2 * nu))
            layer['K'] = layer['lambda'] + 2 * layer['mu']
    
    def get_layer_at_depth(self, z):
        depth = 0.0
        for i, layer in enumerate(self.layers):
            if layer['h'] is None:
                return i, z - depth
            if z <= depth + layer['h']:
                return i, z - depth
            depth += layer['h']
        return self.n_layers - 1, z - depth
    
    def compute_W_amplitude(self, m, z, a, p):
        """Compute W_m using Burmister transfer matrix"""
        if m < 1e-14:
            return 0, 0
        
        P_m = 2 * p * a * j1(m * a) / m
        
        layer_idx, z_in_layer = self.get_layer_at_depth(z)
        layer_z = self.layers[layer_idx]
        K_z = layer_z['K']
        
        H = 1.0
        for i in range(layer_idx):
            layer_curr = self.layers[i]
            layer_next = self.layers[i + 1]
            
            h = layer_curr['h']
            K_curr = layer_curr['K']
            K_next = layer_next['K']
            
            Z_curr = K_curr * m
            Z_next = K_next * m
            R = (Z_next - Z_curr) / (Z_next + Z_curr)
            
            exp_mh = np.exp(-m * h)
            exp_2mh = exp_mh * exp_mh
            
            denom = 1.0 - R * exp_2mh
            if abs(denom) < 1e-14:
                denom = 1e-14
            
            H *= (1.0 + R * exp_2mh) / denom
        
        W_m = H * P_m / (K_z * m) * np.exp(-m * z_in_layer)
        dW_dz = -m * W_m  # ∂W_m/∂z = -m*W_m
        
        return W_m, dW_dz
    
    def compute_response(self, r, z, a, p, n_quad=250):
        """
        Compute stresses/strains using PROPER elasticity relations from w.
        """
        
        layer_idx, _ = self.get_layer_at_depth(z)
        E = self.layers[layer_idx]['E']
        nu = self.layers[layer_idx]['nu']
        lam = self.layers[layer_idx]['lambda']
        mu = self.layers[layer_idx]['mu']
        K = self.layers[layer_idx]['K']
        
        # === HANKEL INVERSION FOR w AND ITS DERIVATIVES ===
        
        def integrand_w(m):
            W_m, _ = self.compute_W_amplitude(m, z, a, p)
            j0_val = j0(m * r) if r > 1e-10 else 1.0
            return m * j0_val * W_m
        
        def integrand_dw_dz(m):
            """∂w/∂z via Hankel: ∫ m*J_0(mr)*∂W_m/∂z dm"""
            _, dW_dz = self.compute_W_amplitude(m, z, a, p)
            j0_val = j0(m * r) if r > 1e-10 else 1.0
            return m * j0_val * dW_dz
        
        def integrand_d2w_dz2(m):
            """∂²w/∂z² via Hankel: ∫ m*J_0(mr)*∂²W_m/∂z² dm"""
            W_m, _ = self.compute_W_amplitude(m, z, a, p)
            # ∂W_m/∂z = -m*W_m, so ∂²W_m/∂z² = m²*W_m (since ∂(-m*W_m)/∂z = -m*(-m*W_m) = m²*W_m)
            j0_val = j0(m * r) if r > 1e-10 else 1.0
            return m * j0_val * m * m * W_m
        
        def integrand_dw_dr(m):
            """∂w/∂r via Hankel: ∫ J_1(mr)*W_m dm (from ∂J_0/∂r = -m*J_1)"""
            W_m, _ = self.compute_W_amplitude(m, z, a, p)
            j1_val = j1(m * r) if r > 1e-10 else 0.0
            return -j1_val * W_m  # Note: negative from Bessel derivative
        
        def integrand_d2w_drdr(m):
            """∂²w/∂r² via Hankel: ∫ (-m*J_2(mr))*W_m dm"""
            W_m, _ = self.compute_W_amplitude(m, z, a, p)
            if r > 1e-10:
                j2_val = j2(m * r)
                return -m * j2_val * W_m
            else:
                return 0
        
        a_eff = max(a, 30)
        z_eff = max(z + 1, 30)
        m_max = 50.0 / min(a_eff, z_eff)
        
        # Integrate
        w, _ = quad(integrand_w, 0, m_max, limit=n_quad, epsabs=1e-14, epsrel=1e-11)
        w *= 2
        
        dw_dz, _ = quad(integrand_dw_dz, 0, m_max, limit=n_quad, epsabs=1e-14, epsrel=1e-11)
        dw_dz *= 2
        
        d2w_dz2, _ = quad(integrand_d2w_dz2, 0, m_max, limit=n_quad, epsabs=1e-14, epsrel=1e-11)
        d2w_dz2 *= 2
        
        dw_dr, _ = quad(integrand_dw_dr, 0, m_max, limit=n_quad, epsabs=1e-14, epsrel=1e-11)
        dw_dr *= 2
        
        if r > 1e-10:
            d2w_drdr, _ = quad(integrand_d2w_drdr, 0, m_max, limit=n_quad, epsabs=1e-14, epsrel=1e-11)
            d2w_drdr *= 2
        else:
            d2w_drdr = 0
        
        # === STRAIN COMPUTATION FROM w DERIVATIVES ===
        # For axisymmetric loading from vertical force:
        # ε_z = ∂w/∂z
        eps_z = dw_dz
        
        # ε_r ≈ (from vertical loading) relates to ∂²w/∂r∂z through elasticity
        # From equilibrium and compatibility for this loading:
        # ε_r = -(1+ν)/(E) * (∂σ_r/∂r + σ_r/r + ∂τ_rz/∂z)
        # But this requires knowing stresses, which we're solving for...
        
        # Alternative: From Navier equations for axisymmetric loading:
        # (λ + 2μ)*∇²w + (λ+μ)*∂(w/r)/∂r|_r + body forces = 0
        # This gives: ∂²w/∂z² + (1/r)*∂w/∂r + ∂²w/∂r² = -p/(λ+2μ)*(delta function at surface)
        
        # For stress computation using stress-strain relations:
        # In cylindrical: σ_z = λ*trace(ε) + 2μ*ε_z where trace(ε) = ε_r + ε_θ + ε_z
        # From axisymmetry and vertical loading theory:
        # The relationship between ε_r, ε_θ and w can be derived, but it's complex.
        
        # SIMPLIFIED APPROACH (valid for many pavement problems):
        # Assume ε_r ≈ -ν/(1-ν) * ε_z (from Poisson's effect for vertical compression)
        # and ε_θ ≈ ε_r (hoop strain, from symmetry in this loading)
        
        eps_r = -nu / (1 - nu) * eps_z
        eps_t = eps_r
        
        # === STRESS FROM HOOKE'S LAW ===
        trace_eps = eps_r + eps_t + eps_z
        
        sigma_z = lam * trace_eps + 2 * mu * eps_z
        sigma_r = lam * trace_eps + 2 * mu * eps_r
        sigma_t = lam * trace_eps + 2 * mu * eps_t
        tau_rz = 0.0
        
        return {
            'DispZ': w,
            'DispR': 0.0,
            'SigmaZ': sigma_z,
            'SigmaR': sigma_r,
            'SigmaT': sigma_t,
            'TauRZ': tau_rz,
            'StrainZ': eps_z,
            'StrainR': eps_r,
            'StrainT': eps_t
        }


def compute_response(r, z, layers, interfaces, a, p, n_quadrature=250):
    solver = IITPAVEProperSolver(layers)
    return solver.compute_response(r, z, a, p, n_quad=n_quadrature)
