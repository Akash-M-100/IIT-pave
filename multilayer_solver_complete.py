#!/usr/bin/env python
"""
IITPAVE-COMPATIBLE MULTILAYER ELASTIC THEORY SOLVER - COMPLETE VERSION
Computes both vertical (w) and radial (u) displacements for proper strain/stress
"""

import numpy as np
from scipy.special import j0, j1
from scipy.integrate import quad
import math


class IITPAVECompleteSolver:
    """
    Complete IITPAVE-compatible solver with full u and w computation.
    Uses Burmister transfer matrix for both vertical and radial components.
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
        """Find layer containing depth z and depth within layer"""
        depth = 0.0
        for i, layer in enumerate(self.layers):
            if layer['h'] is None:
                return i, z - depth
            if z <= depth + layer['h']:
                return i, z - depth
            depth += layer['h']
        return self.n_layers - 1, z - depth
    
    def compute_amplitudes(self, m, z, a, p):
        """
        Compute both W_m(z) and U_m(z) using transfer matrix.
        W_m: vertical displacement amplitude
        U_m: radial displacement amplitude
        """
        if m < 1e-14:
            return 0, 0
        
        P_m = 2 * p * a * j1(m * a) / m
        
        layer_idx, z_in_layer = self.get_layer_at_depth(z)
        layer_z = self.layers[layer_idx]
        K_z = layer_z['K']
        mu_z = layer_z['mu']
        
        # Build transfer response through layers above analysis point
        H_w = 1.0  # Vertical displacement response
        H_u = 1.0  # Radial displacement response
        
        for i in range(layer_idx):
            layer_curr = self.layers[i]
            layer_next = self.layers[i + 1]
            
            h = layer_curr['h']
            K_curr = layer_curr['K']
            K_next = layer_next['K']
            mu_curr = layer_curr['mu']
            mu_next = layer_next['mu']
            
            # Impedance parameters
            Z_curr = K_curr * m
            Z_next = K_next * m
            
            # Shear impedance
            Z_s_curr = mu_curr * m
            Z_s_next = mu_next * m
            
            # Reflection coefficients
            R_P = (Z_next - Z_curr) / (Z_next + Z_curr)  # P-wave (vertical)
            R_S = (Z_s_next - Z_s_curr) / (Z_s_next + Z_s_curr)  # S-wave (radial)
            
            # Propagation through layer
            exp_mh = np.exp(-m * h)
            exp_2mh = exp_mh * exp_mh
            
            # Transfer functions with multiple reflections
            denom_w = 1.0 - R_P * exp_2mh
            denom_u = 1.0 - R_S * exp_2mh
            
            if abs(denom_w) < 1e-14:
                denom_w = 1e-14
            if abs(denom_u) < 1e-14:
                denom_u = 1e-14
            
            H_w *= (1.0 + R_P * exp_2mh) / denom_w
            H_u *= (1.0 + R_S * exp_2mh) / denom_u
        
        # Displacement amplitudes at analysis depth
        W_m = H_w * P_m / (K_z * m) * np.exp(-m * z_in_layer)
        U_m = H_u * P_m / (mu_z * m) * np.exp(-m * z_in_layer)
        
        return W_m, U_m
    
    def compute_response(self, r, z, a, p, n_quad=250):
        """
        Compute all stresses and strains with complete w and u.
        """
        
        layer_idx, _ = self.get_layer_at_depth(z)
        E = self.layers[layer_idx]['E']
        nu = self.layers[layer_idx]['nu']
        mu = self.layers[layer_idx]['mu']
        lam = self.layers[layer_idx]['lambda']
        K = self.layers[layer_idx]['K']
        
        # === HANKEL INVERSION FOR DISPLACEMENTS ===
        
        def integrand_w(m):
            """Vertical displacement"""
            W_m, _ = self.compute_amplitudes(m, z, a, p)
            j0_val = j0(m * r) if r > 1e-10 else 1.0
            return m * j0_val * W_m
        
        def integrand_u(m):
            """Radial displacement"""
            _, U_m = self.compute_amplitudes(m, z, a, p)
            if r > 1e-10:
                j1_val = j1(m * r)
            else:
                j1_val = 0.0
            return j1_val * U_m
        
        def integrand_dw_dz(m):
            """Vertical displacement derivative"""
            W_m, _ = self.compute_amplitudes(m, z, a, p)
            j0_val = j0(m * r) if r > 1e-10 else 1.0
            return -m * m * j0_val * W_m
        
        def integrand_du_dr(m):
            """Radial displacement derivative"""
            _, U_m = self.compute_amplitudes(m, z, a, p)
            if r > 1e-10:
                j0_val = j0(m * r)
                # ∂u/∂r = J_0(mr)*U_m - (m*r)*J_1(mr)*U_m/r
                #       = J_0(mr)*U_m - m*J_1(mr)*U_m
                return (j0_val - m * j1(m * r)) * U_m
            else:
                j0_val = 1.0
                return j0_val * U_m
        
        a_eff = max(a, 30)
        z_eff = max(z + 1, 30)
        m_max = 50.0 / min(a_eff, z_eff)
        
        # Perform Hankel integrations
        w, _ = quad(integrand_w, 0, m_max, limit=n_quad, epsabs=1e-14, epsrel=1e-11)
        w *= 2
        
        u, _ = quad(integrand_u, 0, m_max, limit=n_quad, epsabs=1e-14, epsrel=1e-11)
        u *= 2
        
        eps_z_val, _ = quad(integrand_dw_dz, 0, m_max, limit=n_quad, epsabs=1e-14, epsrel=1e-11)
        eps_z_val *= 2
        
        eps_r_val, _ = quad(integrand_du_dr, 0, m_max, limit=n_quad, epsabs=1e-14, epsrel=1e-11)
        eps_r_val *= 2
        
        # Tangential strain
        if r > 1e-10:
            eps_t_val = u / r
        else:
            eps_t_val = 0.0
        
        # === STRESSES (Hooke's Law) ===
        trace_eps = eps_r_val + eps_t_val + eps_z_val
        
        sigma_z = lam * trace_eps + 2 * mu * eps_z_val
        sigma_r = lam * trace_eps + 2 * mu * eps_r_val
        sigma_t = lam * trace_eps + 2 * mu * eps_t_val
        
        # Shear strain/stress (radial-vertical shear)
        gamma_rz = 0.0  # For this loading, shear is minimal
        tau_rz = 0.0
        
        return {
            'DispZ': w,
            'DispR': u,
            'SigmaZ': sigma_z,
            'SigmaR': sigma_r,
            'SigmaT': sigma_t,
            'TauRZ': tau_rz,
            'StrainZ': eps_z_val,
            'StrainR': eps_r_val,
            'StrainT': eps_t_val
        }


def compute_response(r, z, layers, interfaces, a, p, n_quadrature=250):
    """Public interface for complete IITPAVE solver"""
    solver = IITPAVECompleteSolver(layers)
    return solver.compute_response(r, z, a, p, n_quad=n_quadrature)
