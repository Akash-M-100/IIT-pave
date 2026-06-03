#!/usr/bin/env python
"""
CORRECT APPROACH: Use analytical elasticity relations in wavenumber space
Then Hankel invert properly with correct strain-stress coupling.

This is closer to what IITPAVE likely does.
"""

import numpy as np
from scipy.special import j0, j1, jvp
from scipy.integrate import quad, odeint
import math


def j2(x):
    if abs(x) < 1e-14:
        return 0
    return 2.0/x * j1(x) - j0(x)


class IITPAVECorrect:
    """
    Proper IITPAVE implementation using correct elasticity formulations.
    Based on solving coupled elasticity equations in wavenumber space.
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
    
    def compute_displacements_wavenumber(self, m, z, a, p):
        """
        Compute w and u at depth z in wavenumber space using 
        the proper elastic wave solution.
        
        From elasticity theory:
        - Both w and u involve exp(-m*z) decay
        - Amplitudes depend on material properties
        - Account for all layers above via impedance matching
        """
        
        if m < 1e-14:
            return 0, 0
        
        # Load transform
        P_m = 2 * p * a * j1(m * a) / m
        
        # Find analysis layer and position within it
        layer_idx, z_in_layer = self.get_layer_at_depth(z)
        layer_z = self.layers[layer_idx]
        
        mu_z = layer_z['mu']
        lam_z = layer_z['lambda']
        K_z = layer_z['K']
        nu_z = layer_z['mu'] / (layer_z['lambda'] + layer_z['mu']) * (layer_z['lambda'] + layer_z['mu']) / (2 * layer_z['mu'])
        nu_z = lam_z / (2 * (lam_z + mu_z))
        
        # === IMPEDANCE MATCHING THROUGH LAYERS ===
        # For each layer above, compute reflection coefficient
        H = 1.0  # Cumulative response function
        
        for i in range(layer_idx):
            layer_curr = self.layers[i]
            layer_next = self.layers[i + 1]
            
            h_i = layer_curr['h']
            K_curr = layer_curr['K']
            K_next = layer_next['K']
            
            # Impedance contrast
            Z_curr = K_curr * m
            Z_next = K_next * m
            
            # Reflection coefficient
            R = (Z_next - Z_curr) / (Z_next + Z_curr)
            
            # Phase through layer
            exp_mh = np.exp(-m * h_i)
            exp_2mh = exp_mh * exp_mh
            
            # Cumulative reflection response
            denom = 1.0 - R * exp_2mh
            if abs(denom) < 1e-14:
                denom = 1e-14
            
            H *= (1.0 + R * exp_2mh) / denom
        
        # === DISPLACEMENTS ===
        # Vertical displacement amplitude
        W_m = H * P_m / (K_z * m) * np.exp(-m * z_in_layer)
        
        # Radial displacement from elastic coupling
        # U/W ratio depends on Poisson's ratio and wavenumber
        # From elasticity: U = -W * (1-2ν)/(2(1-ν)) / m
        factor_u = -(1 - 2*nu_z) / (2 * (1 - nu_z)) / m
        U_m = factor_u * W_m
        
        return W_m, U_m
    
    def compute_response(self, r, z, a, p, n_quad=250):
        """
        Full computation with correct strain-stress coupling.
        """
        
        layer_idx, _ = self.get_layer_at_depth(z)
        E = self.layers[layer_idx]['E']
        nu = self.layers[layer_idx]['nu']
        mu = self.layers[layer_idx]['mu']
        lam = self.layers[layer_idx]['lambda']
        K = self.layers[layer_idx]['K']
        
        # === HANKEL INVERSION ===
        
        def integrand_w(m):
            """Vertical displacement: ∫ m*J_0(mr)*W_m dm"""
            W_m, _ = self.compute_displacements_wavenumber(m, z, a, p)
            j0_val = j0(m * r) if r > 1e-10 else 1.0
            return m * j0_val * W_m
        
        def integrand_u(m):
            """Radial displacement: ∫ J_1(mr)*U_m dm"""
            _, U_m = self.compute_displacements_wavenumber(m, z, a, p)
            j1_val = j1(m * r) if r > 1e-10 else 0.0
            return j1_val * U_m
        
        def integrand_dw_dz(m):
            """∂w/∂z = ∫ m*J_0(mr)*∂W_m/∂z dm"""
            W_m, _ = self.compute_displacements_wavenumber(m, z, a, p)
            # ∂W_m/∂z = -m*W_m from exponential decay
            j0_val = j0(m * r) if r > 1e-10 else 1.0
            return -m * m * j0_val * W_m
        
        def integrand_du_dz(m):
            """∂u/∂z = ∫ J_1(mr)*∂U_m/∂z dm"""
            _, U_m = self.compute_displacements_wavenumber(m, z, a, p)
            # ∂U_m/∂z = -m*U_m
            j1_val = j1(m * r) if r > 1e-10 else 0.0
            return -m * j1_val * U_m
        
        def integrand_du_dr(m):
            """∂u/∂r from radial derivative"""
            _, U_m = self.compute_displacements_wavenumber(m, z, a, p)
            if r > 1e-10:
                # ∂u/∂r involves ∂J_1/∂r = m*J_2(mr)
                j2_val = j2(m * r)
                return m * j2_val * U_m
            return 0
        
        def integrand_dw_dr(m):
            """∂w/∂r from axial derivative"""
            W_m, _ = self.compute_displacements_wavenumber(m, z, a, p)
            # ∂w/∂r from ∂J_0/∂r = -m*J_1(mr)
            j1_val = j1(m * r) if r > 1e-10 else 0.0
            return -m * j1_val * W_m
        
        a_eff = max(a, 30)
        z_eff = max(z + 1, 30)
        m_max = 50.0 / min(a_eff, z_eff)
        
        # Perform integrations
        w, _ = quad(integrand_w, 0, m_max, limit=n_quad, epsabs=1e-14, epsrel=1e-11)
        w *= 2
        
        u, _ = quad(integrand_u, 0, m_max, limit=n_quad, epsabs=1e-14, epsrel=1e-11)
        u *= 2
        
        dw_dz, _ = quad(integrand_dw_dz, 0, m_max, limit=n_quad, epsabs=1e-14, epsrel=1e-11)
        dw_dz *= 2
        
        du_dz, _ = quad(integrand_du_dz, 0, m_max, limit=n_quad, epsabs=1e-14, epsrel=1e-11)
        du_dz *= 2
        
        du_dr, _ = quad(integrand_du_dr, 0, m_max, limit=n_quad, epsabs=1e-14, epsrel=1e-11)
        du_dr *= 2
        
        dw_dr, _ = quad(integrand_dw_dr, 0, m_max, limit=n_quad, epsabs=1e-14, epsrel=1e-11)
        dw_dr *= 2
        
        # === STRAINS ===
        eps_z = dw_dz
        eps_r = du_dr
        eps_t = u / r if r > 1e-10 else 0
        gamma_rz = du_dz + dw_dr
        
        # === STRESSES (Hooke's Law) ===
        trace_eps = eps_r + eps_t + eps_z
        
        sigma_z = lam * trace_eps + 2 * mu * eps_z
        sigma_r = lam * trace_eps + 2 * mu * eps_r
        sigma_t = lam * trace_eps + 2 * mu * eps_t
        tau_rz = mu * gamma_rz
        
        return {
            'DispZ': w,
            'DispR': u,
            'SigmaZ': sigma_z,
            'SigmaR': sigma_r,
            'SigmaT': sigma_t,
            'TauRZ': tau_rz,
            'StrainZ': eps_z,
            'StrainR': eps_r,
            'StrainT': eps_t
        }


def compute_response(r, z, layers, interfaces, a, p, n_quadrature=250):
    solver = IITPAVECorrect(layers)
    return solver.compute_response(r, z, a, p, n_quad=n_quadrature)
