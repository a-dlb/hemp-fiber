#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Sun Dec 13 15:10:44 2026

@author: antoinedlbck
"""

import numpy as np

from props import mixture
from ply import Ply
from laminate import Laminate

def symmetric(theta):
    """
    Helper function to explicit a symmetric sequence.
    """
    return theta + theta[::-1]

def clean(M, tol=1e-8):
    """
    Helper function to plot the numerical residues in the
    ABD matrices as zeros (makes them more readable).
    """
    return np.where(np.abs(M) < tol, 0, M)

def main(verbose):

    # Thickness of each ply
    t = 0.29 # mm
    
    if verbose:
        
        # Tolerance under which an element is considered to be 0 in ABD
        # (see clean() helper)
        tol = 1e-8 # - 
        
        # Print option to set the format to :.1f in the matrices
        # (again just to improve readability)
        np.set_printoptions(formatter={'float_kind': '{:.1f}'.format})
    
    # Properties from Konigsberger
    E_f = 79.19e3 # MPa
    rho_f = 0.86e3 # kg/m^3
    nu_f = 0.18 # - 
    G_f = E_f/(2*(1+nu_f)) # MPa
    
    # Properties Scarponi
    V_f = 0.57 # -
    
    # Fiber properties
    fiber = [E_f, V_f, G_f, nu_f, rho_f]
    
    # Properties from Scarponi
    E_m = 3e3 # MPa
    V_m = 1 - V_f # -
    G_m = 1.15e3 # MPa
    rho_m = 1.10e3 # kg/m^3
    
    # Property from Atmakuri
    nu_m = 0.29 # -
    
    # Matrix properties
    matrix = [E_m, V_m, G_m, nu_m, rho_m]
    
    # Law of mixture for in-plane properties
    hemp = mixture(fiber, matrix)
    
    # Declare a single ply to print its properties
    ply = Ply(*hemp, t, 0)
    
    if verbose:
        print(10 * "=" + "Ply properties" + 10 * "=" + "\n")
        print(f"Q = {ply.Q_xyz} \n")
        print(f"m = {ply.m} \n")
        print(f"nu_yx = {ply.nu_yx} \n")
    
    # Stacking sequences (angles)
    no_coupling = symmetric([0,0])
    ext_bend = [0, 90] * 2
    ext_tor = [30, 60, -60, -30]
    bend_tor = symmetric([45, -45])
    ext_shear = [45, -45, 0, -45, 0, -45, -45, -45, 0, -45, -45, -45, 0, 45]
    bend_shear = [45, -45, -45, +45, -45, +45, +45, -45, 0, 0, 0, 0]
    
    # Laminates
    lams = []
    couplings = ["None", "Extension-bending", "Extension-Torsion", "Bending-Torsion",
                 "Extension-Shear", "Bending-Shear"]
    
    ## In every laminate, the thickness of each ply is equal,
    ## but the theta changes. We can use the list of angles
    ## declared above to declare our Laminate dataclasses.
    
    # (1) No coupling
    plies1 = ([Ply(*hemp, t, th) for th in no_coupling])
    lam1 = Laminate([p for p in plies1])
    lams.append(lam1)
    
    # (2) Extension-Bending
    plies2 = ([Ply(*hemp, t, th) for th in ext_bend])
    lam2 = Laminate([p for p in plies2])
    lams.append(lam2)
    
    # (3) Extension-Torsion
    plies3 = ([Ply(*hemp, t, th) for th in ext_tor])
    lam3 = Laminate([p for p in plies3])
    lams.append(lam3)
    
    # (4) Bending-Torsion
    plies4 = ([Ply(*hemp, t, th) for th in bend_tor])
    lam4 = Laminate([p for p in plies4])
    lams.append(lam4)
    
    # (5) Extension-Shear
    plies5 = ([Ply(*hemp, t, th) for th in ext_shear])
    lam5 = Laminate([p for p in plies5])
    lams.append(lam5)
    
    # (6) Bending-Shear
    plies6 = ([Ply(*hemp, t, th) for th in bend_shear])
    lam6 = Laminate([p for p in plies6])
    lams.append(lam6)
    
    
    # Print the ABD matrices for every considered laminate
    if verbose:
        
        for l, c in zip(lams, couplings):
            print("\n" + 10 * "=" + f" Coupling: {c} " + 10 * "=" + "\n")
            print("A matrix:")
            print(clean(l.A, tol))
            print("\nB matrix:")
            print(clean(l.B, tol))
            print("\nD matrix:")
            print(clean(l.D, tol))
        
        
if __name__ == "__main__":
    
    verbose = True
    main(verbose)