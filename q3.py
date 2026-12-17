#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Sun Dec 13 17:46:13 2026

@author: antoinedlbck
"""
import os
import numpy as np
import matplotlib.pyplot as plt

from ply import Ply
from laminate import Laminate

def clean(M, tol=1e-8):
    """
    Helper function to plot the numerical residues in the
    ABD matrices as zeros (makes them more readable).
    """
    return np.where(np.abs(M) < tol, 0, M)

def main(verbose, plot, export):
    
    # Make the export direction if it doesn't exist
    if export:
        os.makedirs("Graphs", exist_ok=True)
    
    if verbose:
        
        # Tolerance under which an element is considered to be 0 in ABD
        # (see clean() helper)
        tol = 1e-8 # - 
        
        # Print option to set the format to :.1f in the matrices
        # (again just to improve readability)
        np.set_printoptions(formatter={'float_kind': '{:.1f}'.format})
    
    # Thickness of each ply
    t = 1 # mm
    
    # Properties of the HMCF plies (rho is irrelevant so set to 0)
    HMCF = [270e3, 10.5e3, 9e3, 0.25, 0] # (MPa, -, kg/m^3)
    HMFC_strength = dict(X_t=1800, X_c=880, Y_t=35, Y_c=220, S=85) # MPa
    
    # Properties of the Kevlar plies (rho is irrelevant so set to 0)
    kevlar = [230e3, 9e3, 6e3, 0.34, 0] # (MPa, -, kg/m^3)
    kevlar_strength = dict(X_t=1900, X_c=700, Y_t=40, Y_c=190, S=74) # MPa
    
    # Definition of the Ply objects (all plies with the same materials also
    # have the same orientation so we can define only 2 plies)
    # As stated in the report, they will have the same strain and stress fields.
    # If this was not the case, we should have defined one Ply object per
    # actual ply to store and compute different stress and strain fields.
    ply1 = Ply(*HMCF, t, theta=0, **HMFC_strength)
    ply2 = Ply(*kevlar, t, theta=90, **kevlar_strength)
    
    # Define a ply dictionary to ease the prints
    if verbose:
        
        plies = dict(HMCF=ply1, Kevlar=ply2)
        
        for (name, ply) in plies.items():
            print("=" * 10 + f" Ply properties ({name}) " + "=" * 10 + "\n")
            print(f"Q = {ply.Q_xyz} \n")
            print(f"m = {ply.m} \n")
            print(f"nu_yx = {ply.nu_yx} \n")
        
    # Define the Laminate object
    lam = Laminate([ply1, ply2, ply2, ply1])
    
    # Print the ABD matrices of the laminate
    if verbose:
        
        print("\n" + 10 * "=" + " Laminate properties " + 10 * "=" + "\n")
        print("A matrix:")
        print(clean(lam.A, tol))
        print("\nB matrix:")
        print(clean(lam.B, tol))
        print("\nD matrix:")
        print(clean(lam.D, tol)) 
    
    # Define the unit loading and apply it to the Laminate object
    loading = np.array([1, 0, 0, 0, 0, 0])
    lam.loading = loading
    
    # Define the target safety factor
    SF_target = 2.5
    
    # For each of the two criteria, compute apply the unit loading and find
    # the target loading to reach SF_target.
    for crit in ["max_stress", "tsai-wu"]:
        
        # Reset to the unit loading (as it is updated later in the loop)
        lam.loading = loading
        
        # Compute the minimal SF across all plies
        SF_min = min(p.failure(crit)[0] for p in lam.plies)
        
        # Compute the target loading to reach the target SF
        target = loading * SF_min / SF_target
    
        # Update the Laminate loading 
        lam.loading = target
    
        # Print the target loading, SF for all plies and corresponding strain
        # and stress fields
        if verbose:
            
            print(f"\n{crit}\n" + 30 * "=")
            print(f"loading = {target}")
            
            for name, p in zip(["HMCF", "Kevlar"], [ply1, ply2]):
                
                # Recover the SF factors for each ply 
                # (and location of the critical constraint on the ply,
                # which is useless here as the fields are uniform over
                # the ply thickness).
                # Also recovers the mode as a list (*mode), so that it is
                # empty for the Tsai-Wu criterion.
                SF, loc, *mode = p.failure(crit)
                
                print("\n" + "=" * 10 + f" {name} (theta = {p.theta}°) " + "=" * 10 + "\n")
                print(f"SF = {SF:.3f}, loc = {loc} \n")
                if mode:
                    print(f"mode = {mode[0]} \n")
        
        
        # Plot the envelopes of both failure criteria (note the plt.close avoid
        # spurious messages in the console)
        if plot:
            
            figs1, legends1 = ply1.plot_allow(loading=target[0])
            figs2, legends2 = ply2.plot_allow(loading=target[0])
            
            names = ["max_stress", "tsai-wu", f"combined_{crit}"]
            
            for ply_name, figs, legends in [("HMCF", figs1, legends1), ("Kevlar", figs2, legends2)]:
                
                for name, fig, legend in zip(names, figs, legends):
                    
                    if export and crit in name:
                        
                        fig.savefig(f"Graphs/{ply_name}_{name}.pdf", dpi=300, bbox_inches="tight")
                        legend.savefig(f"Graphs/{ply_name}_{name}_legend.pdf", dpi=300, bbox_inches="tight")
                        
                    plt.close(legend)
        
            plt.show()
            plt.close("all")
        
        
if __name__ == "__main__":
    
    verbose = True
    plot = True
    export = False
    
    main(verbose, plot, export)

