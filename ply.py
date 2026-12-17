#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Nov 13 16:52:26 2026

@author: antoinedlbck
"""

from dataclasses import dataclass, field
from copy import copy
import numpy as np
import matplotlib.pyplot as plt

@dataclass
class Ply:
    
    E_x: float # MPa
    E_y: float # MPa
    G_xy: float  # MPa
    nu_xy: float # -
    rho: float # kg/m^3
    
    t: float # mm
    theta: float = 0 # deg
    
    X_t: float = 0 # MPa
    X_c: float = 0 # MPa
    Y_t: float = 0 # MPa
    Y_c: float = 0 # MPa
    S: float   = 0 # MPa
    
    # Note: cannot initialize np.ndarray = np.zeros(3) in a class, so we need to use field()
    #       default_factory = function called when creating an instance of the class.
    #       repr = controls if the variable appears in print(ply).
    #       init = controls if the variable can be initialized when creating an instance of the class.
    # => the two latter args are set to False, since _sigma_123 is a 'private' (kinda) 
    # Only sigma123 is stored, see below

    _sigma_123: np.ndarray = field(default_factory = lambda : np.zeros(3),
                                   init = False, repr = False) # MPa
    
    _K_123: np.ndarray = field(default_factory = lambda : np.zeros(3),
                               init = False, repr = False) # -
    
    @property
    def nu_yx(self):
        return self.nu_xy * (self.E_y/self.E_x)
    
    @property
    def m(self):
        return 1/(1 - self.nu_xy * self.nu_yx)
    
    @property
    def Q_xyz(self):
        
        E_x = self.E_x
        E_y = self.E_y
        m = self.m
        nu_xy = self.nu_xy
        nu_yx = self.nu_yx
        G_xy = self.G_xy
        
        return np.array([[m * E_x, m * nu_yx * E_x, 0], [m * nu_xy * E_y, m * E_y, 0], [0, 0, G_xy]])
    
    @property
    def Q_123(self):
        return self.T_sigma(source="xyz") @ self.Q_xyz @ self.T_eps(source="123")
    
    def T_sigma(self, source="xyz"):
        """ 
        Transformation matrix (stresses): 
            from 123 -> xyz : source = "123" 
            from xyz -> 123 : source = "xyz"
        """
        
        theta = np.deg2rad(self.theta)
        
        if source == "123":
            theta = -theta
        
        c = np.cos(theta)
        s = np.sin(theta)
        
        c2 = c ** 2
        s2 = s ** 2
        
        cs = c * s
        
        c2s2 = c2 - s2
        
        return np.array([[c2, s2, -2 * cs], [s2, c2, 2 * cs], [cs, -cs, c2s2]])
    
    def T_eps(self, source="xyz"):
        """ 
        Transformation matrix (strains): 
            from 123 -> xyz : source = "123" 
            from xyz -> 123 : source = "xyz"
        """
        
        theta = np.deg2rad(self.theta)
        
        if source == "123":
            theta = -theta
            
        c = np.cos(theta)
        s = np.sin(theta)
        
        c2 = c ** 2
        s2 = s ** 2
        
        cs = c * s
        
        c2s2 = c2 - s2        
        
        return np.array([[c2, s2, -cs], [s2, c2, cs], [2 * cs, -2 * cs, c2s2]])
    
    
    # Idea: store only _sigma_123, so when we set any field, the other 3
    # are adjusted accordingly. 
    #
    # Principle: define the getter (@property), then define the setter (@field.setter)
    # -> getter: the decorator wraps the field into a property, so that ply.field is called
    #            instead of ply.field() ; it's a shortcut for field = property(field).
    # -> setter: the decorator is a shortcut for field = field.setter(_set),
    #            where _set would be the separately declared setter function.
    #            (Note: .setter() is a method that adds a custom setter function to an object).
    #
    # @property: getter function (recover the field from _sigma_123)
    # @field.setter: setter function (set the field by setting the corresponding _sigma_123)

    @property
    def sigma_123(self):
        return self._sigma_123
    
    @sigma_123.setter
    def sigma_123(self, sigma):
        """
        Stresses in structural axes (MPa)
        """
        self._sigma_123 = np.asarray(sigma)
        
    @property
    def eps_123(self):
        return np.linalg.solve(self.Q_123, self._sigma_123)
    
    @eps_123.setter
    def eps_123(self, eps):
        """
        Strains in structural axes (-)
        """
        self._sigma_123 = self.Q_123 @ eps
        
    @property
    def sigma_xyz(self):
        return self.T_sigma(source="123") @ self._sigma_123
    
    @sigma_xyz.setter
    def sigma_xyz(self, sigma):
        """
        Stresses in material axes (MPa)
        """
        self._sigma_123 = self.T_sigma(source="xyz") @ sigma
        
    @property
    def eps_xyz(self):
        return np.linalg.solve(self.Q_xyz, (self.T_sigma(source="123") @ self._sigma_123))
    
    @eps_xyz.setter
    def eps_xyz(self, eps):
        """
        Strains in material axes (-)
        """
        self._sigma_123 = self.Q_123 @ (self.T_eps(source="xyz") @ eps)
        
    
    @property
    def K_123(self):
        return self._K_123
    
    @K_123.setter
    def K_123(self, K):
        """
        Ply curvature in structural axes (-)
        """
        self._K_123 = np.asarray(K)
        
    @property
    def top(self):
        """
        Get the ply stress and strain fields at the top of the ply.
        """
        
        p = copy(self)
        p.eps_123 = self.eps_123 + self.t / 2 * self.K_123
        
        return p
    
    @property
    def bot(self):
        """
        Get the ply stress and strain fields at the bottom of the ply.
        """
        
        p = copy(self)
        p.eps_123 = self.eps_123 - self.t / 2 * self.K_123
        
        return p
    
    
    def _max_stress_allow(self):
        """
        Gives the allowables for the Maximum Stress criterion.
        """
        
        S_t = [self.X_t, self.Y_t, self.S]
        S_c = [self.X_c, self.Y_c, self.S]
        
        return S_t, S_c

    def _max_stress(self):
        """
        Computes the Safety Factor for the ply given the stress allowables
        using the Maximum Stress criterion and gives the predicted failure
        mode.
        """
        
        sigma_xyz = self.sigma_xyz
        
        S_t, S_c = self._max_stress_allow()
        
        SF = [np.inf if sig == 0
              else S_t[i] / sig if sig > 0
              else -S_c[i] / sig
              for i, sig in enumerate(sigma_xyz)]
        
        R = min(SF)
        
        if R == np.inf:
            mode = None
            
        elif R == SF[0]:
            
            if sigma_xyz[0] > 0:
                mode = "fiber tension"
            else:
                mode = "fiber compression"
                
        elif R == SF[1]:
            
            if sigma_xyz[1] > 0:
                mode = "matrix tension"
            else:
                mode = "matrix compression"
                
        else:
            mode = "shear"
        
        return R, mode
    
    
    def _tsai_wu_allow(self):
        """
        Gives the allowables for the Tsai-Wu criterion.
        (F_ij coefficients from the material strength properties)
        """
        
        X_t = self.X_t
        X_c = self.X_c
        Y_t = self.Y_t
        Y_c = self.Y_c
        S   = self.S
        
        F_1 = 1/X_t - 1/X_c
        F_2 = 1/Y_t - 1/Y_c
        
        # F_6 = = 0 assumed here
    
        F_11 = 1/(X_t * X_c)
        F_22 = 1/(Y_t * Y_c)
        
        F_66 = 1/(S ** 2)
        
        F_12 = -0.5 * (np.sqrt(X_t * X_c * Y_t * Y_c) ** (-1))
        
        return F_1, F_2, F_11, F_22, F_66, F_12
    
    
    def _tsai_wu_ellipse(self, sig_x, sig_y, sig_s):
        """
        Computes the coefficients of the Tsai-Wu ellipse
            a = quadratic terms
            b = linear terms
        """
        
        F_1, F_2, F_11, F_22, F_66, F_12 = self._tsai_wu_allow()
        
        a = (F_11 * (sig_x ** 2) + F_22 * (sig_y ** 2) + F_66 * (sig_s ** 2) 
             + 2 * F_12 * sig_x * sig_y)
        
        b = F_1 * sig_x + F_2 * sig_y
        
        return a, b
    
    
    def _tsai_wu(self):
        """
        Computes the Safety Factor for the ply given the stress allowables
        using the Tsai-Wu criterion.
        """
        
        sig_x = self.sigma_xyz[0]
        sig_y = self.sigma_xyz[1]
        sig_s = self.sigma_xyz[2]
        
        # Equation of the Tsai-Wu ellipse formulated with the 
        # coefficients to find the roots (see Liu & Tsai, 1998)
        a, b = self._tsai_wu_ellipse(sig_x, sig_y, sig_s)
        
        c = -1
        
        delta = (b ** 2) - 4 * a * c
        
        # Keep the positive root (Liu & Tsai, 1998)
        return (-b + np.sqrt(delta))/(2 * a)
    
    
    def failure(self, crit="max_stress"):
        """
        Gives the critical SF for a selected stress criterion (crit),
        and the position of critical stress (only relevant if non zero
                                             curvatures, otherwise uniform
                                             stress field -> loc='same')
        Also gives the failure mode for the Maximum Stress criterion
        """
        
        if crit == "max_stress":
            
            top_SF, top_mode = self.top._max_stress()
            bot_SF, bot_mode = self.bot._max_stress()
        
        elif crit == "tsai-wu":
            
            top_SF = self.top._tsai_wu()
            bot_SF = self.bot._tsai_wu()
            
            # Set to None so we can use the same if/else after
            top_mode = None
            bot_mode = None
        
        else:
            raise ValueError(f"Failure criteria must be 'max_stress' or 'tsai-wu', not {crit}.")
        
        if top_SF < bot_SF:
            SF, loc, mode = top_SF, "top", top_mode
            
        elif bot_SF < top_SF:
            SF, loc, mode = bot_SF, "bottom", bot_mode
            
        else:
            SF, loc, mode = top_SF, "same", top_mode
        
        # Return the mode only if max_stress
        if crit == "max_stress":
            return SF, loc, mode
        
        return SF, loc
    
    
    def _arrow_axes(self, ax):
        """
        Helper generated by Claude Sonnet 5.5 to use arrows as axes in the
        failure criteria envelope plots.
        """
        
        ax.spines[["left", "bottom"]].set_position("zero")
        ax.spines[["left", "bottom"]].set_zorder(1)
        
        ax.spines[["top", "right"]].set_visible(False)
        
        ax.plot(1, 0, ">k", transform=ax.get_yaxis_transform(), clip_on=False, zorder=1)
        ax.plot(0, 1, "^k", transform=ax.get_xaxis_transform(), clip_on=False, zorder=1)
            
        hide_zero = lambda v, pos: "" if v == 0 else f"{v:g}"
        ax.xaxis.set_major_formatter(hide_zero)
        ax.yaxis.set_major_formatter(hide_zero)
        ax.annotate("0", (0, 0), xytext=(-4, -4), textcoords="offset points",
                    ha="right", va="top")
        
        ax.set_xlabel(r"$\sigma_x$ (MPa)", loc="right")
        ax.set_ylabel(r"$\sigma_y$ (MPa)", loc="top", rotation=0)
        
        ax.set_xlim(-2500, 2500)
        ax.set_ylim(-300, 300)
    
    
    def plot_allow(self, loading, SF=2.5):
        """
        Plots the failure criteria envelopes for both criteria,
        (SF = 1 and SF given in argument),
        and a plot with both criteria, on which the stress state is also 
        plotted.
        """
        
        S_t, S_c = self._max_stress_allow()
        
        x = np.array([-S_c[0], S_t[0], S_t[0], -S_c[0], -S_c[0]])
        y = np.array([-S_c[1], -S_c[1], S_t[1], S_t[1], -S_c[1]])
        
        sig_x = np.linspace(-3 * self.X_c, 3 * self.X_t, 500)
        sig_y = np.linspace(-3 * self.Y_c, 3 * self.Y_t, 500)
        SX, SY = np.meshgrid(sig_x, sig_y)
        
        def max_stress(ax):
            
            ax.plot(x, y, color="red", label="Max stress (SF = 1)")
            ax.plot(x / SF, y / SF, color="red", lw=0.8, ls="--", alpha=0.5, label=f"Max stress (SF = {SF})")
        
        def tsai_wu(ax, sig_s):
            
            a, b = self._tsai_wu_ellipse(SX, SY, sig_s)
            ax.contour(SX, SY, a + b, levels=[1], colors="royalblue")
            ax.contour(SX, SY, a * SF ** 2 + b * SF, levels=[1], colors="royalblue", linewidths=0.8, linestyles="--", alpha=0.5)
            ax.plot([], [], color="royalblue", label="Tsai-Wu (SF = 1)")
            ax.plot([], [], color="royalblue", lw=0.8, alpha=0.5, label=f"Tsai-Wu (SF = {SF})")
        
        figs = []
        
        # Plot max. stress allowables
        fig, ax = plt.subplots()
        max_stress(ax)
        figs.append(fig)
        
        # Plot Tsai-Wu allowables
        fig, ax = plt.subplots()
        tsai_wu(ax, 0)
        figs.append(fig)
        
        # Plot both + stress state
        fig, ax = plt.subplots()
        sig_x, sig_y, sig_s = self.sigma_xyz
        max_stress(ax)
        tsai_wu(ax, sig_s)
        ax.scatter(sig_x, sig_y, label = f"Stress state with $N_1$ = {loading:.1f}", zorder=2, color="limegreen", s=20)
        figs.append(fig)
        
        legends = []
        
        for fig in figs:
            ax = fig.axes[0]
            self._arrow_axes(ax)
            
            legend = plt.figure()
            legend.legend(*ax.get_legend_handles_labels(), loc="center")
            legends.append(legend)
        
        return figs, legends