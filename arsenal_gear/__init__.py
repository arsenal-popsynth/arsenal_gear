"""
arsenal-gear
============

A lightweight population synthesis code with an emphasis on the quantities
relevant for stellar feedback from massive stars.
"""

import time
import warnings

import astropy.units as u
import numpy as np
from astropy.units import Quantity
from scipy.integrate import trapezoid as trapz

from . import element_yields, feedbacks, formation, stellar_evolution
from .formation import BinaryPop, SinglePop
from .stellar_evolution.isochrone import AbstractIsochrone
from .stellar_evolution.se_data_structures import Isochrone

__version__ = "0.0.1"
__all__ = [
    "element_yields",
    "feedbacks",
    "stellar_evolution",
    "SynthPop",
]


class SynthPop:
    """
    This class will act as the primary API for aresenal
    Ideally it will take an input yaml file or accept default values for
    certain parameters and return a population of stars with
    pre-calculated parameters for the feedback and radiaiton.
    """

    def __init__(self, **kwargs) -> None:
        # TO DO: unpack the kwargs into relevant sub-sets of arguments
        #       and change the below initialization so that it checks if users
        #       have already initialized the relevant submodules
        # total mass of the population
        self.fdict = self._process_formation_kwargs(kwargs)
        self.form = formation.Formation(**self.fdict)
        mets = [pop.metallicity for pop in self.form.subpops]
        self.edict = self._process_evolution_kwargs(kwargs)
        self.edict["metallicities"] = mets
        # initialize the isochrone interface/interpolator
        self.evol = stellar_evolution.Evolution(**self.edict)

    def _process_formation_kwargs(self, kwargs: dict) -> dict:
        """
        Process the kwargs passed to the SynthPop initializer and return a dictionary of
        arguments to be passed to the Formation class initializer.
        """
        fdict = {}
        for k in kwargs:
            if k.startswith("pop"):
                if not isinstance(kwargs[k], dict):
                    err_msg = (
                        f"Subpopulation {k} is not a dictionary. "
                        "Please provide subpopulation parameters as dictionaries."
                    )
                    raise ValueError(err_msg)
                else:
                    fdict[k] = kwargs[k]
        if "seed" in kwargs:
            fdict["seed"] = kwargs["seed"]
        return fdict

    def _process_evolution_kwargs(self, kwargs: dict) -> dict:
        """
        Process the kwargs passed to the SynthPop initializer and return a dictionary of
        arguments to be passed to the Evolution class initializer.
        """
        edict = {}
        def_args = [
            "single_evolution",
            "test",
            "interp_op",
            "isochrone_opt",
            "rootdir",
            "vvcrit",
            "verbose",
            "force_download",
        ]
        for arg in def_args:
            if arg in kwargs:
                edict[arg] = kwargs[arg]
        # set default se_opt
        if "single_evolution" in edict:
            se_opt = edict["single_evolution"]
        else:
            se_opt = "interpolator"

        # check for population arguments setting evolution parameters
        population_set = False
        se_opt_list = []
        for k in kwargs:
            if k.startswith("pop"):
                pop_dict = kwargs[k]
                if "evolution" in pop_dict:
                    population_set = True
                    se_opt_list.append(pop_dict["evolution"])
                elif population_set:
                    se_opt_list.append(se_opt)
        if population_set:
            edict["single_evolution"] = se_opt_list
        return edict

    def _integrate_subpop(self, iso: Isochrone, pop: SinglePop, q: str) -> np.float64:
        """
        Integrate a given quantity over a single subpopulation given an isochrone
        """
        return pop.Nstar * trapz(iso.qs[q] * pop.imf.pdf(iso.m0), iso.m0.value)

    def nsn(self, t: Quantity["time"]) -> int:
        """
        Return the number of supernovae that have gone off by time t
        """
        scalar = np.isscalar(t.value)
        if scalar:
            t = np.array([t.value]) * t.unit
        NSN = np.zeros_like(t.value)
        for se, pop in zip(self.evol.ses, self.form.subpops):
            tsel = t - pop.tform > 0
            Mmax = se.mmax(t[tsel] - pop.tform)
            if pop.discrete:
                ms = pop.masses.value
                N_exp = [len(np.where((ms >= 8) & (ms >= m))[0]) for m in Mmax.value]
                NSN[tsel] += np.array(N_exp)
            else:
                fexp_8 = 1 - pop.imf.cdf(8 * u.Msun)
                fexp = 1 - pop.imf.cdf(Mmax)
                fexp = fexp * (fexp < fexp_8) + fexp_8 * (fexp >= fexp_8)
                NSN[tsel] += fexp * pop.Nstar
        if scalar:
            return NSN[0]
        else:
            return NSN

    def ndotsn(self, t: Quantity["time"]) -> int:
        """
        Return: the rate of supernovae at time t, the derivative of nsn in Myr^-1
                This is only really defined for a continuous populations: it is a series
                of delta functions for a discrete popultion. We still provide an answer
                for a discrete populations by treating it as a continuous population.
        """
        scalar = np.isscalar(t.value)
        if scalar:
            t = np.array([t.value]) * t.unit
        NSN_dot = np.zeros_like(t.value) / u.Myr
        for se, pop in zip(self.evol.ses, self.form.subpops):
            tsel = t - pop.tform > 0
            Mmax = se.mmax(t[tsel] - pop.tform)
            Mmaxdot = se.mmaxdot(t[tsel] - pop.tform)
            NSN_dot[tsel] += (
                -pop.imf.pdf(Mmax) / u.Msun * Mmaxdot * (Mmax.value > 8) * pop.Nstar
            )
        if scalar:
            return NSN_dot[0]
        else:
            return NSN_dot

    def lbol(self, t: Quantity["time"]) -> Quantity["power"]:
        """
        Returns the bolometric luminosity of the population at time t
        """
        if np.isscalar(t.value):
            lbol_tot = 0 * u.Lsun
        else:
            lbol_tot = np.zeros_like(t.value) * u.Lsun

        for se, pop in zip(self.evol.ses, self.form.subpops):
            if pop.discrete:
                if np.isscalar(t.value):
                    lbol_tot += np.sum(self.lbol_iso(t, se, pop))
                else:
                    lbol_tot += (
                        np.array([np.sum(self.lbol_iso(ti, se, pop)).value for ti in t])
                        * u.Lsun
                    )
            else:
                if np.isscalar(t.value):
                    if pop.tform < t:
                        iso = se.construct_isochrone(t-pop.tform)
                        iso.qs["L_bol"] = iso.lbol
                        lbol_tot += self._integrate_subpop(iso, pop, "L_bol")
                else:
                    res = []
                    for ti in t:
                        if pop.tform < ti:
                            iso = se.construct_isochrone(ti - pop.tform)
                            iso.qs["L_bol"] = iso.lbol
                            res.append(self._integrate_subpop(iso, pop, "L_bol").value)
                        else:
                            res.append(0.0)
                    lbol_tot += np.array(res) * u.Lsun
        return lbol_tot

    def teff(self, t: Quantity["time"]) -> Quantity["temperature"]:
        """
        Returns the bolometric luminosity weighted
        effective temperature of the population at time t
        """
        if np.isscalar(t.value):
            teff_weight_tot = 0 * u.K * u.Lsun
        else:
            teff_weight_tot = np.zeros_like(t.value) * u.K * u.Lsun

        for se, pop in zip(self.evol.ses, self.form.subpops):
            if pop.discrete:
                if np.isscalar(t.value):
                    teffs = self.teff_iso(t, se, pop)
                    lbols = self.lbol_iso(t, se, pop)
                    teff_weight_tot += np.sum(teffs * lbols)
                else:
                    teff_arr = []
                    for ti in t:
                        teffs = self.teff_iso(ti, se, pop)
                        lbols = self.lbol_iso(ti, se, pop)
                        teff_arr.append((np.sum(teffs * lbols)).value)
                    teff_weight_tot += np.array(teff_arr) * u.K * u.Lsun
            else:
                if np.isscalar(t.value):
                    if pop.tform < t:
                        iso = se.construct_isochrone(t-pop.tform)
                        iso.qs["L_bol*Teff"] = iso.lbol.value * iso.teff.value
                        teff_weight_tot += (
                            self._integrate_subpop(iso, pop, "L_bol*Teff") * u.K * u.Lsun
                        )
                else:
                    res = []
                    for ti in t:
                        if pop.tform < ti:
                            iso = se.construct_isochrone(ti-pop.tform)
                            iso.qs["L_bol*Teff"] = iso.lbol.value * iso.teff.value
                            res.append(self._integrate_subpop(iso, pop, "L_bol*Teff"))
                        else:
                            res.append(0.0)
                    teff_weight_tot += np.array(res) * u.K * u.Lsun
        lbol = self.lbol(t)
        return (teff_weight_tot / lbol).to(u.K)

    def lbol_iso(
        self, t: Quantity["time"], se: AbstractIsochrone, pop: SinglePop
    ) -> Quantity["power"]:
        """
        Returns the bolometric luminosity of each star in the population at time t
        """
        if pop.tform < t:
            Lbols = se.lbol(pop.masses, t - pop.tform)
            valid_mask = np.logical_not(Lbols.mask)
            return u.Quantity(Lbols[valid_mask].data, unit=Lbols.unit)
        else:
            return np.zeros_like(pop.masses.value) * u.Lsun

    def teff_iso(
        self, t: Quantity["time"], se: AbstractIsochrone, pop: SinglePop
    ) -> Quantity["temperature"]:
        """
        Returns the effective temperature of each star in the population at time t
        """
        if pop.tform < t:
            Teffs = se.teff(pop.masses, t - pop.tform)
            valid_mask = np.logical_not(Teffs.mask)
            return u.Quantity(Teffs[valid_mask].data, unit=Teffs.unit)
        else:
            return np.zeros_like(pop.masses.value) * u.K

    @property
    def discrete_masses(self) -> Quantity["mass"]:
        """
        Return the masses of all stars in the population as a 1D array
        If the population is not discrete, mass from these populations is not included
        """
        masses = []
        for pop in self.form.subpops:
            if pop.discrete:
                masses.append(pop.masses.to(u.Msun).value)
        return np.concatenate(masses) * u.Msun

    @property
    def Mtot(self) -> Quantity["mass"]:
        """
        Return the total mass of the population
        """
        return self.form.Mtot
