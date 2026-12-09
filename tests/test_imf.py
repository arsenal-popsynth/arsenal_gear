"""
test_imf
==========

This file contains unit tests for the Initial Mass Function (IMF) implementations.
"""

import astropy.units as u
import numpy as np
import pytest

from arsenal_gear.formation.dist_funcs.imf import (
    Chabrier,
    Kroupa1993,
    Kroupa2001,
    MillerScalo,
    Salpeter,
)


@pytest.mark.parametrize(
    "imf_class", [Salpeter, Kroupa1993, Kroupa2001, MillerScalo, Chabrier]
)
@pytest.mark.parametrize(
    "limits",
    [
        (0.1, 100) * u.Msun,  # mass_min, mass_max -- Standard range
    ],
)
class TestIMFs:
    """All tests in this class will run for every IMF and every limit combo"""

    def test_normalization(self, imf_class, limits):
        """Run normalization check on every IMF implementation"""
        min_mass, max_mass = limits
        imf = imf_class(min_mass=min_mass, max_mass=max_mass)

        m_vals = np.geomspace(imf.min_mass, imf.max_mass, 10000)
        pdf_vals = imf.pdf(m_vals)
        area = np.trapezoid(pdf_vals, m_vals)
        assert area == pytest.approx(1.0, abs=1e-3)

    def test_limits(self, imf_class, limits):
        """
        Ensure sampled masses are within specified limits
        for every IMF implementation
        """
        min_mass, max_mass = limits
        imf = imf_class(min_mass=min_mass, max_mass=max_mass)
        N = int(1e6)
        masses = imf.sample(N)

        assert masses.max() <= max_mass
        assert masses.min() >= min_mass

    def test_mean_mass(self, imf_class, limits):
        min_mass, max_mass = limits
        imf = imf_class(min_mass=min_mass, max_mass=max_mass)

        N = int(1e6)
        samples = imf.sample(N)

        assert u.isclose(samples.mean(), imf.mean(), rtol=2e-2)

    def test_count(self, imf_class, limits):
        min_mass, max_mass = limits
        imf = imf_class(min_mass=min_mass, max_mass=max_mass)
        N = int(1e3)
        masses = imf.sample(N)
        assert len(masses) == N

    def test_sample_mass(self, imf_class, limits):
        min_mass, max_mass = limits
        imf = imf_class(min_mass=min_mass, max_mass=max_mass)

        target_mtot = 1e5 * u.Msun
        masses = imf.sample_mass(target_mtot)
        actual_mtot = masses.sum()
        assert u.isclose(actual_mtot, target_mtot, rtol=0.1)
