#!/usr/bin/env python3
"""Testes de calibração do laboratório de geodésicas."""
from __future__ import annotations

import unittest

import numpy as np

import geodesicas as g
import kerr


class TestCalibracao(unittest.TestCase):
    def test_isco(self):
        self.assertAlmostEqual(g.isco_radius(), 6.0, places=12)
        self.assertAlmostEqual(g.isco_angular_momentum(), np.sqrt(12.0), places=12)

    def test_photon_sphere(self):
        self.assertAlmostEqual(g.photon_sphere_radius(), 3.0, places=12)

    def test_shadow(self):
        self.assertAlmostEqual(g.shadow_impact_parameter(), 3.0 * np.sqrt(3.0), places=12)

    def test_derivada_isco(self):
        L = g.isco_angular_momentum()
        r = 6.0
        eps = 1e-6
        d = (g.V_timelike(r + eps, L) - g.V_timelike(r - eps, L)) / (2 * eps)
        self.assertLess(abs(d), 1e-6)

    def test_derivada_foton(self):
        L = 4.0
        r = 3.0
        eps = 1e-6
        d = (g.V_null(r + eps, L) - g.V_null(r - eps, L)) / (2 * eps)
        self.assertLess(abs(d), 1e-6)

    def test_precessao_fraca(self):
        rp, L = 50.0, 8.0
        ra = g.outer_turning_point(rp, L)
        num = g.precession_numeric(L, rp, 20.0 * np.pi)
        weak = g.precession_weak(rp, ra)
        self.assertLess(abs(num - weak) / abs(weak), 0.10)

    def test_captura_e_fuga(self):
        self.assertEqual(g.null_outcome(5.0), "capturado")
        self.assertEqual(g.null_outcome(6.0), "escapa")


class TestKerr(unittest.TestCase):
    def test_limite_schwarzschild(self):
        self.assertAlmostEqual(kerr.horizon(0.0), 2.0, places=12)
        self.assertAlmostEqual(kerr.isco(0.0), 6.0, places=12)
        self.assertAlmostEqual(kerr.photon_radius(0.0), 3.0, places=12)
        self.assertAlmostEqual(kerr.omega_horizon(0.0), 0.0, places=12)

    def test_extremal(self):
        self.assertAlmostEqual(kerr.horizon(1.0), 1.0, places=12)
        self.assertAlmostEqual(kerr.isco(1.0), 1.0, places=10)
        self.assertAlmostEqual(kerr.isco(-1.0), 9.0, places=10)
        self.assertAlmostEqual(kerr.photon_radius(1.0, True), 1.0, places=10)
        self.assertAlmostEqual(kerr.photon_radius(1.0, False), 4.0, places=10)

    def test_isco_a09(self):
        self.assertAlmostEqual(kerr.isco(0.9), 2.320883, places=5)
        self.assertAlmostEqual(kerr.isco(-0.9), 8.717352, places=5)
        self.assertGreater(kerr.omega_horizon(0.9), 0.0)

    def test_sombra_schwarzschild(self):
        alpha, beta = kerr.kerr_shadow(0.0)
        raio = np.sqrt(alpha**2 + beta**2)
        self.assertAlmostEqual(float(np.max(raio)), 3.0 * np.sqrt(3.0), places=5)

    def test_sombra_kerr_assimetrica(self):
        alpha, beta = kerr.kerr_shadow(0.9)
        self.assertGreater(float(np.max(alpha)), 6.0)
        self.assertLess(float(np.min(alpha)), -2.0)
        self.assertGreater(float(np.max(beta)), 5.0)


if __name__ == "__main__":
    unittest.main()
