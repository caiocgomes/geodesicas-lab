#!/usr/bin/env python3
"""Testes de calibração do laboratório de geodésicas."""
from __future__ import annotations

import unittest

import numpy as np

import geodesicas as g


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


if __name__ == "__main__":
    unittest.main()
