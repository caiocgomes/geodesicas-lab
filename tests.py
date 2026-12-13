#!/usr/bin/env python3
"""Testes de calibração do laboratório de geodésicas."""
from __future__ import annotations

import unittest

import numpy as np

import geodesicas as g
import kerr
import kerr_geodesics as kg
import mapa_fases as mp
import mapa_fases_q as mq
import separatriz as sp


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


class TestKerrGeodesica(unittest.TestCase):
    def test_normalizacao(self):
        y = kg.initial_state_velocity(0.9, 0.95, 2.0, 10.0, np.pi / 3)
        norm = y[4:] @ kg.kerr_metric(y[:4], 0.9) @ y[4:]
        self.assertAlmostEqual(float(norm), -1.0, places=8)

    def test_conservacao(self):
        _lam, y, _events = kg.integrate(lam_max=60.0)
        c0 = kg.constants_at(y[0], 0.9)
        c1 = kg.constants_at(y[-1], 0.9)
        self.assertLess(abs(c1["E"] - c0["E"]), 1e-7)
        self.assertLess(abs(c1["L"] - c0["L"]), 1e-7)
        self.assertLess(abs(c1["Q_theta"] - c0["Q_theta"]), 1e-7)

    def test_nao_planar(self):
        _lam, y, _events = kg.integrate(lam_max=120.0)
        self.assertGreater(float(np.max(y[:, 2]) - np.min(y[:, 2])), 0.5)
        self.assertGreater(float(np.min(y[:, 1])), 2.0)


class TestMapaFases(unittest.TestCase):
    """Calibração do mapa de fases contra as curvas analíticas e Kerr a=0."""

    def test_isco_schwarzschild_no_mapa(self):
        L_isco = np.sqrt(12.0)
        E_isco = np.sqrt(8.0 / 9.0)
        self.assertAlmostEqual(mp.curva_estavel_schwarzschild(L_isco), E_isco, places=12)
        self.assertAlmostEqual(mp.curva_instavel_schwarzschild(L_isco), E_isco, places=12)
        r_max, r_min = mp.extremos_schwarzschild(L_isco)
        self.assertAlmostEqual(r_max, 6.0, places=9)
        self.assertAlmostEqual(r_min, 6.0, places=9)
        self.assertAlmostEqual(mp.F_schwarzschild(6.0, E_isco, L_isco), 0.0, places=14)
        eps = 1e-5
        derivada = (
            mp.F_schwarzschild(6.0 + eps, E_isco, L_isco)
            - mp.F_schwarzschild(6.0 - eps, E_isco, L_isco)
        ) / (2.0 * eps)
        self.assertLess(abs(derivada), 1e-7)
        # A banda ligada começa logo acima da borda estável.
        for L in (3.5, 4.0, 6.0):
            borda = mp.curva_estavel_schwarzschild(L)
            topo = min(mp.curva_instavel_schwarzschild(L), 1.0)
            passo = min(1e-3, 0.25 * (topo - borda))
            acima, _ = mp.rotulo_schwarzschild(borda + passo, L)
            abaixo, _ = mp.rotulo_schwarzschild(borda - passo, L)
            self.assertEqual(acima, "ligada", msg=f"L={L}")
            self.assertEqual(abaixo, "capturada", msg=f"L={L}")

    def test_kerr_a0_concorda_schwarzschild(self):
        mapa_s = mp.mapa_fases(None, nE=101, nL=81)
        mapa_k = mp.mapa_fases(0.0, nE=101, nL=81)
        comp = mp.concordancia(mapa_s["indices"], mapa_k["indices"])
        self.assertGreater(comp["validos"], 0.5 * comp["total"])
        self.assertGreaterEqual(comp["taxa"], 0.99)
        self.assertGreaterEqual(comp["taxa_todos"], 0.99)

    def test_kerr_a09_isco_prograde_diferente(self):
        r_9, E_9, L_9 = mp.isco_kerr(0.9)
        self.assertAlmostEqual(r_9, kerr.isco(0.9), places=12)
        self.assertAlmostEqual(r_9, 2.320883, places=6)
        self.assertNotAlmostEqual(L_9, np.sqrt(12.0), places=3)
        self.assertNotAlmostEqual(E_9, np.sqrt(8.0 / 9.0), places=3)
        self.assertAlmostEqual(mp.kerr_R(r_9, E_9, L_9, 0.9), 0.0, places=6)
        eps = 1e-5
        derivada = (
            mp.kerr_R(r_9 + eps, E_9, L_9, 0.9) - mp.kerr_R(r_9 - eps, E_9, L_9, 0.9)
        ) / (2.0 * eps)
        self.assertLess(abs(derivada), 1e-5)
        # A rotação muda o mapa: este ponto é ligado em Kerr a=0.9 e capturado em Schwarzschild.
        self.assertEqual(mp.rotulo_kerr(0.88, 2.3, 0.9)[0], "ligada")
        self.assertEqual(mp.rotulo_schwarzschild(0.88, 2.3)[0], "capturada")

    def test_classificacao_pontos_conhecidos(self):
        casos = (
            (None, 0.90, 1.0, "capturada"),
            (None, 0.90, 5.0, "capturada"),
            (None, 0.98, 5.0, "ligada"),
            (None, 0.995, 8.0, "ligada"),
            (None, 1.00, 3.0, "capturada"),
            (None, 1.02, 5.0, "escapante"),
            (0.0, 0.98, 5.0, "ligada"),
            (0.0, 1.02, 5.0, "escapante"),
            (0.9, 1.02, 5.0, "escapante"),
            (0.9, 0.88, 2.3, "ligada"),
            (0.9, 0.85, 2.3, "capturada"),
        )
        for a, E, L, esperado in casos:
            if a is None:
                rotulo, _ = mp.rotulo_schwarzschild(E, L)
            else:
                rotulo, _ = mp.rotulo_kerr(E, L, a)
            self.assertEqual(rotulo, esperado, msg=f"a={a} E={E} L={L}")

    def test_classificador_sem_orbita(self):
        # Nenhuma região permitida: o classificador precisa devolver sem órbita.
        self.assertEqual(mp.classificar(lambda r: -1.0, [], 2.0), "sem órbita")
        # Uma região permitida que chega ao infinito, sem barreira: capturada.
        self.assertEqual(mp.classificar(lambda r: 1.0, [], 2.0), "capturada")

    def test_integracao_concorda_com_raizes(self):
        amostra = (
            (None, 0.98, 5.0),
            (None, 1.02, 5.0),
            (0.9, 0.90, 2.5),
            (0.9, 1.02, 5.0),
        )
        for a, E, L in amostra:
            destino, _info = mp.destino_integrado(E, L, a)
            if a is None:
                esperado, _ = mp.rotulo_schwarzschild(E, L)
            else:
                esperado, _ = mp.rotulo_kerr(E, L, a)
            self.assertEqual(destino, esperado, msg=f"a={a} E={E} L={L}")


class TestMapaFasesQ(unittest.TestCase):
    """Calibração da fatia não planar em (E, Q)."""

    def test_controle_na_zona_ligada(self):
        rotulo, info = mq.rotulo_q(mq.CONTROLE_E, mq.CONTROLE_L, mq.CONTROLE_Q, 0.9)
        self.assertEqual(rotulo, "ligada")
        raizes = info["raizes_R"]
        self.assertEqual(len(raizes), 3)
        for r, esperado in zip(raizes, mq.CONTROLE_RAIZES_R):
            self.assertAlmostEqual(r, esperado, places=5)
        theta = info["theta"]["raizes"]
        self.assertEqual(len(theta), 2)
        for t, esperado in zip(theta, mq.CONTROLE_RAIZES_THETA):
            self.assertAlmostEqual(t, esperado, places=5)
        self.assertIsNotNone(info["banda_horizonte"])
        self.assertAlmostEqual(info["banda_horizonte"][1], raizes[0], places=12)
        # Na fatia L = 2.0 o rótulo continua ligada.
        rotulo_grade, _ = mq.rotulo_q(mq.CONTROLE_E, 2.0, mq.CONTROLE_Q, 0.9)
        self.assertEqual(rotulo_grade, "ligada")

    def test_linha_q0_concorda_com_mapa_anterior(self):
        resultado = mq.validar_q0(0.9, 2.0, nE=401)
        self.assertEqual(resultado["iguais"], resultado["n"])
        self.assertEqual(resultado["divergentes"], [])
        for E in (0.85, 0.95, 1.0, 1.03):
            self.assertEqual(
                mq.rotulo_q(E, 2.0, 0.0, 0.9)[0], mp.rotulo_kerr(E, 2.0, 0.9)[0]
            )

    def test_degenerescencia_radial_a0(self):
        resultado = mq.validar_a0()
        self.assertLess(resultado["erro_relativo_max_R"], 1e-12)
        r1 = resultado["pares"][0]["raizes_R"]
        r2 = resultado["pares"][1]["raizes_R"]
        self.assertEqual(len(r1), len(r2))
        for x, y in zip(r1, r2):
            self.assertAlmostEqual(x, y, places=10)
        self.assertTrue(resultado["theta_difere"])
        self.assertAlmostEqual(resultado["pares"][0]["u_max"], 2.0 / 3.0, places=12)
        self.assertAlmostEqual(resultado["pares"][1]["u_max"], 0.25, places=12)

    def test_classificacao_q_pontos_conhecidos(self):
        casos = (
            (0.85, 8.0, "capturada"),
            (0.96, 6.0, "ligada"),
            (0.995, 18.0, "ligada"),
            (1.02, 8.0, "escapante"),
            (1.03, 12.0, "escapante"),
        )
        for E, Q, esperado in casos:
            self.assertEqual(mq.rotulo_q(E, 2.0, Q, 0.9)[0], esperado, msg=f"E={E} Q={Q}")

    def test_christoffel_vetorial_igual(self):
        self.assertLess(mq.conferir_christoffel(0.9), 1e-12)


class TestSeparatriz(unittest.TestCase):
    """Calibração da separatriz analítica no plano (E, Q)."""

    @classmethod
    def setUpClass(cls):
        cls.familia = sp.familia_esferica()
        cls.ramos = sp.ramo_principal(cls.familia)

    def test_residuos_R_e_Rp_na_curva(self):
        for r in (3.0, 5.0, 10.0, 10.8212666, 20.0):
            opcoes = [e for e in sp.energias_esfericas(r, 0.9, 2.0) if 0.0 < e < 1.2]
            self.assertTrue(opcoes, msg=f"sem raiz física em r={r}")
            E = min(opcoes)
            Q = sp.carter_Q(r, E, 0.9, 2.0)
            R, Rp, _Rpp = sp.residuos(r, E, Q, 0.9, 2.0)
            A = r * r + 0.81
            S = (2.0 - 0.9 * E) ** 2 + Q + r * r
            escala = (E * A - 0.9 * 2.0) ** 2 + abs(sp.delta(r, 0.9)) * S
            self.assertLess(abs(R) / escala, 1e-12, msg=f"R em r={r}")
            self.assertLess(abs(Rp) / escala, 1e-12, msg=f"R' em r={r}")

    def test_Rpp_analitico_contra_diferencas_finitas(self):
        for r in (4.0, 6.0, 10.0, 20.0):
            E = min(e for e in sp.energias_esfericas(r, 0.9, 2.0) if 0.0 < e < 1.2)
            Q = sp.carter_Q(r, E, 0.9, 2.0)
            _R, _Rp, Rpp = sp.residuos(r, E, Q, 0.9, 2.0)
            h = 1e-3 * r
            mais, _, _ = sp.residuos(r + h, E, Q, 0.9, 2.0)
            menos, _, _ = sp.residuos(r - h, E, Q, 0.9, 2.0)
            numerico = (mais - 2.0 * _R + menos) / (h * h)
            self.assertLess(abs(numerico - Rpp) / abs(Rpp), 1e-4, msg=f"r={r}")

    def test_limite_a0_contra_v_eff(self):
        resultado = sp.validar_schwarzschild(L=4.0)
        self.assertLess(resultado["erro_max"], 1e-12)
        self.assertEqual(resultado["n"], 400)
        # L = 4 tem máximo do potencial em r = 4 (E = 1) e mínimo em r = 12.
        self.assertAlmostEqual(resultado["instavel"]["E"], 1.0, places=12)
        self.assertAlmostEqual(resultado["estavel"]["E"], np.sqrt(25.0 / 27.0), places=12)
        self.assertAlmostEqual(resultado["instavel"]["Q"], 0.0, places=10)
        self.assertAlmostEqual(resultado["estavel"]["Q"], 0.0, places=10)

    def test_sinal_de_Rpp_no_limite_schwarzschild(self):
        # R é o quadrado da velocidade radial: máximo de R (R'' < 0) é estável.
        # Em Schwarzschild com L = 4, r = 12 é estável e r = 4 é instável.
        resultado = sp.validar_schwarzschild(L=4.0)
        self.assertAlmostEqual(resultado["estavel"]["Rpp"], -16.0, places=8)
        self.assertAlmostEqual(resultado["instavel"]["Rpp"], 16.0, places=8)
        self.assertEqual(sp.rotulo_ramo(resultado["estavel"]["Rpp"]), "estável")
        self.assertEqual(sp.rotulo_ramo(resultado["instavel"]["Rpp"]), "instável")

    def test_ponto_de_controle_ficou_acima_da_separatriz(self):
        controle = sp.validar_controle(self.familia)
        self.assertAlmostEqual(controle["E_separatriz"], 0.956902, places=6)
        self.assertAlmostEqual(controle["distancia_E"], 0.0002145, places=6)
        self.assertGreater(controle["distancia_E"], 0.0)
        self.assertLess(controle["distancia_E"], 0.0004)
        self.assertEqual(controle["rotulo_no_mapa"], "ligada")
        self.assertEqual(controle["rotulo_na_grade"], "ligada")
        # O ramo que faz a fronteira inferior da banda é o de R'' < 0.
        self.assertLess(controle["Rpp_separatriz"], 0.0)
        self.assertEqual(controle["ramo"], "estável")

    def test_apice_e_fold_da_familia(self):
        apice = sp.apice(self.familia)
        self.assertIsNotNone(apice)
        self.assertAlmostEqual(apice["Q"], 1.3391, places=3)
        self.assertAlmostEqual(apice["E"], 0.86742, places=4)
        self.assertAlmostEqual(apice["r"], 2.6107, places=3)
        _R, _Rp, Rpp = sp.residuos(
            apice["r"], apice["E"], apice["Q"], 0.9, 2.0
        )
        self.assertLess(abs(Rpp), 1e-9)
        # Abaixo do Q do ápice não existe banda ligada nesta fatia.
        self.assertEqual(mq.rotulo_q(0.87, 2.0, 1.0, 0.9)[0], "capturada")
        self.assertEqual(mq.rotulo_q(0.8865, 2.0, 2.0, 0.9)[0], "ligada")
        fold = sp.pontos_fold(0.9, 2.0)[-1]
        self.assertAlmostEqual(fold["r"], 2.2104, places=3)
        self.assertAlmostEqual(fold["E"], 1.024326, places=5)
        self.assertAlmostEqual(fold["Q"], 6.71707, places=4)

    def test_dois_ramos_limitam_a_banda_em_q2(self):
        E_estavel, r_estavel = sp.E_na_curva(2.0, "estável", self.familia)
        E_instavel, r_instavel = sp.E_na_curva(2.0, "instável", self.familia)
        self.assertAlmostEqual(E_estavel, 0.8846600, places=6)
        self.assertAlmostEqual(E_instavel, 0.8883543, places=6)
        self.assertLess(E_estavel, E_instavel)
        self.assertGreater(r_estavel, r_instavel)
        # A banda numérica fica entre os dois ramos.
        rotulo, _info = mq.rotulo_q(E_estavel - 0.0005, 2.0, 2.0, 0.9)
        self.assertEqual(rotulo, "capturada")
        rotulo, _info = mq.rotulo_q(0.5 * (E_estavel + E_instavel), 2.0, 2.0, 0.9)
        self.assertEqual(rotulo, "ligada")
        rotulo, _info = mq.rotulo_q(E_instavel + 0.0005, 2.0, 2.0, 0.9)
        self.assertEqual(rotulo, "capturada")

    def test_fronteira_numerica_concorda_com_a_curva(self):
        mapa = mq.mapa_q(0.9, 2.0, 201, 101)
        val = sp.validar_fronteira(mapa, self.familia)
        passo = val["resolucao_E"]
        self.assertAlmostEqual(passo, 0.00125, places=9)
        inferior = val["fronteira_inferior"]
        self.assertGreater(inferior["n"], 80)
        self.assertLess(inferior["max"], 0.75 * passo)
        self.assertLess(inferior["mediana"], 0.5 * passo)
        self.assertGreater(inferior["max"], 0.0)
        superior = val["fronteira_superior"]
        self.assertGreater(superior["n"], 10)
        self.assertLess(superior["max"], 0.75 * passo)


if __name__ == "__main__":
    unittest.main()
