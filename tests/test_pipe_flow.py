"""Tests pinned to the numbers in the EG5029 coursework hand calculation (Appendix A)."""

import math
import unittest

from pipe_flow import (
    area_from_diameter,
    contraction_loss_coefficient,
    darcy_pressure_drop,
    expansion_loss_coefficient,
    flow_regime,
    friction_factor_colebrook,
    reynolds_number,
    reynolds_number_from_mass_flow,
    restrictor_pipe,
    velocity_from_mass_flow,
)

# Water at 80 degC, Cengel and Cimbala (2018), as used in the report.
RHO = 971.8
MU = 0.355e-3
ROUGHNESS = 45e-6


class TestReynolds(unittest.TestCase):
    def test_matches_report_inlet_velocity(self):
        area = area_from_diameter(0.080)
        velocity = velocity_from_mass_flow(26.0401, RHO, area)
        self.assertAlmostEqual(velocity, 5.33, places=2)
        # The report quotes 5.353 m/s from the CFD density (968 kg/m3); back-calculating
        # the density that value implies must land within 0.4% of the tables.
        implied_density = 26.0401 / (area * 5.353)
        self.assertLess(abs(implied_density - RHO) / RHO, 0.005)  # about 0.4%

    def test_mass_flow_form_matches_velocity_form(self):
        re_velocity = reynolds_number(9.48, 0.060, RHO, MU)
        re_mass = reynolds_number_from_mass_flow(26.0401, 0.060, MU)
        self.assertAlmostEqual(re_velocity / re_mass, 1.0, places=2)

    def test_report_reynolds_numbers(self):
        area_small = area_from_diameter(0.060)
        area_large = area_from_diameter(0.080)
        v2 = velocity_from_mass_flow(26.0401, RHO, area_small)
        v1 = velocity_from_mass_flow(26.0401, RHO, area_large)
        self.assertAlmostEqual(reynolds_number(v1, 0.080, RHO, MU) / 1.17e6, 1.0, places=2)
        self.assertAlmostEqual(reynolds_number(v2, 0.060, RHO, MU) / 1.56e6, 1.0, places=2)


class TestFlowRegime(unittest.TestCase):
    def test_bands(self):
        self.assertEqual(flow_regime(1500), "laminar")
        self.assertEqual(flow_regime(2300), "transitional")
        self.assertEqual(flow_regime(3900), "transitional")
        self.assertEqual(flow_regime(4000), "turbulent")
        self.assertEqual(flow_regime(1.56e6), "turbulent")


class TestFrictionFactor(unittest.TestCase):
    def test_laminar_poiseuille(self):
        self.assertAlmostEqual(friction_factor_colebrook(1000, 0.0), 0.064, places=6)

    def test_report_colebrook_factors(self):
        f1 = friction_factor_colebrook(1.469e6, ROUGHNESS / 0.080)
        f2 = friction_factor_colebrook(1.959e6, ROUGHNESS / 0.060)
        self.assertAlmostEqual(f1, 0.0175, places=4)
        self.assertAlmostEqual(f2, 0.0185, places=4)

    def test_colebrook_residual(self):
        re, eps_d = 1.959e6, ROUGHNESS / 0.060
        f = friction_factor_colebrook(re, eps_d)
        lhs = 1.0 / math.sqrt(f)
        rhs = -2.0 * math.log10(eps_d / 3.7 + 2.51 / (re * math.sqrt(f)))
        self.assertAlmostEqual(lhs, rhs, places=9)

    def test_rough_pipe_limit(self):
        # Very high Re tends to the fully rough value 1/sqrt(f) = -2 log10(eps/3.7D).
        eps_d = 1e-3
        f = friction_factor_colebrook(1e9, eps_d)
        expected = (-2.0 * math.log10(eps_d / 3.7)) ** -2
        self.assertAlmostEqual(f, expected, places=6)


class TestLossCoefficients(unittest.TestCase):
    def test_report_minor_losses(self):
        area_small = area_from_diameter(0.060)
        area_large = area_from_diameter(0.080)
        self.assertAlmostEqual(contraction_loss_coefficient(area_small, area_large), 0.219, places=3)
        self.assertAlmostEqual(expansion_loss_coefficient(area_small, area_large), 0.191, places=3)


class TestRestrictorCase(unittest.TestCase):
    def setUp(self):
        self.result = restrictor_pipe()

    def test_restrictor_velocity(self):
        self.assertAlmostEqual(self.result.reference_velocity, 11.93, places=2)

    def test_mass_flow(self):
        self.assertAlmostEqual(self.result.mass_flow, 32.77, places=1)

    def test_total_loss_coefficient(self):
        self.assertAlmostEqual(self.result.total_loss_coefficient, 0.579, places=3)

    def test_pressure_drop_is_satisfied(self):
        self.assertAlmostEqual(self.result.pressure_drop, 40_000, delta=1)

    def test_friction_terms_match_report(self):
        # Report step 6: 0.076 for the two 80 mm sections, 0.093 for the restrictor.
        coefficients = {loss.name: loss.loss_coefficient for loss in self.result.losses}
        large_bore = coefficients["inlet pipe"] + coefficients["outlet pipe"]
        self.assertAlmostEqual(large_bore, 0.076, places=3)
        self.assertAlmostEqual(coefficients["restrictor"], 0.093, places=3)

    def test_implied_loss_coefficient_at_cfd_flow(self):
        # 40 kPa over the CFD flow implies K = 0.917 (report step 10).
        v2 = velocity_from_mass_flow(26.0401, RHO, area_from_diameter(0.060))
        implied = 40_000 / (0.5 * RHO * v2**2)
        self.assertAlmostEqual(implied, 0.917, places=3)

    def test_head_loss_scales_with_velocity_squared(self):
        dp = darcy_pressure_drop(0.0185, 0.3, 0.060, 9.48, RHO)
        self.assertAlmostEqual(dp / 1000, 4.05, places=1)


if __name__ == "__main__":
    unittest.main()
