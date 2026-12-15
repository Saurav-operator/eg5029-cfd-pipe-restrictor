"""Core pipe-flow hydraulics: Reynolds number, flow regime, friction factor and head loss.

All functions use SI units (m, s, kg, Pa, K). The friction factor returned is
the Darcy-Weisbach factor f, so head loss is h_f = f (L/D) V^2 / (2g).
"""

from __future__ import annotations

import math

G = 9.81  # gravitational acceleration, m/s^2

# Conventional transition band for pipe flow.
RE_LAMINAR_MAX = 2300.0
RE_TURBULENT_MIN = 4000.0


def reynolds_number(velocity: float, diameter: float, density: float, viscosity: float) -> float:
    """Reynolds number Re = rho * V * D / mu."""
    _require_positive(velocity=velocity, diameter=diameter, density=density, viscosity=viscosity)
    return density * velocity * diameter / viscosity


def reynolds_number_from_mass_flow(
    mass_flow: float, diameter: float, viscosity: float
) -> float:
    """Reynolds number from mass flow rate, Re = 4 * mdot / (pi * D * mu)."""
    _require_positive(mass_flow=mass_flow, diameter=diameter, viscosity=viscosity)
    return 4.0 * mass_flow / (math.pi * diameter * viscosity)


def flow_regime(reynolds: float) -> str:
    """Classify the flow as laminar, transitional or turbulent."""
    if reynolds < 0:
        raise ValueError("Reynolds number must be non-negative.")
    if reynolds < RE_LAMINAR_MAX:
        return "laminar"
    if reynolds < RE_TURBULENT_MIN:
        return "transitional"
    return "turbulent"


def friction_factor_colebrook(
    reynolds: float,
    relative_roughness: float = 0.0,
    tolerance: float = 1e-10,
    max_iterations: int = 100,
) -> float:
    """Darcy friction factor from the Colebrook-White equation.

    1 / sqrt(f) = -2 log10( eps/(3.7 D) + 2.51 / (Re sqrt(f)) )

    Solved by fixed-point iteration on 1/sqrt(f), which converges for the
    Reynolds numbers of engineering interest. Laminar flow falls back to
    f = 64/Re.
    """
    _require_positive(reynolds=reynolds)
    if relative_roughness < 0:
        raise ValueError("Relative roughness must be non-negative.")

    if reynolds < RE_LAMINAR_MAX:
        return 64.0 / reynolds

    # Fully turbulent (rough-pipe) limit used as the starting guess.
    argument = relative_roughness / 3.7
    x = -2.0 * math.log10(argument) if argument > 0 else 8.0  # x = 1/sqrt(f)

    for _ in range(max_iterations):
        f = 1.0 / (x * x)
        x_new = -2.0 * math.log10(argument + 2.51 / (reynolds * math.sqrt(f)))
        if abs(x_new - x) < tolerance:
            return 1.0 / (x_new * x_new)
        x = x_new

    raise RuntimeError("Colebrook iteration did not converge.")


def friction_factor(reynolds: float, relative_roughness: float = 0.0) -> float:
    """Alias kept for readability: Darcy friction factor with automatic regime handling."""
    return friction_factor_colebrook(reynolds, relative_roughness)


def darcy_head_loss(friction_factor_value: float, length: float, diameter: float, velocity: float) -> float:
    """Darcy-Weisbach head loss h_f = f (L/D) V^2 / (2g), in metres."""
    _require_positive(length=length, diameter=diameter, velocity=velocity)
    if friction_factor_value < 0:
        raise ValueError("Friction factor must be non-negative.")
    return friction_factor_value * (length / diameter) * velocity**2 / (2.0 * G)


def darcy_pressure_drop(
    friction_factor_value: float, length: float, diameter: float, velocity: float, density: float
) -> float:
    """Darcy-Weisbach pressure drop dP = f (L/D) (rho V^2 / 2), in Pa."""
    return darcy_head_loss(friction_factor_value, length, diameter, velocity) * density * G


def minor_loss_pressure_drop(loss_coefficient: float, velocity: float, density: float) -> float:
    """Pressure drop through a fitting dP = K (rho V^2 / 2), in Pa."""
    if loss_coefficient < 0:
        raise ValueError("Loss coefficient must be non-negative.")
    return loss_coefficient * 0.5 * density * velocity**2


def contraction_loss_coefficient(area_small: float, area_large: float) -> float:
    """Sudden contraction loss coefficient referenced to the small-bore velocity.

    K_c = 0.5 (1 - A2/A1), the standard sharp-edged value (White, 2016).
    """
    _require_positive(area_small=area_small, area_large=area_large)
    if area_small > area_large:
        raise ValueError("Small-bore area cannot exceed large-bore area.")
    return 0.5 * (1.0 - area_small / area_large)


def expansion_loss_coefficient(area_small: float, area_large: float) -> float:
    """Sudden expansion loss coefficient, K_e = (1 - A2/A1)^2 (Borda-Carnot)."""
    _require_positive(area_small=area_small, area_large=area_large)
    if area_small > area_large:
        raise ValueError("Small-bore area cannot exceed large-bore area.")
    return (1.0 - area_small / area_large) ** 2


def mass_flow_rate(density: float, area: float, velocity: float) -> float:
    """Mass flow rate mdot = rho A V, in kg/s."""
    _require_positive(density=density, area=area, velocity=velocity)
    return density * area * velocity


def velocity_from_mass_flow(mass_flow: float, density: float, area: float) -> float:
    """Mean velocity V = mdot / (rho A), in m/s."""
    _require_positive(mass_flow=mass_flow, density=density, area=area)
    return mass_flow / (density * area)


def area_from_diameter(diameter: float) -> float:
    """Cross-sectional area of a circular bore, in m^2."""
    _require_positive(diameter=diameter)
    return math.pi * diameter**2 / 4.0


def _require_positive(**quantities: float) -> None:
    for name, value in quantities.items():
        if value <= 0:
            raise ValueError(f"{name} must be positive, got {value!r}.")
