"""Series pipe networks with changes of bore: solve the flow driven by a pressure difference.

The motivating case is the restrictor pipe of the EG5029 coursework: an 80 mm
bore, a 300 mm long 60 mm restrictor and a return to 80 mm, driven by 40 kPa.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from .core import (
    darcy_head_loss,
    expansion_loss_coefficient,
    contraction_loss_coefficient,
    friction_factor_colebrook,
    mass_flow_rate,
    reynolds_number,
    area_from_diameter,
)


@dataclass(frozen=True)
class Section:
    """A constant-bore length of pipe."""

    name: str
    length: float
    diameter: float
    roughness: float = 0.0  # absolute wall roughness, m

    @property
    def area(self) -> float:
        return area_from_diameter(self.diameter)

    @property
    def relative_roughness(self) -> float:
        return self.roughness / self.diameter


@dataclass(frozen=True)
class MinorLoss:
    """A local loss K referenced to the mean velocity in a named section."""

    name: str
    coefficient: float
    section: str


@dataclass(frozen=True)
class LossResult:
    name: str
    kind: str  # "friction" or "minor"
    velocity: float
    reynolds: float | None
    friction_factor: float | None
    head_loss: float
    pressure_drop: float
    loss_coefficient: float  # referenced to the reference-section velocity


@dataclass(frozen=True)
class SeriesFlowResult:
    reference_section: str
    reference_velocity: float
    mass_flow: float
    total_loss_coefficient: float
    pressure_drop: float
    losses: tuple[LossResult, ...]


def solve_series_pipe(
    sections: list[Section],
    pressure_drop: float,
    density: float,
    viscosity: float,
    minor_losses: list[MinorLoss] | None = None,
    reference_section: int = -1,
    tolerance: float = 1e-10,
) -> SeriesFlowResult:
    """Find the steady flow rate through a series of sections for a given pressure drop.

    The pressure drop is the sum of Darcy-Weisbach friction in every section plus
    any minor losses, with velocities linked by continuity. Because every term
    scales with the square of the reference velocity, the solve is a one
    dimensional root find (bisection) on that velocity, recomputing Reynolds
    number and the Colebrook friction factor at each trial.
    """
    if not sections:
        raise ValueError("At least one section is required.")
    if pressure_drop <= 0:
        raise ValueError("Pressure drop must be positive.")

    sections = list(sections)
    minor_losses = list(minor_losses or [])
    reference = sections[reference_section]

    def evaluate(reference_velocity: float) -> tuple[float, list[LossResult]]:
        losses: list[LossResult] = []
        total = 0.0
        velocities = {}
        for section in sections:
            velocity = reference_velocity * reference.area / section.area
            velocities[section.name] = velocity
            re = reynolds_number(velocity, section.diameter, density, viscosity)
            f = friction_factor_colebrook(re, section.relative_roughness)
            dp = f * (section.length / section.diameter) * 0.5 * density * velocity**2
            coefficient = dp / (0.5 * density * reference_velocity**2)
            losses.append(
                LossResult(
                    name=section.name,
                    kind="friction",
                    velocity=velocity,
                    reynolds=re,
                    friction_factor=f,
                    head_loss=darcy_head_loss(f, section.length, section.diameter, velocity),
                    pressure_drop=dp,
                    loss_coefficient=coefficient,
                )
            )
            total += dp
        for minor in minor_losses:
            if minor.section not in velocities:
                raise ValueError(f"Minor loss {minor.name!r} refers to unknown section {minor.section!r}.")
            velocity = velocities[minor.section]
            dp = minor.coefficient * 0.5 * density * velocity**2
            losses.append(
                LossResult(
                    name=minor.name,
                    kind="minor",
                    velocity=velocity,
                    reynolds=None,
                    friction_factor=None,
                    head_loss=dp / (density * 9.81),
                    pressure_drop=dp,
                    loss_coefficient=dp / (0.5 * density * reference_velocity**2),
                )
            )
            total += dp
        return total, losses

    low, high = 1e-6, 1.0
    while evaluate(high)[0] < pressure_drop:
        high *= 2.0
        if high > 1e4:
            raise RuntimeError("No solution found below 10 km/s; check the inputs.")

    for _ in range(200):
        mid = 0.5 * (low + high)
        total, _ = evaluate(mid)
        if abs(total - pressure_drop) < tolerance * pressure_drop:
            break
        if total < pressure_drop:
            low = mid
        else:
            high = mid

    velocity = 0.5 * (low + high)
    total, losses = evaluate(velocity)
    return SeriesFlowResult(
        reference_section=reference.name,
        reference_velocity=velocity,
        mass_flow=mass_flow_rate(density, reference.area, velocity),
        total_loss_coefficient=sum(loss.loss_coefficient for loss in losses),
        pressure_drop=total,
        losses=tuple(losses),
    )


def restrictor_pipe(
    bore_large: float = 0.080,
    bore_small: float = 0.060,
    inlet_length: float = 0.300,
    restrictor_length: float = 0.300,
    outlet_length: float = 0.800,
    roughness: float = 45e-6,
    density: float = 971.8,
    viscosity: float = 0.355e-3,
    pressure_drop: float = 40e3,
) -> SeriesFlowResult:
    """The coursework geometry: large bore, short restrictor, large bore.

    Defaults are water at 80 degC (Cengel and Cimbala, 2018) in a steel pipe.
    """
    sections = [
        Section("inlet pipe", inlet_length, bore_large, roughness),
        Section("restrictor", restrictor_length, bore_small, roughness),
        Section("outlet pipe", outlet_length, bore_large, roughness),
    ]
    small_area = sections[1].area
    large_area = sections[0].area
    minor_losses = [
        MinorLoss("contraction", contraction_loss_coefficient(small_area, large_area), "restrictor"),
        MinorLoss("expansion", expansion_loss_coefficient(small_area, large_area), "restrictor"),
    ]
    return solve_series_pipe(
        sections,
        pressure_drop=pressure_drop,
        density=density,
        viscosity=viscosity,
        minor_losses=minor_losses,
        reference_section=1,
    )
