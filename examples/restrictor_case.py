"""Reproduce the hand calculation of the EG5029 coursework and compare it with the CFD result.

Run from the repository root:

    python -m examples.restrictor_case

The CFD values quoted below are the converged SOLIDWORKS Flow Simulation results
reported in docs/cfd-report-EG5029-CW2.pdf (mass flow 26.0401 kg/s, restrictor
velocity 9.48 m/s, 39.16 kPa at the end of the restrictor).
"""

from pipe_flow import (
    area_from_diameter,
    contraction_loss_coefficient,
    friction_factor_colebrook,
    reynolds_number,
    restrictor_pipe,
    velocity_from_mass_flow,
)

RHO = 971.8  # kg/m3, water at 80 degC (Cengel and Cimbala, 2018)
MU = 0.355e-3  # Pa s
ROUGHNESS = 45e-6  # m
PRESSURE_DROP = 40e3  # Pa, 100 kPa inlet to 60 kPa outlet

CFD_MASS_FLOW = 26.0401  # kg/s
CFD_EXIT_PRESSURE = 39_164.0  # Pa, surface average at x = 600 mm


def print_theory() -> float:
    result = restrictor_pipe(density=RHO, viscosity=MU, roughness=ROUGHNESS, pressure_drop=PRESSURE_DROP)

    print("Pipe-flow theory (iteration on the restrictor velocity)")
    print(f"  Restrictor velocity V2 : {result.reference_velocity:8.2f} m/s")
    print(f"  Mass flow rate         : {result.mass_flow:8.2f} kg/s")
    print(f"  Total loss coefficient : {result.total_loss_coefficient:8.3f}  (ref. 0.5 rho V2^2)")
    print()
    print(f"  {'Loss':<14}{'Kind':<10}{'V (m/s)':>9}{'Re':>11}{'f':>8}{'dP (Pa)':>10}{'K':>8}")
    for loss in result.losses:
        re_text = f"{loss.reynolds:.2e}" if loss.reynolds else "-"
        f_text = f"{loss.friction_factor:.4f}" if loss.friction_factor else "-"
        print(
            f"  {loss.name:<14}{loss.kind:<10}{loss.velocity:9.2f}{re_text:>11}"
            f"{f_text:>8}{loss.pressure_drop:10.0f}{loss.loss_coefficient:8.3f}"
        )
    print()
    return result.mass_flow


def print_cfd() -> tuple[float, float, float, float]:
    area_large = area_from_diameter(0.080)
    area_small = area_from_diameter(0.060)
    v1 = velocity_from_mass_flow(CFD_MASS_FLOW, RHO, area_large)
    v2 = velocity_from_mass_flow(CFD_MASS_FLOW, RHO, area_small)
    re1 = reynolds_number(v1, 0.080, RHO, MU)
    re2 = reynolds_number(v2, 0.060, RHO, MU)
    implied_k = PRESSURE_DROP / (0.5 * RHO * v2**2)

    print("CFD result at the converged flow rate")
    print(f"  Inlet velocity V1      : {v1:8.2f} m/s")
    print(f"  Restrictor velocity V2 : {v2:8.2f} m/s")
    print(f"  Re in 80 mm sections   : {re1:8.2e}")
    print(f"  Re in 60 mm restrictor : {re2:8.2e}")
    print(f"  Loss coefficient implied by 40 kPa : {implied_k:5.3f}")
    print()
    return v1, v2, re1, re2


def print_pressure_budget(v1: float, v2: float, re1: float, re2: float) -> None:
    q1 = 0.5 * RHO * v1**2
    q2 = 0.5 * RHO * v2**2
    f1 = friction_factor_colebrook(re1, ROUGHNESS / 0.080)
    f2 = friction_factor_colebrook(re2, ROUGHNESS / 0.060)

    friction_in = f1 * 0.3 / 0.080 * q1
    acceleration = q2 - q1
    friction_restrictor = f2 * 0.3 / 0.060 * q2
    contraction = 100_000.0 - CFD_EXIT_PRESSURE - friction_in - acceleration - friction_restrictor
    recovery = RHO * v1 * (v2 - v1)
    friction_out = f1 * 0.8 / 0.080 * q1
    kc_ideal = contraction_loss_coefficient(area_from_diameter(0.060), area_from_diameter(0.080))

    rows = [
        ("Inlet lid (boundary condition)", None, 100_000.0),
        ("Friction, 0.3 m of 80 mm pipe", -friction_in, None),
        ("Acceleration, 0.5 rho (V2^2 - V1^2)", -acceleration, None),
        ("Friction, 0.3 m of 60 mm restrictor", -friction_restrictor, None),
        ("Contraction loss (from the CFD exit value)", -contraction, None),
        ("Momentum recovery in the expansion", recovery, None),
        ("Friction, 0.8 m of 80 mm pipe", -friction_out, None),
    ]

    print("Pressure budget along the pipe at the CFD flow rate")
    pressure = 100_000.0
    print(f"  {'Location / effect':<42}{'Change (Pa)':>12}{'Pressure (Pa)':>15}")
    for name, change, fixed in rows:
        if fixed is None:
            pressure += change
            change_text = f"{change:+.0f}"
        else:
            pressure = fixed
            change_text = "-"
        print(f"  {name:<42}{change_text:>12}{pressure:>15.0f}")

    print()
    print(f"  Apparent contraction loss coefficient : {contraction / q2:.2f}"
          f"  (ideal sharp-edged value {kc_ideal:.2f})")
    print(f"  Outlet pressure predicted from the budget: {pressure / 1000:.1f} kPa"
          f"  (60.0 kPa imposed)")


def main() -> None:
    theory_mass_flow = print_theory()
    v1, v2, re1, re2 = print_cfd()
    print(f"  Mass flow shortfall    : {100 * (1 - CFD_MASS_FLOW / theory_mass_flow):5.1f} % below theory")
    print()
    print_pressure_budget(v1, v2, re1, re2)


if __name__ == "__main__":
    main()
