# CFD Analysis of Flow Through a Pipe Restrictor

Steady CFD study of water flowing through a pipe with a short 60 mm restrictor, compared against a hand calculation of the same case. Coursework for **EG5029 Thermofluids Dynamics**, Year 2 Mechanical Engineering at the University of East London.

![Section view of the pipe geometry with boundary conditions](figures/pipe-geometry.jpg)

## Overview

The pipeline is 5 mm steel wall with an 80 mm bore for 300 mm, a 60 mm bore for 300 mm, then an 80 mm bore for 800 mm. Water at 80 °C is driven through it by a 40 kPa pressure difference — 100 kPa at the inlet lid, 60 kPa at the outlet — which produces a fully turbulent flow of about 26 kg/s.

The case was solved in SOLIDWORKS Flow Simulation 2025 as a steady, three-dimensional internal flow with the k–ε turbulence model and wall functions, on the automatic level-4 mesh specified by the brief. The same case was then calculated by hand from Darcy–Weisbach friction, Colebrook friction factors and standard minor-loss coefficients, so that the CFD result could be checked against pipe-flow theory.

The two agree on the physics and differ by 20% on the flow rate. That gap, and where it comes from, is the substance of the study. The full report is in [`docs/`](docs/cfd-report-EG5029-CW2.pdf), and the SOLIDWORKS part used to build the geometry is in [`cad/`](cad/).

## Results at a glance

| Quantity | Result |
| --- | --- |
| Solution convergence | 89 iterations; both goals inside criterion |
| Mass flow rate | 26.04 kg/s (inlet +26.0401, outlet −26.0401 kg/s) |
| Mean velocity, 80 mm sections | 5.35 m/s inlet, 5.39 m/s outlet |
| Mean velocity, 60 mm restrictor | 9.48 m/s (peak 12.8 m/s in the core) |
| Static pressure at restrictor exit | 39.16 kPa surface average (37.42–40.13 kPa) |
| Reynolds number | 1.17 × 10⁶ (80 mm), 1.56 × 10⁶ (60 mm) — fully turbulent |
| Recirculation behind the step | Peak reverse velocity 1.2 m/s |
| Mass flow vs theory | 20.5% below the 32.8 kg/s hand calculation |

![Velocity magnitude contours and vectors on the mid-plane](figures/velocity-contours.jpg)

The contraction accelerates the flow to a vena contracta well above the 9.5 m/s mean, and the jet leaving the restrictor separates at the sudden expansion and reattaches downstream, leaving a thin ring of reversed flow along the wall.

## What's in this repository

```
eg5029-cfd-pipe-restrictor/
├── cad/
│   └── EG5029_u3231709_CW2-1.SLDPRT  # SOLIDWORKS part for the pipe and restrictor
├── docs/
│   └── cfd-report-EG5029-CW2.pdf    # full coursework report
├── figures/                         # figures extracted from the report
├── pipe_flow/                       # the hand-calculation benchmark
│   ├── core.py                      # Reynolds, Colebrook, Darcy-Weisbach, minor losses
│   └── restrictor.py                # series-pipe solver for this geometry
├── examples/
│   └── restrictor_case.py           # reproduces the report's hand calculation and pressure budget
├── tests/
│   └── test_pipe_flow.py            # 16 tests pinned to the report's numbers
├── pyproject.toml
└── README.md
```

## The benchmark calculation

The benchmark solves the same pipe by hand, in code. With equal inlet and outlet diameters, the 40 kPa drop is the sum of friction in the three sections plus the contraction and expansion losses:

\[
p_{in} - p_{out} = \tfrac12 \rho V_2^2 \left[ f_1 \frac{L_1+L_3}{D_1}\left(\frac{A_2}{A_1}\right)^2 + f_2 \frac{L_2}{D_2} + K_c + K_e \right]
\]

with \(K_c = 0.5(1-A_2/A_1) = 0.219\), \(K_e = (1-A_2/A_1)^2 = 0.191\), and the friction factors from Colebrook–White,

\[
\frac{1}{\sqrt{f}} = -2\log_{10}\left[\frac{\varepsilon}{3.7D} + \frac{2.51}{Re\sqrt{f}}\right], \qquad Re = \frac{\rho V D}{\mu}
\]

Because the friction factors depend on the velocity the equation is solving for, the code iterates: guess the restrictor velocity, compute Reynolds numbers and Colebrook factors, sum the losses, and repeat until the pressure drop matches 40 kPa.

```bash
pip install -e .
python -m examples.restrictor_case
```

```
Pipe-flow theory (iteration on the restrictor velocity)
  Restrictor velocity V2 :    11.93 m/s
  Mass flow rate         :    32.77 kg/s
  Total loss coefficient :    0.579  (ref. 0.5 rho V2^2)

  Loss          Kind        V (m/s)         Re       f   dP (Pa)       K
  inlet pipe    friction       6.71   1.47e+06  0.0175      1433   0.021
  restrictor    friction      11.93   1.96e+06  0.0185      6402   0.093
  outlet pipe   friction       6.71   1.47e+06  0.0175      3821   0.055
  contraction   minor         11.93          -       -     15117   0.219
  expansion     minor         11.93          -       -     13228   0.191
```

The library can also be used directly:

```python
from pipe_flow import darcy_head_loss, flow_regime, friction_factor_colebrook, reynolds_number

rho, mu, d, v = 971.8, 0.355e-3, 0.060, 9.48   # water at 80 °C
re = reynolds_number(v, d, rho, mu)             # 1.56e6
f = friction_factor_colebrook(re, 45e-6 / d)    # 0.0186
hf = darcy_head_loss(f, 0.3, d, v)              # 0.43 m over the 300 mm restrictor
flow_regime(re)                                 # 'turbulent'
```

## Validation: CFD against theory

| Quantity | CFD | Theory | Comment |
| --- | --- | --- | --- |
| Mass flow rate (kg/s) | 26.04 | 32.8 | CFD 20.5% lower |
| Restrictor velocity V₂ (m/s) | 9.48 | 11.93 | |
| Re in 80 mm sections | 1.17 × 10⁶ | 1.47 × 10⁶ | Fully turbulent |
| Re in 60 mm restrictor | 1.56 × 10⁶ | 1.96 × 10⁶ | Fully turbulent |
| Total loss coefficient (ref. ½ρV₂²) | 0.92 implied by 40 kPa | 0.58 | |

Both methods use the same pressure difference, so the CFD solution must be losing more head. The pressure budget in the report locates almost all of the excess at the contraction: 26.0 kPa of loss there, an apparent \(K_c\) of 0.60 against the ideal 0.22. The textbook coefficients assume fully developed flow and an ideal sharp-edged entry, whereas here the inlet is only 3.75D upstream of the contraction, the vena contracta sits inside a short 5D restrictor, and the fixed coarse mesh resolves the separating region only roughly.

The remaining discrepancy is physical rather than numerical. The surface-averaged pressure at the restrictor exit, 39.2 kPa, is below the vapour pressure of water at 80 °C (about 47.4 kPa), so a real pipe would cavitate there and pass less flow than either model predicts. The single-phase model cannot represent that, so 26.04 kg/s is the flow predicted without cavitation.

## Model summary

| Item | Setting |
| --- | --- |
| Analysis | SOLIDWORKS Flow Simulation 2025; 3-D, steady, internal; laminar and turbulent (k–ε) |
| Geometry | 5 mm steel wall; bore Ø80 / Ø60 / Ø80 mm; lengths 300 / 300 / 800 mm; axis along X |
| Fluid | Water at 80 °C; ρ = 971.8 kg/m³, μ = 0.355 mPa·s (Çengel and Cimbala, 2018) |
| Walls | No-slip, roughness 0.045 mm, adiabatic |
| Boundary conditions | Inlet lid static pressure 100 000 Pa; outlet lid static pressure 60 000 Pa |
| Goals and mesh | Global average static pressure and average velocity (X); automatic mesh, level 4 |
| Convergence | Static pressure at iteration 89 (65.46 kPa, criterion 310 Pa); velocity at iteration 83 |

![Goal progression with iteration number](figures/solver-convergence.jpg)

## Limitations

- The k–ε model with wall functions assumes near-equilibrium boundary layers and is least reliable in the separating, reattaching flow at the two steps, so the reattachment length, contraction loss and minimum pressure carry the largest uncertainty.
- The automatic level-4 mesh was prescribed by the brief, so no mesh-independence study was possible. The near-wall reversed-flow layer is only a few millimetres thick and is covered by very few cells.
- The flow is modelled as steady and single-phase, although the shear layer behind the step is physically unsteady and the restrictor exit pressure is below the vapour pressure.
- The hand calculation relies on tabulated loss coefficients for ideal sudden changes of area, so it is itself an approximation.

## Tests

```bash
python -m unittest discover -s tests -t .
```

The 16 tests pin the benchmark to the values published in the report: friction factors of 0.0175 and 0.0185, a restrictor velocity of 11.93 m/s, a mass flow of 32.77 kg/s, a total loss coefficient of 0.579, minor-loss coefficients of 0.219 and 0.191, the Reynolds numbers, and the Colebrook residual itself.

## References

- Armaly, B.F., Durst, F., Pereira, J.C.F. and Schönung, B. (1983) 'Experimental and theoretical investigation of backward-facing step flow', *Journal of Fluid Mechanics*, 127, pp. 473–496.
- Çengel, Y.A. and Cimbala, J.M. (2018) *Fluid Mechanics: Fundamentals and Applications*. 4th edn. New York: McGraw-Hill Education.
- Colebrook, C.F. (1939) 'Turbulent flow in pipes, with particular reference to the transition region between the smooth and rough pipe laws', *Journal of the Institution of Civil Engineers*, 11(4), pp. 133–156.
- Dassault Systèmes (2025) *SOLIDWORKS Flow Simulation Technical Reference*. Vélizy-Villacoublay: Dassault Systèmes.
- White, F.M. (2016) *Fluid Mechanics*. 8th edn. New York: McGraw-Hill Education.

## Author

Saurav Thapa — BEng Mechanical Engineering, University of East London. 

Full report: [EG5029 Thermofluids Dynamics, Coursework 2 — CFD Analysis of Flow Through a Pipe Restrictor](docs/cfd-report-EG5029-CW2.pdf).
