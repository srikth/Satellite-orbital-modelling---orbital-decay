# Satellite Orbital Modelling and Orbital Decay Simulation

## Overview

This project implements a numerical satellite orbital simulation to study orbital dynamics, gravitational perturbations, and atmospheric drag-induced orbital decay in Low Earth Orbit (LEO).

The simulation models satellite motion under Earth's central gravitational field, incorporates the J₂ oblateness perturbation, and accounts for atmospheric drag using an altitude-dependent exponential atmospheric density model.

It also compares numerical and analytical predictions of nodal regression to validate the gravitational perturbation model.

## Objectives

- Simulate satellite motion in Low Earth Orbit.
- Investigate Earth's J₂ gravitational perturbation.
- Validate numerical nodal regression against the analytical solution.
- Model atmospheric drag and orbital energy loss.
- Track changes in orbital altitude and semi-major axis.
- Estimate orbital lifetime using a predefined altitude threshold.

## Physical Models

**1. Two-body gravitational dynamics**

Newtonian gravitational acceleration is used to calculate the satellite's orbital motion.

**2. J₂ gravitational perturbation**

Earth's non-spherical gravitational field is approximated using the second zonal harmonic coefficient (J₂).

**3. Atmospheric drag**

Atmospheric resistance is calculated using relative velocity between the satellite and Earth's rotating atmosphere, with atmospheric density varying according to altitude.

**4. Orbital decay**

The equations of motion are numerically integrated to investigate the evolution of orbital altitude and semi-major axis.

## Technologies Used

- Python
- NumPy
- SciPy
- Matplotlib
- Numerical integration (DOP853)
- Orbital mechanics
- Gravitational perturbation modelling
- Atmospheric density modelling

## Simulation Parameters

| Parameter | Value |
|---|---:|
| Initial altitude | 300 km |
| Orbital inclination | 51.6° |
| Drag coefficient | 2.2 |
| Reference area | 1 m² |
| Satellite mass | 100 kg |
| Ballistic parameter | 0.022 m²/kg |
| J₂ coefficient | 1.08263 × 10⁻³ |
| Altitude threshold | 120 km |

## Results

The simulation produced the following results:

| Measurement | Result |
|---|---:|
| Numerical nodal regression | −5.3104°/day |
| Analytical nodal regression | −5.2695°/day |
| Simulated threshold-crossing time | ~16.1 days |
| Reported semi-major-axis reduction | 155.8 km |

The numerical nodal regression is in close agreement with the analytical J₂ prediction.

The orbital decay plots demonstrate progressive altitude reduction, with an increasingly rapid decay as the satellite approaches the denser atmospheric region.

## Visualizations

The project generates:
- Orbital altitude versus simulation time.
- Mean semi-major-axis altitude versus simulation time.
- Numerical and analytical nodal regression comparison through printed results.

## How to Run

Install the dependencies:

```bash
pip install numpy scipy matplotlib
```

Run the Python script:

```bash
python orbital_decay.py
```

The simulation generates:

```text
orbit_decay.png
```

## Scientific Significance

This project demonstrates the application of computational methods to orbital mechanics, satellite trajectory prediction, gravitational perturbation analysis, and atmospheric drag modelling.

It provides a foundation for further studies involving satellite lifetime estimation, orbital propagation, space debris dynamics, and more advanced atmospheric models.

## Model Limitations

- Uses a simplified exponential atmospheric density model.
- Assumes a constant drag coefficient, reference area, and satellite mass.
- Does not incorporate time-varying solar and geomagnetic atmospheric conditions.
- Does not include third-body gravitational perturbations or higher-order geopotential terms.
- The 120 km threshold is a simulation stopping criterion, not a complete physical re-entry model.

## Author

Srikanth Shanmugam

**Field:** Computational Physics | Astrophysics | Space Science
