# Environment Module 🌍

## Overview

The **Environment Module** provides atmospheric disturbance models for UAV endurance
and energy optimization simulations.

It defines the external flight conditions that directly affect:

- aerodynamic power demand  
- mission feasibility  
- optimization difficulty  
- turbulence-driven endurance degradation  

This module is designed to be modular and extensible, allowing multiple environment
types to be swapped into the AeroEndure pipeline.

---

## Implemented Models

### `CalmAtmosphere`
Baseline ISA-like environment with minimal disturbance.

### `WindyEnvironment`
Deterministic wind fields such as:

- constant wind layers  
- sinusoidal gust profiles  
- terrain-driven variation (future extension)

### `TurbulentEnvironment`
Stochastic turbulence generation using simplified:

- Dryden gust model  
- Von Kármán spectral turbulence (planned)

### `UrbanEnvironment` *(Planned)*
Future support for:

- wind shear zones  
- temperature gradients  
- GPS/navigation disturbances  

### `CustomEnvironment`
Placeholder for user-supplied datasets or real atmospheric profiles.

---

## Key Outputs

Each environment provides:

- wind velocity field  
- turbulence intensity  
- air density and temperature assumptions  

These outputs are passed directly into vehicle power and optimization modules.

---

## Status

⚠️ Experimental research prototype.

Turbulence parameters are currently tuned for demonstration purposes and will require
validation for real-world deployment.
