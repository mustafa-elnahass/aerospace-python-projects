# Vehicles & Aerodynamics Module ✈️

## Overview

The **Vehicles Module** encapsulates UAV aerodynamic performance and propulsion-based
energy consumption models.

It provides standardized UAV platform classes used throughout AeroEndure to compute:

- lift and drag forces  
- required thrust  
- propulsion power demand  
- endurance sensitivity to wind disturbances  

This module is central to comparing UAV configurations under identical missions.

---

## Implemented UAV Classes

### `FixedWingUAV`
Represents conventional fixed-wing aircraft performance:

- high cruise efficiency  
- lift-generated flight  
- endurance-dominant missions  

Key parameters:

- mass  
- wing area  
- drag polar coefficients  
- propulsive efficiency  

---

### `QuadrotorUAV`
Represents multirotor hover-capable UAVs:

- vertical lift  
- high control authority  
- lower endurance due to constant thrust demand  

---

### `HybridVTOLUAV` *(Planned)*
Future extension combining:

- hover takeoff  
- efficient fixed-wing cruise  

---

## Model Outputs

Vehicle models compute:

- aerodynamic power requirement  
- propulsion efficiency scaling  
- energy cost per mission segment  

These are passed into the battery and optimization modules.

---

## Status

⚠️ Active development prototype.

Current aerodynamic models are simplified and intended for:

- comparative endurance studies  
- optimization demonstrations  
- early-stage research experimentation
