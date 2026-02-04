# Aircraft Performance Simulator ✈️

This project is a Python-based aircraft performance simulation tool designed to explore fundamental fixed-wing flight mechanics.

It models key performance quantities such as lift, drag, thrust, acceleration, fuel consumption, and stall margins using a simplified time-stepped simulation approach.

---

## Key Features

- **Lift equilibrium modeling** (required Cl for level flight)
- **Drag polar approximation**

\[
C_D = C_{D0} + kC_L^2
\]

- Thrust scaling with air density
- Fuel burn estimation coupled to thrust demand
- Stall speed detection using \(C_{L_{max}}\)
- Automatic plot generation + CSV export

---

## Outputs

The simulator produces:

- Velocity vs time  
- Thrust vs drag (excess thrust)  
- Lift and drag coefficient evolution  
- Fuel remaining vs distance  
- Stall speed comparison plots  

Simulation results are saved in:

