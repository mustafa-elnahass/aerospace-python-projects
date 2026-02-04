# AeroEndure Framework 🚀  
### Modular UAV Energy–Endurance Optimization Under Realistic Wind Disturbances

AeroEndure is an experimental research-oriented framework for evaluating and optimizing  
UAV endurance and mission energy performance under realistic atmospheric environments.

The framework integrates:

- Stochastic turbulence models (Dryden / Von Kármán)
- Multiple UAV platform energy models (Fixed-Wing, Multirotor, Hybrid VTOL)
- Shared Li-Ion battery SOC estimation
- Energy-aware speed scheduling optimization strategies

> ⚠️ **Status:** Active Development  
> AeroEndure is currently an independent research prototype and not yet a finalized library.

---

## 🔥 Core Vision

Small UAV missions are fundamentally endurance-limited.  
AeroEndure explores how **environment-aware optimization** can reduce energy consumption by adapting mission execution to wind, turbulence, and atmospheric variation.

---

## Framework Modules

| Module | Purpose |
|--------|---------|
| **Environment** | Wind profiles, gusts, turbulence (Dryden / Von Kármán), urban shear zones |
| **Vehicles** | Aerodynamic + propulsion power models for multiple UAV classes |
| **Energy** | Shared Li-Ion battery SOC tracking |
| **Optimization** | Full-horizon, constrained smoothing, MPC-style schedulers |
| **Mission** | Route discretization and execution pipeline |

---

## Demo Pipeline Included

A full demonstration notebook is provided:

- Dryden gust generation along a 10 km mission
- Fixed-Wing vs Quadrotor energy comparison
- Baseline vs optimized speed scheduling
- Automatic SOC and power profiling

The demo results show that adaptive scheduling can reduce mission energy by ~10–14%  
in the synthetic scenario.

📄 Supporting Report:  
- `docs/UAV_Energy_Optimization_Framework__Demo_2_report_.pdf`

---

## Optimization Strategies Implemented

1. **Primary Full-Horizon Optimizer (L-BFGS-B)**  
   Direct minimization of integrated mission energy.

2. **Secondary Smoothed + Time-Constrained Optimizer (SLSQP)**  
   Adds smoothness penalties and total-time constraints.

3. **MPC-Style Receding Horizon Scheduler**  
   Sequential horizon optimization for real-time feasibility.

---

## Experimental Disclaimer

This framework is intended for:

- Research prototyping  
- Algorithm demonstration  
- Comparative endurance studies  

It is **not yet validated for real flight-critical deployment**.

Future work will include:

- Higher-fidelity propulsion maps
- Equivalent-circuit battery models
- Closed-loop flight control integration
- Monte-Carlo turbulence evaluation

---

## Documentation & References

The framework design is supported by included research documents:

- Architecture overview (`docs/Uav Framework Architecture.pdf`)
- Demo mini-paper (`docs/UAV_Energy_Optimization_Framework__Mini_Paper_for_Demo_2_.pdf`)

Key theoretical basis:

- Beard & McLain — *Small Unmanned Aircraft Systems*
- Dryden gust turbulence formalism
- SciPy numerical optimization + signal filtering tools

---

## Author

**Mustafa Elnahass**  
Aerospace Engineering — Beijing Institute of Technology  
Independent Research Project (2025–Present)

---

## License

Currently under development. License will be added once the framework stabilizes.
