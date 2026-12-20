# SpaceEndure Demonstration Report

**Project:** SpaceEndure - Spacecraft Mission Energy and Attitude-Scheduling Demo  
**Author:** Mustafa Elnahass  
**Status:** Educational simulation prototype; not flight-validated.

## 1. Purpose

This one-pipeline demo combines a simplified circular LEO orbit, eclipse geometry, one-axis attitude-mode tracking, body-mounted solar-array incidence, battery energy balance and a schedule optimizer. It searches for one contiguous nadir-observation window that maximizes payload operating time while respecting a minimum battery state-of-charge (SOC) reserve.

## 2. Reference case

| Parameter | Value |
|---|---:|
| Orbit altitude | 550 km |
| Circular-orbit period | 95.65 min |
| Simulated eclipse time | 35.58 min |
| Battery capacity | 60.0 Wh |
| Initial SOC | 65% |
| Minimum SOC reserve | 45% (throughout orbit) |
| Terminal SOC reserve | 50% |
| Solar-array output at normal incidence | 16.0 W |
| Bus load / payload load | 6.0 W / 12.0 W |

## 3. Methods

The circular orbit uses the two-body mean motion $n=\sqrt{\mu_E/r^3}$. Eclipse is approximated using a cylindrical Earth shadow. Attitude is a planar one-axis state governed by a saturated PD torque law. The observation mode points the payload boresight to nadir; the power mode points the panel normal towards the Sun. Solar output is scaled by the positive cosine of incidence and set to zero during eclipse.

The optimizer enumerates candidate start times and observation durations on a 3-minute grid. Its objective is to maximize observation duration subject to the minimum SOC over the entire orbit being no lower than the specified reserve and terminal SOC meeting a separate reserve requirement.

## 4. Results

| Result | Fixed baseline | Optimized schedule |
|---|---:|---:|
| Observation time | 25.0 min | 50.0 min |
| Observation start | 10.0 min | 30.0 min |
| Minimum SOC | 0.512 | 0.466 |
| Final SOC | 0.586 | 0.504 |
| Solar energy generated | 12.32 Wh | 12.75 Wh |
| Total electrical load energy | 15.15 Wh | 20.15 Wh |

For this illustrative configuration, the selected schedule increases payload-on time by **100.0%** relative to the fixed baseline while satisfying the same SOC reserve. This is a result of the declared synthetic model and assumptions; it is not a general performance claim.

## 5. Figures

![orbit_eclipse](figures/orbit_eclipse.png)
![attitude_schedule](figures/attitude_schedule.png)
![power_and_soc](figures/power_and_soc.png)
![schedule_feasibility_map](figures/schedule_feasibility_map.png)
![reserve_tradeoff](figures/reserve_tradeoff.png)

## 6. Assumptions and limitations

- Circular two-body orbit; no J2, atmospheric drag, third-body perturbations or orbit determination error.
- Planar one-axis attitude model; no full quaternion or three-axis rigid-body dynamics.
- Simplified torque-limited PD response; reaction-wheel momentum storage, saturation and unloading are omitted.
- A single body-fixed solar-panel normal; no articulated array, string-level or degradation model.
- Constant bus and payload loads; simple charge/discharge efficiencies; no battery voltage, thermal, current-limit or ageing model.
- Cylindrical eclipse; no penumbra or solar beta-angle variation.
- One contiguous observation window; no data volume, pointing-accuracy or minimum-dwell constraints.
- Parameters are illustrative placeholders, not calibrated spacecraft data.

## 7. Recommended next development steps

1. Replace the planar attitude proxy with quaternion-based three-axis rigid-body dynamics.
2. Add reaction-wheel momentum states, actuator saturation and disturbance torques.
3. Add a more detailed electrical-power model with battery limits and eclipse/solar-beta sweeps.
4. Extend mission scheduling to multiple observation windows, data-volume constraints and attitude slew costs.
5. Validate each subsystem independently against analytical cases, published references or suitable laboratory/simulation data.

## 8. Reproducibility

The script uses deterministic inputs and writes the figures, result tables, JSON summary, this report and a LaTeX mini-paper to the output directory. Run `python spaceendure_demo.py` or execute the single code cell in `SpaceEndure_Demo.ipynb`.
