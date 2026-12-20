# Solar System & Interplanetary Mission Visualizer v2

This is a **separate project** from AeroEndure and SpaceEndure. It upgrades the original circular-orbit demonstration into a more technically meaningful educational astrodynamics visualizer.

## Improvements over the first version

- Uses a common Julian Date epoch for all planets, rather than unrelated animation speed multipliers.
- Uses JPL's approximate Keplerian elements and rates (Table 1; valid 1800–2050).
- Solves Kepler's equation numerically and computes elliptical, inclined heliocentric positions.
- Adds a 3-D inclined-orbit view rather than placing all planets on z=0.
- Adds an idealized Earth–Mars Hohmann-transfer ellipse as a geometric illustration.
- Exports a JSON file of the epoch and planetary positions.
- Retains an optional interactive Plotly animation with consistent elapsed time.

## Run

```bash
python -m pip install numpy matplotlib
# Optional interactive HTML:
python -m pip install plotly
python solar_system_visualizer_v2.py
```

Outputs are written to `SolarSystem_Visualizer_Output/`.

## Scientific limits

- The planet positions use JPL approximate Keplerian formulae, not a high-precision integrated ephemeris. JPL states the Table 1 fit is valid from 1800 to 2050.
- Earth is represented by the Earth–Moon barycentre in the source table.
- The displayed Earth–Mars transfer is an idealized half-ellipse between circular radii. It is not phase-matched to Mars and is not a launch-window or mission-design solution.
- Perturbations, planetary masses beyond the Sun-centred Keplerian model, spacecraft thrust, navigation errors and patched-conic targeting are outside scope.
- For precision ephemerides, use JPL Horizons rather than this educational visualization.

## Reference

NASA/JPL Solar System Dynamics, *Approximate Positions of the Planets*: https://ssd.jpl.nasa.gov/planets/approx_pos.html
