# SpaceEndure Demonstration

**SpaceEndure** is a standalone educational demonstration pipeline for a simplified spacecraft mission. It follows the single-script/single-notebook style of the original AeroEndure demonstration, but it is a separate spacecraft-focused prototype.

## What the demo includes

- Circular, planar low-Earth orbit using a two-body mean-motion model.
- Cylindrical Earth-shadow/eclipse classification.
- Two operational attitude modes: nadir observation and Sun-tracking power mode.
- A one-axis rigid-body attitude response with a saturated PD torque command.
- Simplified body-mounted solar-array incidence and electrical power generation.
- Simplified battery energy and state-of-charge accounting.
- A deterministic grid-search optimizer that selects the start time and duration of one contiguous payload-observation window.
- Comparison against a fixed baseline schedule.
- Five generated figures, a CSV time history, JSON summary, Markdown/PDF demo report and LaTeX/PDF mini-paper.

## Run it

### Option A — Python script

Install dependencies:

```bash
python -m pip install numpy matplotlib reportlab
```

Then run:

```bash
python spaceendure_demo.py
```

### Option B — Jupyter Notebook

Open `SpaceEndure_Demo.ipynb` and run the single main code cell. It contains the same pipeline as the `.py` script; it does not depend on importing a separate project module.

The notebook/script writes all generated files into `SpaceEndure_Output/` alongside the source file (or in the notebook's current working directory). The notebook contains the same complete pipeline in one main code cell; it does not require the Python script to be imported.

A LaTeX installation with `pdflatex` is optional. When available, the pipeline compiles `SpaceEndure_Mini_Paper.tex` into a PDF. The `.tex` file is always generated.

## Reference-case assumptions

The default demo uses a 550-km circular orbit, a 60-Wh notional battery, 65% initial SOC, a 45% minimum-SOC constraint and a 50% terminal-SOC constraint. The solar-array output, subsystem loads, attitude inertia, control gains and actuator limits are representative placeholders. They are not vendor specifications and are not calibrated to a particular spacecraft.

## Important limitations

This is not a spacecraft digital twin, flight software, or a validated satellite design. It uses a planar one-axis attitude model rather than full three-axis quaternion dynamics; a cylindrical eclipse model; one body-fixed panel normal; constant loads; simple battery efficiencies; and a single observation window. It does not model reaction-wheel momentum storage/unloading, detailed EPS electronics, battery voltage/temperature/degradation, thermal coupling, eclipse penumbra, orbital perturbations, payload pointing accuracy or data-volume constraints.

The optimization is a deterministic grid search over two schedule variables. It is not a novel optimizer and is not a full mixed-integer or optimal-control formulation. Results are illustrative and should not be presented as real satellite performance.

## Project relationship

SpaceEndure is intentionally separate from AeroEndure at this stage. The long-term architecture could share generic software services (optimization interfaces, experiment management, reporting, plotting, configuration and uncertainty analysis), but aircraft aerodynamic models must not be reused as spacecraft physics. Integration should occur only after the spacecraft subsystem models are independently verified.

## Generated outputs

- `SpaceEndure_Demo_Report.pdf` / `.md`
- `SpaceEndure_Mini_Paper.pdf` / `.tex`
- `SpaceEndure_Summary.json`
- `SpaceEndure_Time_Histories.csv`
- `figures/*.png`
