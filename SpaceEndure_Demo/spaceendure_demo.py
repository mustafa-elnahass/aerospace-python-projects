#!/usr/bin/env python3
"""SpaceEndure: single-pipeline spacecraft attitude and energy scheduling demo.

This is an educational, deterministic simulation prototype. It is not a flight
software product, a validated spacecraft digital twin, or an operational mission
planner. It uses a circular, planar LEO orbit; a one-axis attitude model; a
cylindrical Earth-shadow approximation; a simplified solar array and battery;
and a grid search over one contiguous payload-observation window.

Run:
    python spaceendure_demo.py

Outputs are written to ./SpaceEndure_Output/.
Dependencies: numpy, matplotlib, reportlab. A LaTeX installation is optional
for PDF compilation of the generated mini-paper.
"""

from __future__ import annotations

import csv
import json
import math
import re
import shutil
import subprocess
import textwrap
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle


# ------------------------------ Configuration ------------------------------

@dataclass(frozen=True)
class SpaceEndureConfig:
    # Orbit and Earth constants
    earth_mu_m3_s2: float = 3.986004418e14
    earth_radius_m: float = 6_378_137.0
    altitude_m: float = 550_000.0
    sun_angle_rad: float = 0.0  # Sun direction in the inertial orbit plane
    dt_s: float = 5.0

    # Spacecraft attitude model: one-axis planar rigid body
    inertia_kg_m2: float = 0.020
    kp_nm_rad: float = 4.0e-4
    kd_nms_rad: float = 5.0e-3
    torque_limit_nm: float = 1.5e-3
    rate_limit_rad_s: float = 0.035

    # Simplified reaction-wheel / attitude electronics power model
    attitude_idle_w: float = 0.35
    attitude_torque_power_w: float = 1.0
    attitude_rate_power_w: float = 0.8

    # Electrical power system (representative assumptions, not vendor data)
    solar_array_max_w: float = 16.0  # electrical output at normal incidence, in sunlight
    bus_load_w: float = 6.0
    payload_load_w: float = 12.0
    battery_capacity_wh: float = 60.0
    initial_soc: float = 0.65
    charge_efficiency: float = 0.92
    discharge_efficiency: float = 0.95
    minimum_soc_reserve: float = 0.45
    terminal_soc_reserve: float = 0.50

    # Demonstration mission and schedule search
    baseline_observation_start_min: float = 10.0
    baseline_observation_duration_min: float = 25.0
    schedule_grid_min: float = 3.0
    minimum_observation_min: float = 5.0
    reserve_sweep: Tuple[float, ...] = (0.30, 0.35, 0.40, 0.45, 0.50, 0.55)


CFG = SpaceEndureConfig()
try:
    ROOT_DIR = Path(__file__).resolve().parent
except NameError:  # Running the same code cell inside Jupyter
    ROOT_DIR = Path.cwd()
OUTPUT_DIR = ROOT_DIR / "SpaceEndure_Output"
FIG_DIR = OUTPUT_DIR / "figures"


def wrap_angle(angle: float) -> float:
    """Wrap an angle to [-pi, pi)."""
    return (angle + math.pi) % (2.0 * math.pi) - math.pi


def build_orbit(cfg: SpaceEndureConfig) -> Dict[str, np.ndarray | float]:
    """Create a circular planar orbit and cylindrical Earth-shadow model."""
    orbital_radius = cfg.earth_radius_m + cfg.altitude_m
    mean_motion = math.sqrt(cfg.earth_mu_m3_s2 / orbital_radius**3)
    period_s = 2.0 * math.pi / mean_motion
    n_steps = int(math.ceil(period_s / cfg.dt_s)) + 1
    time_s = np.linspace(0.0, period_s, n_steps)
    dt_s = float(time_s[1] - time_s[0])
    true_anomaly = mean_motion * time_s
    position = np.column_stack((
        orbital_radius * np.cos(true_anomaly),
        orbital_radius * np.sin(true_anomaly),
    ))
    sun_hat = np.array([math.cos(cfg.sun_angle_rad), math.sin(cfg.sun_angle_rad)])
    projection = position[:, :2] @ sun_hat
    perpendicular_distance = np.linalg.norm(
        position[:, :2] - projection[:, None] * sun_hat[None, :], axis=1
    )
    # Satellite is behind Earth relative to the Sun and inside Earth's cylindrical shadow.
    eclipse = (projection < 0.0) & (perpendicular_distance < cfg.earth_radius_m)
    return {
        "orbital_radius_m": orbital_radius,
        "mean_motion_rad_s": mean_motion,
        "period_s": period_s,
        "time_s": time_s,
        "dt_s": dt_s,
        "true_anomaly_rad": true_anomaly,
        "position_m": position,
        "eclipse": eclipse,
        "sun_hat": sun_hat,
    }


def simulate_schedule(
    start_s: float,
    duration_s: float,
    orbit: Dict[str, np.ndarray | float],
    cfg: SpaceEndureConfig,
    keep_history: bool = True,
) -> Dict[str, np.ndarray | float]:
    """Simulate one orbit under one nadir-observation interval.

    Mode definitions:
      - OBSERVE: body boresight tracks nadir (payload active); the single
        body-fixed solar-panel normal is opposite the boresight.
      - SUN_TRACK: body boresight points anti-sun, placing the panel normal
        toward the Sun; payload is inactive.

    Attitude is a one-axis inertial angle with a saturated PD torque law.
    """
    t = np.asarray(orbit["time_s"], dtype=float)
    nu = np.asarray(orbit["true_anomaly_rad"], dtype=float)
    eclipse = np.asarray(orbit["eclipse"], dtype=bool)
    dt = float(orbit["dt_s"])
    sun_angle = cfg.sun_angle_rad

    observation = (t >= start_s) & (t < start_s + duration_s)
    n = len(t)
    theta = math.pi  # Initial anti-sun boresight; panel normal initially sunward.
    omega = 0.0
    battery_wh = cfg.initial_soc * cfg.battery_capacity_wh

    # Allocate histories.
    theta_hist = np.zeros(n)
    target_hist = np.zeros(n)
    omega_hist = np.zeros(n)
    torque_hist = np.zeros(n)
    solar_hist = np.zeros(n)
    load_hist = np.zeros(n)
    attitude_power_hist = np.zeros(n)
    soc_hist = np.zeros(n)
    battery_wh_hist = np.zeros(n)

    for k in range(n):
        # Nadir vector angle is true anomaly + pi. Sun-track points boresight
        # anti-sun so the panel normal (boresight + pi) faces the Sun.
        theta_target = nu[k] + math.pi if observation[k] else math.pi
        error = wrap_angle(theta_target - theta)
        torque = float(np.clip(
            cfg.kp_nm_rad * error - cfg.kd_nms_rad * omega,
            -cfg.torque_limit_nm,
            cfg.torque_limit_nm,
        ))
        angular_accel = torque / cfg.inertia_kg_m2
        omega = float(np.clip(
            omega + angular_accel * dt,
            -cfg.rate_limit_rad_s,
            cfg.rate_limit_rad_s,
        ))
        theta += omega * dt

        panel_angle = theta + math.pi
        incidence = max(0.0, math.cos(wrap_angle(panel_angle - sun_angle)))
        solar_power = 0.0 if eclipse[k] else cfg.solar_array_max_w * incidence

        attitude_power = (
            cfg.attitude_idle_w
            + cfg.attitude_torque_power_w * (torque / cfg.torque_limit_nm) ** 2
            + cfg.attitude_rate_power_w * (omega / cfg.rate_limit_rad_s) ** 2
        )
        payload_power = cfg.payload_load_w if observation[k] else 0.0
        load_power = cfg.bus_load_w + payload_power + attitude_power

        # Solar energy first supplies the instantaneous bus load. Surplus charges
        # the battery; a deficit draws from it. Efficiencies are applied to the
        # battery flow, not independently to generation and load.
        net_bus_surplus_w = solar_power - load_power
        if net_bus_surplus_w >= 0.0:
            battery_delta_wh = (
                cfg.charge_efficiency * net_bus_surplus_w * dt / 3600.0
            )
        else:
            battery_delta_wh = (
                net_bus_surplus_w / cfg.discharge_efficiency * dt / 3600.0
            )
        battery_wh = float(np.clip(
            battery_wh + battery_delta_wh,
            0.0,
            cfg.battery_capacity_wh,
        ))

        theta_hist[k] = theta
        target_hist[k] = theta_target
        omega_hist[k] = omega
        torque_hist[k] = torque
        solar_hist[k] = solar_power
        load_hist[k] = load_power
        attitude_power_hist[k] = attitude_power
        soc_hist[k] = battery_wh / cfg.battery_capacity_wh
        battery_wh_hist[k] = battery_wh

    if not keep_history:
        return {
            "min_soc": float(np.min(soc_hist)),
            "final_soc": float(soc_hist[-1]),
            "observation_duration_s": float(np.sum(observation) * dt),
        }

    return {
        "time_s": t,
        "observation": observation,
        "theta_rad": theta_hist,
        "target_theta_rad": target_hist,
        "omega_rad_s": omega_hist,
        "torque_nm": torque_hist,
        "solar_power_w": solar_hist,
        "load_power_w": load_hist,
        "attitude_power_w": attitude_power_hist,
        "soc": soc_hist,
        "battery_wh": battery_wh_hist,
        "min_soc": float(np.min(soc_hist)),
        "final_soc": float(soc_hist[-1]),
        "observation_duration_s": float(np.sum(observation) * dt),
        "generated_energy_wh": float(np.sum(solar_hist) * dt / 3600.0),
        "load_energy_wh": float(np.sum(load_hist) * dt / 3600.0),
        "attitude_energy_wh": float(np.sum(attitude_power_hist) * dt / 3600.0),
    }


def enumerate_schedule_candidates(
    orbit: Dict[str, np.ndarray | float], cfg: SpaceEndureConfig
) -> Dict[str, np.ndarray]:
    """Evaluate one-window schedules on a deterministic time grid."""
    period_s = float(orbit["period_s"])
    step_s = cfg.schedule_grid_min * 60.0
    starts = np.arange(0.0, max(0.0, period_s - cfg.minimum_observation_min * 60.0) + 1e-9, step_s)
    durations = np.arange(
        cfg.minimum_observation_min * 60.0,
        period_s + 1e-9,
        step_s,
    )
    min_soc = np.full((len(durations), len(starts)), np.nan)
    final_soc = np.full_like(min_soc, np.nan)
    for j, start in enumerate(starts):
        for i, duration in enumerate(durations):
            if start + duration > period_s + 1e-9:
                continue
            metrics = simulate_schedule(start, duration, orbit, cfg, keep_history=False)
            min_soc[i, j] = metrics["min_soc"]
            final_soc[i, j] = metrics["final_soc"]
    return {
        "starts_s": starts,
        "durations_s": durations,
        "min_soc": min_soc,
        "final_soc": final_soc,
    }


def select_best_schedule(
    candidates: Dict[str, np.ndarray], reserve: float, terminal_reserve: float = 0.50
) -> Optional[Dict[str, float]]:
    """Maximise observation duration subject to minimum and terminal SOC reserves."""
    starts = candidates["starts_s"]
    durations = candidates["durations_s"]
    min_soc = candidates["min_soc"]
    final_soc = candidates["final_soc"]
    feasible = (np.isfinite(min_soc) & np.isfinite(final_soc)
                & (min_soc >= reserve) & (final_soc >= terminal_reserve))
    if not np.any(feasible):
        return None
    # Longest observation window; break ties by higher final SOC, then earlier start.
    best_duration = float(np.max(np.broadcast_to(durations[:, None], min_soc.shape)[feasible]))
    idxs = np.argwhere(feasible & (durations[:, None] == best_duration))
    best_idx = max(
        (tuple(idx) for idx in idxs),
        key=lambda ij: (final_soc[ij], -starts[ij[1]]),
    )
    i, j = best_idx
    return {
        "start_s": float(starts[j]),
        "duration_s": float(durations[i]),
        "min_soc": float(min_soc[i, j]),
        "final_soc": float(final_soc[i, j]),
    }


def make_figures(
    orbit: Dict[str, np.ndarray | float],
    baseline: Dict[str, np.ndarray | float],
    optimized: Dict[str, np.ndarray | float],
    candidates: Dict[str, np.ndarray],
    tradeoff: List[Dict[str, float | None]],
    cfg: SpaceEndureConfig,
) -> List[Path]:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    saved: List[Path] = []
    t_min = np.asarray(orbit["time_s"]) / 60.0
    pos = np.asarray(orbit["position_m"]) / 1000.0
    eclipse = np.asarray(orbit["eclipse"], dtype=bool)
    Re_km = cfg.earth_radius_m / 1000.0
    r_km = float(orbit["orbital_radius_m"]) / 1000.0

    # 1. Orbit and shadow geometry.
    fig, ax = plt.subplots(figsize=(7.4, 6.2))
    earth = Circle((0, 0), Re_km, color="#3976A8", alpha=0.85, label="Earth")
    ax.add_patch(earth)
    ax.plot(pos[:, 0], pos[:, 1], color="#AAB5C0", lw=1.0, ls=":", label="Reference orbit")
    ax.scatter(pos[~eclipse, 0], pos[~eclipse, 1], color="#E2A23B", s=5, label="Sunlit samples")
    ax.scatter(pos[eclipse, 0], pos[eclipse, 1], color="#777777", s=5, label="Eclipse samples")
    ax.scatter([pos[0, 0]], [pos[0, 1]], color="#2D9D78", s=48, zorder=4, label="Initial position")
    ax.arrow(0, 0, 0.42*r_km, 0, width=35, head_width=230, head_length=260,
             color="#E5B94C", length_includes_head=True, label="Sun direction")
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("Inertial x (km)")
    ax.set_ylabel("Inertial y (km)")
    ax.set_title("Circular LEO Reference Orbit and Cylindrical Eclipse")
    ax.grid(alpha=0.25)
    ax.legend(loc="upper right", fontsize=8)
    fig.tight_layout()
    p = FIG_DIR / "orbit_eclipse.png"; fig.savefig(p, dpi=180); plt.close(fig); saved.append(p)

    # 2. Attitude, mode and pointing command.
    fig, axs = plt.subplots(2, 1, figsize=(9.0, 6.0), sharex=True)
    for label, hist, color in [("Fixed baseline", baseline, "#277DA1"), ("Optimized schedule", optimized, "#E07A2D")]:
        axs[0].plot(t_min, np.rad2deg(np.unwrap(np.asarray(hist["theta_rad"]))), label=f"{label}: actual", lw=1.5, color=color)
        axs[0].plot(t_min, np.rad2deg(np.unwrap(np.asarray(hist["target_theta_rad"]))), ls="--", alpha=0.65, label=f"{label}: command", color=color)
    axs[0].set_ylabel("Boresight angle (deg, unwrapped)")
    axs[0].set_title("Spacecraft Attitude Response")
    axs[0].grid(alpha=0.25); axs[0].legend(fontsize=7.5, ncol=2, loc="upper center", bbox_to_anchor=(0.5, -0.20))
    axs[1].step(t_min, np.asarray(baseline["observation"], dtype=int), where="post", label="Baseline observation", color="#277DA1")
    axs[1].step(t_min, np.asarray(optimized["observation"], dtype=int) + 1.2, where="post", label="Optimized observation", color="#E07A2D")
    axs[1].set_yticks([0, 1, 1.2, 2.2]); axs[1].set_yticklabels(["Sun-track", "Observe", "Sun-track", "Observe"])
    axs[1].set_xlabel("Time from orbit start (min)"); axs[1].set_ylabel("Mode (offset for visibility)")
    axs[1].grid(alpha=0.25); axs[1].legend(fontsize=8, loc="upper right")
    fig.tight_layout()
    p = FIG_DIR / "attitude_schedule.png"; fig.savefig(p, dpi=180); plt.close(fig); saved.append(p)

    # 3. Power generation, load and battery SOC.
    fig, axs = plt.subplots(2, 1, figsize=(9.0, 6.2), sharex=True)
    axs[0].plot(t_min, baseline["solar_power_w"], color="#E5B94C", lw=1.6, label="Solar generation: baseline")
    axs[0].plot(t_min, baseline["load_power_w"], color="#277DA1", lw=1.4, label="Total load: baseline")
    axs[0].plot(t_min, optimized["solar_power_w"], color="#D17A22", lw=1.4, ls="--", label="Solar generation: optimized")
    axs[0].plot(t_min, optimized["load_power_w"], color="#7B6DAA", lw=1.4, ls="--", label="Total load: optimized")
    axs[0].set_ylabel("Power (W)"); axs[0].set_title("Electrical Power Balance")
    axs[0].grid(alpha=0.25); axs[0].legend(fontsize=7.5, ncol=2, loc="upper center", bbox_to_anchor=(0.5, -0.20))
    axs[1].plot(t_min, baseline["soc"], label="Baseline SOC", color="#277DA1", lw=1.8)
    axs[1].plot(t_min, optimized["soc"], label="Optimized SOC", color="#E07A2D", lw=1.8)
    axs[1].axhline(cfg.minimum_soc_reserve, color="#B33A3A", ls=":", label=f"SOC reserve ({cfg.minimum_soc_reserve:.0%})")
    axs[1].set_xlabel("Time from orbit start (min)"); axs[1].set_ylabel("Battery SOC (fraction)")
    axs[1].set_ylim(0, 1.02); axs[1].grid(alpha=0.25); axs[1].legend(fontsize=8, loc="best")
    fig.tight_layout()
    p = FIG_DIR / "power_and_soc.png"; fig.savefig(p, dpi=180); plt.close(fig); saved.append(p)

    # 4. Feasibility map: minimum SOC over the orbit for candidate windows.
    fig, ax = plt.subplots(figsize=(9.0, 5.6))
    x = np.asarray(candidates["starts_s"]) / 60.0
    y = np.asarray(candidates["durations_s"]) / 60.0
    z = np.asarray(candidates["min_soc"])
    image = ax.pcolormesh(x, y, z, shading="nearest", cmap="viridis", vmin=0.25, vmax=0.70)
    fig.colorbar(image, ax=ax, label="Minimum SOC during orbit")
    ax.contour(x, y, z, levels=[cfg.minimum_soc_reserve], colors=["#D43D3D"], linewidths=1.8)
    terminal_bad = (np.asarray(candidates["final_soc"]) < cfg.terminal_soc_reserve) & np.isfinite(np.asarray(candidates["final_soc"]))
    bad_i, bad_j = np.where(terminal_bad & (z >= cfg.minimum_soc_reserve))
    if len(bad_i):
        ax.scatter(x[bad_j], y[bad_i], marker="x", color="black", s=12, alpha=0.55, label="Fails terminal SOC reserve")
    ax.scatter([float(optimized["observation_start_min"])], [float(optimized["observation_duration_min"])],
               marker="*", s=170, color="white", edgecolor="black", label="Selected schedule")
    ax.set_xlabel("Observation start time (min)"); ax.set_ylabel("Observation duration (min)")
    ax.set_title(f"Schedule Search: SOC Feasibility (terminal SOC >= {cfg.terminal_soc_reserve:.0%})")
    ax.grid(alpha=0.15); ax.legend()
    fig.tight_layout()
    p = FIG_DIR / "schedule_feasibility_map.png"; fig.savefig(p, dpi=180); plt.close(fig); saved.append(p)

    # 5. Maximum feasible observation time versus reserve requirement.
    fig, ax = plt.subplots(figsize=(7.8, 4.8))
    reserves = [float(v["reserve"]) for v in tradeoff]
    durations = [np.nan if v["best_duration_min"] is None else float(v["best_duration_min"]) for v in tradeoff]
    ax.plot(reserves, durations, marker="o", lw=2.0, color="#347B98")
    ax.set_xlabel("Required minimum SOC")
    ax.set_ylabel("Maximum feasible observation time (min)")
    ax.set_title("Mission-Science / Battery-Reserve Trade-off")
    ax.grid(alpha=0.25)
    fig.tight_layout()
    p = FIG_DIR / "reserve_tradeoff.png"; fig.savefig(p, dpi=180); plt.close(fig); saved.append(p)
    return saved


def write_latex_paper(
    summary: Dict[str, object],
    baseline: Dict[str, np.ndarray | float],
    optimized: Dict[str, np.ndarray | float],
    out_path: Path,
) -> None:
    base_min = float(baseline["observation_duration_s"]) / 60.0
    opt_min = float(optimized["observation_duration_s"]) / 60.0
    increase = 100.0 * (opt_min / base_min - 1.0) if base_min > 0 else float("nan")
    start = float(optimized["observation_start_min"])
    paper = r'''\documentclass[10pt,a4paper]{article}
\usepackage[margin=0.78in]{geometry}
\usepackage{amsmath,amssymb,booktabs,graphicx,siunitx,hyperref,caption}
\usepackage{float}
\hypersetup{colorlinks=true,linkcolor=blue,urlcolor=blue,citecolor=blue}
\title{SpaceEndure: A Demonstration Pipeline for Coupled Spacecraft Attitude-Mode and Energy-Scheduling Optimization}
\author{Mustafa Elnahass\\\small Beijing Institute of Technology}
\date{Demo study -- not a validated spacecraft design}
\begin{document}
\maketitle
\begin{abstract}
This paper presents SpaceEndure, a compact, reproducible demonstration pipeline for studying the interaction between spacecraft attitude modes and electrical energy management during a low-Earth-orbit (LEO) mission. A circular planar orbit, cylindrical Earth-shadow model, one-axis attitude response, body-mounted solar-array model, simplified battery energy balance, and payload observation load are coupled in a single simulation. A deterministic grid search selects the start time and duration of one contiguous nadir-observation window to maximize payload operating time subject to a battery state-of-charge (SOC) reserve. In the illustrative reference case, the baseline schedule provides BASE_MIN minutes of observation, while the optimized schedule provides OPT_MIN minutes, subject to a prescribed minimum SOC of RESERVE throughout the orbit and a terminal SOC requirement of TERMINAL_RESERVE. The result is a software demonstration of mission-mode scheduling, not evidence of flight performance or a validated spacecraft digital twin. All component values are declared assumptions and require mission-specific verification.
\end{abstract}

\section{Introduction}
A spacecraft electrical power subsystem must balance generation, storage and loads, while attitude affects the orientation of body-mounted solar arrays and the ability to perform payload observations. NASA's small-spacecraft technology overview describes the electrical power subsystem as encompassing generation, storage and distribution, and notes the role of solar arrays, batteries and power-management hardware \cite{nasa_power}. The purpose of this prototype is to demonstrate, in one transparent pipeline, how a simple operational-mode decision can affect attitude response, solar incidence, power balance and available payload time.

The demonstration is intentionally limited. It does not propose a new spacecraft-control algorithm, and it does not represent a high-fidelity power-system or attitude-control design. Its contribution is a compact educational workflow with explicit assumptions, reproducible outputs and a schedule-optimization example.

\section{Reference Mission and Models}
\subsection{Circular orbit and eclipse geometry}
The spacecraft is placed in a circular orbit of radius $r=R_E+h$. Under a two-body approximation, the mean motion and orbital period are
\begin{equation}
 n=\sqrt{\frac{\mu_E}{r^3}}, \qquad T=\frac{2\pi}{n}.
\end{equation}
The orbit is represented in a fixed inertial plane. A cylindrical umbra approximation declares eclipse when the spacecraft is behind Earth relative to the Sun and its perpendicular distance from the Sun-Earth axis is less than $R_E$.

\subsection{Attitude modes and one-axis response}
Two idealized modes are considered: (i) nadir observation, in which the payload boresight tracks the local nadir direction, and (ii) Sun-tracking power mode, in which the boresight is directed anti-sun so that a single body-fixed panel normal faces the Sun. The planar attitude coordinate $\theta$ follows
\begin{equation}
 I_z\ddot{\theta}=\tau, \qquad
 \tau=\operatorname{sat}_{\tau_{\max}}\left[K_p\,\mathrm{wrap}(\theta_d-\theta)-K_d\dot{\theta}\right].
\end{equation}
This is a simplified torque-limited tracking model. It is not a full three-axis quaternion model, and wheel momentum storage, unloading, actuator electrical maps and coupled disturbance torques are omitted.

\subsection{Solar generation and battery balance}
The array output is approximated by
\begin{equation}
 P_{SA}=\chi_{sun} P_{SA,0}\max\left(0,\cos(\theta_{panel}-\theta_{sun})\right),
\end{equation}
where $\chi_{sun}$ is zero in eclipse and one otherwise. Total load is the sum of bus, payload and attitude-control power. The battery energy state is updated as
\begin{equation}
 E_{k+1}=\operatorname{clip}\left[E_k+\frac{\Delta t}{3600}
 \left(\eta_c\max(P_{SA}-P_L,0)-\frac{\max(P_L-P_{SA},0)}{\eta_d}\right),
 0,E_{max}\right],
\end{equation}
with $E$ in Wh and powers in W. This first-order model uses constant charge and discharge efficiencies and does not model voltage, temperature, degradation, current limits or detailed power electronics.

\section{Schedule Optimization}
The schedule is restricted to one contiguous observation window with start time $t_0$ and duration $D$. A deterministic grid search maximizes observation duration:
\begin{equation}
 \max_{t_0,D}\quad D
 \quad\text{subject to}\quad \min_{t\in[0,T]}\mathrm{SOC}(t)\geq \mathrm{SOC}_{min},\quad \mathrm{SOC}(T)\geq \mathrm{SOC}_{terminal},
\end{equation}
with $0\leq t_0$, $D\geq D_{min}$ and $t_0+D\leq T$. The attitude and power model is simulated for each candidate schedule. The search is deliberately transparent and is not claimed to be globally optimal for general mixed-integer attitude/payload scheduling problems.

\section{Illustrative Results}
The reference orbit has an altitude of ALT_KM km and a period of PERIOD_MIN minutes. The baseline uses a fixed OBS_BASE_MIN-minute observation window beginning at BASE_START_MIN minutes. The selected schedule starts at OPT_START_MIN minutes and provides OPT_MIN minutes of observation, with minimum and final SOC values of MIN_SOC and FINAL_SOC, respectively.

\begin{table}[H]
\centering
\caption{Illustrative one-orbit scheduling results.}
\begin{tabular}{lrrrr}
\toprule
Case & Observation (min) & Start (min) & Minimum SOC & Final SOC\\
\midrule
Fixed baseline & BASE_MIN & BASE_START_MIN & BASE_MINSOC & BASE_FINALSOC\\
Optimized schedule & OPT_MIN & OPT_START_MIN & MIN_SOC & FINAL_SOC\\
\bottomrule
\end{tabular}
\end{table}

\begin{figure}[H]\centering
\includegraphics[width=0.78\linewidth]{figures/orbit_eclipse.png}
\caption{Planar reference orbit and cylindrical eclipse classification.}\end{figure}
\begin{figure}[H]\centering
\includegraphics[width=0.95\linewidth]{figures/attitude_schedule.png}
\caption{Attitude response and observation-mode scheduling.}\end{figure}
\begin{figure}[H]\centering
\includegraphics[width=0.95\linewidth]{figures/power_and_soc.png}
\caption{Solar generation, total electrical load and battery SOC.}\end{figure}
\begin{figure}[H]\centering
\includegraphics[width=0.95\linewidth]{figures/schedule_feasibility_map.png}
\caption{Minimum-SOC feasibility across candidate observation windows.}\end{figure}
\begin{figure}[H]\centering
\includegraphics[width=0.82\linewidth]{figures/reserve_tradeoff.png}
\caption{Maximum feasible payload observation time versus required SOC reserve.}\end{figure}

\section{Discussion and Limitations}
The example demonstrates that payload opportunity cannot be assessed independently of spacecraft attitude and power generation: changing the observation window changes the pointing command, the panel incidence history, attitude-control demand and battery trajectory. The grid search can expose the trade-off between longer payload operation and a specified SOC reserve. However, the numerical result is specific to the illustrative parameters and one orbit. It should not be generalized to operational satellites.

Important omissions include three-axis quaternion attitude, realistic reaction-wheel dynamics and momentum saturation, disturbance torques, flexible appendages, detailed solar-array strings and degradation, battery equivalent-circuit behaviour, thermal coupling, eclipse penumbra, solar beta-angle variation, orbit perturbations, payload pointing accuracy and data-volume constraints. The model also treats solar-array orientation with a single planar panel normal. These should be added progressively and validated against reference models or mission data before any engineering conclusion is made.

\section{Conclusion}
SpaceEndure provides a compact demonstration of a spacecraft mission-analysis pipeline that combines orbital geometry, a simplified attitude response, eclipse-dependent solar power, battery energy accounting and observation-schedule optimization. Its value at this stage is educational and architectural: it provides a clear starting point for later work on quaternion attitude dynamics, spacecraft ADCS, detailed electrical-power models and multi-objective mission scheduling.

\begin{thebibliography}{9}
\bibitem{nasa_power} NASA Small Spacecraft Systems Virtual Institute, ``State-of-the-Art of Small Spacecraft Technology: Power Subsystems,'' NASA, 2026. \url{https://www.nasa.gov/smallsat-institute/sst-soa/power-subsystems/}.
\bibitem{wertz} J. R. Wertz, ed., \emph{Spacecraft Attitude Determination and Control}. Dordrecht: D. Reidel, 1978.
\bibitem{larson} W. J. Larson and J. R. Wertz, eds., \emph{Space Mission Analysis and Design}, 3rd ed. Microcosm Press, 1999.
\bibitem{curtis} H. D. Curtis, \emph{Orbital Mechanics for Engineering Students}, 4th ed. Butterworth-Heinemann, 2020.
\end{thebibliography}
\end{document}
'''
    replacements = {
        "BASE_MIN": f"{base_min:.1f}",
        "OPT_MIN": f"{opt_min:.1f}",
        "RESERVE": f"{float(summary['reserve']):.0%}",
        "TERMINAL_RESERVE": f"{float(summary['terminal_reserve']):.0%}",
        "ALT_KM": f"{float(summary['altitude_km']):.0f}",
        "PERIOD_MIN": f"{summary['orbital_period_min']:.2f}",
        "OBS_BASE_MIN": f"{base_min:.1f}",
        "BASE_START_MIN": f"{summary['baseline_start_min']:.1f}",
        "OPT_START_MIN": f"{start:.1f}",
        "MIN_SOC": f"{float(optimized['min_soc']):.3f}",
        "FINAL_SOC": f"{float(optimized['final_soc']):.3f}",
        "BASE_MINSOC": f"{float(baseline['min_soc']):.3f}",
        "BASE_FINALSOC": f"{float(baseline['final_soc']):.3f}",
    }
    for key, value in replacements.items():
        paper = re.sub(r"\b" + re.escape(key) + r"\b", value, paper)
    out_path.write_text(paper, encoding="utf-8")


def write_markdown_report(
    summary: Dict[str, object],
    baseline: Dict[str, np.ndarray | float],
    optimized: Dict[str, np.ndarray | float],
    figures: List[Path],
    out_path: Path,
) -> None:
    def mins(x: float) -> float:
        return x / 60.0
    base_obs = mins(float(baseline["observation_duration_s"]))
    opt_obs = mins(float(optimized["observation_duration_s"]))
    uplift = 100.0 * (opt_obs / base_obs - 1.0) if base_obs else 0.0
    fig_lines = "\n".join(f"![{p.stem}](figures/{p.name})" for p in figures)
    md = f'''# SpaceEndure Demonstration Report

**Project:** SpaceEndure - Spacecraft Mission Energy and Attitude-Scheduling Demo  
**Author:** Mustafa Elnahass  
**Status:** Educational simulation prototype; not flight-validated.

## 1. Purpose

This one-pipeline demo combines a simplified circular LEO orbit, eclipse geometry, one-axis attitude-mode tracking, body-mounted solar-array incidence, battery energy balance and a schedule optimizer. It searches for one contiguous nadir-observation window that maximizes payload operating time while respecting a minimum battery state-of-charge (SOC) reserve.

## 2. Reference case

| Parameter | Value |
|---|---:|
| Orbit altitude | {summary['altitude_km']:.0f} km |
| Circular-orbit period | {summary['orbital_period_min']:.2f} min |
| Simulated eclipse time | {summary['eclipse_duration_min']:.2f} min |
| Battery capacity | {summary['battery_capacity_wh']:.1f} Wh |
| Initial SOC | {summary['initial_soc']:.0%} |
| Minimum SOC reserve | {summary['reserve']:.0%} (throughout orbit) |
| Terminal SOC reserve | {summary['terminal_reserve']:.0%} |
| Solar-array output at normal incidence | {summary['solar_array_max_w']:.1f} W |
| Bus load / payload load | {summary['bus_load_w']:.1f} W / {summary['payload_load_w']:.1f} W |

## 3. Methods

The circular orbit uses the two-body mean motion $n=\\sqrt{{\\mu_E/r^3}}$. Eclipse is approximated using a cylindrical Earth shadow. Attitude is a planar one-axis state governed by a saturated PD torque law. The observation mode points the payload boresight to nadir; the power mode points the panel normal towards the Sun. Solar output is scaled by the positive cosine of incidence and set to zero during eclipse.

The optimizer enumerates candidate start times and observation durations on a {summary['schedule_grid_min']:.0f}-minute grid. Its objective is to maximize observation duration subject to the minimum SOC over the entire orbit being no lower than the specified reserve and terminal SOC meeting a separate reserve requirement.

## 4. Results

| Result | Fixed baseline | Optimized schedule |
|---|---:|---:|
| Observation time | {base_obs:.1f} min | {opt_obs:.1f} min |
| Observation start | {summary['baseline_start_min']:.1f} min | {summary['optimized_start_min']:.1f} min |
| Minimum SOC | {float(baseline['min_soc']):.3f} | {float(optimized['min_soc']):.3f} |
| Final SOC | {float(baseline['final_soc']):.3f} | {float(optimized['final_soc']):.3f} |
| Solar energy generated | {float(baseline['generated_energy_wh']):.2f} Wh | {float(optimized['generated_energy_wh']):.2f} Wh |
| Total electrical load energy | {float(baseline['load_energy_wh']):.2f} Wh | {float(optimized['load_energy_wh']):.2f} Wh |

For this illustrative configuration, the selected schedule increases payload-on time by **{uplift:.1f}%** relative to the fixed baseline while satisfying the same SOC reserve. This is a result of the declared synthetic model and assumptions; it is not a general performance claim.

## 5. Figures

{fig_lines}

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
'''
    out_path.write_text(md, encoding="utf-8")


def create_report_pdf(md_text: str, figures: List[Path], output_pdf: Path, summary: Dict[str, object]) -> None:
    """Create a compact PDF report using ReportLab."""
    from reportlab.lib import colors
    from reportlab.lib.enums import TA_CENTER, TA_LEFT
    from reportlab.lib.pagesizes import A4
    from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
    from reportlab.lib.units import mm
    from reportlab.platypus import (
        SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle, Image as RLImage,
        PageBreak, KeepTogether,
    )

    styles = getSampleStyleSheet()
    styles.add(ParagraphStyle(name="CoverTitle", parent=styles["Title"], fontName="Helvetica-Bold", fontSize=21,
                              leading=25, textColor=colors.HexColor("#17365D"), alignment=TA_CENTER, spaceAfter=12))
    styles.add(ParagraphStyle(name="SubTitle", parent=styles["Normal"], fontName="Helvetica", fontSize=10.5,
                              leading=15, textColor=colors.HexColor("#536273"), alignment=TA_CENTER, spaceAfter=12))
    styles.add(ParagraphStyle(name="Section", parent=styles["Heading2"], fontName="Helvetica-Bold", fontSize=13,
                              leading=16, textColor=colors.HexColor("#17365D"), spaceBefore=8, spaceAfter=5))
    styles.add(ParagraphStyle(name="BodyTight", parent=styles["BodyText"], fontName="Helvetica", fontSize=9.1,
                              leading=13, spaceAfter=5))
    styles.add(ParagraphStyle(name="Small", parent=styles["BodyText"], fontName="Helvetica", fontSize=7.8,
                              leading=10, textColor=colors.HexColor("#536273"), spaceAfter=3))

    doc = SimpleDocTemplate(str(output_pdf), pagesize=A4, rightMargin=17*mm, leftMargin=17*mm,
                            topMargin=16*mm, bottomMargin=16*mm)
    story = []
    story.append(Spacer(1, 22*mm))
    story.append(Paragraph("SpaceEndure", styles["CoverTitle"]))
    story.append(Paragraph("Spacecraft Mission Energy and Attitude-Scheduling Demonstration", styles["SubTitle"]))
    story.append(Spacer(1, 8*mm))
    story.append(Paragraph("A compact, reproducible simulation pipeline for a circular LEO reference mission", styles["SubTitle"]))
    story.append(Spacer(1, 8*mm))
    story.append(Paragraph("Author: Mustafa Elnahass<br/>Educational simulation prototype - not flight-validated", styles["SubTitle"]))
    story.append(Spacer(1, 12*mm))
    summary_rows = [
        ["Reference orbit", f"{summary['altitude_km']:.0f} km LEO / {summary['orbital_period_min']:.2f} min period"],
        ["Eclipse", f"{summary['eclipse_duration_min']:.2f} min per orbit (cylindrical approximation)"],
        ["Battery", f"{summary['battery_capacity_wh']:.1f} Wh; initial SOC {summary['initial_soc']:.0%}"],
        ["Reserve", f"Minimum SOC {summary['reserve']:.0%}; terminal SOC {summary['terminal_reserve']:.0%}"],
        ["Baseline payload time", f"{summary['baseline_observation_min']:.1f} min"],
        ["Optimized payload time", f"{summary['optimized_observation_min']:.1f} min"],
        ["Optimized window start", f"{summary['optimized_start_min']:.1f} min after orbit start"],
    ]
    tbl = Table(summary_rows, colWidths=[48*mm, 112*mm])
    tbl.setStyle(TableStyle([
        ("BACKGROUND", (0,0), (0,-1), colors.HexColor("#EAF1F8")),
        ("TEXTCOLOR", (0,0), (0,-1), colors.HexColor("#17365D")),
        ("FONTNAME", (0,0), (0,-1), "Helvetica-Bold"),
        ("FONTNAME", (1,0), (1,-1), "Helvetica"),
        ("FONTSIZE", (0,0), (-1,-1), 8.5),
        ("GRID", (0,0), (-1,-1), 0.35, colors.HexColor("#C7D2DE")),
        ("VALIGN", (0,0), (-1,-1), "MIDDLE"),
        ("LEFTPADDING", (0,0), (-1,-1), 7), ("RIGHTPADDING", (0,0), (-1,-1), 7),
        ("TOPPADDING", (0,0), (-1,-1), 6), ("BOTTOMPADDING", (0,0), (-1,-1), 6),
    ]))
    story.append(tbl)
    story.append(Spacer(1, 10*mm))
    story.append(Paragraph("Purpose", styles["Section"]))
    story.append(Paragraph("SpaceEndure couples a simplified orbit, eclipse geometry, attitude-mode response, solar-array incidence, battery energy balance and an observation-window schedule search. The purpose is to demonstrate a complete spacecraft-oriented computational pipeline in one script or notebook, not to predict the performance of a real satellite.", styles["BodyTight"]))
    story.append(Paragraph("Main result", styles["Section"]))
    uplift = 100.0 * (summary['optimized_observation_min'] / summary['baseline_observation_min'] - 1.0)
    story.append(Paragraph(f"The schedule search increased payload-on time from {summary['baseline_observation_min']:.1f} to {summary['optimized_observation_min']:.1f} minutes ({uplift:.1f}% in this single illustrative case) while maintaining the specified {summary['reserve']:.0%} minimum-SOC constraint. The result depends on the selected assumptions and should not be generalized.", styles["BodyTight"]))
    story.append(PageBreak())
    story.append(Paragraph("1. Model and workflow", styles["Section"]))
    story.append(Paragraph("The orbit is circular and planar. The period is derived from the two-body mean-motion relation. Eclipse is detected with a cylindrical Earth shadow. In SUN_TRACK mode the body-fixed panel normal is pointed toward the Sun; in OBSERVE mode the payload boresight tracks nadir and the panel orientation follows the simplified fixed-body geometry. A saturated one-axis PD torque law tracks the commanded attitude. Electrical load includes bus, payload and a simple attitude-power proxy. Battery SOC is integrated from the solar-generation/load difference using constant charge and discharge efficiencies.", styles["BodyTight"]))
    story.append(Paragraph("The optimizer enumerates start-time and duration pairs for one contiguous observation window. It maximizes observation duration subject to a minimum SOC across the orbit and a terminal-SOC requirement. It is a transparent grid search, not a general mixed-integer or optimal-control solver.", styles["BodyTight"]))
    story.append(Paragraph("2. Orbit and eclipse", styles["Section"]))
    story.append(RLImage(str(FIG_DIR / "orbit_eclipse.png"), width=125*mm, height=103*mm))
    story.append(Paragraph("Figure 1. Circular reference orbit and cylindrical eclipse classification.", styles["Small"]))
    story.append(PageBreak())
    story.append(Paragraph("3. Attitude and electrical power", styles["Section"]))
    story.append(RLImage(str(FIG_DIR / "attitude_schedule.png"), width=165*mm, height=110*mm))
    story.append(Paragraph("Figure 2. One-axis attitude response to the fixed and optimized mode schedules.", styles["Small"]))
    story.append(RLImage(str(FIG_DIR / "power_and_soc.png"), width=165*mm, height=110*mm))
    story.append(Paragraph("Figure 3. Solar generation, total load and battery state of charge.", styles["Small"]))
    story.append(PageBreak())
    story.append(Paragraph("4. Optimization and sensitivity", styles["Section"]))
    story.append(RLImage(str(FIG_DIR / "schedule_feasibility_map.png"), width=165*mm, height=100*mm))
    story.append(Paragraph("Figure 4. Minimum SOC across candidate observation windows; the selected schedule is marked.", styles["Small"]))
    story.append(RLImage(str(FIG_DIR / "reserve_tradeoff.png"), width=145*mm, height=88*mm))
    story.append(Paragraph("Figure 5. Maximum feasible observation time as the reserve requirement changes.", styles["Small"]))
    story.append(PageBreak())
    story.append(Paragraph("5. Assumptions and limitations", styles["Section"]))
    limitations = [
        "Circular two-body orbit; no J2, drag, third-body perturbations or navigation error.",
        "One-axis planar attitude model; not a full quaternion three-axis rigid-body model.",
        "Simplified torque-limited PD attitude response; reaction-wheel momentum storage, saturation and unloading are omitted.",
        "Single body-fixed solar-panel normal; no articulated solar array, string-level model, degradation or detailed power electronics.",
        "Constant bus and payload loads; simplified battery energy capacity and constant efficiencies.",
        "Cylindrical eclipse only; no penumbra, beta-angle variation or thermal coupling.",
        "One contiguous observation window; no data-volume, payload-pointing accuracy or minimum-dwell constraints.",
        "All platform parameters are illustrative placeholders and are not calibrated spacecraft data.",
    ]
    for item in limitations:
        story.append(Paragraph("&bull; " + item, styles["BodyTight"]))
    story.append(Paragraph("Recommended next steps", styles["Section"]))
    story.append(Paragraph("A more advanced version could add quaternion-based three-axis attitude dynamics, reaction-wheel momentum states and disturbance torques, multi-face or articulated solar arrays, battery equivalent-circuit and thermal models, multiple observation windows, data-volume constraints and comparison against a public spacecraft simulation reference. Each subsystem should be verified independently before it is integrated into the wider AeroEndure/SpaceEndure architecture.", styles["BodyTight"]))
    story.append(Paragraph("References", styles["Section"]))
    story.append(Paragraph("NASA Small Spacecraft Systems Virtual Institute, State-of-the-Art of Small Spacecraft Technology: Power Subsystems (2026). J. R. Wertz (ed.), Spacecraft Attitude Determination and Control (1978). W. J. Larson and J. R. Wertz (eds.), Space Mission Analysis and Design, 3rd ed. H. D. Curtis, Orbital Mechanics for Engineering Students, 4th ed.", styles["Small"]))
    story.append(Paragraph("Reproducibility: the accompanying Python script and notebook regenerate the report, figures, CSV/JSON outputs and LaTeX mini-paper using deterministic settings.", styles["Small"]))
    doc.build(story)


def main() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    orbit = build_orbit(CFG)
    period_s = float(orbit["period_s"])

    baseline_start_s = CFG.baseline_observation_start_min * 60.0
    baseline_duration_s = CFG.baseline_observation_duration_min * 60.0
    baseline = simulate_schedule(baseline_start_s, baseline_duration_s, orbit, CFG, keep_history=True)

    candidates = enumerate_schedule_candidates(orbit, CFG)
    best = select_best_schedule(candidates, CFG.minimum_soc_reserve, CFG.terminal_soc_reserve)
    if best is None:
        raise RuntimeError("No feasible observation schedule found for the configured SOC reserve.")
    optimized = simulate_schedule(best["start_s"], best["duration_s"], orbit, CFG, keep_history=True)
    optimized["observation_start_min"] = best["start_s"] / 60.0
    optimized["observation_duration_min"] = best["duration_s"] / 60.0
    baseline["observation_start_min"] = baseline_start_s / 60.0
    baseline["observation_duration_min"] = baseline_duration_s / 60.0

    tradeoff: List[Dict[str, float | None]] = []
    for reserve in CFG.reserve_sweep:
        entry = select_best_schedule(candidates, float(reserve), CFG.terminal_soc_reserve)
        tradeoff.append({
            "reserve": float(reserve),
            "best_duration_min": None if entry is None else entry["duration_s"] / 60.0,
            "best_start_min": None if entry is None else entry["start_s"] / 60.0,
            "min_soc": None if entry is None else entry["min_soc"],
            "final_soc": None if entry is None else entry["final_soc"],
        })

    summary: Dict[str, object] = {
        "project": "SpaceEndure",
        "model_status": "educational demonstration; not flight-validated",
        "altitude_km": CFG.altitude_m / 1000.0,
        "orbital_period_min": period_s / 60.0,
        "eclipse_duration_min": float(np.sum(orbit["eclipse"]) * float(orbit["dt_s"]) / 60.0),
        "battery_capacity_wh": CFG.battery_capacity_wh,
        "initial_soc": CFG.initial_soc,
        "reserve": CFG.minimum_soc_reserve,
        "terminal_reserve": CFG.terminal_soc_reserve,
        "solar_array_max_w": CFG.solar_array_max_w,
        "bus_load_w": CFG.bus_load_w,
        "payload_load_w": CFG.payload_load_w,
        "schedule_grid_min": CFG.schedule_grid_min,
        "baseline_start_min": baseline_start_s / 60.0,
        "baseline_observation_min": float(baseline["observation_duration_s"]) / 60.0,
        "baseline_min_soc": float(baseline["min_soc"]),
        "baseline_final_soc": float(baseline["final_soc"]),
        "optimized_start_min": best["start_s"] / 60.0,
        "optimized_observation_min": float(optimized["observation_duration_s"]) / 60.0,
        "optimized_min_soc": float(optimized["min_soc"]),
        "optimized_final_soc": float(optimized["final_soc"]),
        "baseline_generated_energy_wh": float(baseline["generated_energy_wh"]),
        "optimized_generated_energy_wh": float(optimized["generated_energy_wh"]),
        "baseline_load_energy_wh": float(baseline["load_energy_wh"]),
        "optimized_load_energy_wh": float(optimized["load_energy_wh"]),
        "baseline_attitude_energy_wh": float(baseline["attitude_energy_wh"]),
        "optimized_attitude_energy_wh": float(optimized["attitude_energy_wh"]),
        "tradeoff": tradeoff,
    }

    # Persist main time histories for reproducibility.
    csv_path = OUTPUT_DIR / "SpaceEndure_Time_Histories.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow([
            "time_min", "true_anomaly_deg", "eclipse", "baseline_observe", "optimized_observe",
            "baseline_solar_power_w", "baseline_load_power_w", "baseline_soc",
            "optimized_solar_power_w", "optimized_load_power_w", "optimized_soc",
            "baseline_attitude_rad", "optimized_attitude_rad", "baseline_torque_nm", "optimized_torque_nm",
        ])
        for i, time_s in enumerate(np.asarray(orbit["time_s"])):
            writer.writerow([
                time_s / 60.0,
                math.degrees(float(np.asarray(orbit["true_anomaly_rad"])[i])),
                int(np.asarray(orbit["eclipse"])[i]),
                int(np.asarray(baseline["observation"])[i]),
                int(np.asarray(optimized["observation"])[i]),
                baseline["solar_power_w"][i], baseline["load_power_w"][i], baseline["soc"][i],
                optimized["solar_power_w"][i], optimized["load_power_w"][i], optimized["soc"][i],
                baseline["theta_rad"][i], optimized["theta_rad"][i], baseline["torque_nm"][i], optimized["torque_nm"][i],
            ])

    summary_path = OUTPUT_DIR / "SpaceEndure_Summary.json"
    summary_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    figures = make_figures(orbit, baseline, optimized, candidates, tradeoff, CFG)
    report_md = OUTPUT_DIR / "SpaceEndure_Demo_Report.md"
    write_markdown_report(summary, baseline, optimized, figures, report_md)
    paper_tex = OUTPUT_DIR / "SpaceEndure_Mini_Paper.tex"
    write_latex_paper(summary, baseline, optimized, paper_tex)
    report_pdf = OUTPUT_DIR / "SpaceEndure_Demo_Report.pdf"
    create_report_pdf(report_md.read_text(encoding="utf-8"), figures, report_pdf, summary)

    # Compile mini-paper when a LaTeX engine is present.
    latex_compiled = False
    if shutil.which("pdflatex"):
        for _ in range(2):
            proc = subprocess.run(
                ["pdflatex", "-interaction=nonstopmode", "-halt-on-error", paper_tex.name],
                cwd=OUTPUT_DIR,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
            )
            if proc.returncode != 0:
                (OUTPUT_DIR / "latex_compile.log").write_text(proc.stdout, encoding="utf-8")
                break
        else:
            latex_compiled = (OUTPUT_DIR / "SpaceEndure_Mini_Paper.pdf").exists()

    print("\nSPACEENDURE DEMO COMPLETE")
    print(f"Orbit period: {summary['orbital_period_min']:.2f} min")
    print(f"Eclipse: {summary['eclipse_duration_min']:.2f} min")
    print(f"Baseline observation: {summary['baseline_observation_min']:.1f} min; min/final SOC: {summary['baseline_min_soc']:.3f}/{summary['baseline_final_soc']:.3f}")
    print(f"Optimized observation: {summary['optimized_observation_min']:.1f} min starting at {summary['optimized_start_min']:.1f} min; min/final SOC: {summary['optimized_min_soc']:.3f}/{summary['optimized_final_soc']:.3f}")
    print(f"Constraints: minimum SOC >= {CFG.minimum_soc_reserve:.0%}; terminal SOC >= {CFG.terminal_soc_reserve:.0%}")
    print(f"Outputs: {OUTPUT_DIR.resolve()}")
    print(f"LaTeX PDF compiled: {latex_compiled}")


if __name__ == "__main__":
    main()
