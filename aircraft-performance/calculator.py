"""
Aircraft Performance Simulator & Calculator
==============================================================

A lightweight fixed-wing aircraft performance simulator written in Python.

This tool models:

- Lift equilibrium (required CL for level flight)
- Drag polar aerodynamic model
- Thrust scaling with altitude density
- Fuel burn coupled to thrust demand
- Stall speed tracking
- Automatic plots + CSV export

Author: Mustafa El-Nahass
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path
import math


# ============================================================
# CONFIGURATION
# ============================================================

OUTPUT_DIR = Path("output")
OUTPUT_DIR.mkdir(exist_ok=True)

G = 9.81
RHO0 = 1.225  # sea-level density

# Aerodynamic defaults
DEFAULT_CD0 = 0.025
DEFAULT_K = 0.04
DEFAULT_CL_MAX = 1.4

# Engine + fuel model defaults
DEFAULT_THRUST_SL = 15000.0        # N
DEFAULT_FUEL_COEFF = 5e-6         # kg/(N*s)

# Simulation safety caps
MAX_VELOCITY = 340.0
MIN_VELOCITY = 5.0


# ============================================================
# ENVIRONMENT MODEL (ISA Fallback)
# ============================================================

def isa_density(h_m: float) -> float:
    """Simple exponential ISA density approximation."""
    H = 8500.0
    return RHO0 * np.exp(-h_m / H)


def generate_demo_environment():
    """
    Generates a synthetic climb environment so the script runs
    even without external atmosphere files.
    """
    N = 250
    time = np.linspace(0, 2500, N)
    altitude = np.linspace(0, 3000, N)
    rho = [isa_density(h) for h in altitude]

    return pd.DataFrame({
        "time_s": time,
        "altitude_m": altitude,
        "rho": rho
    })


# ============================================================
# AIRCRAFT MODEL
# ============================================================

class Aircraft:
    def __init__(
        self,
        mass_kg,
        payload_kg,
        fuel_capacity_kg,
        wing_area_m2,
        cd0=DEFAULT_CD0,
        induced_k=DEFAULT_K,
        cl_max=DEFAULT_CL_MAX,
        thrust_sl=DEFAULT_THRUST_SL,
        fuel_coeff=DEFAULT_FUEL_COEFF,
        v0=70.0
    ):
        self.mass = mass_kg
        self.payload = payload_kg
        self.fuel_capacity = fuel_capacity_kg
        self.fuel = fuel_capacity_kg

        self.S = wing_area_m2
        self.cd0 = cd0
        self.k = induced_k
        self.cl_max = cl_max

        self.thrust_sl = thrust_sl
        self.fuel_coeff = fuel_coeff

        self.velocity = v0

    def total_mass(self):
        return self.mass + self.payload + self.fuel

    def weight(self):
        return self.total_mass() * G

    def required_cl(self, rho):
        """CL needed for level flight equilibrium."""
        return 2 * self.weight() / (rho * self.velocity**2 * self.S)

    def drag_coefficient(self, cl):
        """Drag polar model."""
        return self.cd0 + self.k * cl**2

    def drag(self, rho, cl):
        cd = self.drag_coefficient(cl)
        return 0.5 * rho * self.velocity**2 * self.S * cd

    def lift(self, rho, cl):
        return 0.5 * rho * self.velocity**2 * self.S * cl

    def thrust_available(self, rho):
        """Thrust scaling with density."""
        return self.thrust_sl * (rho / RHO0) ** 0.7

    def stall_speed(self, rho):
        """Stall speed from CLmax."""
        return math.sqrt((2 * self.weight()) / (rho * self.S * self.cl_max))

    def burn_fuel(self, thrust, dt):
        """Fuel flow coupled to thrust demand."""
        burned = self.fuel_coeff * thrust * dt
        burned = min(burned, self.fuel)
        self.fuel -= burned
        return burned


# ============================================================
# SIMULATION LOOP
# ============================================================

def simulate(aircraft: Aircraft, env: pd.DataFrame):

    results = []
    prev_time = env["time_s"].iloc[0]

    distance = 0.0

    for _, row in env.iterrows():

        t = row["time_s"]
        dt = max(t - prev_time, 1e-6)

        rho = row["rho"]
        alt = row["altitude_m"]

        # Aerodynamics
        cl_req = aircraft.required_cl(rho)
        drag = aircraft.drag(rho, cl_req)
        lift = aircraft.lift(rho, cl_req)

        # Propulsion
        thrust = aircraft.thrust_available(rho)

        # Acceleration
        accel = (thrust - drag) / aircraft.total_mass()

        # Integrate velocity
        aircraft.velocity += accel * dt
        aircraft.velocity = np.clip(aircraft.velocity, MIN_VELOCITY, MAX_VELOCITY)

        # Distance traveled
        distance += aircraft.velocity * dt

        # Fuel burn
        fuel_burned = aircraft.burn_fuel(thrust, dt)

        # Stall tracking
        v_stall = aircraft.stall_speed(rho)
        stall_flag = aircraft.velocity < v_stall

        results.append({
            "time_s": t,
            "altitude_m": alt,
            "rho": rho,
            "velocity_mps": aircraft.velocity,
            "lift_N": lift,
            "drag_N": drag,
            "thrust_N": thrust,
            "accel_mps2": accel,
            "fuel_remaining_kg": aircraft.fuel,
            "fuel_burned_kg": fuel_burned,
            "distance_m": distance,
            "stall_speed_mps": v_stall,
            "stall": stall_flag
        })

        if aircraft.fuel <= 0:
            print("Fuel exhausted. Simulation ended.")
            break

        prev_time = t

    return pd.DataFrame(results)


# ============================================================
# PLOTTING
# ============================================================

def plot_results(df: pd.DataFrame):

    # Velocity vs Time
    plt.figure()
    plt.plot(df["time_s"], df["velocity_mps"], label="Velocity")
    plt.plot(df["time_s"], df["stall_speed_mps"], linestyle="--", label="Stall Speed")
    plt.xlabel("Time (s)")
    plt.ylabel("Velocity (m/s)")
    plt.title("Velocity Profile with Stall Margin")
    plt.grid()
    plt.legend()
    plt.savefig(OUTPUT_DIR / "velocity.png", dpi=200)
    plt.show()

    # Thrust vs Drag
    plt.figure()
    plt.plot(df["time_s"], df["thrust_N"], label="Thrust")
    plt.plot(df["time_s"], df["drag_N"], label="Drag")
    plt.xlabel("Time (s)")
    plt.ylabel("Force (N)")
    plt.title("Thrust vs Drag")
    plt.grid()
    plt.legend()
    plt.savefig(OUTPUT_DIR / "forces.png", dpi=200)
    plt.show()

    # Fuel Remaining
    plt.figure()
    plt.plot(df["time_s"], df["fuel_remaining_kg"])
    plt.xlabel("Time (s)")
    plt.ylabel("Fuel Remaining (kg)")
    plt.title("Fuel Burn")
    plt.grid()
    plt.savefig(OUTPUT_DIR / "fuel.png", dpi=200)
    plt.show()


# ============================================================
# MAIN ENTRY POINT
# ============================================================

if __name__ == "__main__":

    print("\nAircraft Performance Simulator (Portfolio Version)\n")

    env = generate_demo_environment()

    aircraft = Aircraft(
        mass_kg=4000,
        payload_kg=200,
        fuel_capacity_kg=600,
        wing_area_m2=25,
        v0=70
    )

    df = simulate(aircraft, env)

    df.to_csv(OUTPUT_DIR / "simulation_results.csv", index=False)
    print("Results saved to output/simulation_results.csv")

    plot_results(df)
    print("Plots saved to output/")
