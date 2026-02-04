import numpy as np
import pandas as pd
import os
import json

# ==========================================
# REFERENCES
# ==========================================
# [1] K. Cole and A. Wickenheiser, “Spatio-Temporal Wind Modeling for UAV Simulations,” arXiv:1905.09954, May 2019.
# [2] J. C. D. Siqueira, “Modeling of Wind Phenomena and Analysis of Their Effects on UAV Trajectory Tracking Performance,” M.S. thesis, Dept. Aerosp. Eng., West Virginia Univ., Morgantown, WV, USA, 2017.
# [3] J. D. C. Siqueira, M. G. Perhinschi, and G. Al-Sinbol, “Simplified atmospheric model for UAV simulation and evaluation,” Int. J. Intell. Unmanned Syst., vol. 5, no. 2/3, pp. 63–82, 2017.

# ==========================================
# 1. CALM ATMOSPHERE (BASE CLASS)
# ==========================================
class BaseEnvironment:
    """
    Calm Atmosphere: Standard, ISA-like model with little to no turbulence.
    Implements standard International Standard Atmosphere (ISA) equations.
    """
    def __init__(self, air_density=None, temperature=None, pressure=None, seed=42, csv_path=None):
        self.rng = np.random.RandomState(seed)
        self.time = 0.0

        # Default to ISA conditions at sea level if not provided
        self.air_density = air_density if air_density is not None else 1.225 # kg/m^3
        self.temperature = temperature if temperature is not None else 288.15  # K
        self.pressure = pressure if pressure is not None else 101325        # Pa

    def update_state(self, t, position):
        """
        Updates the environmental state.
        Base environment has zero wind vector.
        """
        return {
            "wind_vec": np.array([0.0, 0.0, 0.0]),
            "air_density": self.air_density,
            "temperature": self.temperature,
            "pressure": self.pressure,
            "humidity": 0.5,
            "irradiance": 800,
            "altitude": position[2]
        }

    def step(self, dt, position):
        self.time += dt
        return self.update_state(self.time, position)

# ==========================================
# 2. WINDY ENVIRONMENT (DETERMINISTIC)
# ==========================================
class WindyEnvironment(BaseEnvironment):
    """
    Deterministic varying wind.
    Implements Logarithmic Mean Wind Profile [1] and 1-Cos Discrete Gusts [1, 3].
    """
    def __init__(self, base_speed=5.0, gust_prob=0.005, surface_roughness=0.1, **kwargs):
        super().__init__(**kwargs)

        # Wind Parameters
        self.base_speed = base_speed  # Reference wind speed at 20ft (6m) [1]
        self.gust_prob = gust_prob    # Probability of gust occurrence
        self.z0 = surface_roughness  # Surface roughness length z0 (m) [1]

        # Constants
        self.k_von = 0.42             # Von Karman constant [1]
        self.z_ref = 6.0              # Reference height (approx 20ft) [1]

        # Active gust state
        self.active_gust = None

    def _get_mean_wind(self, altitude):
        """
        Calculates wind speed based on altitude using Logarithmic Profile.
        Ref: [1] Eq 2.1: u(z) = (u*/k) * ln(z/z0)
        """
        if altitude <= self.z0: altitude = self.z0 + 0.01

        # Calculate friction velocity u*
        u_star = (self.k_von * self.base_speed) / np.log(self.z_ref / self.z0)

        # Calculate wind at altitude z
        u_z = (u_star / self.k_von) * np.log(altitude / self.z0)

        # Assuming wind is blowing primarily in the +X direction
        return np.array([u_z, 0.0, 0.0])

    def _get_gust(self, t, mean_speed):
        """
        Calculates discrete gust magnitude using 1-cos shape.
        Ref: [1] Fig 1.2A, [3] Eq 28.
        """
        # Check for gust start
        if self.active_gust is None:
            if self.rng.rand() < self.gust_prob:
                # Amplitude linearly related to mean wind [1] Eq 6.1
                amp = (52/43) * mean_speed - (1/8)
                if amp < 0: amp = 0

                # Random duration between 2s and 5s
                dur = self.rng.uniform(2.0, 5.0)
                self.active_gust = {'start': t, 'amp': amp, 'dur': dur}

        # Calculate current gust value if active
        if self.active_gust:
            dt = t - self.active_gust['start']
            if dt > self.active_gust['dur']:
                self.active_gust = None
                return 0.0

            # 1-Cos Gust Shape: 0.5 * (1 - cos(2*pi * t / T))
            return self.active_gust['amp'] * 0.5 * (1 - np.cos(2 * np.pi * dt / self.active_gust['dur']))

        return 0.0

    def update_state(self, t, position):
        state = super().update_state(t, position)

        # 1. Calculate Mean Wind (Logarithmic Profile)
        mean_vec = self._get_mean_wind(position[2])

        # 2. Add Gust (in X direction)
        gust_mag = self._get_gust(t, mean_vec[0])
        gust_vec = np.array([gust_mag, 0.0, 0.0])

        state["wind_vec"] = mean_vec + gust_vec
        return state

# ==========================================
# 3. TURBULENT ENVIRONMENT (STOCHASTIC)
# ==========================================
class TurbulentEnvironment(WindyEnvironment):
    """
    Uses Dryden or Von Kármán turbulence models.
    Refs:
    - Von Kármán: [1] Table 3.1, Eq 4.14
    - Dryden: [3] Eq 20-22
    """
    def __init__(self, turbulence_model='Dryden', turbulence_intensity='medium', **kwargs):
        super().__init__(**kwargs)

        self.turb_model = turbulence_model    # 'Dryden' or 'VonKarman'
        self.intensity = turbulence_intensity # 'light', 'medium', 'severe'

        # Setup Von Karman specific parameters (Phase pre-calculation)
        if self.turb_model == 'VonKarman':
            self._setup_von_karman()

    def _setup_von_karman(self):
        """Pre-calculates random phases for Von Karman spectral synthesis."""
        self.freqs = np.linspace(0.01, 8.0, 100) # 0-8 Hz range [1]
        self.omegas = 2 * np.pi * self.freqs
        self.d_omega = self.omegas[1] - self.omegas[0]
        # Generate random phases psi for spatial/temporal consistency [1] Eq 4.14
        self.psi_u = self.rng.uniform(0, 2*np.pi, 100)
        self.psi_v = self.rng.uniform(0, 2*np.pi, 100)
        self.psi_w = self.rng.uniform(0, 2*np.pi, 100)

    def _get_von_karman_turbulence(self, x, z, t, u_mean):
        """
        Generates spatio-temporal turbulence using Von Kármán PSD.
        Ref: [1] Table 3.1
        """
        # Convert Z to feet (Paper uses imperial for scale lengths)
        z_ft = z / 0.3048

        # 1. Calculate Scale Lengths (L) and Intensities (Sigma) [1] Table 3.1
        denom = (0.177 + 0.000823 * z_ft)**1.2
        Lu_ft = z_ft / denom
        Lw_ft = z_ft

        # Convert L to meters
        L_u = Lu_ft * 0.3048
        L_w = z_ft * 0.3048 # Lw = z approx

        # Intensity
        sigma_w = 0.1 * u_mean
        sigma_u = sigma_w / ((0.177 + 0.000823 * z_ft)**0.4)
        sigma_v = sigma_u

        # 2. Calculate PSD (Power Spectral Density) [1] Table 3.1
        term_a = (2 * sigma_u**2 * L_u) / (np.pi * u_mean)
        scaled_arg = (1.339 * L_u * self.omegas) / u_mean
        Phi = term_a / ((1 + scaled_arg**2)**(5.0/6.0))

        # 3. Spatial Phase (Wavenumber k = omega / u) [1] Eq 5.5
        k = self.omegas / u_mean
        spatial_phase = k * x # Assuming wind in X direction

        # 4. Summation for Time Series [1] Eq 4.14
        turb_u = np.sum(np.sqrt(2 * Phi * self.d_omega) * np.cos(self.omegas * t + spatial_phase + self.psi_u))
        turb_v = np.sum(np.sqrt(2 * Phi * self.d_omega) * np.cos(self.omegas * t + spatial_phase + self.psi_v))
        turb_w = np.sum(np.sqrt(2 * Phi * self.d_omega) * np.cos(self.omegas * t + spatial_phase + self.psi_w))

        return np.array([turb_u, turb_v, turb_w])

    def _get_dryden_turbulence(self, z):
        """
        Generates turbulence using Dryden model (Simplified).
        Ref: [3] Eq 20-22
        """
        z_ft = z / 0.3048

        # Map intensity string to u20 (wind speed at 20ft) in m/s [3]
        u20_map = {'light': 5.14, 'medium': 12.86, 'severe': 20.57}
        u20 = u20_map.get(self.intensity, 12.86)

        if u20 == 0: return np.zeros(3)

        # Intensity Sigma [3] Eq 21
        sigma_w = 0.1 * u20
        sigma_u = sigma_w / ((0.177 + 0.000823 * z_ft)**0.4)

        # Simplified instantaneous noise generation
        return self.rng.randn(3) * np.array([sigma_u, sigma_u, sigma_w])

    def update_state(self, t, position):
        # Get base wind and gusts from parent (WindyEnvironment)
        state = super().update_state(t, position)

        x, y, z = position
        mean_speed = np.linalg.norm(state["wind_vec"])

        # Select Model and Calculate Turbulence
        if self.turb_model == 'VonKarman':
            turb_vec = self._get_von_karman_turbulence(x, z, t, mean_speed)
        else: # Default to Dryden
            turb_vec = self._get_dryden_turbulence(z)

        # Add turbulence to wind vector
        state["wind_vec"] += turb_vec
        return state

# ==========================================
# 4. URBAN ENVIRONMENT (SHEAR & ROUGHNESS)
# ==========================================
class UrbanEnvironment(TurbulentEnvironment):
    """
    Includes Wind Shear Gradients [3] and high surface roughness.
    Ref: [3] Eq 30-36 (Wind Shear Tensor)
    """
    def __init__(self, shear_zones=None, surface_roughness=1.0, **kwargs):
        # Urban implies rough terrain
        super().__init__(surface_roughness=surface_roughness, **kwargs)

        # Define shear zones: List of dicts
        # Example: {'pos': [x,y,z], 'tensor': [[dx,dy,dz]...], 'radius': float}
        self.shear_zones = shear_zones if shear_zones else []

    def _get_shear(self, position):
        """
        Calculates wind shear using spatial gradients (Tensors).
        Ref: [3] Eq 33: W_shear = Gradient_Tensor . Position_Vector
        """
        total_shear = np.zeros(3)

        for zone in self.shear_zones:
            center = np.array(zone['pos'])
            dist = np.linalg.norm(position - center)

            # Check if UAV is inside the shear zone
            if dist < zone['radius']:
                # Vector relative to zone center
                r_rel = position - center

                # Apply Gradient Tensor
                shear_vec = np.dot(zone['tensor'], r_rel)
                total_shear += shear_vec

        return total_shear

    def update_state(self, t, position):
        state = super().update_state(t, position)

        # Add Wind Shear
        shear_vec = self._get_shear(position)
        state["wind_vec"] += shear_vec

        return state

# ==========================================
# 5. CUSTOM ENVIRONMENT (DATASETS)
# ==========================================
class CustomEnvironment(BaseEnvironment):
    """
    Allows user-uploaded environmental datasets (CSV or JSON).
    Interpolates wind data from the file based on position/time.
    """
    def __init__(self, data_path=None, interpolation_method='linear', **kwargs):
        super().__init__(**kwargs)
        self.data_path = data_path
        self.method = interpolation_method

        # Load dataset (Assumes format: t, x, y, z, u, v, w)
        if data_path and os.path.exists(data_path):
            self.raw_data = pd.read_csv(data_path)
            # Simple placeholder for interpolation logic
            print(f"Loaded custom dataset from {data_path}")
        else:
            self.raw_data = None

    def update_state(self, t, position):
        state = super().update_state(t, position)

        # If data exists, update wind_vec based on interpolation
        # (Implementation depends on your specific CSV structure)
        if self.raw_data is not None:
            # Placeholder: Find closest row in CSV
            # state["wind_vec"] = self.interpolate_wind(t, position)
            pass

        return state

# ==========================================
# EXAMPLE USAGE (MAIN BLOCK)
# ==========================================
if __name__ == "__main__":
    print("--- Testing Environment Module ---")

    # 1. Calm Environment
    env_calm = BaseEnvironment()
    state_calm = env_calm.step(0.1, np.array([0,0,10]))
    print(f"Calm Wind: {state_calm['wind_vec']}")

    # 2. Windy Environment (Log Profile + Gust)
    env_windy = WindyEnvironment(base_speed=5.0, surface_roughness=0.1)
    state_windy = env_windy.step(0.1, np.array([0,0,10]))
    print(f"Windy Wind (at 10m): {state_windy['wind_vec']}")

    # 3. Turbulent Environment (Von Karman)
    env_turb_vk = TurbulentEnvironment(turbulence_model='VonKarman', base_speed=10.0)
    state_turb = env_turb_vk.step(0.1, np.array([10,0,10]))
    print(f"Turbulent (Von Karman) Wind: {state_turb['wind_vec']}")

    # 4. Urban Environment (Shear + Turbulent)
    # Define a shear zone tensor (dWind / dPosition)
    # Strong vertical shear (dw/dz) and horizontal shear (du/dx)
    shear_tensor = np.array([
        [0.05, 0.0, 0.0], # du/dx, du/dy, du/dz
        [0.0, 0.0, 0.0], # dv/dx ...
        [0.0, 0.0, 0.1]  # dw/dz (Vertical wind gradient)
    ])
    zone = {'pos': [50, 0, 50], 'tensor': shear_tensor, 'radius': 30}

    env_urban = UrbanEnvironment(shear_zones=[zone], surface_roughness=1.0)
    # Position UAV inside the shear zone
    state_urban = env_urban.step(0.1, np.array([60, 0, 50]))
    print(f"Urban Wind (with shear): {state_urban['wind_vec']}")
