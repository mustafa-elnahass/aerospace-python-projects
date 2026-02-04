# -*- coding: utf-8 -*-
"""AeroEndure FrameWork (Demo)*
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import signal

# ------------------------------------------------------------
# 1) Regenerate Environment Data (with Dryden wind gust model)
# ------------------------------------------------------------

def dryden_filters(Va, Lu, Lv, Lw, sigma_u, sigma_v, sigma_w, dt):
    """Return discrete-time transfer functions (bilinear-transformed) for Dryden gust."""
    s = signal.lti([], [], 1)  # dummy continuous-time system (placeholder trick)

    # define continuous transfer functions manually
    Hu_num, Hu_den = [sigma_u * np.sqrt(2 * Va / Lu)], [1, Va / Lu]
    Hv_num, Hv_den = [sigma_v * np.sqrt(3 * Va / Lv), sigma_v * np.sqrt(3 * Va / Lv) * (Va * np.sqrt(3) / Lv)], [1, 2 * Va / Lv, (Va / Lv)**2]
    Hw_num, Hw_den = [sigma_w * np.sqrt(3 * Va / Lw), sigma_w * np.sqrt(3 * Va / Lw) * (Va * np.sqrt(3) / Lw)],[1, 2 * Va / Lw, (Va / Lw)**2]

    bu, au = signal.cont2discrete((Hu_num, Hu_den), dt, method='bilinear')[:2]
    bv, av = signal.cont2discrete((Hv_num, Hv_den), dt, method='bilinear')[:2]
    bw, aw = signal.cont2discrete((Hw_num, Hw_den), dt, method='bilinear')[:2]
    return (bu.flatten(), au.flatten()), (bv.flatten(), av.flatten()), (bw.flatten(), aw.flatten())

def generate_dryden_gust(N, Va, Lu, Lv, Lw, sigma_u, sigma_v, sigma_w, dt, seed=None):
    """Generate Dryden gust turbulence time histories (u, v, w components)."""
    rng = np.random.default_rng(seed)
    (bu, au), (bv, av), (bw, aw) = dryden_filters(Va, Lu, Lv, Lw, sigma_u, sigma_v, sigma_w, dt)
    wn_u = rng.normal(size=N)
    wn_v = rng.normal(size=N)
    wn_w = rng.normal(size=N)
    uwg = signal.lfilter(bu, au, wn_u)
    vwg = signal.lfilter(bv, av, wn_v)
    wwg = signal.lfilter(bw, aw, wn_w)
    return uwg, vwg, wwg

# mission parameters
total_distance = 10000.0  # m (10 km mission)
N = 100                   # number of sample points
distance = np.linspace(0, total_distance, N)

v_baseline = 15.0         # m/s baseline ground speed
total_time_est = total_distance / v_baseline
dt = total_time_est / (N - 1)

# Dryden parameters (from literature example)
Va_ref = v_baseline
Lu, Lv, Lw = 200.0, 200.0, 50.0
sigma_u, sigma_v, sigma_w = 2.0, 1.5, 0.8

# generate gust data
uwg, vwg, wwg = generate_dryden_gust(N, Va_ref, Lu, Lv, Lw, sigma_u, sigma_v, sigma_w, dt, seed=42)

# along-path (streamwise) wind = u-component
wind_speed_dryden = uwg

# atmospheric properties
altitude = 500.0  # meters
rho0 = 1.225
rho = rho0 * np.exp(-altitude/8500.0) + np.random.rand(N)*0.005
temperature = 15.0 - 0.0065*altitude + np.random.rand(N)*0.2

# create the dataframe
env_df = pd.DataFrame({
    'distance_m': distance,
    'wind_speed_mps': wind_speed_dryden,
    'temperature_C': temperature,
    'air_density': rho
})

# quick plot for verification
plt.figure(figsize=(8,3))
plt.plot(env_df['distance_m'], env_df['wind_speed_mps'], label='Dryden wind gust')
plt.xlabel('Distance (m)')
plt.ylabel('Wind Speed (m/s)')
plt.title('Dryden Turbulence Wind Profile Along Path')
plt.grid(True)
plt.legend()
plt.show()

print(f"✅ Environment regenerated: {len(env_df)} points, mean wind = {env_df['wind_speed_mps'].mean():.2f} m/s")

"""# **Battery Model**"""

# -------------------------
# 3) Shared battery model (simple)
# -------------------------
class LiIonBattery:
    def __init__(self, V_nom=22.2, Q_nom_Ah=10.0):
        self.V_nom = V_nom
        self.Q_nom = Q_nom_Ah
        self.Ecap_Wh = V_nom * Q_nom_Ah

    def soc_trajectory_from_power(self, P_array, dt_array):
        E_seg_Wh = P_array * dt_array / 3600.0
        E_cum = np.cumsum(E_seg_Wh)
        SOC = 1.0 - E_cum / self.Ecap_Wh
        SOC = np.clip(SOC, 0.0, 1.0)
        return SOC, E_seg_Wh, E_cum

bat = LiIonBattery(V_nom=22.2, Q_nom_Ah=10.0)

"""# **UAV Aerodynamics & Structures Module**"""

# -------------------------
# 4) UAV classes
# -------------------------
class FixedWing:
    def __init__(self, mass=5.0, S=0.4, CD0=0.03, k_ind=0.08, eta_prop=0.7, g=9.81):
        self.mass = mass; self.S = S; self.CD0 = CD0; self.k_ind = k_ind; self.eta = eta_prop; self.g = g

    def power_profile(self, v_ground_profile, env_df):
        rho = env_df['air_density'].values
        wind = env_df['wind_speed_mps'].values
        v_ground = np.asarray(v_ground_profile)
        Va = np.maximum(v_ground - wind, 0.1)
        CL_req = 2.0 * self.mass * self.g / (rho * Va**2 * self.S)
        CD = self.CD0 + self.k_ind * CL_req**2
        D = 0.5 * rho * Va**2 * self.S * CD
        T = D
        P_req = T * Va / self.eta
        return Va, P_req

class QuadrotorSimple:
    def __init__(self, mass=3.0, n_rotors=4, rotor_radius=0.15, A_parasitic=0.1, Cd_parasitic=1.0, eta=0.7, g=9.81):
        self.mass = mass; self.n = n_rotors; self.r = rotor_radius
        self.A_disk = n_rotors * np.pi * rotor_radius**2
        self.A_parasitic = A_parasitic; self.Cd_parasitic = Cd_parasitic
        self.eta = eta; self.g = g

    def power_profile(self, v_ground_profile, env_df):
        # rotorcraft approximate model: induced power + parasitic
        rho = env_df['air_density'].values
        wind = env_df['wind_speed_mps'].values
        v_ground = np.asarray(v_ground_profile)
        Va = np.maximum(v_ground - wind, 0.01)
        T = self.mass * self.g  # assume nearly constant thrust to support weight (hover value)
        # add small extra thrust due to parasitic drag at speed (approx)
        D_par = 0.5 * rho * Va**2 * self.A_parasitic * self.Cd_parasitic
        T_total = T + D_par
        # induced velocity (momentum theory)
        vi = np.sqrt(T_total / (2.0 * rho * self.A_disk))
        P_ind = T_total * vi
        # approximate profile power (scales with rotor speed); use small constant fraction
        P_profile = 0.1 * P_ind
        # parasitic power due to forward flight (rough)
        P_par = D_par * Va
        P_req = (P_ind + P_profile + P_par) / self.eta
        return Va, P_req

# create instances
fw = FixedWing(mass=5.0, S=0.4, CD0=0.03, k_ind=0.08, eta_prop=0.7)
qr = QuadrotorSimple(mass=3.0, n_rotors=4, rotor_radius=0.15, A_parasitic=0.12, Cd_parasitic=1.0, eta=0.7)

"""# **Optimization Module**"""

# 5) Utility: compute dt array from v_ground profile
# -------------------------
def compute_dt_from_distance(distance_array, v_ground_profile):
    dx = np.diff(distance_array, prepend=distance_array[0])
    v_ground = np.maximum(np.asarray(v_ground_profile), 0.1)
    dt = dx / v_ground
    return dt

# -------------------------
# 6) Optimizers (primary, secondary, MPC-style receding horizon)
# -------------------------
# Primary full-horizon unconstrained (box) optimizer
def optimize_full_horizon(uav_obj, env_df, v_bounds=(8.0, 28.0), v_init=None):
    N = len(env_df)
    if v_init is None:
        v_init = np.full(N, v_baseline)
    distance_arr = env_df['distance_m'].values
    def energy_obj(v_profile):
        Va, P = uav_obj.power_profile(v_profile, env_df)
        dt = compute_dt_from_distance(distance_arr, v_profile)
        E_seg = P * dt / 3600.0
        return np.sum(E_seg)
    bounds = [v_bounds]*N
    res = minimize(energy_obj, x0=v_init, bounds=bounds, method='L-BFGS-B', options={'maxiter':300})
    return res.x, res

# Secondary smoothed + time-constrained optimizer (SLSQP)
def optimize_smoothed_time(uav_obj, env_df, v_bounds=(8.0, 28.0), v_init=None, lam=1e-2, time_frac=1.05):
    N = len(env_df)
    if v_init is None:
        v_init = np.full(N, v_baseline)
    distance_arr = env_df['distance_m'].values
    baseline_time = np.sum(np.diff(distance_arr, prepend=0) / v_baseline)
    T_max = baseline_time * time_frac
    def obj(v_profile):
        v = np.clip(v_profile, 5.0, 30.0)
        Va, P = uav_obj.power_profile(v, env_df)
        dt = compute_dt_from_distance(distance_arr, v)
        E_seg = P * dt / 3600.0
        E_total = np.sum(E_seg)
        smooth_pen = lam * np.sum(np.diff(v)**2)
        return E_total + smooth_pen
    def cons_time(v_profile):
        v = np.clip(v_profile, 5.0, 30.0)
        dx = np.diff(distance_arr, prepend=0)
        total_time = np.sum(dx / v)
        return T_max - total_time
    cons = ({'type': 'ineq', 'fun': cons_time})
    bounds = [v_bounds]*N
    res = minimize(obj, x0=v_init, bounds=bounds, constraints=cons, method='SLSQP', options={'maxiter':500})
    return res.x, res

# MPC-style receding-horizon optimizer (small horizon solved repeatedly)
def optimize_mpc_receding(uav_obj, env_df, v_bounds=(8.0,28.0), horizon=10):
    N = len(env_df)
    v_profile = np.full(N, v_baseline)
    distance_arr = env_df['distance_m'].values

    for i in range(N):
        # define horizon window
        h_end = min(i + horizon, N)
        H = h_end - i
        # initial guess for horizon = current baseline slice
        x0 = v_profile[i:h_end].copy()
        # objective for horizon
        def obj_h(v_h):
            v_full = v_profile.copy()
            v_full[i:h_end] = v_h
            Va, P = uav_obj.power_profile(v_full, env_df)
            dt = compute_dt_from_distance(distance_arr, v_full)
            E_seg = P * dt / 3600.0
            # cost: sum energy over horizon
            return np.sum(E_seg[i:h_end]) + 1e-3*np.sum(np.diff(v_h)**2)
        bounds = [v_bounds]*H
        # small local optimization
        res = minimize(obj_h, x0=x0, bounds=bounds, method='L-BFGS-B', options={'maxiter':200})
        if res.success:
            v_profile[i] = res.x[0]  # apply first control
            # optionally warm-start next
            if H>1:
                v_profile[i+1:h_end] = res.x[1:]
    # final solve finished
    return v_profile, None

"""# **Simulation Results (Baseline Vs Optimized)**"""

# -------------------------
# 7) Run optimizations for both UAVs and collect results
# -------------------------
uavs = {'FixedWing': fw, 'Quadrotor': qr}
results = {}

for name, u in uavs.items():
    print(f"\n--- Running for {name} ---")
    # baseline
    baseline_speed = np.full(len(env_df), v_baseline)
    Va_b, P_b = u.power_profile(baseline_speed, env_df)
    dt_b = compute_dt_from_distance(env_df['distance_m'].values, baseline_speed)
    SOC_b, E_seg_b, E_cum_b = bat.soc_trajectory_from_power(P_b, dt_b)
    E_tot_b = E_cum_b[-1]

    # primary
    v_opt1, res1 = optimize_full_horizon(u, env_df)
    Va1, P1 = u.power_profile(v_opt1, env_df)
    dt1 = compute_dt_from_distance(env_df['distance_m'].values, v_opt1)
    SOC1, Eseg1, Ecum1 = bat.soc_trajectory_from_power(P1, dt1)
    E_tot1 = Ecum1[-1]
    saved1 = 100*(1 - E_tot1 / E_tot_b)

    # secondary
    v_opt2, res2 = optimize_smoothed_time(u, env_df, lam=1e-2, time_frac=1.05)
    Va2, P2 = u.power_profile(v_opt2, env_df)
    dt2 = compute_dt_from_distance(env_df['distance_m'].values, v_opt2)
    SOC2, Eseg2, Ecum2 = bat.soc_trajectory_from_power(P2, dt2)
    E_tot2 = Ecum2[-1]
    saved2 = 100*(1 - E_tot2 / E_tot_b)

    # mpc style
    v_opt3, res3 = optimize_mpc_receding(u, env_df, horizon=12)
    Va3, P3 = u.power_profile(v_opt3, env_df)
    dt3 = compute_dt_from_distance(env_df['distance_m'].values, v_opt3)
    SOC3, Eseg3, Ecum3 = bat.soc_trajectory_from_power(P3, dt3)
    E_tot3 = Ecum3[-1]
    saved3 = 100*(1 - E_tot3 / E_tot_b)

    results[name] = {
        'baseline': {'v': baseline_speed, 'Va': Va_b, 'P': P_b, 'SOC': SOC_b, 'E_tot': E_tot_b},
        'primary': {'v': v_opt1, 'Va': Va1, 'P': P1, 'SOC': SOC1, 'E_tot': E_tot1, 'res':res1},
        'secondary': {'v': v_opt2, 'Va': Va2, 'P': P2, 'SOC': SOC2, 'E_tot': E_tot2, 'res':res2},
        'mpc': {'v': v_opt3, 'Va': Va3, 'P': P3, 'SOC': SOC3, 'E_tot': E_tot3, 'res':res3},
    }
    print(f"{name} energies (Wh): baseline {E_tot_b:.3f}, primary {E_tot1:.3f} ({saved1:.1f}% saved), secondary {E_tot2:.3f} ({saved2:.1f}%), mpc {E_tot3:.3f} ({saved3:.1f}%)")

# -------------------------
# 8) Plot comparison grids (for each UAV)
# -------------------------
for name, data in results.items():
    plt.figure(figsize=(12,9))
    dist = env_df['distance_m'].values

    plt.suptitle(f"{name} — Baseline vs Primary vs Secondary vs MPC")

    plt.subplot(2,2,1)
    plt.plot(dist, data['baseline']['v'], label='Baseline')
    plt.plot(dist, data['primary']['v'], '--', label='Primary Opt')
    plt.plot(dist, data['secondary']['v'], '--', label='Secondary Opt')
    plt.plot(dist, data['mpc']['v'], '--', label='MPC Opt')
    plt.title('Ground Speed (m/s)'); plt.xlabel('Distance (m)'); plt.ylabel('v_g'); plt.legend(); plt.grid(True)

    plt.subplot(2,2,2)
    plt.plot(dist, data['baseline']['Va'], label='Baseline')
    plt.plot(dist, data['primary']['Va'], '--', label='Primary Opt')
    plt.plot(dist, data['secondary']['Va'], '--', label='Secondary Opt')
    plt.plot(dist, data['mpc']['Va'], '--', label='MPC Opt')
    plt.title('Airspeed (m/s)'); plt.xlabel('Distance (m)'); plt.ylabel('V_a'); plt.legend(); plt.grid(True)

    plt.subplot(2,2,3)
    plt.plot(dist, data['baseline']['P'], label='Baseline')
    plt.plot(dist, data['primary']['P'], '--', label='Primary Opt')
    plt.plot(dist, data['secondary']['P'], '--', label='Secondary Opt')
    plt.plot(dist, data['mpc']['P'], '--', label='MPC Opt')
    plt.title('Power (W)'); plt.xlabel('Distance (m)'); plt.ylabel('Power'); plt.legend(); plt.grid(True)

    plt.subplot(2,2,4)
    plt.plot(dist, data['baseline']['SOC'], label='Baseline')
    plt.plot(dist, data['primary']['SOC'], '--', label='Primary Opt')
    plt.plot(dist, data['secondary']['SOC'], '--', label='Secondary Opt')
    plt.plot(dist, data['mpc']['SOC'], '--', label='MPC Opt')
    plt.title('SOC (fraction)'); plt.xlabel('Distance (m)'); plt.ylabel('SOC'); plt.legend(); plt.grid(True)

    plt.tight_layout(rect=[0,0,1,0.96])
    plt.show()
