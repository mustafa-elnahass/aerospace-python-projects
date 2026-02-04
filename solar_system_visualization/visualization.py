"""
Solar System Visualization (Experimental Demo Project)
=====================================================

⚠ Disclaimer:
This project is a simplified and experimental visualization tool
built for educational and portfolio demonstration purposes only.

It does NOT represent real orbital mechanics with full accuracy.

Modes Included:
- 2D Animated Orbit Demo (Interactive)
- 3D Orbit View (Experimental / Work in Progress)
- Plotly Interactive Animation (Best Portfolio Mode)

Author: Mustafa El-Nahass
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation

try:
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots
    PLOTLY_AVAILABLE = True
except ImportError:
    PLOTLY_AVAILABLE = False


# ============================================================
# PLANET DATA (Simplified)
# ============================================================

PLANETS = [
    ("Mercury", 0.39, 0.24),
    ("Venus",   0.72, 0.62),
    ("Earth",   1.00, 1.00),
    ("Mars",    1.52, 1.88),
    ("Jupiter", 5.20, 11.86),
    ("Saturn",  9.58, 29.46),
    ("Uranus", 19.22, 84.01),
    ("Neptune",30.05,164.80),
]


# ============================================================
# 2D MATPLOTLIB ANIMATION (FAST DEMO)
# ============================================================

def animate_2d():
    """
    2D Orbit Animation Demo

    Notes:
    - Motion is intentionally sped up for visibility.
    - Circular orbits are assumed.
    - Intended as a visualization demonstration only.
    """

    plt.style.use("dark_background")
    fig, ax = plt.subplots(figsize=(8, 8))

    # Sun
    ax.scatter(0, 0, s=250, label="Sun")

    # Orbit paths
    theta = np.linspace(0, 2*np.pi, 400)
    for name, radius, _ in PLANETS:
        ax.plot(radius*np.cos(theta),
                radius*np.sin(theta),
                "--", alpha=0.4)

    # Planet markers
    dots = []
    for name, _, _ in PLANETS:
        dot, = ax.plot([], [], "o", label=name)
        dots.append(dot)

    # Plot formatting
    ax.set_aspect("equal")
    ax.set_xlim(-32, 32)
    ax.set_ylim(-32, 32)
    ax.set_title("Solar System Orbit Animation (2D Demo)")
    ax.legend(fontsize=7)

    # Speed multiplier (demo purposes)
    SPEED_BOOST = 6.0

    def update(frame):
        for i, (name, radius, period) in enumerate(PLANETS):

            # Faster motion for demonstration
            angle = SPEED_BOOST * 2*np.pi * frame / (150 * period)

            x = radius * np.cos(angle)
            y = radius * np.sin(angle)

            dots[i].set_data([x], [y])

        return dots

    # Animation
    anim = FuncAnimation(
        fig,
        update,
        frames=400,
        interval=30,
        blit=True
    )

    plt.show()


# ============================================================
# 3D VIEW (EXPERIMENTAL MODE)
# ============================================================

def plot_3d():
    """
    Experimental 3D Orbit Visualization

    ⚠ Work in Progress:
    - Currently uses flat circular orbits (z=0).
    - Inclinations + elliptical motion will be added later.
    """

    from mpl_toolkits.mplot3d import Axes3D

    plt.style.use("dark_background")
    fig = plt.figure(figsize=(10, 8))
    ax = fig.add_subplot(111, projection="3d")

    ax.scatter(0, 0, 0, s=300, label="Sun")

    theta = np.linspace(0, 2*np.pi, 400)

    for name, radius, _ in PLANETS:
        x = radius*np.cos(theta)
        y = radius*np.sin(theta)
        z = np.zeros_like(x)

        ax.plot(x, y, z, label=name)

    ax.set_title("Solar System Orbits (3D Experimental View)")
    ax.set_xlabel("X (AU)")
    ax.set_ylabel("Y (AU)")
    ax.set_zlabel("Z (AU)")

    ax.legend(fontsize=7)
    plt.show()


# ============================================================
# PLOTLY INTERACTIVE MODE (BEST PORTFOLIO OUTPUT)
# ============================================================

def interactive_plotly():
    """
    Plotly Interactive Orbit Animation

    Best mode for GitHub + portfolio because it supports:
    - Play / Pause controls
    - Smooth interactive viewing
    """

    if not PLOTLY_AVAILABLE:
        print("Plotly not installed. Run: pip install plotly")
        return

    steps = 250
    time = np.linspace(0, 2*np.pi, steps)

    SPEED_BOOST = 5.0

    frames = []
    for t in range(steps):

        frame_data = []
        for name, radius, period in PLANETS:

            angle = SPEED_BOOST * time[t] / period
            x = radius * np.cos(angle)
            y = radius * np.sin(angle)

            frame_data.append(go.Scatter3d(
                x=[x], y=[y], z=[0],
                mode="markers",
                name=name,
                marker=dict(size=4)
            ))

        frames.append(go.Frame(data=frame_data))

    # Initial positions
    init_data = []
    for name, radius, period in PLANETS:
        init_data.append(go.Scatter3d(
            x=[radius], y=[0], z=[0],
            mode="markers",
            name=name,
            marker=dict(size=4)
        ))

    fig = go.Figure(data=init_data, frames=frames)

    fig.update_layout(
        title="Solar System Interactive Orbit Animation (Demo)",
        template="plotly_dark",
        updatemenus=[dict(
            type="buttons",
            buttons=[
                dict(label="▶ Play",
                     method="animate",
                     args=[None,
                           {"frame": {"duration": 40},
                            "fromcurrent": True}]),
                dict(label="⏸ Pause",
                     method="animate",
                     args=[[None],
                           {"mode": "immediate"}])
            ]
        )]
    )

    fig.show()


# ============================================================
# MAIN MENU
# ============================================================

if __name__ == "__main__":

    print("\nSolar System Visualization (Experimental Demo)")
    print("1 - 2D Orbit Animation (Fast Demo)")
    print("2 - 3D Orbit View (Experimental)")
    print("3 - Interactive Animation (Plotly Best Mode)\n")

    choice = input("Select mode (1/2/3): ")

    if choice == "1":
        animate_2d()
    elif choice == "2":
        plot_3d()
    elif choice == "3":
        interactive_plotly()
    else:
        print("Invalid choice.")
