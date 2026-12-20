#!/usr/bin/env python3
"""Solar System & Interplanetary Mission Visualizer v2.

A small educational astronomy/astrodynamics visualization using JPL's
approximate Keplerian elements (valid 1800-2050). The project is separate from
AeroEndure and SpaceEndure.

Modes:
  1. 2-D heliocentric overview (PNG)
  2. 3-D inclined-orbit overview (PNG)
  3. Interactive Plotly animation (HTML; Plotly optional)

The Earth-Mars Hohmann transfer shown is idealized geometry between circular
orbits. It is not a launch-window solution or a high-fidelity trajectory.
Planet positions are approximate; use JPL Horizons for precision work.
"""
from __future__ import annotations

from dataclasses import dataclass
from datetime import datetime, timezone, timedelta
from pathlib import Path
import json
import math
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

try:
    import plotly.graph_objects as go
    PLOTLY_AVAILABLE = True
except ImportError:
    PLOTLY_AVAILABLE = False

AU_KM = 149_597_870.7
DAY_S = 86_400.0
J2000 = 2451545.0


@dataclass(frozen=True)
class Elements:
    name: str
    a: float       # AU
    adot: float    # AU/century
    e: float
    edot: float
    inc: float     # deg
    incdot: float
    L: float       # deg
    Ldot: float
    varpi: float   # deg
    varpidot: float
    Omega: float   # deg
    Omegadot: float
    color: str
    size: int


# JPL Table 1: approximate Keplerian elements and rates valid 1800-2050.
# Earth's orbital reference is the Earth-Moon barycentre (EM Bary) from JPL.
PLANETS = [
    Elements("Mercury", 0.38709927, 0.00000037, 0.20563593, 0.00001906, 7.00497902, -0.00594749, 252.25032350, 149472.67411175, 77.45779628, 0.16047689, 48.33076593, -0.12534081, "#9b8c81", 6),
    Elements("Venus", 0.72333566, 0.00000390, 0.00677672, -0.00004107, 3.39467605, -0.00078890, 181.97909950, 58517.81538729, 131.60246718, 0.00268329, 76.67984255, -0.27769418, "#d8a85f", 8),
    Elements("Earth-Moon barycentre", 1.00000261, 0.00000562, 0.01671123, -0.00004392, -0.00001531, -0.01294668, 100.46457166, 35999.37244981, 102.93768193, 0.32327364, 0.0, 0.0, "#3b83c5", 9),
    Elements("Mars", 1.52371034, 0.00001847, 0.09339410, 0.00007882, 1.84969142, -0.00813131, -4.55343205, 19140.30268499, -23.94362959, 0.44441088, 49.55953891, -0.29257343, "#c85b45", 8),
    Elements("Jupiter", 5.20288700, -0.00011607, 0.04838624, -0.00013253, 1.30439695, -0.00183714, 34.39644051, 3034.74612775, 14.72847983, 0.21252668, 100.47390909, 0.20469106, "#c69a6b", 12),
    Elements("Saturn", 9.53667594, -0.00125060, 0.05386179, -0.00050991, 2.48599187, 0.00193609, 49.95424423, 1222.49362201, 92.59887831, -0.41897216, 113.66242448, -0.28867794, "#d6bd82", 11),
    Elements("Uranus", 19.18916464, -0.00196176, 0.04725744, -0.00004397, 0.77263783, -0.00242939, 313.23810451, 428.48202785, 170.95427630, 0.40805281, 74.01692503, 0.04240589, "#69b9c5", 10),
    Elements("Neptune", 30.06992276, 0.00026291, 0.00859048, 0.00005105, 1.77004347, 0.00035372, -55.12002969, 218.45945325, 44.96476227, -0.32241464, 131.78422574, -0.00508664, "#446fbd", 10),
]


def datetime_to_jd(dt: datetime) -> float:
    """Convert UTC datetime to Julian Date."""
    if dt.tzinfo is None:
        dt = dt.replace(tzinfo=timezone.utc)
    dt = dt.astimezone(timezone.utc)
    y, m = dt.year, dt.month
    day = dt.day + (dt.hour + (dt.minute + (dt.second + dt.microsecond / 1e6) / 60) / 60) / 24
    if m <= 2:
        y -= 1
        m += 12
    A = math.floor(y / 100)
    B = 2 - A + math.floor(A / 4)
    return math.floor(365.25 * (y + 4716)) + math.floor(30.6001 * (m + 1)) + day + B - 1524.5


def solve_kepler(M_rad: float, eccentricity: float, tol: float = 1e-12, max_iter: int = 30) -> float:
    """Newton solution of E - e sin(E) = M for elliptic orbits."""
    M = (M_rad + math.pi) % (2 * math.pi) - math.pi
    E = M if eccentricity < 0.8 else (math.pi if M >= 0 else -math.pi)
    for _ in range(max_iter):
        f = E - eccentricity * math.sin(E) - M
        fp = 1.0 - eccentricity * math.cos(E)
        step = f / fp
        E -= step
        if abs(step) < tol:
            return E
    raise RuntimeError("Kepler solver did not converge")


def elements_at(elements: Elements, jd: float) -> dict:
    T = (jd - J2000) / 36525.0
    return {
        "a": elements.a + elements.adot * T,
        "e": elements.e + elements.edot * T,
        "inc": math.radians(elements.inc + elements.incdot * T),
        "L": math.radians(elements.L + elements.Ldot * T),
        "varpi": math.radians(elements.varpi + elements.varpidot * T),
        "Omega": math.radians(elements.Omega + elements.Omegadot * T),
    }


def position_ecliptic_au(elements: Elements, jd: float) -> np.ndarray:
    """JPL approximate Keplerian position in J2000 ecliptic coordinates (AU)."""
    el = elements_at(elements, jd)
    a, e, inc, L, varpi, Omega = el["a"], el["e"], el["inc"], el["L"], el["varpi"], el["Omega"]
    omega = varpi - Omega
    M = (L - varpi + math.pi) % (2 * math.pi) - math.pi
    E = solve_kepler(M, e)
    xp = a * (math.cos(E) - e)
    yp = a * math.sqrt(1 - e * e) * math.sin(E)
    cw, sw = math.cos(omega), math.sin(omega)
    cO, sO = math.cos(Omega), math.sin(Omega)
    cI, sI = math.cos(inc), math.sin(inc)
    x = (cw*cO - sw*sO*cI)*xp + (-sw*cO - cw*sO*cI)*yp
    y = (cw*sO + sw*cO*cI)*xp + (-sw*sO + cw*cO*cI)*yp
    z = (sw*sI)*xp + (cw*sI)*yp
    return np.array([x, y, z], dtype=float)


def orbit_curve_ecliptic_au(elements: Elements, jd: float, samples: int = 500) -> np.ndarray:
    """Approximate osculating ellipse using the elements at the selected epoch."""
    el = elements_at(elements, jd)
    a,e,inc,varpi,Omega = el["a"],el["e"],el["inc"],el["varpi"],el["Omega"]
    omega = varpi - Omega
    E = np.linspace(0, 2*math.pi, samples)
    xp = a * (np.cos(E)-e)
    yp = a * math.sqrt(1-e*e) * np.sin(E)
    cw,sw,cO,sO,cI,sI = math.cos(omega),math.sin(omega),math.cos(Omega),math.sin(Omega),math.cos(inc),math.sin(inc)
    x=(cw*cO-sw*sO*cI)*xp+(-sw*cO-cw*sO*cI)*yp
    y=(cw*sO+sw*cO*cI)*xp+(-sw*sO+cw*cO*cI)*yp
    z=(sw*sI)*xp+(cw*sI)*yp
    return np.column_stack((x,y,z))


def hohmann_geometry(r1: float = 1.0, r2: float = 1.5237, start_angle: float = 0.0, samples: int = 300) -> np.ndarray:
    """Idealised half-ellipse from circular radius r1 to r2; not phase-matched."""
    at = 0.5 * (r1 + r2)
    ecc = (r2-r1)/(r2+r1)
    E = np.linspace(0, math.pi, samples)
    x = at * (np.cos(E)-ecc)
    y = at * math.sqrt(1-ecc*ecc) * np.sin(E)
    c,s = math.cos(start_angle),math.sin(start_angle)
    return np.column_stack((c*x-s*y, s*x+c*y, np.zeros_like(x)))


def build_2d(jd: float, output: Path) -> Path:
    fig,ax=plt.subplots(figsize=(11,9))
    ax.scatter([0],[0],s=260,c="#f6c445",edgecolor="#b77b0e",zorder=8,label="Sun")
    inner = {"Mercury", "Venus", "Earth-Moon barycentre", "Mars"}
    for pl in PLANETS:
        curve=orbit_curve_ecliptic_au(pl,jd)
        pos=position_ecliptic_au(pl,jd)
        ax.plot(curve[:,0],curve[:,1],lw=0.85,alpha=0.65,color=pl.color)
        ax.scatter([pos[0]],[pos[1]],s=pl.size*7,color=pl.color,edgecolor="black",linewidth=0.4,zorder=6)
        if pl.name not in inner:
            ax.annotate(pl.name,(pos[0],pos[1]),xytext=(5,5),textcoords="offset points",fontsize=8)
    earth=position_ecliptic_au(PLANETS[2],jd)
    transfer=hohmann_geometry(start_angle=math.atan2(earth[1],earth[0]))
    ax.plot(transfer[:,0],transfer[:,1],"--",color="#d46a36",lw=1.6,label="Idealised Earth–Mars Hohmann geometry")
    ax.set_aspect("equal",adjustable="box")
    ax.set_xlabel("J2000 ecliptic X (AU)")
    ax.set_ylabel("J2000 ecliptic Y (AU)")
    date_text=datetime.fromtimestamp((jd-2440587.5)*86400,timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    ax.set_title("Solar System — approximate Keplerian positions\n"+date_text)
    ax.grid(alpha=0.2); ax.legend(loc="upper right",fontsize=8)
    ax.set_xlim(-32,32); ax.set_ylim(-32,32)
    # Inset separates the crowded inner-planet system from the outer-planet scale.
    ins=ax.inset_axes([0.035,0.055,0.34,0.34])
    ins.scatter([0],[0],s=65,c="#f6c445",edgecolor="#b77b0e",zorder=8)
    for pl in PLANETS[:4]:
        curve=orbit_curve_ecliptic_au(pl,jd)
        pos=position_ecliptic_au(pl,jd)
        ins.plot(curve[:,0],curve[:,1],lw=0.8,alpha=0.75,color=pl.color)
        ins.scatter([pos[0]],[pos[1]],s=28,color=pl.color,edgecolor="black",linewidth=0.35,zorder=6)
        label = "Earth*" if pl.name == "Earth-Moon barycentre" else pl.name
        ins.annotate(label,(pos[0],pos[1]),xytext=(4,3),textcoords="offset points",fontsize=7)
    ins.plot(transfer[:,0],transfer[:,1],"--",color="#d46a36",lw=1.2)
    ins.set_xlim(-1.85,1.85); ins.set_ylim(-1.85,1.85); ins.set_aspect("equal")
    ins.set_title("Inner planets (zoom)",fontsize=8)
    ins.grid(alpha=0.18); ins.tick_params(labelsize=6)
    fig.text(0.01,0.01,"*Earth is represented by the Earth–Moon barycentre. Hohmann curve is idealized geometry only; no launch-window phasing.",fontsize=8)
    fig.tight_layout()
    output.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(output,dpi=180,bbox_inches="tight")
    plt.close(fig)
    return output


def build_3d(jd: float, output: Path) -> Path:
    fig=plt.figure(figsize=(11,9)); ax=fig.add_subplot(111,projection="3d")
    ax.scatter([0],[0],[0],s=250,c="#f6c445",edgecolor="#b77b0e",label="Sun")
    for pl in PLANETS:
        curve=orbit_curve_ecliptic_au(pl,jd)
        pos=position_ecliptic_au(pl,jd)
        ax.plot(curve[:,0],curve[:,1],curve[:,2],lw=0.8,color=pl.color,alpha=0.7)
        ax.scatter([pos[0]],[pos[1]],[pos[2]],s=pl.size*6,color=pl.color,label=pl.name)
    ax.set_xlabel("Ecliptic X (AU)"); ax.set_ylabel("Ecliptic Y (AU)"); ax.set_zlabel("Ecliptic Z (AU)")
    ax.set_title("Inclined planetary orbit geometry (JPL approximate elements)")
    ax.set_xlim(-32,32); ax.set_ylim(-32,32); ax.set_zlim(-3,3)
    ax.legend(loc="upper left",fontsize=7)
    fig.tight_layout(); output.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(output,dpi=180,bbox_inches="tight"); plt.close(fig)
    return output


def build_plotly_animation(jd0: float, output: Path, days: int=365, frames_n: int=80) -> Path:
    if not PLOTLY_AVAILABLE:
        raise RuntimeError("Plotly is not installed. Run: pip install plotly")
    fig=go.Figure()
    # Static orbit tracks.
    for pl in PLANETS:
        curve=orbit_curve_ecliptic_au(pl,jd0)
        fig.add_trace(go.Scatter3d(x=curve[:,0],y=curve[:,1],z=curve[:,2],mode="lines",line=dict(color=pl.color,width=3),name=f"{pl.name} orbit",showlegend=False,hoverinfo="skip"))
    marker_trace_ids=[]
    initial=[]
    for pl in PLANETS:
        p=position_ecliptic_au(pl,jd0)
        marker_trace_ids.append(len(fig.data))
        initial.append(go.Scatter3d(x=[p[0]],y=[p[1]],z=[p[2]],mode="markers+text",text=[pl.name.replace("Earth-Moon barycentre","Earth*")],textposition="top center",marker=dict(size=pl.size,color=pl.color),name=pl.name))
        fig.add_trace(initial[-1])
    frames=[]
    for i,day in enumerate(np.linspace(0,days,frames_n)):
        jd=jd0+day
        frdata=[]
        for pl in PLANETS:
            p=position_ecliptic_au(pl,jd)
            frdata.append(go.Scatter3d(x=[p[0]],y=[p[1]],z=[p[2]],mode="markers+text",text=[pl.name.replace("Earth-Moon barycentre","Earth*")],textposition="top center",marker=dict(size=pl.size,color=pl.color)))
        frames.append(go.Frame(data=frdata,traces=marker_trace_ids,name=str(i)))
    fig.frames=frames
    fig.add_trace(go.Scatter3d(x=[0],y=[0],z=[0],mode="markers",marker=dict(size=12,color="#f6c445",symbol="circle"),name="Sun"))
    fig.update_layout(
        title="Interactive Solar System — JPL Approximate Keplerian Positions",
        template="plotly_dark",scene=dict(xaxis_title="X (AU)",yaxis_title="Y (AU)",zaxis_title="Z (AU)",xaxis=dict(range=[-32,32]),yaxis=dict(range=[-32,32]),zaxis=dict(range=[-3,3]),aspectmode="manual",aspectratio=dict(x=1,y=1,z=0.18)),
        updatemenus=[dict(type="buttons",showactive=False,x=0.05,y=1.08,buttons=[dict(label="Play",method="animate",args=[None,{"frame":{"duration":80,"redraw":True},"fromcurrent":True}]),dict(label="Pause",method="animate",args=[[None],{"mode":"immediate","frame":{"duration":0,"redraw":False}}])])],
        sliders=[dict(active=0,steps=[dict(method="animate",args=[[str(i)],{"mode":"immediate","frame":{"duration":0,"redraw":True}}],label=f"{int(i*days/(frames_n-1))} d") for i in range(frames_n)],x=0.1,y=0.02,len=0.8)]
    )
    output.parent.mkdir(parents=True,exist_ok=True)
    fig.write_html(output,include_plotlyjs="cdn",full_html=True)
    return output


def main():
    root=Path(__file__).resolve().parent
    out=root/"SolarSystem_Visualizer_Output"
    jd=datetime_to_jd(datetime.now(timezone.utc))
    print("Solar System & Interplanetary Mission Visualizer v2")
    print("Epoch JD:",f"{jd:.6f}")
    p2=build_2d(jd,out/"solar_system_2d.png")
    p3=build_3d(jd,out/"solar_system_3d.png")
    positions={pl.name:position_ecliptic_au(pl,jd).tolist() for pl in PLANETS}
    summary={"epoch_utc":datetime.now(timezone.utc).isoformat(),"julian_date":jd,"model":"JPL Table 1 approximate Keplerian elements (1800–2050)","positions_au_ecliptic":positions,"warning":"Approximate heliocentric positions; Earth represented by Earth-Moon barycentre. The Hohmann curve is idealized geometry and not phase-matched."}
    (out/"planet_positions.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
    print("Saved",p2)
    print("Saved",p3)
    if PLOTLY_AVAILABLE:
        html=build_plotly_animation(jd,out/"solar_system_interactive.html")
        print("Saved",html)
    else:
        print("Plotly is not installed; interactive HTML skipped. Install with: pip install plotly")

if __name__ == "__main__":
    main()
