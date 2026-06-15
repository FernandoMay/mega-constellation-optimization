"""
MEGA-CONSTELLATION OPTIMIZER
=============================
Multi-Objective Optimization of LEO Satellite Mega-Constellations
using Evolutionary Algorithms (NSGA-II).

PhD-level Monte Carlo simulation framework for IEEE paper.
Course: Intelligent Optimization Methods (智能优化方法)
Instructor: Prof. Lu Hui (路辉) — Beihang University (BUAA)

Dependencies: numpy, scipy, matplotlib, cartopy (optional)
Author: F. May Fuentes (费尔南多)
"""

import numpy as np
from dataclasses import dataclass, field
from typing import List, Tuple, Optional, Callable
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import pandas as pd
import os
import warnings
import math
warnings.filterwarnings('ignore')

RANDOM_SEED = 2026
np.random.seed(RANDOM_SEED)

RE = 6371.0        # Earth radius [km]
MU = 3.986e5       # Earth gravitational parameter [km^3/s^2]
C = 3e8            # Speed of light [m/s]


# =====================================================================
# 1. CONSTELLATION GEOMETRY MODELS
# =====================================================================

@dataclass
class WalkerDelta:
    """Walker-Delta constellation pattern."""
    N_sat: int          # Total number of satellites
    P: int              # Number of orbital planes
    h: float            # Altitude [km]
    inc: float          # Inclination [deg]
    f: int = 1          # Phasing factor

    def __post_init__(self):
        self.T = self.N_sat // self.P    # Satellites per plane
        self.a = RE + self.h             # Semi-major axis [km]
        self.n = np.sqrt(MU / self.a**3) # Mean motion [rad/s]
        self.T_period = 2 * np.pi / self.n  # Orbital period [s]

    def satellite_positions(self, t: float) -> np.ndarray:
        """Return (N_sat, 3) ECI positions at time t [s]."""
        RAAN = np.tile(np.linspace(0, 2*np.pi, self.P, endpoint=False),
                       self.T)
        phase = np.repeat(np.arange(self.T), self.P)
        phasing = 2 * np.pi * self.f * phase / (self.N_sat)
        mean_anomaly = (self.n * t + phasing) % (2 * np.pi)
        pos = np.zeros((self.N_sat, 3))
        for i in range(self.N_sat):
            raan = RAAN[i]
            ma = mean_anomaly[i]
            # True anomaly approx = mean anomaly (circular orbits)
            ta = ma
            r = self.a
            x = r * (np.cos(raan)*np.cos(ta) - np.sin(raan)*np.sin(ta)*np.cos(np.radians(self.inc)))
            y = r * (np.sin(raan)*np.cos(ta) + np.cos(raan)*np.sin(ta)*np.cos(np.radians(self.inc)))
            z = r * np.sin(ta) * np.sin(np.radians(self.inc))
            pos[i] = [x, y, z]
        return pos

    def ground_tracks(self, t: float, omega_e: float = 7.2921e-5) -> np.ndarray:
        """Return (N_sat, 2) lat/lon [deg] at time t [s]."""
        pos = self.satellite_positions(t)
        lat = np.degrees(np.arcsin(pos[:, 2] / np.linalg.norm(pos, axis=1)))
        lon = np.degrees(np.arctan2(pos[:, 1], pos[:, 0]))
        lon -= np.degrees(omega_e * t)
        lon = (lon + 180) % 360 - 180
        return np.column_stack([lat, lon])

    def coverage_radius(self, elev_min: float = 10.0) -> float:
        """Coverage radius [km] for minimum elevation angle."""
        phi = np.deg2rad(elev_min)
        rho = np.arcsin(RE / (RE + self.h) * np.cos(phi))
        lam = np.pi/2 - phi - rho
        return lam * RE


# =====================================================================
# 2. COVERAGE AND PERFORMANCE MODELS
# =====================================================================

def spherical_distance(lat1, lon1, lat2, lon2):
    """Great-circle distance [km] between two points."""
    dlat, dlon = np.radians(lat2 - lat1), np.radians(lon2 - lon1)
    a = np.sin(dlat/2)**2 + np.cos(np.radians(lat1)) * np.cos(np.radians(lat2)) * np.sin(dlon/2)**2
    return 2 * RE * np.arcsin(np.sqrt(np.clip(a, 0, 1)))


def ground_point_coverage(sat_lat, sat_lon, sat_alt, point_lat, point_lon, elev_min=10.0):
    """Check if a ground point is covered by a satellite."""
    d = spherical_distance(sat_lat, sat_lon, point_lat, point_lon)
    phi = np.deg2rad(elev_min)
    rho = np.arcsin(RE / (RE + sat_alt) * np.cos(phi))
    lam = np.pi/2 - phi - rho
    max_dist = lam * RE
    return d <= max_dist


def global_coverage_fraction(constellation: WalkerDelta,
                              n_samples: int = 100,
                              n_time: int = 10,
                              elev_min: float = 10.0) -> Tuple[float, float]:
    """Monte Carlo estimate of mean and min coverage fraction (vectorized)."""
    np.random.seed(RANDOM_SEED + int(constellation.h))
    n_pts = n_samples
    lat_pts = np.degrees(np.arcsin(2 * np.random.rand(n_pts) - 1))
    lon_pts = np.random.rand(n_pts) * 360 - 180

    T = constellation.T_period
    t_vals = np.linspace(0, T, n_time)
    max_dist = np.arcsin(RE / (RE + constellation.h) * np.cos(np.deg2rad(elev_min)))
    max_km = (np.pi/2 - np.deg2rad(elev_min) - max_dist) * RE

    covered_count = np.zeros(n_time)
    for ti, t in enumerate(t_vals):
        gt = constellation.ground_tracks(t)
        sat_lat = gt[:, 0][:, np.newaxis]  # (N_sat, 1)
        sat_lon = gt[:, 1][:, np.newaxis]
        # Vectorized great-circle distance
        dlat = np.radians(lat_pts - sat_lat)
        dlon = np.radians(lon_pts - sat_lon)
        a = np.sin(dlat/2)**2 + np.cos(np.radians(sat_lat)) * np.cos(np.radians(lat_pts)) * np.sin(dlon/2)**2
        dist = 2 * RE * np.arcsin(np.sqrt(np.clip(a, 0, 1)))
        cov = np.any(dist <= max_km, axis=0)
        covered_count[ti] = cov.sum()
    coverage_frac = covered_count / n_pts
    return coverage_frac.mean(), coverage_frac.min()


def link_budget_snr(freq_hz: float, distance_km: float,
                    P_tx_dbm: float = 20.0,
                    G_tx_dbi: float = 30.0,
                    G_rx_dbi: float = 40.0,
                    B_mhz: float = 100.0,
                    NF_db: float = 5.0) -> float:
    """Link budget SNR [dB] for satellite-to-ground link."""
    lam = C / freq_hz
    fspl = 20 * np.log10(4 * np.pi * distance_km * 1000 / lam)
    P_rx = P_tx_dbm + G_tx_dbi + G_rx_dbi - fspl
    kT = 10 * np.log10(1.380649e-23 * 290 * 1000) + NF_db  # dBm
    N = kT + 10 * np.log10(B_mhz * 1e6)
    return P_rx - N


def revisit_time_estimate(constellation: WalkerDelta,
                          n_points: int = 100,
                          n_orbits: int = 10) -> float:
    """Estimate mean revisit time [min] via simulation."""
    np.random.seed(RANDOM_SEED)
    lat_pts = np.degrees(np.arcsin(2 * np.random.rand(n_points) - 1))
    lon_pts = np.random.rand(n_points) * 360 - 180
    T = constellation.T_period
    dt = T / 100
    n_steps = int(n_orbits * T / dt)
    revisit_gaps = []
    last_covered = np.full(n_points, -1)
    for step in range(n_steps):
        t = step * dt
        gt = constellation.ground_tracks(t)
        lat_sats, lon_sats = gt[:, 0], gt[:, 1]
        for i in range(n_points):
            covered = False
            for j in range(constellation.N_sat):
                if ground_point_coverage(lat_sats[j], lon_sats[j],
                                          constellation.h,
                                          lat_pts[i], lon_pts[i], 10.0):
                    covered = True
                    break
            if covered:
                if last_covered[i] >= 0:
                    gap = step - last_covered[i]
                    if gap > 1:
                        revisit_gaps.append(gap * dt / 60)
                last_covered[i] = step
    if not revisit_gaps:
        return 1e10
    return np.median(revisit_gaps)


# =====================================================================
# 3. MULTI-OBJECTIVE OPTIMIZER (NSGA-II)
# =====================================================================

class Individual:
    """An individual in the evolutionary algorithm."""
    def __init__(self, n_sat: int, P: int, h: float, inc: float):
        self.x = np.array([n_sat, P, h, inc], dtype=float)
        self.objectives: Optional[np.ndarray] = None
        self.constraints: Optional[np.ndarray] = None
        self.rank: int = -1
        self.crowding: float = 0.0

    def decode(self) -> Tuple[int, int, float, float]:
        return (int(round(self.x[0])), max(1, int(round(self.x[1]))),
                float(self.x[2]), float(self.x[3]))


def nsgaii_initialization(pop_size: int = 100) -> List[Individual]:
    """Create initial population."""
    pop = []
    for _ in range(pop_size):
        P = np.random.randint(1, 20)
        T = np.random.randint(5, 30)
        n_sat = P * T
        h = np.random.uniform(300, 1500)
        inc = np.random.uniform(30, 90)
        ind = Individual(n_sat, P, h, inc)
        pop.append(ind)
    return pop


def nsgaii_evaluate(pop: List[Individual],
                     obj_funcs: List[Callable],
                     constr_funcs: List[Callable] = []):
    """Evaluate all individuals."""
    for ind in pop:
        try:
            n_sat, P, h, inc = ind.decode()
            if n_sat < P or n_sat % P != 0:
                ind.objectives = np.array([1.0, 1e6, 1.0])
                continue
            ind.objectives = np.array([f(n_sat, P, h, inc) for f in obj_funcs])
            ind.constraints = np.array([c(n_sat, P, h, inc) for c in constr_funcs])
        except:
            ind.objectives = np.array([1.0, 1e6, 1.0])


def nsgaii_nondominated_sort(pop: List[Individual]):
    """Fast non-dominated sort (NSGA-II)."""
    n_pop = len(pop)
    if n_pop == 0:
        return []
    S = [[] for _ in range(n_pop)]
    n = np.zeros(n_pop)
    F = [[]]
    for p in range(n_pop):
        if pop[p].objectives is None:
            n[p] = float('inf')
            continue
        for q in range(n_pop):
            if pop[q].objectives is None:
                continue
            if np.all(pop[p].objectives <= pop[q].objectives) and np.any(pop[p].objectives < pop[q].objectives):
                S[p].append(q)
            elif np.all(pop[q].objectives <= pop[p].objectives) and np.any(pop[q].objectives < pop[p].objectives):
                n[p] += 1
        if n[p] == 0:
            pop[p].rank = 0
            F[0].append(p)
    if not F[0]:
        return [[]]
    i = 0
    while i < len(F) and F[i]:
        Q = []
        for p in F[i]:
            for q in S[p]:
                n[q] -= 1
                if n[q] == 0:
                    pop[q].rank = i + 1
                    Q.append(q)
        i += 1
        if Q:
            F.append(Q)
    return F


def nsgaii_crowding_distance(pop: List[Individual], front: List[int]):
    """Compute crowding distance for individuals in a front."""
    if len(front) <= 2:
        for idx in front:
            pop[idx].crowding = float('inf')
        return
    n_obj = len(pop[front[0]].objectives)
    for idx in front:
        pop[idx].crowding = 0.0
    for m in range(n_obj):
        front_sorted = sorted(front, key=lambda i: pop[i].objectives[m])
        objs = [pop[i].objectives[m] for i in front_sorted]
        obj_min, obj_max = min(objs), max(objs)
        if obj_max - obj_min < 1e-10:
            continue
        pop[front_sorted[0]].crowding = float('inf')
        pop[front_sorted[-1]].crowding = float('inf')
        for j in range(1, len(front_sorted) - 1):
            pop[front_sorted[j]].crowding += (
                pop[front_sorted[j+1]].objectives[m]
                - pop[front_sorted[j-1]].objectives[m]) / (obj_max - obj_min)


def nsgaii_crossover(parent1: Individual, parent2: Individual) -> Individual:
    """SBX crossover."""
    child = Individual(100, 5, 550, 53)
    eta = 20
    for i in range(4):
        if np.random.rand() < 0.5:
            u = np.random.rand()
            beta = (2*u)**(1/(eta+1)) if u <= 0.5 else (1/(2*(1-u)))**(1/(eta+1))
            child.x[i] = 0.5 * ((1+beta)*parent1.x[i] + (1-beta)*parent2.x[i])
        else:
            child.x[i] = parent1.x[i]
    # Ensure validity
    child.x[0] = max(10, round(child.x[0]))
    child.x[1] = max(1, min(int(round(child.x[1])), int(child.x[0])))
    child.x[1] = max(1, child.x[1])
    if int(child.x[1]) > 0 and int(child.x[0]) % int(child.x[1]) != 0:
        child.x[0] = (int(child.x[0]) // int(child.x[1])) * int(child.x[1])
        child.x[0] = max(10, child.x[0])
    return child


def nsgaii_mutation(ind: Individual, pm: float = 0.1):
    """Polynomial mutation."""
    eta = 20
    bounds = [(10, 500), (1, 40), (300, 1500), (0, 90)]
    for i in range(4):
        if np.random.rand() < pm:
            u = np.random.rand()
            delta = (2*u)**(1/(eta+1)) - 1 if u < 0.5 else 1 - (2*(1-u))**(1/(eta+1))
            ind.x[i] += delta * (bounds[i][1] - bounds[i][0]) * 0.1
            ind.x[i] = np.clip(ind.x[i], bounds[i][0], bounds[i][1])
    ind.x[0] = max(10, round(ind.x[0]))
    ind.x[1] = max(1, int(round(ind.x[1])))
    if int(ind.x[1]) > 0 and int(ind.x[0]) % int(ind.x[1]) != 0:
        ind.x[0] = (int(ind.x[0]) // int(ind.x[1])) * int(ind.x[1])
        ind.x[0] = max(10, ind.x[0])


def nsgaii_selection(pop: List[Individual]) -> Tuple[Individual, Individual]:
    """Binary tournament selection."""
    valid = [i for i, ind in enumerate(pop) if ind.objectives is not None]
    if len(valid) < 2:
        return pop[0], pop[-1]
    def better(a: Individual, b: Individual) -> bool:
        return a.rank < b.rank or (a.rank == b.rank and a.crowding > b.crowding)
    i1, i2 = np.random.choice(valid, 2, replace=False)
    j1, j2 = np.random.choice(valid, 2, replace=False)
    c1 = i1 if better(pop[i1], pop[i2]) else i2
    c2 = j1 if better(pop[j1], pop[j2]) else j2
    return pop[c1], pop[c2]


def nsgaii_run(pop_size: int, n_generations: int,
                obj_funcs: List[Callable],
                constr_funcs: List[Callable] = [],
                callback: Optional[Callable] = None) -> List[Individual]:
    """Run NSGA-II optimization."""
    pop = nsgaii_initialization(pop_size)
    nsgaii_evaluate(pop, obj_funcs, constr_funcs)

    for gen in range(n_generations):
        # Offspring generation
        offspring = []
        for _ in range(pop_size):
            p1, p2 = nsgaii_selection(pop)
            child = nsgaii_crossover(p1, p2)
            nsgaii_mutation(child)
            offspring.append(child)
        nsgaii_evaluate(offspring, obj_funcs, constr_funcs)

        # Combine and select
        combined = pop + offspring
        nsgaii_evaluate(combined, obj_funcs, constr_funcs)
        fronts = nsgaii_nondominated_sort(combined)
        for f in fronts:
            nsgaii_crowding_distance(combined, f)

        # Next generation
        next_pop = []
        for f in fronts:
            if len(next_pop) + len(f) <= pop_size:
                for idx in f:
                    next_pop.append(combined[idx])
            else:
                f_sorted = sorted(f, key=lambda i: combined[i].crowding, reverse=True)
                n_remain = pop_size - len(next_pop)
                for idx in f_sorted[:n_remain]:
                    next_pop.append(combined[idx])
                break
        pop = next_pop

        if callback:
            callback(gen, pop)

    return pop


# =====================================================================
# 4. OBJECTIVE FUNCTIONS
# =====================================================================

_coverage_cache = {}

def objective_coverage_recip(n_sat: int, P: int, h: float, inc: float) -> float:
    """Minimize 1 - coverage (i.e., maximize coverage)."""
    key = (n_sat, P, round(h, 1), round(inc, 1))
    if key in _coverage_cache:
        return _coverage_cache[key]
    try:
        const = WalkerDelta(n_sat, P, h, inc)
        cov_mean, _ = global_coverage_fraction(const, n_samples=30, n_time=5)
        result = float(1.0 - cov_mean)
        _coverage_cache[key] = result
        return result
    except:
        return 1.0


def objective_latency(n_sat: int, P: int, h: float, inc: float) -> float:
    """Minimize round-trip latency [ms]."""
    d_km = np.sqrt((RE + h)**2 - RE**2) + h
    return 2 * d_km * 1000 / C * 1000


def objective_cost(n_sat: int, P: int, h: float, inc: float) -> float:
    """Minimize total cost (proportional to N_sat)."""
    return n_sat / 500.0


def constraint_min_sats(n_sat: int, P: int, h: float, inc: float) -> float:
    """Constraint: at least 10 satellites for viable constellation."""
    return max(0, 10 - n_sat)


def constraint_max_altitude(n_sat: int, P: int, h: float, inc: float) -> float:
    """Constraint: altitude within 300-1500 km."""
    return max(0, h - 1500, 300 - h) / 1000


# =====================================================================
# 5. RESULTS ANALYSIS AND FIGURES
# =====================================================================

def set_style():
    plt.rcParams.update({
        'font.family': 'serif', 'font.serif': ['Times New Roman'],
        'font.size': 9, 'axes.titlesize': 10, 'axes.labelsize': 9,
        'legend.fontsize': 8, 'xtick.labelsize': 8, 'ytick.labelsize': 8,
        'lines.linewidth': 1.5, 'figure.dpi': 300, 'savefig.dpi': 300,
    })


def generate_figures(pop: List[Individual], out: str = 'figures'):
    if not os.path.exists(out):
        os.makedirs(out)
    set_style()

    objs = np.array([ind.objectives for ind in pop])
    designs = np.array([ind.x for ind in pop])

    # ---- Fig 1: Pareto Front ----
    fig, ax = plt.subplots(figsize=(7.0, 3.5))
    sc = ax.scatter(objs[:, 0], objs[:, 1], c=objs[:, 2],
                    cmap='viridis', s=30, alpha=0.7, edgecolors='k', linewidth=0.3)
    cb = plt.colorbar(sc, ax=ax, label='Normalized Cost')
    ax.set_xlabel('Coverage Gap (1 - Coverage Fraction)')
    ax.set_ylabel('Latency [ms]')
    ax.set_title('NSGA-II Pareto Front: LEO Mega-Constellation Optimization',
                 fontsize=10, fontweight='bold')
    ax.grid(True, linestyle=':', alpha=0.4)
    plt.tight_layout()
    fig.savefig(os.path.join(out, 'fig1_pareto_front.pdf'), bbox_inches='tight')
    plt.close()
    print('[+] fig1_pareto_front.pdf')

    # ---- Fig 2: Coverage vs Altitude ----
    fig, ax = plt.subplots(figsize=(7.0, 3.2))
    ax.scatter(designs[:, 2], 1 - objs[:, 0], c=objs[:, 2],
               cmap='viridis', s=20, alpha=0.6, edgecolors='k', linewidth=0.2)
    ax.set_xlabel('Altitude [km]')
    ax.set_ylabel('Coverage Fraction')
    ax.set_title('Coverage vs Altitude for Pareto-Optimal Designs',
                 fontsize=10, fontweight='bold')
    ax.grid(True, linestyle=':', alpha=0.4)
    plt.tight_layout()
    fig.savefig(os.path.join(out, 'fig2_coverage_vs_altitude.pdf'), bbox_inches='tight')
    plt.close()
    print('[+] fig2_coverage_vs_altitude.pdf')

    # ---- Fig 3: Constellation Size Trade-off ----
    fig, ax = plt.subplots(figsize=(7.0, 3.2))
    sizes = designs[:, 0]
    ax.scatter(sizes, 1 - objs[:, 0], c=objs[:, 1],
               cmap='plasma', s=25, alpha=0.7, edgecolors='k', linewidth=0.2)
    cb = plt.colorbar(ax.collections[0], ax=ax, label='Latency [ms]')
    ax.set_xlabel('Number of Satellites')
    ax.set_ylabel('Coverage Fraction')
    ax.set_title('Coverage vs Constellation Size (Pareto-Optimal)',
                 fontsize=10, fontweight='bold')
    ax.grid(True, linestyle=':', alpha=0.4)
    plt.tight_layout()
    fig.savefig(os.path.join(out, 'fig3_constellation_size.pdf'), bbox_inches='tight')
    plt.close()
    print('[+] fig3_constellation_size.pdf')

    # ---- Fig 4: Orbital Configuration ----
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.0, 3.2))
    a1.scatter(designs[:, 1], designs[:, 2], c=1 - objs[:, 0],
               cmap='viridis', s=20, alpha=0.6, edgecolors='k', linewidth=0.2)
    a1.set_xlabel('Orbital Planes')
    a1.set_ylabel('Altitude [km]')
    a1.set_title('Planes vs Altitude', fontsize=9, fontweight='bold')
    a1.grid(True, linestyle=':', alpha=0.3)
    a2.scatter(designs[:, 1], designs[:, 3], c=objs[:, 1],
               cmap='plasma', s=20, alpha=0.6, edgecolors='k', linewidth=0.2)
    a2.set_xlabel('Orbital Planes')
    a2.set_ylabel('Inclination [deg]')
    a2.set_title('Planes vs Inclination', fontsize=9, fontweight='bold')
    a2.grid(True, linestyle=':', alpha=0.3)
    plt.tight_layout()
    fig.savefig(os.path.join(out, 'fig4_orbital_config.pdf'), bbox_inches='tight')
    plt.close()
    print('[+] fig4_orbital_config.pdf')

    # ---- Fig 5: Ground Track Example ----
    fig, ax = plt.subplots(figsize=(7.0, 3.5))
    # Use a representative Pareto-optimal design
    best_idx = np.argmin(objs[:, 1])  # Lowest latency
    n_sat, P, h, inc = pop[best_idx].decode()
    const = WalkerDelta(n_sat, P, h, inc)
    gt = const.ground_tracks(0)
    ax.scatter(gt[:, 1], gt[:, 0], s=5, c='#1f77b4', alpha=0.5, label=f'{n_sat} sats, {P} planes')
    ax.set_xlim(-180, 180)
    ax.set_ylim(-90, 90)
    ax.set_xlabel('Longitude [deg]')
    ax.set_ylabel('Latitude [deg]')
    ax.set_title(f'Ground Tracks: Walker-Delta Constellation (h={h:.0f} km, inc={inc:.0f}$^\\circ$)',
                 fontsize=10, fontweight='bold')
    ax.grid(True, linestyle=':', alpha=0.3)
    ax.legend(fontsize=8, loc='lower right')
    plt.tight_layout()
    fig.savefig(os.path.join(out, 'fig5_ground_tracks.pdf'), bbox_inches='tight')
    plt.close()
    print('[+] fig5_ground_tracks.pdf')


def generate_summary(pop: List[Individual], out: str = 'figures'):
    objs = np.array([ind.objectives for ind in pop])
    designs = np.array([ind.x for ind in pop])

    # Pareto front (rank 0)
    pareto = [ind for ind in pop if ind.rank == 0]
    objs_p = np.array([ind.objectives for ind in pareto])
    designs_p = np.array([ind.x for ind in pareto])

    # Best coverage
    best_cov = pareto[np.argmin(objs_p[:, 0])]
    # Best latency
    best_lat = pareto[np.argmin(objs_p[:, 1])]
    # Best cost
    best_cost = pareto[np.argmin(objs_p[:, 2])]

    rows = []
    for label, ind in [('Max Coverage', best_cov), ('Min Latency', best_lat), ('Min Cost', best_cost)]:
        n_s, p, h, inc = ind.decode()
        cov = 1 - ind.objectives[0]
        lat = ind.objectives[1]
        cost = ind.objectives[2]
        rows.append([label, n_s, p, h, inc, f'{cov:.3f}', f'{lat:.1f}', f'{cost:.3f}'])

    latex = r"""\begin{tabular}{lccccccc}
\toprule
Design & $N_{\text{sat}}$ & $P$ & $h$ [km] & inc [$^\circ$] & Coverage & Lat. [ms] & Cost \\
\midrule
"""
    for r in rows:
        latex += " & ".join(str(x) for x in r) + r" \\" + "\n"
    latex += r"\bottomrule" + "\n\\end{tabular}"

    path = os.path.join(out, 'pareto_summary.tex')
    with open(path, 'w') as f:
        f.write(latex)
    print(f'[+] {path}')
    print()
    print('=== PARETO-OPTIMAL DESIGNS ===')
    print(f'{"Design":<15} {"N_sat":>6} {"P":>4} {"h[km]":>8} {"inc":>6} {"Cov":>7} {"Lat[ms]":>8} {"Cost":>7}')
    print('-'*65)
    for r in rows:
        print(f'{str(r[0]):<15} {int(r[1]):>6} {int(r[2]):>4} {float(r[3]):>8.0f} {float(r[4]):>6.0f} {str(r[5]):>7} {str(r[6]):>8} {str(r[7]):>7}')
    print(f'\nTotal Pareto-optimal designs: {len(pareto)}')
    print(f'Total population: {len(pop)}')


# =====================================================================
# 6. MAIN
# =====================================================================

if __name__ == '__main__':
    import sys
    pop_size = int(sys.argv[1]) if len(sys.argv) > 1 else 100
    n_gen = int(sys.argv[2]) if len(sys.argv) > 2 else 50

    print('=' * 65)
    print('  MEGA-CONSTELLATION OPTIMIZER')
    print('  Multi-Objective Optimization of LEO Satellite Constellations')
    print('  using NSGA-II Evolutionary Algorithm')
    print('=' * 65)

    print(f'\n[*] Population size: {pop_size}')
    print(f'[*] Generations: {n_gen}')
    print(f'[*] Objectives: Coverage, Latency, Cost')

    obj_funcs = [objective_coverage_recip, objective_latency, objective_cost]
    constr_funcs = [constraint_min_sats, constraint_max_altitude]

    def callback(gen, pop):
        if gen % 10 == 0 or gen == n_gen - 1:
            pareto_count = sum(1 for ind in pop if ind.rank == 0)
            print(f'  Generation {gen+1:3d}/{n_gen} | Pareto front: {pareto_count} individuals')

    pop = nsgaii_run(pop_size, n_gen, obj_funcs, constr_funcs, callback)

    print('\n[*] Generating figures...')
    generate_figures(pop, 'figures')
    generate_summary(pop, 'figures')

    # Save raw data
    data = []
    for ind in pop:
        n_s, P, h, inc = ind.decode()
        data.append({
            'n_sat': n_s, 'P': P, 'h': h, 'inc': inc,
            'coverage_gap': ind.objectives[0], 'latency': ind.objectives[1],
            'cost': ind.objectives[2], 'rank': ind.rank,
        })
    df = pd.DataFrame(data)
    df.to_csv('nsgaii_results.csv', index=False)
    print('[+] Raw data: nsgaii_results.csv')

    print('\n' + '=' * 65)
    print('  Optimization complete.')
    print('=' * 65)
