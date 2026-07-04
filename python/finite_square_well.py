"""
Finite square well - numerical reproduction (Python)
====================================================

Reproduces, in Python, the numerical part of the take-home exercise
"Finite square well" (Quantum Physics, GEMF - URV, May 2026).

The full analytical derivation and the original MATLAB root-finder are in
`../report.pdf` and `../matlab/finite_square_well_roots.m`. This script
re-derives the same results with numpy/scipy/matplotlib and regenerates the
figures, as a computational companion to the report.

Exercise units: L = m = hbar = 1, V0 = 50.

Bound states satisfy the transcendental equations (dimensionless form,
with sigma = k1*L/2, rho = k2*L/2 = sqrt(rho0^2 - sigma^2)):

    symmetric:       sigma * tan(sigma)  =  rho
    antisymmetric:  -sigma * cot(sigma)  =  rho
"""

import numpy as np
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")            # headless: only save files, never open a window
import matplotlib.pyplot as plt
from pathlib import Path

# ------------------------------------------------------------------
# Physical constants (units of the exercise)
# ------------------------------------------------------------------
L, m, hbar, V0 = 1.0, 1.0, 1.0, 50.0

# Dimensionless well strength: rho0^2 = m * L^2 * V0 / (2 * hbar^2)
rho0 = np.sqrt(m * L**2 * V0 / (2 * hbar**2))          # -> 5.0

FIG = Path(__file__).parent / "figures"
FIG.mkdir(exist_ok=True)


# ------------------------------------------------------------------
# Transcendental equations, written without the tan/cot poles
# ------------------------------------------------------------------
# Multiplying sigma*tan(sigma) = rho by cos(sigma), and -sigma*cot(sigma) = rho
# by sin(sigma), removes the singularities so the root finder is well behaved.
def rho_of(sigma):
    return np.sqrt(np.maximum(rho0**2 - sigma**2, 0.0))

def f_sym(sigma):     # sigma*sin - rho*cos = 0   <=>   sigma*tan(sigma) = rho
    return sigma * np.sin(sigma) - rho_of(sigma) * np.cos(sigma)

def f_anti(sigma):    # sigma*cos + rho*sin = 0   <=>  -sigma*cot(sigma) = rho
    return sigma * np.cos(sigma) + rho_of(sigma) * np.sin(sigma)


# ------------------------------------------------------------------
# Find the bound states: one root per branch, 0 < sigma < rho0
# ------------------------------------------------------------------
# Each bracket sits inside one branch, away from the tan/cot poles.
brackets = [
    ("symmetric",     f_sym,  0.05, 1.55),
    ("antisymmetric", f_anti, 1.60, 3.10),
    ("symmetric",     f_sym,  3.20, 4.66),
    ("antisymmetric", f_anti, 4.75, 4.999),
]

states = []
for parity, f, a, b in brackets:
    sigma = brentq(f, a, b, xtol=1e-12)
    rho = float(rho_of(sigma))
    E = 2.0 * sigma**2                      # E = 2*hbar^2*sigma^2/(m*L^2) = 2*sigma^2
    states.append({"parity": parity, "sigma": sigma, "rho": rho, "E": E})

n_expected = int(np.ceil(2 * rho0 / np.pi))
print(f"rho0 = {rho0:.0f}  ->  {n_expected} bound states expected\n")
print(f"{'n':>2} {'parity':>13} {'sigma':>10} {'rho':>10} "
      f"{'E (finite)':>12} {'E (infinite)':>13}")
for n, s in enumerate(states, 1):
    E_inf = (n * np.pi) ** 2 / 2            # infinite well, same units: E_n = n^2*pi^2/2
    print(f"{n:>2} {s['parity']:>13} {s['sigma']:>10.6f} {s['rho']:>10.6f} "
          f"{s['E']:>12.6f} {E_inf:>13.6f}")


# ------------------------------------------------------------------
# Normalised wave function of a single bound state
# ------------------------------------------------------------------
def bound_state(state):
    sigma, rho, parity = state["sigma"], state["rho"], state["parity"]
    k1 = 2 * sigma / L                      # inside  (oscillatory)
    k2 = 2 * rho / L                        # outside (exponential decay)

    if parity == "symmetric":
        inside = np.cos                     # psi_in = B * cos(k1 x)
        BC = np.exp(-rho) / np.cos(sigma)   # B/C from continuity at x = L/2
        Iin = 0.5 * L + np.sin(k1 * L) / (2 * k1)     # integral of cos^2 over the well
    else:
        inside = np.sin                     # psi_in = B * sin(k1 x)
        BC = np.exp(-rho) / np.sin(sigma)
        Iin = 0.5 * L - np.sin(k1 * L) / (2 * k1)     # integral of sin^2 over the well

    Iout = np.exp(-k2 * L) / (2 * k2)       # tail integral on one side
    C = 1.0 / np.sqrt(2 * Iout + BC**2 * Iin)         # normalisation: total prob = 1
    B = BC * C
    Pout = 2 * C**2 * Iout                  # probability of being outside the well

    x = np.linspace(-1.5, 1.5, 1200)
    psi = np.empty_like(x)
    core = np.abs(x) <= L / 2
    psi[core] = B * inside(k1 * x[core])
    psi[x > L / 2] = C * np.exp(-k2 * x[x > L / 2])
    sign = 1.0 if parity == "symmetric" else -1.0     # even vs odd continuation
    psi[x < -L / 2] = sign * C * np.exp(k2 * x[x < -L / 2])

    return {"k1": k1, "k2": k2, "BC": BC, "C": C, "B": B, "Pout": Pout, "x": x, "psi": psi}


# ------------------------------------------------------------------
# Figure 1: graphical solution of the transcendental equations
# ------------------------------------------------------------------
sig = np.linspace(1e-3, rho0 - 1e-3, 4000)
tan_branch = sig * np.tan(sig)
cot_branch = -sig / np.tan(sig)
for arr in (tan_branch, cot_branch):
    arr[arr < 0] = np.nan                   # keep only the physical (positive) part
    arr[arr > 6] = np.nan                   # clip near the poles for a clean plot

plt.figure(figsize=(7, 5))
plt.plot(sig, np.sqrt(rho0**2 - sig**2), "k--", lw=1.6, label=r"$\sqrt{\rho_0^2-\sigma^2}$")
plt.plot(sig, tan_branch, color="#1f6f5c", lw=1.8, label=r"$\sigma\,\tan\sigma$  (symmetric)")
plt.plot(sig, cot_branch, color="#b5651d", lw=1.8, label=r"$-\sigma\,\cot\sigma$  (antisymmetric)")
for s in states:
    plt.plot(s["sigma"], s["rho"], "o", color="crimson", zorder=5)
plt.xlim(0, rho0); plt.ylim(0, 6)
plt.xlabel(r"$\sigma$"); plt.ylabel("left / right-hand side")
plt.title(fr"Graphical solution for $\rho_0={rho0:.0f}$  $\rightarrow$  {len(states)} bound states")
plt.legend(loc="upper right"); plt.tight_layout()
plt.savefig(FIG / "graphical_solution.png", dpi=140); plt.close()


# ------------------------------------------------------------------
# Figures 2 & 3: lowest and highest bound-state wave functions
# ------------------------------------------------------------------
def plot_wavefunction(state, filename, title):
    w = bound_state(state)
    x, psi = w["x"], w["psi"]
    print(f"\n{title}")
    print(f"  k1 = {w['k1']:.6f}   k2 = {w['k2']:.6f}   B/C = {w['BC']:.6f}")
    print(f"  C  = {w['C']:.6f}   B  = {w['B']:.6f}   P(outside) = {100*w['Pout']:.2f}%")

    plt.figure(figsize=(7, 5))
    plt.axvspan(-L/2, L/2, color="0.92", label="inside the well")
    plt.axhline(0, color="0.6", lw=0.8)
    plt.plot(x, psi, color="#1f6f5c", lw=2.0, label=r"$\psi(x)$")
    plt.plot(x, psi**2, color="#b5651d", lw=1.8, label=r"$|\psi(x)|^2$")
    plt.xlim(-1.5, 1.5)
    plt.xlabel("x"); plt.ylabel("value")
    plt.title(f"{title}  (P outside = {100*w['Pout']:.2f}%)")
    plt.legend(loc="upper right"); plt.tight_layout()
    plt.savefig(FIG / filename, dpi=140); plt.close()
    return w

plot_wavefunction(states[0],  "wavefunction_ground.png",  "Lowest bound state (symmetric)")
plot_wavefunction(states[-1], "wavefunction_highest.png", "Highest bound state (antisymmetric)")

print(f"\nFigures written to {FIG}/")
