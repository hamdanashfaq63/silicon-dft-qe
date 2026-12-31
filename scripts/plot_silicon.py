"""Plots and key numbers for the silicon project.
Reads the Quantum ESPRESSO results in outputs/ and writes the figures to figures/.
Usage: python scripts/plot_silicon.py
"""
import re
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.spatial import Voronoi

ROOT = Path(__file__).resolve().parent.parent
OUT, FIG = ROOT / "outputs", ROOT / "figures"
RY, BOHR = 13.605693, 0.529177211        # Ry -> eV, bohr -> angstrom
BLUE, ORANGE = "#1F5FA8", "#C4570A"
plt.rcParams.update({"font.size": 8, "axes.labelsize": 8.5, "axes.titlesize": 8.5,
                     "axes.titlelocation": "left", "axes.spines.top": False,
                     "axes.spines.right": False, "legend.frameon": False,
                     "savefig.dpi": 300, "xtick.labelsize": 8, "ytick.labelsize": 8})


def energy(path):
    """Last total energy (Ry) in a pw.x output."""
    return float(re.findall(r"^!\s+total energy\s+=\s+(\S+)", path.read_text(), re.M)[-1])


def read_bands(path):
    """k-points (cartesian, units of 2pi/a) and eigenvalues (eV) from bands.x."""
    text = path.read_text().split("\n")
    nb, nk = map(int, re.findall(r"\d+", text[0])[:2])
    v = np.array(" ".join(text[1:]).split(), float).reshape(nk, 3 + nb)
    return v[:, :3], v[:, 3:]


# ---------------------------------------------------------------- structure
relax = (OUT / "si.vc-relax.out").read_text()
start = float(re.search(r"celldm\(1\)=\s*(\S+)", relax).group(1))
final = relax.split("Begin final coordinates")[1]
scale = 2 * max(abs(float(x)) for x in re.search(r"CELL_PARAMETERS.*?\n(.*?\n)", final).group(1).split())
a_bohr = start * scale
a = a_bohr * BOHR
pressure = float(re.findall(r"P=\s*(\S+)", relax)[-1])
force = float(re.findall(r"Total force =\s+(\S+)", relax)[-1])
print(f"lattice constant  {start:.4f} -> {a_bohr:.6f} bohr = {a:.4f} A ({100*(scale-1):+.2f} %)")
print(f"Si-Si distance    {a*3**0.5/4:.4f} A")
print(f"final pressure    {pressure} kbar, total force {force} Ry/bohr")

# ---------------------------------------------------------------- bands
k, e = read_bands(OUT / "si.bands.dat")
NOCC = 4                                  # 8 valence electrons / 2
vbm, cbm = e[:, NOCC-1].max(), e[:, NOCC].min()
kc = k[e[:, NOCC].argmin()]
ig = np.linalg.norm(k, axis=1).argmin()
direct = e[ig, NOCC] - e[ig, NOCC-1]
print(f"indirect gap      {cbm-vbm:.3f} eV, conduction minimum at k = {kc} (2pi/a)")
print(f"direct gap, Gamma {direct:.3f} eV")

# labels, in the order of the path in si.bands.in; index = running sum of the weights
weights = [40, 14, 1, 42, 35, 28, 20]
names = ["Γ", "X", "U", "K", "Γ", "L", "W", "X"]
idx = np.r_[0, np.cumsum(weights)]
assert idx[-1] == len(k) - 1, "weights here must match K_POINTS in si.bands.in"
step = np.linalg.norm(np.diff(k, axis=0), axis=1)
step[idx[2]] = 0                          # U to K is a jump between equivalent points
x = np.r_[0, np.cumsum(step)]
ticks = [x[i] for n, i in enumerate(idx) if n != 3]
labels = ["Γ", "X", "U|K", "Γ", "L", "W", "X"]

fig, ax = plt.subplots(figsize=(4.2, 3.35))
for b in range(e.shape[1]):
    ax.plot(x, e[:, b] - vbm, color=BLUE if b < NOCC else ORANGE,
            ls="-" if b < NOCC else (0, (5, 1.2)), lw=1.3)
ax.axhspan(0, cbm - vbm, color="#E9E9E9", zorder=0, lw=0)
for t in ticks:
    ax.axvline(t, color="#C8C8C8", lw=0.7, zorder=0)
ic = e[:, NOCC].argmin()
ax.plot(0, 0, "o", color=BLUE, ms=5, clip_on=False, zorder=5)
ax.plot(x[ic], cbm - vbm, "s", color=ORANGE, ms=5, zorder=5)
ax.set(xticks=ticks, xticklabels=labels, xlim=(0, x[-1]), ylim=(-12.6, 6),
       ylabel="Energy relative to valence maximum (eV)")
fig.legend(handles=[Line2D([], [], color=BLUE, lw=1.6, marker="o", label="Valence (dot: max.)"),
                    Line2D([], [], color=ORANGE, lw=1.6, ls=(0, (5, 1.2)), marker="s", label="Conduction (square: min.)")],
           loc="lower center", ncols=2, fontsize=8, bbox_to_anchor=(0.53, -0.02))
fig.tight_layout(rect=(0, 0.05, 1, 1))
fig.savefig(FIG / "si_bands.png")

# ---------------------------------------------------------------- DOS
E, dos, _ = np.loadtxt(OUT / "si.dos.dat").T
E = E - vbm
fig, ax = plt.subplots(figsize=(4.6, 2.35))
v, c = E <= (cbm - vbm) / 2, E >= (cbm - vbm) / 2
for m, col, lab in ((v, BLUE, "Valence states"), (c, ORANGE, "Conduction states")):
    ax.fill_between(E[m], dos[m], color=col, alpha=0.25, lw=0)
    ax.plot(E[m], dos[m], color=col, lw=1.4)
ax.set(xlim=(-13, 6), ylim=(0, 1.22 * dos[(E > -13) & (E < 6)].max()),
       xlabel="Energy relative to valence maximum (eV)", ylabel="States per eV per cell")
ax.text(-6.5, ax.get_ylim()[1]*0.93, "Valence", color=BLUE, ha="center")
ax.text(3.6, ax.get_ylim()[1]*0.93, "Conduction", color=ORANGE, ha="center")
ax.annotate("gap", xy=((cbm-vbm)/2, 0.02), xytext=((cbm-vbm)/2, ax.get_ylim()[1]*0.62),
            ha="center", arrowprops=dict(arrowstyle="->", color="black", lw=0.9))
fig.tight_layout()
fig.savefig(FIG / "si_dos.png")
inside = E[(dos > 1e-4)]
print(f"zero-DOS window   {inside[inside < 0.3].max():.3f} to {inside[inside > 0.3].min():.3f} eV")

# ---------------------------------------------------------------- convergence
C = OUT / "convergence"
get = lambda ec, kk: energy(C / f"si.ecut{ec}.k{kk}.out") / 2 * RY * 1000   # meV/atom
cut, grid = [24, 30, 36], [6, 8, 10]
d1 = [get(c_, 8) - get(36, 8) for c_ in cut]
d2 = [get(30, g) - get(30, 10) for g in grid]
print("cutoff (Ry), 8x8x8    ", dict(zip(cut, np.round(d1, 2).tolist())), "meV/atom")
print("k-grid, 30 Ry         ", dict(zip(grid, np.round(d2, 2).tolist())), "meV/atom")
fig, axes = plt.subplots(1, 2, figsize=(5.0, 2.0))
for ax, xs, ys, lab, tl in ((axes[0], cut, d1, "Wavefunction cutoff (Ry)", "Cutoff, 8×8×8 grid"),
                            (axes[1], grid, d2, "k-points per direction", "k-grid, 30 Ry cutoff")):
    ax.axhspan(0, 2, color="#DDE8F4", lw=0, zorder=0)
    ax.plot(xs, ys, "o-", color=BLUE, lw=1.3, ms=4.5)
    ax.set(xticks=xs, xlabel=lab, ylim=(-0.4, 13))
    ax.margins(x=0.08)
    ax.set_title(tl)
axes[0].set_ylabel("Energy above best run\n(meV per atom)")
axes[1].text(9.95, 2.35, "2 meV target", color=BLUE, ha="right", fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "si_convergence.png")

# ---------------------------------------------------------------- Brillouin zone
A = np.array([[-.5, 0, .5], [0, .5, .5], [-.5, .5, 0]])     # QE ibrav = 2, units of a
B = np.linalg.inv(A).T                                       # reciprocal vectors, 2pi/a
G = np.array([[i, j, l] for i in (-1, 0, 1) for j in (-1, 0, 1) for l in (-1, 0, 1)]) @ B
vor = Voronoi(G)
o = int(np.linalg.norm(G, axis=1).argmin())
fig = plt.figure(figsize=(2.1, 1.9))
ax = fig.add_subplot(projection="3d", proj_type="ortho")
view = np.array([np.cos(np.radians(18))*np.cos(np.radians(62)), np.cos(np.radians(18))*np.sin(np.radians(62)), np.sin(np.radians(18))])
edges = {}
for pair, ridge in zip(vor.ridge_points, vor.ridge_vertices):
    if o in pair and -1 not in ridge:
        n = G[pair[0] if pair[1] == o else pair[1]]
        for p, q in zip(ridge, ridge[1:] + ridge[:1]):
            edges[frozenset((p, q))] = edges.get(frozenset((p, q)), False) or n @ view > 0
for ed, front in edges.items():
    p, q = (vor.vertices[i] for i in ed)
    ax.plot(*zip(p, q), color="#444444" if front else "#BBBBBB", lw=0.7 if front else 0.5, ls="-" if front else ":")
pts = [k[j] for j in idx]
for i in range(len(pts) - 1):
    if i != 2:
        ax.plot(*zip(pts[i], pts[i+1]), color=ORANGE, lw=1.5)
right, up = np.array([-.883, .469, 0]), np.array([-.145, -.273, .951])   # screen axes of this view
off = {"Γ": .05*right + .17*up, "X": .17*right, "U": .06*right + .18*up, "K": -.18*right - .06*up,
       "L": .18*up, "W": -.19*up}
for n, p in {n: p for n, p in zip(names, pts)}.items():
    ax.scatter(*p, color=ORANGE, s=9, depthshade=False)
    ax.text(*(p + off[n]), n, fontsize=8.5, ha="center", va="center")
ax.view_init(elev=18, azim=62)
ax.set_box_aspect((1, 1, 1), zoom=1.3)
ax.set(xlim=(-.95, .95), ylim=(-.95, .95), zlim=(-.95, .95))
ax.set_axis_off()
fig.subplots_adjust(0, 0, 1, 1)
fig.savefig(FIG / "si_brillouin_zone.png")
