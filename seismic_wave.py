"""2D acoustic wave in a layered soil model (finite differences)."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter

nx, nz, dx = 301, 201, 5.0          # grid points and spacing (m)
dt, nt, f = 0.0007, 1400, 20.0       # time step (s), steps, frequency (Hz)

# Velocity model (m/s): three layers, the deeper interface is folded
x, z = np.meshgrid(np.arange(nx) * dx, np.arange(nz) * dx)
v = np.full(x.shape, 1800.0)
v[z > 400] = 2500.0
v[z > 700 + 60 * np.sin(x / 200)] = 3500.0

# Sponge layer outside the model, to damp reflections at the edges
width = 40
vp = np.pad(v, width, mode="edge")  # padded velocity model
iz, ix = np.indices(vp.shape)
dist = np.minimum.reduce([ix, vp.shape[1] - 1 - ix, iz, vp.shape[0] - 1 - iz])
damp = np.exp(-(0.015 * np.clip(width - dist, 0, None)) ** 2)
inner = (slice(width, width + nz), slice(width, width + nx))
src_row, src_col = width + 20, width + nx // 2   # 100 m depth, centre

def ricker(t):
    a = (np.pi * f * (t - 1.2 / f)) ** 2
    return (1 - 2 * a) * np.exp(-a)

old, p, snapshots = np.zeros_like(vp), np.zeros_like(vp), []
seis = np.zeros((nt, nx))           # receivers at 100 m depth
for it in range(nt):
    lap = np.zeros_like(p)
    lap[1:-1, 1:-1] = (p[2:, 1:-1] + p[:-2, 1:-1] + p[1:-1, 2:]
                       + p[1:-1, :-2] - 4 * p[1:-1, 1:-1]) / dx**2
    new = 2 * p - old + (vp * dt) ** 2 * lap
    new[src_row, src_col] += ricker(it * dt)
    old, p = p * damp, new * damp
    seis[it] = p[src_row, width:width + nx]
    if it % 12 == 0:
        snapshots.append(p[inner].copy())

extent = [0, (nx - 1) * dx, (nz - 1) * dx, 0]
clip = 0.5 * np.abs(snapshots[35]).max()     # color scale
fig, ax = plt.subplots(figsize=(7, 5))
ax.imshow(v, cmap="gray_r", extent=extent)
wave = ax.imshow(snapshots[0], cmap="RdBu_r", vmin=-clip, vmax=clip,
                 extent=extent, alpha=0.8)
ax.plot(nx // 2 * dx, 100, "*", ms=14, color="gold", mec="black")
ax.set(xlabel="Distance (m)", ylabel="Depth (m)")

def frame(i):
    wave.set_data(snapshots[i])
    ax.set_title(f"Seismic wave, t = {i * 12 * dt:.2f} s")
    return [wave]

frame(35)
fig.tight_layout()
fig.savefig("seismic_wave.png", dpi=100)
FuncAnimation(fig, frame, frames=len(snapshots)).save(
    "seismic_wave.gif", writer=PillowWriter(fps=12), dpi=80)
plt.close(fig)

# Seismogram (shot gather) with theoretical arrival times
offset = np.arange(nx) * dx - nx // 2 * dx
t0, v1, h = 1.2 / f, 1800.0, 300.0     # delay, top velocity, reflector below source
direct = t0 + np.abs(offset) / v1
reflect = t0 + np.sqrt(offset**2 + (2 * h) ** 2) / v1

lim = np.percentile(np.abs(seis), 98)
fig, ax = plt.subplots(figsize=(7, 7))
ax.imshow(seis, cmap="gray", vmin=-lim, vmax=lim, aspect="auto",
          extent=[offset[0], offset[-1], (nt - 1) * dt, 0])
ax.plot(offset, direct, "--", color="orange", label="Direct wave (theory)")
ax.plot(offset, reflect, "--", color="cyan", label="1st reflection (theory)")
ax.annotate("2nd reflection", xy=(0, 0.61), xytext=(220, 0.8),
            color="yellow", arrowprops=dict(color="yellow", arrowstyle="->"))
ax.set(title="Synthetic seismogram", xlabel="Offset (m)", ylabel="Time (s)",
       ylim=((nt - 1) * dt, 0))
ax.legend(loc="lower left")
fig.tight_layout()
fig.savefig("seismogram.png", dpi=120)
plt.close(fig)

try:
    from IPython import get_ipython
    from IPython.display import Image, display
    if get_ipython():
        display(Image(filename="seismic_wave.gif"))
        display(Image(filename="seismogram.png"))
except ImportError:
    pass
