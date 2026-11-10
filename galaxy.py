"""Milky Way, face-on. Real Gaia DR3 stars (data/gaia.csv) orbit with the measured
rotation curve; a synthetic exponential disc with spiral arms gives context.
    python galaxy.py          -> galaxy.png + galaxy.gif
    python galaxy.py --fetch  -> re-download the Gaia sample first
"""
import sys, urllib.parse, urllib.request
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.animation import FuncAnimation, PillowWriter

R_SUN = 8.2        # kpc, Sun-Galactic centre distance (GRAVITY 2019)
V_FLAT = 229.0     # km/s, flat rotation speed (Eilers+ 2019)
H_DISC = 2.6       # kpc, disc scale length (Bland-Hawthorn & Gerhard 2016)
KMS_TO_KPC_MYR = 1.0227e-3
OMEGA_PATTERN = 25 * KMS_TO_KPC_MYR  # spiral pattern speed, 25 km/s/kpc in rad/Myr

QUERY = """SELECT TOP 30000 l, b, parallax, phot_g_mean_mag FROM gaiadr3.gaia_source
WHERE parallax_over_error > 5 AND parallax > 0.2 AND random_index < 3000000"""


def fetch(path="data/gaia.csv"):
    d = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": QUERY}).encode()
    r = urllib.request.urlopen("https://gea.esac.esa.int/tap-server/tap/sync", d, timeout=170).read()
    open(path, "wb").write(r)


def omega(R):
    """Angular speed in rad/Myr from a rising-then-flat rotation curve."""
    v = V_FLAT * (1 - np.exp(-R / 1.5))
    return v * KMS_TO_KPC_MYR / np.maximum(R, 0.05)


def real_stars():
    g = pd.read_csv("data/gaia.csv")
    d = 1 / g.parallax                       # kpc
    l, b = np.radians(g.l), np.radians(g.b)
    x = -R_SUN + d * np.cos(b) * np.cos(l)   # galactocentric; Sun at (-R_SUN, 0)
    y = d * np.cos(b) * np.sin(l)
    return np.hypot(x, y), np.arctan2(y, x), g.phot_g_mean_mag.to_numpy()


def disc(n=60000, seed=1):
    rng = np.random.default_rng(seed)
    R = rng.gamma(2, H_DISC, n * 2)
    th = rng.uniform(0, 2 * np.pi, n * 2)
    arms = 1 + 0.9 * np.cos(2 * (th - np.log(np.maximum(R, 0.1) / 3) / np.tan(np.radians(13))))
    keep = (rng.uniform(0, 1.9, n * 2) < arms) & (R < 15)
    return R[keep][:n], th[keep][:n]


def main():
    if "--fetch" in sys.argv:
        fetch()
    R, th0, mag = real_stars()
    Rd, thd = disc()
    size = np.clip((16 - mag) * 0.6, 0.3, 3)

    fig = plt.figure(figsize=(8, 8), facecolor="black")
    ax = fig.add_axes([0, 0, 1, 1], facecolor="black")
    ax.set_xlim(-16, 16); ax.set_ylim(-16, 16); ax.axis("off")
    bg = ax.scatter(Rd, Rd, s=0.4, c="#5b7bd5", alpha=0.35, linewidths=0)
    fg = ax.scatter(R, R, s=size, c="#ffe9b0", alpha=0.7, linewidths=0)
    ax.plot(0, 0, "o", c="#fff2c0", ms=6)                       # Sgr A*
    ax.plot(-R_SUN, 0, "o", c="#ff5555", ms=3)                  # Sun (its start position)
    ax.text(-15.6, 15, "Milky Way, face-on  |  Gaia DR3 stars (yellow) over a modelled disc (blue)",
            color="w", fontsize=8, va="top")
    clock = ax.text(-15.6, -15.4, "", color="w", fontsize=9)

    def draw(t):  # t in Myr; real stars shear (differential rotation), arms rotate rigidly
        a = th0 - omega(R) * t                                   # clockwise seen from NGP
        fg.set_offsets(np.c_[R * np.cos(a), R * np.sin(a)])
        b = thd - OMEGA_PATTERN * t
        bg.set_offsets(np.c_[Rd * np.cos(b), Rd * np.sin(b)])
        clock.set_text(f"t = {t:.0f} Myr")

    draw(0); fig.savefig("galaxy.png", dpi=110, facecolor="black")
    ani = FuncAnimation(fig, lambda i: draw(i * 8), frames=90)
    ani.save("galaxy.gif", writer=PillowWriter(fps=20), dpi=70, savefig_kwargs={"facecolor": "black"})


if __name__ == "__main__":
    main()
