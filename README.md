# galaxy-sim

Face-on Milky Way animation in Python.

![galaxy](galaxy.gif)

- **Real data:** 30,000 stars from Gaia DR3 (ESA archive, parallax S/N > 5, within a few kpc), converted to galactocentric positions (`data/gaia.csv`).
- **Real physics inputs:** Sun at 8.2 kpc, flat rotation curve 229 km/s, disc scale length 2.6 kpc, spiral pattern speed 25 km/s/kpc.
- **Simulated:** the Gaia stars follow circular orbits with differential rotation (you see them shear). The blue disc with spiral arms is a *model*, not data. Gaia only covers our local patch (the yellow wedge, empty toward the galactic centre because of dust).

```
pip install numpy pandas matplotlib pillow
python galaxy.py            # writes galaxy.png and galaxy.gif
python galaxy.py --fetch    # re-download the Gaia sample first
```
