"""Expansion speed, deceleration parameter and acceleration vs redshift: LCDM, DESI w0wa, Janus."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

z = np.linspace(0, 3, 600)

def E_lcdm(z, om=0.31):
    return np.sqrt(om * (1 + z) ** 3 + 1 - om)

def E_cpl(z, om=0.31, w0=-0.75, wa=-0.86):
    f = (1 + z) ** (3 * (1 + w0 + wa)) * np.exp(-3 * wa * z / (1 + z))
    return np.sqrt(om * (1 + z) ** 3 + (1 - om) * f)

def E_janus(z, q0):
    arg = 1 + 2 * q0 * z
    return np.where(arg > 0, (1 + z) * np.sqrt(np.clip(arg, 0, None)), np.nan)

models = [("flat ΛCDM (Ωm = 0.31)", E_lcdm(z), "C0", "-"),
          ("DESI w0wa (−0.75, −0.86)", E_cpl(z), "C2", "-"),
          ("Janus q0 = −0.087", E_janus(z, -0.087), "C3", "-"),
          ("Janus q0 = +0.085", E_janus(z, 0.085), "C3", "--")]

fig, ax = plt.subplots(1, 3, figsize=(15, 4.3))
lines = ["z_acc (onset of acceleration) and z of maximum acceleration", ""]
for name, E, c, ls in models:
    adot = E / (1 + z)                                   # da/dt in units of H0
    lnE = np.log(E)
    q = np.gradient(lnE, np.log(1 + z)) - 1              # q = dlnH/dln(1+z) - 1
    addot = -q * E**2 / (1 + z)                          # d2a/dt2 in units of H0^2
    ax[0].plot(z, adot, c, ls=ls, label=name)
    ax[1].plot(z, q, c, ls=ls, label=name)
    ax[2].plot(z, addot, c, ls=ls, label=name)
    ok = np.isfinite(q)
    sign = np.where(np.diff(np.sign(q[ok])) != 0)[0]
    zacc = z[ok][sign[0]] if len(sign) else None
    zmax = z[ok][np.nanargmax(addot[ok])]
    lines.append(f"{name:28s} z_acc = {('none (q<0 at all z)' if (zacc is None and np.all(q[ok] < 0)) else ('none (q>0 at all z)' if zacc is None else f'{zacc:.2f}')):>22s}   max acceleration at z = {zmax:.2f}")
ax[0].set_ylabel("ȧ / H0  (expansion speed)"); ax[0].set_title("drift ∝ ȧ(today) − ȧ(z)")
ax[1].axhline(0, color="k", lw=0.7); ax[1].set_ylabel("q(z)  (q < 0: accelerating)")
ax[2].axhline(0, color="k", lw=0.7); ax[2].set_ylabel("ä / H0²  (acceleration)")
for a in ax:
    a.set_xlabel("z"); a.legend(fontsize=7)
fig.tight_layout()
fig.savefig("results/acceleration_history.png", dpi=120)
text = "\n".join(lines); print(text)
open("results/acceleration_history.txt", "w").write(text + "\n")
