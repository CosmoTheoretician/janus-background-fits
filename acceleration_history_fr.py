"""Version française, annotée, de la figure vitesse / décélération / accélération."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

z = np.linspace(0, 3, 600)
def E_lcdm(z, om=0.31): return np.sqrt(om * (1 + z) ** 3 + 1 - om)
def E_cpl(z, om=0.31, w0=-0.75, wa=-0.86):
    return np.sqrt(om * (1 + z) ** 3 + (1 - om) * (1 + z) ** (3 * (1 + w0 + wa)) * np.exp(-3 * wa * z / (1 + z)))
def E_janus(z, q0):
    arg = 1 + 2 * q0 * z
    return np.where(arg > 0, (1 + z) * np.sqrt(np.clip(arg, 0, None)), np.nan)

models = [("Modèle standard ΛCDM", E_lcdm(z), "C0", "-", 2.0),
          ("Ajustement de DESI (énergie noire variable)", E_cpl(z), "C2", "-", 2.0),
          ("Janus, valeur publiée q₀ = −0,087", E_janus(z, -0.087), "C3", "-", 2.5),
          ("Janus, meilleur ajustement aux données (q₀ = +0,085)", E_janus(z, 0.085), "C3", "--", 1.5)]

curves = []
for name, E, c, ls, lw in models:
    adot = E / (1 + z)
    q = np.gradient(np.log(E), np.log(1 + z)) - 1
    addot = -q * E**2 / (1 + z)
    curves.append((name, c, ls, lw, adot, q, addot))

fig, ax = plt.subplots(1, 3, figsize=(17, 5.4))
titles = ["① Vitesse d'expansion",
          "② Paramètre de décélération q",
          "③ Accélération de l'expansion"]
ylabels = ["vitesse ȧ, divisée par sa valeur actuelle",
           "q   (négatif = accélère, positif = freine)",
           "accélération ä, en unités de H₀²\n(positif = accélère, négatif = freine)"]
for k, a in enumerate(ax):
    for name, c, ls, lw, adot, q, addot in curves:
        a.plot(z, [adot, q, addot][k], color=c, ls=ls, lw=lw, label=name)
    a.set_title(titles[k], fontsize=12)
    a.set_ylabel(ylabels[k], fontsize=9)
    a.set_xlabel("décalage vers le rouge z", fontsize=9)
    a.axvline(0.65, color="C0", lw=0.6, ls=":")
    a.axvline(0.8, color="C2", lw=0.6, ls=":")
for a in ax[1:]:
    a.axhline(0, color="k", lw=0.8)
# shaded deceleration zone for the standard model / DESI (z > 0.8)
for a in ax:
    a.axvspan(0.8, 3, color="0.85", alpha=0.35, lw=0)
ax[1].text(1.5, -0.55, "zone grisée : ΛCDM et DESI\nfreinaient (z > 0,8)", fontsize=8, ha="center")
ax[2].annotate("DESI : maximum vers z ≈ 0,2,\nlégèrement plus faible aujourd'hui",
               xy=(0.18, 0.31), xytext=(0.6, 0.95), fontsize=8, arrowprops=dict(arrowstyle="->", lw=0.7))
ax[2].annotate("Janus : accélère de plus en plus\nfort en remontant dans le passé",
               xy=(2.5, 1.07), xytext=(1.15, 1.3), fontsize=8, arrowprops=dict(arrowstyle="->", lw=0.7))
ax[0].legend(fontsize=8, loc="lower left")
fig.suptitle("Histoire de l'expansion : modèle standard, ajustement de DESI et modèle Janus", fontsize=13)
fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig("results/acceleration_history_fr.png", dpi=130)
print("figure : results/acceleration_history_fr.png")
