#!/usr/bin/env python3
"""analise_q31b.py - ITEM 3.1 REFEITO (arquivo dados/Q31_1.csv), com o bloco DERIV_FILT, VP = Vc1/Vin.

Sintonia IAE digitada: kp 7,222; ki 0,06449; kd 71,63; alfa = 1 (PI_D); Tf_D = 1 s.
Degrau de SP 44,1 -> 50,1 % em t = 1005 s (SO manual = 51,0 antes de fechar a malha).
Uso (da pasta entrega/):  python3 codigos/python/analise_q31b.py  -> figs_exp/q31b.png e resultados_q31b.txt
"""

import sys, os, io, numpy as np

sys.path.insert(0, os.path.dirname(__file__))
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from load_q import load
from simexp import mediana_movel
from plc_sim import plc

plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.alpha": 0.3, "figure.dpi": 150})
KP, KI, KD, TF, OFF1, TS = 7.222, 0.06449, 71.63, 1.0, -0.30, 0.02
LOG = io.StringIO()


def pr(s):
    print(s)
    LOG.write(s + "\n")


d = load("dados/Q31_1.csv")
SO, SP, VP = d["SO"], d["SP"], d["VP"]
i0, up = 960, 1005
sp, ex, so = SP[i0:], VP[i0:], SO[i0:]
n, td = len(sp), up - i0
sp0, sp1 = SP[up - 1], SP[up]


def roda(sigma, deriv="filt2"):
    t, sc, _, vpr = plc(
        sp,
        SO[i0],
        VP[i0],
        kp=KP,
        ki=KI,
        kd=KD,
        alfa=1.0,
        sigma_lsb=sigma,
        deriv=deriv,
        tf=TF,
        d_init_auto=True,
        no=0,
        off=OFF1,
    )
    ix = (np.arange(n) / TS).astype(int)
    return sc[ix], vpr[ix]


def metr(y):
    dd = sp1 - sp0
    yn = (y - sp0) / dd
    t63 = next(i for i in range(td, len(y)) if yn[i] >= 0.632) - td
    fora = np.where(np.abs(y - sp1) > 0.02 * dd)[0]
    return max(0, (y[td:].max() - sp1) / dd * 100), t63, (fora[-1] - td if len(fora) and fora[-1] > td else 0)


pr(
    "== Q31_1 (item 3.1 refeito, VP = Vc1): SP %.1f -> %.1f em t=%d s (degrau de %.1f pontos)"
    % (sp0, sp1, up, sp1 - sp0)
)
S, V = roda(0.15)
S4, V4 = roda(0.15, deriv="4pt")  # o que o programa ORIGINAL (sem filtro) faria
m = mediana_movel(so, 9)
for rot, y in (("ENSAIO", mediana_movel(ex, 5)), ("SIM DERIV_FILT", V)):
    o, t63, ts = metr(y)
    pr("   %-16s sobressinal %.1f %% | t63 %d s | acomodacao (2 %%) %d s" % (rot, o, t63, ts))
pr(
    "   RMS VP sim x ensaio: %.3f %% (max %.2f) | RMS SC sim x SO(mediana): %.2f %%"
    % (np.sqrt(np.mean((V - ex) ** 2)), np.abs(V - ex).max(), np.sqrt(np.mean((S - m) ** 2)))
)
pr(
    "   SO apos o degrau (3 s): ensaio max %.1f | sim max %.1f | final ensaio %.1f sim %.1f | desvio do SO (ult. 200 s) ensaio %.2f sim %.2f"
    % (
        so[td : td + 3].max(),
        S[td : td + 3].max(),
        so[-100:].mean(),
        S[-100:].mean(),
        so[-200:].std(),
        S[-200:].std(),
    )
)
pr(
    "   com a derivada ORIGINAL (4 pontos) a simulacao daria desvio do SO %.1f (saturando em 10 e 100 %%): o DERIV_FILT resolveu o ruido"
    % S4[-200:].std()
)
fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
tt = np.arange(n) - td
ax[0].plot(tt, sp, "k:", label="SP")
ax[0].plot(tt, ex, "b", lw=1, label="VP ensaio (Vc1)")
ax[0].plot(tt, V, "g", lw=1, label="VP sim (DERIV_FILT)")
ax[0].set(xlabel="t - degrau [s]", ylabel="%", title="Q31 refeito: VP")
ax[0].legend(fontsize=7)
ax[1].plot(tt, so, color="#9cc9e0", lw=0.6, label="SO bruto")
ax[1].plot(tt, m, "b", lw=1, label="SO (mediana)")
ax[1].plot(tt, S, "g", lw=1, label="SC sim")
ax[1].set(xlabel="t - degrau [s]", title="Q31 refeito: sinal de controle")
ax[1].legend(fontsize=7)
plt.tight_layout()
plt.savefig("figs_exp/q31b.png")
open("resultados_q31b.txt", "w").write(LOG.getvalue())
