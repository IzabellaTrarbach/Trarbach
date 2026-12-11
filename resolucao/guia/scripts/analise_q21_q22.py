#!/usr/bin/env python3
"""analise_q21_q22.py - ENSAIOS Q21 (item 2.1, PID 2GL) E Q22 (item 2.2, disturbio com Rp) x SIMULACAO.

IMPORTANTE: nestes dois ensaios a VP e a tensao do capacitor 1 (Vc1/Vin, curva tipo C, ganho 0,87), nao a Vc3.
A sintonia e a do PID 2GL do item 2.1 (kp 5,057; ki 0,0558; kd 56,21; alfa do programa 0,36; DERIV_FILT com Tf = 1 s).
  Q21: degrau de SP 44,1 -> 54,1 % (malha fechada).
  Q22: malha fechada em VP = SP = 25,7 %; Rp = 37,5 kohm ligado em paralelo com R4 (no 3) em t = 257 s (VP1 comeca a cair).
Uso (da pasta entrega/):  python3 codigos/python/analise_q21_q22.py  -> figs_exp/q21.png, q22.png e resultados_q21_q22.txt
"""

import sys, os, io, numpy as np

sys.path.insert(0, os.path.dirname(__file__))
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from load_q import load
from simexp import mediana_movel, A, B
from plc_sim import plc

plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.alpha": 0.3, "figure.dpi": 150})
os.makedirs("figs_exp", exist_ok=True)
LOG = io.StringIO()


def pr(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    LOG.write(s + "\n")


KP, KI, KD, ALFA, TF = 5.057, 0.0558, 56.21, 0.36, 1.0  # sintonia digitada no programa
OFF1 = -0.30  # offset da reta VP = K1*SO + off para o no 1 (ajustada nos patamares)
TS = 0.02


def roda(sp, so0, vp0, alfa=ALFA, sigma=0.15, **kw):
    """Simulacao fiel ao PLC (no 1 medido, DERIV_FILT); devolve SC e VP em 1 amostra/s."""
    t, sc, vpa, vpr = plc(
        sp,
        so0,
        vp0,
        kp=KP,
        ki=KI,
        kd=KD,
        alfa=alfa,
        sigma_lsb=sigma,
        deriv="filt2",
        tf=TF,
        d_init_auto=True,
        no=0,
        off=OFF1,
        **kw
    )
    ix = (np.arange(len(sp)) / TS).astype(int)
    return sc[ix], vpr[ix]


# ================================================================ Q21
d = load("dados/Q21.csv")
SO, SP, VP = d["SO"], d["SP"], d["VP"]
i0, up = 1100, 1183  # inicio do trecho (SO manual = 51,1; SP acompanha a VP) e degrau do SP
sp, ex, so = SP[i0:], VP[i0:], SO[i0:]
n, td = len(sp), up - i0
pr(
    "== Q21 (item 2.1, PID 2GL, VP = Vc1): SP %.1f -> %.1f em t=%d s (degrau de %.1f pontos)"
    % (SP[up - 1], SP[up], up, SP[up] - SP[up - 1])
)
S, V = roda(sp, SO[i0], VP[i0])
S1, V1 = roda(sp, SO[i0], VP[i0], alfa=1.0)  # mesma sintonia com PI_D comum (alfa = 1), so previsao
m = mediana_movel(so, 9)
sp0, sp1 = SP[up - 1], SP[up]


def metr(y):
    dd = sp1 - sp0
    yn = (y - sp0) / dd
    t63 = next(i for i in range(td, len(y)) if yn[i] >= 0.632) - td
    fora = np.where(np.abs(y - sp1) > 0.02 * dd)[0]
    return max(0, (y[td:].max() - sp1) / dd * 100), t63, (fora[-1] - td if len(fora) and fora[-1] > td else 0)


for rot, y in (("ENSAIO", mediana_movel(ex, 5)), ("SIM 2GL alfa=0,36", V), ("SIM alfa=1 (PI_D)", V1)):
    o, t63, ts = metr(y)
    pr("   %-18s sobressinal %.1f %% | t63 %d s | acomodacao (2 %%) %d s" % (rot, o, t63, ts))
pr(
    "   RMS VP sim x ensaio: %.3f %% (max %.2f) | RMS SC sim x SO(mediana): %.2f %%"
    % (np.sqrt(np.mean((V - ex) ** 2)), np.abs(V - ex).max(), np.sqrt(np.mean((S - m) ** 2)))
)
pr(
    "   salto do SO nos 3 s apos o degrau: ensaio %.1f -> %.1f | sim %.1f -> %.1f ; SO final ensaio %.1f sim %.1f ; alfa=1 daria SO max %.1f"
    % (
        so[td - 1],
        so[td : td + 3].max(),
        S[td - 1],
        S[td : td + 3].max(),
        so[-100:].mean(),
        S[-100:].mean(),
        S1.max(),
    )
)
fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
tt = np.arange(n) - td
ax[0].plot(tt, sp, "k:", label="SP")
ax[0].plot(tt, ex, "b", lw=1, label="VP ensaio")
ax[0].plot(tt, V, "g", lw=1, label="VP sim (2GL, alfa 0,36)")
ax[0].plot(tt, V1, "r--", lw=1, label="VP sim (alfa = 1)")
ax[0].set(xlabel="t - degrau [s]", ylabel="%", title="Q21: VP (Vc1)")
ax[0].legend(fontsize=7)
ax[1].plot(tt, so, color="#9cc9e0", lw=0.6, label="SO bruto")
ax[1].plot(tt, m, "b", lw=1, label="SO (mediana)")
ax[1].plot(tt, S, "g", lw=1, label="SC sim (2GL)")
ax[1].plot(tt, S1, "r--", lw=1, label="SC sim (alfa = 1)")
ax[1].set(xlabel="t - degrau [s]", title="Q21: sinal de controle")
ax[1].legend(fontsize=7)
plt.tight_layout()
plt.savefig("figs_exp/q21.png")
plt.close()

# ================================================================ Q22
RP, TRP = 37500.0, 257
d = load("dados/Q22.csv")
SO, SP, VP, VP1 = d["SO"], d["SP"], d["VP"], d["VP1"]
n = len(SO)
pr(
    "\n== Q22 (item 2.2, VP = Vc1): VP = SP = %.2f %%, SO = %.1f; Rp = %.1f kohm ligado em t=%d s"
    % (SP[0], SO[0], RP / 1000, TRP)
)
S, V = roda(SP, SO[0], VP[0], Rp_gp=1 / RP, gp_t=TRP)
m = mediana_movel(SO, 9)
pr(
    "   VP: media antes %.2f | minimo depois %.2f (queda %.2f pontos) | media final %.2f"
    % (VP[:TRP].mean(), VP[TRP:].min(), VP[:TRP].mean() - VP[TRP:].min(), VP[-100:].mean())
)
pr(
    "   SIM: minimo depois %.2f (queda %.2f) | RMS VP sim x ensaio %.3f (max %.2f)"
    % (V[TRP:].min(), V[:TRP].mean() - V[TRP:].min(), np.sqrt(np.mean((V - VP) ** 2)), np.abs(V - VP).max())
)
pr(
    "   SO: antes %.1f -> final ensaio %.1f | sim %.1f (RMS SC x SO mediana %.2f)"
    % (SO[:TRP].mean(), SO[-100:].mean(), S[-100:].mean(), np.sqrt(np.mean((S - m) ** 2)))
)
A2 = A.copy()
A2[2, 2] -= 1 / RP / 955e-6
x0 = np.linalg.solve(-A, B) * SO[:TRP].mean()
x1 = np.linalg.solve(-A2, B) * SO[-100:].mean()
pr(
    "   no 2 (VP1): ensaio %.2f -> %.2f | modelo (regime) %.2f -> %.2f ; no 3 previsto pelo modelo: %.2f -> %.2f"
    % (VP1[:TRP].mean(), VP1[-100:].mean(), x0[1], x1[1], x0[2], x1[2])
)
fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
ax[0].plot(SP, "k:", label="SP")
ax[0].plot(VP, "b", lw=1, label="VP ensaio (Vc1)")
ax[0].plot(V, "g", lw=1, label="VP sim")
ax[0].axvline(TRP, color="gray", ls="--", lw=0.8)
ax[0].set(xlabel="t [s]", ylabel="%", title="Q22: VP com Rp ligado em %d s" % TRP, ylim=(24.5, 26.5))
ax[0].legend(fontsize=7)
ax[1].plot(SO, color="#9cc9e0", lw=0.6, label="SO bruto")
ax[1].plot(m, "b", lw=1, label="SO (mediana)")
ax[1].plot(S, "g", lw=1, label="SC sim")
ax[1].axvline(TRP, color="gray", ls="--", lw=0.8)
ax[1].set(xlabel="t [s]", title="Q22: sinal de controle")
ax[1].legend(fontsize=7)
plt.tight_layout()
plt.savefig("figs_exp/q22.png")
plt.close()
open("resultados_q21_q22.txt", "w").write(LOG.getvalue())
