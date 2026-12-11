#!/usr/bin/env python3
"""analise_q41.py - ENSAIO Q41 (item 4.1): PID de Ziegler-Nichols (razao de decaimento 1/4), VP = Vc3/Vin.

Sintonia digitada: kp 28,654; ki 0,6659 (Ti 43,03 s); kd 197,3 (Td 6,885 s); alfa = 1 (PI_D); DERIV_FILT com Tf = 1 s.
O registro tem DOIS degraus de SP:  3,9 -> 10 % (em t = 58 s, SC satura em 100 %)  e  10 -> 11 % (em t = 399 s).
Uso (da pasta entrega/):  python3 codigos/python/analise_q41.py  -> figs_exp/q41.png e resultados_q41.txt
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
KP, TI, TD, TF, TS = 28.654, 43.031, 6.885, 1.0, 0.02
LOG = io.StringIO()


def pr(s):
    print(s)
    LOG.write(s + "\n")


d = load("dados/Q41.csv")
SO, SP, VP = d["SO"], d["SP"], d["VP"]
i0 = 20  # inicio do trecho (SO manual = 10,4; SP acompanha a VP em 3,9)
s1 = next(i for i in range(i0, len(SP)) if SP[i] - SP[i - 1] > 3)  # 1o degrau
s2 = next(i for i in range(s1 + 50, len(SP)) if SP[i] - SP[i - 1] > 0.5)  # 2o degrau
sp = SP[i0:].copy()
sp[: s1 - i0 - 1] = SP[i0]  # ignora o "piscar" do SP em manual
ex, so, n = VP[i0:], SO[i0:], len(SP) - i0
t, sc, _, vr = plc(
    sp,
    10.4,
    ex[0],
    kp=KP,
    ki=KP / TI,
    kd=KP * TD,
    alfa=1.0,
    sigma_lsb=0.15,
    deriv="filt2",
    tf=TF,
    d_init_auto=True,
)
ix = (np.arange(n) / TS).astype(int)
S, V = sc[ix], vr[ix]
m = mediana_movel(so, 9)
pr(
    "== Q41 (item 4.1, Ziegler-Nichols PID, VP = Vc3): degraus de SP em t=%d s (%.1f -> %.1f) e t=%d s (%.1f -> %.1f)"
    % (s1, SP[s1 - 1], SP[s1], s2, SP[s2 - 1], SP[s2])
)
pr(
    "   RMS VP sim x ensaio: %.3f %% (max %.2f) | RMS SC sim x SO(mediana): %.2f %%"
    % (np.sqrt(np.mean((V - ex) ** 2)), np.abs(V - ex).max(), np.sqrt(np.mean((S - m) ** 2)))
)


def seg(nome, y, a, b, sp0, sp1):
    """sobressinal, t63 e razao de decaimento (2o pico / 1o pico) de um degrau, entre as amostras a e b."""
    dd = sp1 - sp0
    seg_ = y[a:b]
    pico = seg_.max()
    yn = (seg_ - sp0) / dd
    t63 = next(i for i in range(len(seg_)) if yn[i] >= 0.632)
    # razao de decaimento: 1o pico, vale seguinte e 2o pico (VP suavizada com mediana de 7 s)
    ys = mediana_movel(seg_, 7)
    p1 = int(np.argmax(ys[:70]))
    v = p1 + int(np.argmin(ys[p1 : p1 + 70]))
    p2 = v + int(np.argmax(ys[v : v + 70]))
    r = (ys[p2] - sp1) / (ys[p1] - sp1) if ys[p1] > sp1 else float("nan")
    pk = [p1]
    pr(
        "   %-8s degrau %.1f->%.1f: sobressinal %.0f %% | t63 %d s | razao de decaimento (2o/1o pico) %.2f | 1o pico em %d s"
        % (nome, sp0, sp1, max(0, (pico - sp1) / dd * 100), t63, r, pk[0] if pk else -1)
    )


for nome, y in (("ENSAIO", ex), ("SIMUL.", V)):
    seg(nome + " 1o", y, s1 - i0, s2 - i0 - 5, SP[s1 - 1], SP[s1])
    seg(nome + " 2o", y, s2 - i0, n, SP[s2 - 1], SP[s2])
pr(
    "   SO: 1o degrau satura em 100 %% por ~%d s (ensaio) | SO final ensaio %.1f sim %.1f"
    % (np.sum(so[s1 - i0 : s1 - i0 + 40] > 99), so[-100:].mean(), S[-100:].mean())
)
fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
tt = np.arange(n) + i0
ax[0].plot(tt, sp, "k:", label="SP")
ax[0].plot(tt, ex, "b", lw=1, label="VP ensaio")
ax[0].plot(tt, V, "g", lw=1, label="VP sim (PLC, DERIV_FILT)")
ax[0].set(xlabel="t [s]", ylabel="%", title="Q41: VP (Vc3)")
ax[0].legend(fontsize=7)
ax[1].plot(tt, so, color="#9cc9e0", lw=0.6, label="SO bruto")
ax[1].plot(tt, m, "b", lw=1, label="SO (mediana)")
ax[1].plot(tt, S, "g", lw=1, label="SC sim")
ax[1].set(xlabel="t [s]", title="Q41: sinal de controle")
ax[1].legend(fontsize=7)
plt.tight_layout()
plt.savefig("figs_exp/q41.png")
open("resultados_q41.txt", "w").write(LOG.getvalue())
