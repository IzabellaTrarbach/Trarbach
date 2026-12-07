#!/usr/bin/env python3
"""analise_q31_q42.py - ANALISE DOS ENSAIOS Q31 (item 3.1, IAE) E Q42 (item 4.2, I_PD com Ziegler-Nichols).

O que faz:
  Q31: compara o ensaio com (a) simulacao ideal, (b) simulacao fiel ao PLC com a derivada original (4 pontos)
       e (c) previsao com o novo bloco DERIV_FILT. Mostra que o programa usado foi o ORIGINAL (SO saturando).
  Q42: compara o ensaio com a simulacao ideal (I_PD) e com a simulacao fiel ao PLC usando DERIV_FILT (Tf = 1 s).
Uso (da pasta entrega/):  python3 codigos/python/analise_q31_q42.py   -> figs_exp/q31.png, q42.png e resultados_q31_q42.txt
"""

import sys, os, io, numpy as np

sys.path.insert(0, os.path.dirname(__file__))
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from load_q import load
from simexp import simula, amostra, mediana_movel
from plc_sim import plc

plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.alpha": 0.3, "figure.dpi": 150})
os.makedirs("figs_exp", exist_ok=True)
LOG = io.StringIO()


def pr(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    LOG.write(s + "\n")


TS = 0.02


def roda_plc(SP, so0, vp0, kp, ki, kd, alfa, **kw):
    """Roda o simulador fiel ao PLC e devolve SC e VP real em 1 amostra/s."""
    t, sc, vpa, vpr = plc(SP, so0, vp0, kp=kp, ki=ki, kd=kd, alfa=alfa, **kw)
    ix = (np.arange(len(SP)) / TS).astype(int)
    return sc[ix], vpr[ix]


# ============================================================ Q31 (item 3.1: IAE, Kp 7,222; Ti 111,98; Td 9,917)
KP, TI, TD = 7.222, 111.98, 9.917
KI, KD = KP / TI, KP * TD
d = load("dados/Q31.csv")
SO, SP, VP = d["SO"], d["SP"], d["VP"]
i0 = 527  # segundo em que o SO deixa de ser 20 (malha fechada); SP ainda ~ VP (7,7)
up = 530  # SP vai para 25 %
sp = SP[i0:].copy()
sp[: up - i0] = SP[i0]  # ignora o "piscar" do SP em 524 (digitacao em manual)
ex = VP[i0:]
so = SO[i0:]
n = len(sp)
pr(
    "== Q31 (item 3.1): malha fechada em t=%d s (SO manual 20 %%, VP %.2f %%); SP 7,7 -> 25 %% em t=%d s (degrau de %.1f pontos)"
    % (i0, VP[i0 - 1], up, 25 - SP[i0])
)
pr(
    "   EXP: VP final (ult. 300 s) %.2f %% (SP = 25)  | SO medio %.1f | desvio padrao do SO %.1f | fracao do tempo saturado (SO<=10,1 ou >=99) %.2f"
    % (ex[-300:].mean(), so[-300:].mean(), so[-300:].std(), np.mean((so[-300:] > 99) | (so[-300:] < 10.1)))
)
yn = (mediana_movel(ex, 9) - 7.7) / (25 - 7.7)
t63 = next(i for i in range(len(yn)) if yn[i] >= 0.632) - (up - i0)
pr("   EXP: VP chega a 63,2 %% do degrau em %d s; VP maxima %.2f %%" % (t63, ex.max()))
# (a) ideal
t, vp, sc = simula(sp, 20.0, VP[i0 - 1], KP, TI, TD)
vpi = amostra(t, vp, n)
sci = amostra(t, sc, n)
yi = (vpi - 7.7) / (25 - 7.7)
pr(
    "   IDEAL (sem ruido): VP final %.2f %% | t63 %d s | sobressinal %.1f %%"
    % (
        vpi[-300:].mean(),
        next(i for i in range(n) if yi[i] >= 0.632) - (up - i0),
        max(0, (vpi.max() - 25) / 17.3 * 100),
    )
)
# (b) fiel ao PLC, derivada original; sigma do AD ajustado (0,15 reproduziu o Q11; aqui o ruido e maior)
res = {}
for sg in (0.15, 1.2):
    S, V = roda_plc(sp, 20.0, VP[i0 - 1], KP, KI, KD, 1.0, sigma_lsb=sg)
    res[sg] = (S, V)
    pr(
        "   PLC original (sigma=%.2f LSB): VP final %.2f | SO medio %.1f | sd %.1f | saturado %.2f | VP RMS x exp %.2f"
        % (
            sg,
            V[-300:].mean(),
            S[-300:].mean(),
            S[-300:].std(),
            np.mean((S[-300:] > 99) | (S[-300:] < 10.1)),
            np.sqrt(np.mean((V - ex) ** 2)),
        )
    )
# (b2) varredura do ruido do AD: mostra por que sigma = 1,2 LSB (e nao 0,15) reproduz este ensaio
for sg in (0.15, 0.3, 0.5, 0.8, 1.2):
    S, V = roda_plc(sp, 20.0, VP[i0 - 1], KP, KI, KD, 1.0, sigma_lsb=sg)
    pr(
        "   varredura sigma=%.2f LSB: VP final %.2f | SO medio %.1f | sd %.1f | saturado %.2f"
        % (sg, V[-300:].mean(), S[-300:].mean(), S[-300:].std(), np.mean((S[-300:] > 99) | (S[-300:] < 10.1)))
    )
# (c) previsao com DERIV_FILT
Sf, Vf = roda_plc(
    sp, 20.0, VP[i0 - 1], KP, KI, KD, 1.0, sigma_lsb=1.2, deriv="filt2", tf=1.0, d_init_auto=True
)
yf = (Vf - 7.7) / 17.3
pr(
    "   PREVISAO DERIV_FILT Tf=1 (sigma=1,2): VP final %.2f | SO medio %.1f | sd %.2f | t63 %d s | sobressinal %.1f %%"
    % (
        Vf[-300:].mean(),
        Sf[-300:].mean(),
        Sf[-300:].std(),
        next(i for i in range(n) if yf[i] >= 0.632) - (up - i0),
        max(0, (Vf.max() - 25) / 17.3 * 100),
    )
)
tt = np.arange(n) - (up - i0)
fig, ax = plt.subplots(2, 2, figsize=(10, 5.6), sharex=True)
ax[0, 0].plot(tt, sp, "k:", label="SP")
ax[0, 0].plot(tt, ex, "b", label="VP exp.")
ax[0, 0].plot(tt, vpi, "r--", label="VP sim. ideal")
ax[0, 0].plot(tt, res[1.2][1], "g", lw=0.8, label="VP sim. PLC original")
ax[0, 0].legend(fontsize=7)
ax[0, 0].set_title("Q31 (item 3.1): VP")
ax[0, 1].plot(tt, ex, "b", label="VP exp.")
ax[0, 1].plot(tt, Vf, "m", label="VP prevista com DERIV_FILT")
ax[0, 1].plot(tt, sp, "k:")
ax[0, 1].legend(fontsize=7)
ax[0, 1].set_title("Previsao com o bloco DERIV_FILT (Tf = 1 s)")
ax[1, 0].plot(tt, so, color="#9ecae1", lw=0.6, label="SO exp.")
ax[1, 0].plot(tt, res[1.2][0], color="#fb6a4a", lw=0.5, alpha=0.7, label="SO sim. PLC original")
ax[1, 0].plot(tt, sci, "r--", lw=1, label="SC ideal")
ax[1, 0].legend(fontsize=7)
ax[1, 0].set_title("SO: saturando entre 10 e 100 %")
ax[1, 0].set_ylim(0, 105)
ax[1, 1].plot(tt, Sf, "m", lw=0.8, label="SC previsto com DERIV_FILT")
ax[1, 1].plot(tt, sci, "r--", lw=1, label="SC ideal")
ax[1, 1].legend(fontsize=7)
ax[1, 1].set_ylim(0, 105)
for a in ax[1]:
    a.set_xlabel("t - t_degrau [s]")
plt.tight_layout()
plt.savefig("figs_exp/q31.png")
plt.close()

# ============================================================ Q42 (item 4.2: I_PD, Z-N: Kp 28,654; Ti 43,031; Td 6,885; alfa = 0)
KP, TI, TD = 28.654, 43.031, 6.885
KI, KD = KP / TI, KP * TD
d = load("dados/Q42.csv")
SO, SP, VP = d["SO"], d["SP"], d["VP"]
i0 = 276
st = 281  # malha fechada (SO sai de 20) e degrau do SP
sp = SP[i0:].copy()
sp[: st - i0] = SP[i0]
ex = VP[i0:]
so = SO[i0:]
n = len(sp)
sp0 = 7.7
sp1 = SP[st + 5]
pr(
    "\n== Q42 (item 4.2, I_PD com Z-N): malha fechada em t=%d s (SO manual 20 %%); SP %.1f -> %.2f %% em t=%d s (degrau de %.1f pontos)"
    % (i0, sp0, sp1, st, sp1 - sp0)
)
yn = (mediana_movel(ex, 9) - sp0) / (sp1 - sp0)
t63 = next(i for i in range(n) if yn[i] >= 0.632) - (st - i0)
bad = np.where(np.abs(mediana_movel(ex, 15) - sp1) > 0.02 * (sp1 - sp0))[0]
pr(
    "   EXP: VP max %.2f %% (sobressinal %.1f %%) | t63 %d s | VP final (ult. 200 s) %.2f %% | SO max %.1f min %.1f | SO medio final %.1f sd %.1f"
    % (
        ex.max(),
        (ex.max() - sp1) / (sp1 - sp0) * 100,
        t63,
        ex[-200:].mean(),
        so.max(),
        so.min(),
        so[-200:].mean(),
        so[-200:].std(),
    )
)
t, vp, sc = simula(sp, 20.0, VP[i0 - 1], KP, TI, TD, modo="I_PD")
vpi = amostra(t, vp, n)
sci = amostra(t, sc, n)
yi = (vpi - sp0) / (sp1 - sp0)
pr(
    "   IDEAL I_PD: sobressinal %.1f %% | t63 %d s | SC max %.1f | SC final %.1f | VP RMS x exp %.2f"
    % (
        max(0, (vpi.max() - sp1) / (sp1 - sp0) * 100),
        next(i for i in range(n) if yi[i] >= 0.632) - (st - i0),
        sci.max(),
        sci[-1],
        np.sqrt(np.mean((vpi - ex) ** 2)),
    )
)
res = {}
for lab, kw in (
    ("PLC original (4 pontos)", dict()),
    ("PLC com DERIV_FILT Tf=1", dict(deriv="filt2", tf=1.0, d_init_auto=True)),
):
    S, V = roda_plc(sp, 20.0, VP[i0 - 1], KP, KI, KD, 0.0, sigma_lsb=0.15, **kw)
    res[lab] = (S, V)
    pr(
        "   %-26s VP RMS x exp %.2f | VP max %.2f | SO sd(ult. 200 s) %.1f (exp %.1f) | SO medio %.1f (exp %.1f)"
        % (
            lab,
            np.sqrt(np.mean((V - ex) ** 2)),
            V.max(),
            S[-200:].std(),
            so[-200:].std(),
            S[-200:].mean(),
            so[-200:].mean(),
        )
    )
tt = np.arange(n) - (st - i0)
fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
ax[0].plot(tt, sp, "k:", label="SP")
ax[0].plot(tt, ex, "b", label="VP exp.")
ax[0].plot(tt, vpi, "r--", label="VP sim. ideal (I_PD)")
ax[0].plot(tt, res["PLC com DERIV_FILT Tf=1"][1], "g", lw=0.8, label="VP sim. PLC + DERIV_FILT")
ax[0].legend(fontsize=7)
ax[0].set_title("Q42 (item 4.2, I_PD): VP")
ax[1].plot(tt, so, color="#9ecae1", lw=0.7, label="SO exp.")
ax[1].plot(tt, sci, "r--", label="SC ideal")
ax[1].plot(tt, res["PLC com DERIV_FILT Tf=1"][0], "g", lw=0.8, label="SC sim. PLC + DERIV_FILT")
ax[1].legend(fontsize=7)
ax[1].set_title("Q42: sinal de controle")
for a in ax:
    a.set_xlabel("t - t_degrau [s]")
plt.tight_layout()
plt.savefig("figs_exp/q42.png")
plt.close()
open("resultados_q31_q42.txt", "w").write(LOG.getvalue())
