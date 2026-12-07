#!/usr/bin/env python3
"""compara_ensaio.py - FERRAMENTA PARA O DIA DA PROVA: compara QUALQUER ensaio (CSV do ScadaBR) com a simulacao
fiel ao PLC, mostrando VP e SC (experimento x simulacao), e imprime as metricas do degrau.

Passos:  1) le o CSV   2) corta no instante em que a malha foi fechada   3) simula com a MESMA sintonia
         4) calcula RMS, sobressinal, t63, tempo de acomodacao   5) salva a figura.

Exemplos (da pasta entrega/):
  # 2.1  PID 2GL (alfa do PROGRAMA = 1 - alfa do TCC), com o bloco DERIV_FILT
  python3 codigos/python/compara_ensaio.py dados/Q21.csv --inicio 300 --so0 51.1 --kp 5.057 --ki 0.05558 --kd 56.21 --alfa 0.36 --deriv filt2 --tf 1.0
  # 2.2  distúrbio Rp = 133,6 kohm ligado 100 s depois do inicio
  python3 codigos/python/compara_ensaio.py dados/Q22.csv --inicio 300 --so0 63.7 --kp 5.057 --ki 0.05558 --kd 56.21 --alfa 0.36 --deriv filt2 --rp 133600 --rp-t 100
Opcoes: --sigma (ruido do AD em LSB; 0,15 e o padrao; 0 = sem ruido), --nome (prefixo do arquivo de saida).
"""

import sys, os, argparse, numpy as np

sys.path.insert(0, os.path.dirname(__file__))
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from load_q import load
from simexp import mediana_movel
from plc_sim import plc

ap = argparse.ArgumentParser()
ap.add_argument("csv")
ap.add_argument("--inicio", type=int, required=True, help="segundo em que a malha foi FECHADA")
ap.add_argument("--so0", type=float, required=True, help="SO manual imediatamente antes de fechar [%]")
ap.add_argument("--kp", type=float, required=True)
ap.add_argument("--ki", type=float, required=True)
ap.add_argument("--kd", type=float, required=True)
ap.add_argument("--alfa", type=float, default=1.0)
ap.add_argument("--deriv", default="4pt", choices=["4pt", "filt2"])
ap.add_argument("--tf", type=float, default=1.0)
ap.add_argument("--sigma", type=float, default=0.15)
ap.add_argument("--rp", type=float, default=0.0, help="Rp em ohm (item 2.2)")
ap.add_argument("--rp-t", type=float, default=0.0, help="segundos apos o inicio em que Rp foi ligado")
ap.add_argument("--sem-aw", action="store_true", help="desliga o STOP_INTGR")
ap.add_argument("--nome", default="comparacao_ensaio")
a = ap.parse_args()

d = load(a.csv)
SO, SP, VP = d["SO"], d["SP"], d["VP"]
i0 = a.inicio
sp = SP[i0:].copy()
ex = VP[i0:]
so = SO[i0:]
n = len(sp)
kw = dict(deriv=a.deriv, tf=a.tf, d_init_auto=(a.deriv == "filt2"), sigma_lsb=a.sigma, stop_aw=not a.sem_aw)
if a.rp > 0:
    kw.update(Rp_gp=1.0 / a.rp, gp_t=a.rp_t)
t, sc, vpa, vpr = plc(
    sp, a.so0, VP[i0 - 1], kp=a.kp, ki=a.ki, kd=a.kd, alfa=a.alfa, **kw
)  # simulacao fiel ao PLC
ix = (np.arange(n) / 0.02).astype(int)
S = sc[ix]
V = vpr[ix]
# metricas do degrau (se houver mudanca de SP)
ch = [k for k in range(1, n) if abs(sp[k] - sp[k - 1]) > 0.5]
print("VP : RMS %.2f %% | erro maximo %.2f %%" % (np.sqrt(np.mean((V - ex) ** 2)), np.max(np.abs(V - ex))))
print(
    "SC : RMS x SO(mediana 15 s) %.2f %% | SO desvio padrao (ult. 200 s) exp %.1f sim %.1f | SO medio final exp %.1f sim %.1f"
    % (
        np.sqrt(np.mean((S - mediana_movel(so, 15)) ** 2)),
        so[-200:].std(),
        S[-200:].std(),
        so[-200:].mean(),
        S[-200:].mean(),
    )
)
if ch:
    st = ch[0]
    sp0 = sp[st - 1]
    sp1 = sp[-1]
    dd = sp1 - sp0
    for rot, y in (("EXP", mediana_movel(ex, 9)), ("SIM", V)):
        yn = (y - sp0) / dd
        t63 = next((i for i in range(st, n) if yn[i] >= 0.632), None)
        bad = np.where(np.abs(mediana_movel(y, 15) - sp1) > 0.02 * abs(dd))[0]
        pico = ex.max() if rot == "EXP" else V.max()
        print(
            "%s: SP %.2f -> %.2f | sobressinal %.1f %% | t63 %s s | tempo de acomodacao (2 %%) %s s | pico da VP %.2f"
            % (
                rot,
                sp0,
                sp1,
                max(0, (pico - sp1) / dd * 100) if dd > 0 else 0,
                None if t63 is None else t63 - st,
                bad[-1] - st if len(bad) else 0,
                pico,
            )
        )
    print(
        "SC no degrau: SO antes %.1f -> depois %.1f (exp, mediana) | sim %.1f -> %.1f"
        % (np.median(so[max(0, st - 8) : st]), np.median(so[st + 1 : st + 6]), S[st - 1], S[st + 2])
    )
tt = np.arange(n)
fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
ax[0].plot(tt, sp, "k:", label="SP")
ax[0].plot(tt, ex, "b", label="VP exp.")
ax[0].plot(tt, V, "r--", label="VP sim.")
ax[0].legend()
ax[0].set_title("VP")
ax[0].set_xlabel("t desde o fechamento [s]")
ax[1].plot(tt, so, color="#9ecae1", lw=0.7, label="SO exp.")
ax[1].plot(tt, mediana_movel(so, 15), "b", label="SO mediana 15 s")
ax[1].plot(tt, S, "r--", lw=1, label="SC sim.")
ax[1].legend()
ax[1].set_title("Sinal de controle")
ax[1].set_xlabel("t desde o fechamento [s]")
for x in ax:
    x.grid(alpha=0.3)
plt.tight_layout()
plt.savefig(a.nome + ".png", dpi=150)
print("salvo:", a.nome + ".png")
