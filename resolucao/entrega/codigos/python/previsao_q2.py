#!/usr/bin/env python3
"""previsao_q2.py - PREVISAO (so simulacao) DOS ITENS 2.1 E 2.2, com o bloco DERIV_FILT.

2.1: PID 2GL (alfa do programa = 0,36), degrau de SP 20 -> 30 %, comparado com alfa = 1 (PI_D comum).
2.2: distúrbio Rp = 133,6 kohm ligado com a malha fechada em VP = SP = 25 %.
Uso (da pasta entrega/):  python3 codigos/python/previsao_q2.py   -> resultados_q2.txt
"""

import sys, os
import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from simexp import A, B
from plc_sim import plc

TS = 0.02
linhas = []


def pr(texto):
    print(texto)
    linhas.append(texto)


def um_por_segundo(v, n):
    """Pega 1 amostra por segundo da simulacao (que roda a cada 20 ms)."""
    return v[(np.arange(n) / TS).astype(int)]


def metricas_degrau(V, sp0, sp1, t_degrau):
    """Sobressinal [%], t63 [s] e tempo de acomodacao (+-2 %) [s] de um degrau sp0 -> sp1."""
    yn = (V - sp0) / (sp1 - sp0)
    t63 = next(i for i in range(t_degrau, len(V)) if yn[i] >= 0.632) - t_degrau
    fora = np.where(np.abs(V - sp1) > 0.02 * (sp1 - sp0))[0]
    return max(0, (V.max() - sp1) / (sp1 - sp0) * 100), t63, fora[-1] - t_degrau


# ------------------------------------------------------------------ item 2.1
KP, KI, KD = 5.057, 0.05558, 56.21  # PID 2GL (tau_c = 20 s)
N = 900
sp = np.where(np.arange(N) < 50, 20.0, 30.0)  # degrau de SP em t = 50 s
so0 = (20 + 0.262) / 0.3963  # SO manual que da VP = 20 %
pr("== 2.1: degrau de SP 20 -> 30 % (DERIV_FILT, Tf = 1 s, sem ruido de leitura)")
for alfa in (0.36, 1.0):
    _, sc, _, vp = plc(
        sp, so0, 20.0, kp=KP, ki=KI, kd=KD, alfa=alfa, sigma_lsb=0, deriv="filt2", tf=1.0, d_init_auto=True
    )
    S, V = um_por_segundo(sc, N), um_por_segundo(vp, N)
    os_, t63, ts = metricas_degrau(V, 20, 30, 50)
    pr(
        "   alfa %.2f: salto do SC em 0+ -> %.1f | SC max %.1f | SC final %.1f | sobressinal %.1f %% | t63 %d s | acomodacao %d s"
        % (alfa, S[51], S.max(), S[-100:].mean(), os_, t63, ts)
    )

# ------------------------------------------------------------------ item 2.2
RP = 133600.0  # ohm  (2 x R4)
gp = 1.0 / RP
A2 = A.copy()
A2[2, 2] -= gp / 955e-6  # o Rp soma uma condutancia no no 3
K0 = np.linalg.solve(-A, B)[2]
K1 = np.linalg.solve(-A2, B)[2]
pr("\n== 2.2: Rp = %.1f kohm ligado em t = 50 s, malha fechada em VP = SP = 25 %%" % (RP / 1000))
pr(
    "   ganho estatico: %.4f -> %.4f (razao %.3f); SO necessario para VP = 25 %%: %.1f -> %.1f"
    % (K0, K1, K1 / K0, 25.262 / 0.3963, 25.262 / 0.3963 * K0 / K1)
)
sp = np.full(N, 25.0)
so0 = (25 + 0.262) / 0.3963
for nome, (kp, ki, kd, alfa) in (
    ("PID 2GL", (5.057, 0.05558, 56.21, 0.36)),
    ("Dahlin tau_c=40", (3.523, 0.03872, 39.16, 1.0)),
):
    _, sc, _, vp = plc(
        sp,
        so0,
        25.0,
        kp=kp,
        ki=ki,
        kd=kd,
        alfa=alfa,
        sigma_lsb=0,
        deriv="filt2",
        tf=1.0,
        d_init_auto=True,
        Rp_gp=gp,
        gp_t=50,
    )
    S, V = um_por_segundo(sc, N), um_por_segundo(vp, N)
    t_min = int(np.argmin(V[50:]))
    volta = next(i for i in range(50 + t_min, N) if abs(V[i] - 25) < 1.0) - 50
    pr(
        "   %-16s queda %.2f pontos em %d s | VP a +-1 do SP em %d s | SC: %.1f -> %.1f (pico %.1f)"
        % (nome, 25 - V[50:].min(), t_min, volta, S[40], S[-100:].mean(), S.max())
    )
open("resultados_q2.txt", "w").write("\n".join(linhas) + "\n")
