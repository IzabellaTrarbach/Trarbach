#!/usr/bin/env python3
"""previsao_dmin.py - PREVISAO (so simulacao) com o NOVO bloco DERIV_FILT, para escolher Tf_D.

O que faz:
  1) Tabela: para varios Tf, o ruido do SO (desvio padrao em regime) e o sobressinal/t63 de cada item.
  2) Compara com o programa ORIGINAL (derivada de 4 pontos sem filtro).
Uso (da pasta entrega/):  python3 codigos/python/previsao_dmin.py   -> escreve resultados_dmin.txt
Depois de rodar na bancada, compare os numeros reais com os desta tabela.
"""

import sys, os

sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
from simexp import mediana_movel
from plc_sim import plc

SIG = 0.15  # ruido do AD (em degraus) que reproduziu os ensaios
TS = 0.02
linhas = []


def pr(s):
    print(s)
    linhas.append(s)


# Roda um degrau para o programa original e para DERIV_FILT com varios Tf.
def cenario(nome, kp, ki, kd, alfa, sp0, sp1, tend=700, tstep=50):
    """Roda o degrau sp0 -> sp1 com o original e com DERIV_FILT para varios Tf."""
    sp = np.where(np.arange(tend) < tstep, sp0, sp1).astype(float)
    so0 = (sp0 + 0.262) / 0.3963  # SO inicial (da reta VP = 0,3963*SO - 0,262)
    casos = [("original (4 pontos)", dict())]
    for tf in (0.5, 1.0, 1.5, 2.0):
        casos.append(("DERIV_FILT Tf=%.1f" % tf, dict(deriv="filt2", tf=tf, d_init_auto=True)))
    for rot, kw in casos:
        t, sc, vpa, vpr = plc(sp, so0, sp0, kp=kp, ki=ki, kd=kd, alfa=alfa, sigma_lsb=SIG, **kw)
        ix = (np.arange(tend) / TS).astype(int)
        S, V = sc[ix], vpr[ix]  # 1 amostra por segundo
        dd = sp1 - sp0
        yn = (V - sp0) / dd
        t63 = next((i for i in range(tstep, tend) if yn[i] >= 0.632), tend) - tstep
        sobre = max(0, (V.max() - sp1) / dd * 100)
        sd = S[tstep + 250 :].std()  # ruido do SO em regime
        pr(
            "%-26s %-22s SO sd %5.1f | sobressinal %5.1f %% | t63 %3d s | SO max %5.1f | SO min %5.1f"
            % (nome, rot, sd, sobre, t63, S.max(), S.min())
        )


pr("== Previsao com o bloco DERIV_FILT (s/(Tf s+1)^2), ruido do AD sigma = %.2f degrau" % SIG)
cenario("1.1 Dahlin 20->30", 3.523, 0.03872, 39.16, 1.0, 20.0, 30.0)
cenario("3.1 IAE 20->25", 7.222, 0.06449, 71.63, 1.0, 20.0, 25.0)
cenario("4.1 Z-N PID 20->21", 28.654, 0.6659, 197.3, 1.0, 20.0, 21.0, tend=500)
cenario("4.2 I_PD 20->22", 28.654, 0.6659, 197.3, 0.0, 20.0, 22.0, tend=500)
open("resultados_dmin.txt", "w").write("\n".join(linhas) + "\n")
