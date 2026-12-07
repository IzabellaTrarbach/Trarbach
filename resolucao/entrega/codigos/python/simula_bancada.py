#!/usr/bin/env python3
"""simula_bancada.py - COMPARA QUALQUER ENSAIO (CSV do ScadaBR) COM A SIMULACAO IDEAL, pela linha de comando.

Uso (da pasta entrega/):
  python3 codigos/python/simula_bancada.py autoteste
  python3 codigos/python/simula_bancada.py comparar dados/Q11.csv --inicio 1606 --kp 3.523 --ti 90.99 --td 11.114 --sat --aw clamp
Opcoes: --alpha (2GL), --modo I_PD, --rp 133600 --rp-t 50 (perturbacao Rp), --umin --umax (limites do SC).
Imprime o RMS e o erro maximo da VP e do SC e salva comparacao.png.  Unidades: % da escala (100 % = 5 V) e segundos.
"""

import sys, argparse, numpy as np
from scipy.linalg import expm

# Valores medidos do circuito (edite com os seus): resistores [ohm] e capacitores [F]
R = np.array([22000, 46800, 32600, 66800.0])  # ohm  (EDITE com os SEUS valores medidos)
C = np.array([947e-6, 947e-6, 955e-6])  # F
g = 1 / R


# Matriz A do circuito; gp = condutancia da perturbacao Rp em paralelo com C3
def A_mat(gp=0.0):
    return np.array(
        [
            [-(g[0] + g[1]) / C[0], g[1] / C[0], 0],
            [g[1] / C[1], -(g[1] + g[2]) / C[1], g[2] / C[1]],
            [0, g[2] / C[2], -(g[2] + g[3] + gp) / C[2]],
        ]
    )


# Vetor B (a entrada atua so no 1o capacitor)
B_vec = np.array([g[0] / C[0], 0, 0])


# SIMULADOR da malha fechada (mesma ideia do simexp.py): le VP, calcula PID, satura, avanca o circuito
def simula(
    sp,
    so0,
    Kp,
    Ti,
    Td,
    dt=0.05,
    mu=0.1,
    alpha=0.0,
    modo="PI_D",
    sat=False,
    aw="none",
    gp=0.0,
    gp_t=None,
    Kaw=1.0,
    umin=0.0,
    umax=100.0,
):
    """sp: vetor do SP (uma amostra por segundo). so0: SC inicial [%] (regime). Retorna t, VP, SC."""
    # Ganhos paralelos e constante do filtro da derivada
    Ki, Kd, Tf = Kp / Ti, Kp * Td, mu * Td
    T = len(sp)
    n = int(T / dt)
    t = np.arange(n) * dt
    A = A_mat()
    x = np.linalg.solve(-A, B_vec) * so0

    # Discretizacao exata do circuito para o passo dt
    def disc(Am):
        Phi = expm(Am * dt)
        return Phi, np.linalg.solve(Am, Phi - np.eye(3)) @ B_vec

    Phi, Gam = disc(A)
    Phi2, Gam2 = disc(A_mat(gp)) if gp > 0 else (Phi, Gam)
    # Condicoes iniciais: integral comeca em so0 (sem pulo), VP filtrada = VP
    y0 = x[2]
    I = so0 if modo == "PI_D" else so0 + Kp * y0
    xf = y0
    xs = sp[0]
    VP = np.zeros(n)
    SC = np.zeros(n)
    for k in range(n):
        spk = sp[min(int(t[k]), T - 1)]
        if gp_t is not None and t[k] >= gp_t:
            Phi, Gam = Phi2, Gam2
        # Filtro de setpoint do PID 2GL: ((1-alfa)Ti s+1)/(Ti s+1) aplicado ao SP
        if alpha > 0:  # filtro 2GL: ((1-a)Ti s+1)/(Ti s+1)
            xs += (1 - np.exp(-dt / Ti)) * (spk - xs)
            spf = (1 - alpha) * spk + alpha * xs
        else:
            spf = spk
        # Derivada filtrada da VP
        y = x[2]
        xf += (1 - np.exp(-dt / Tf)) * (y - xf)
        der = Kd * (y - xf) / Tf
        e = spf - y
        # Lei de controle: PI_D (P e I no erro, D na VP) ou I_PD (so o I no erro)
        u = (Kp * e + I - der) if modo == "PI_D" else (I - Kp * y - der)
        uc = min(max(u, umin), umax) if sat else u
        # Anti-windup: clamp (para de integrar saturado) ou back-calculation
        if aw == "clamp":
            if not ((u > umax and e > 0) or (u < umin and e < 0)):
                I += Ki * e * dt
        elif aw == "backcalc":
            I += (Ki * e + Kaw * (uc - u)) * dt
        else:
            I += Ki * e * dt
        VP[k] = y
        SC[k] = uc if sat else u
        x = Phi @ x + Gam * uc
    return t, VP, SC


# Le o CSV do ScadaBR e alinha SO, SP, VP, VP1, VP2 numa grade de 1 s (igual ao load_q.py)
def le_csv(nome):
    """Le o CSV do ScadaBR (formato real: 'Nome do data point,Tempo,Valor,Processado,Comentario').
    Separa as variaveis pelo NOME (uno - SO, SP, VP, VP1, VP2), coloca todas numa grade de 1 s e
    repete o ultimo valor nos instantes sem registro. Retorna SO, SP, VP, VP1, VP2 (vetores de mesmo tamanho).
    """
    import datetime as dtm

    d = {}
    for ln in open(nome, encoding="latin-1"):
        p = ln.strip().split(",")
        if len(p) < 3 or "-" not in p[0] or not p[0].startswith("uno"):
            continue
        k = p[0].split("-")[1].strip()
        try:
            d.setdefault(k, []).append(
                (dtm.datetime.strptime(p[1], "%Y/%m/%d %H:%M:%S"), float(p[2].replace(",", ".")))
            )
        except ValueError:
            pass
    t0 = min(v[0][0] for v in d.values())
    t1 = max(v[-1][0] for v in d.values())
    n = int((t1 - t0).total_seconds()) + 1
    out = []
    for k in ("SO", "SP", "VP", "VP1", "VP2"):
        a = np.full(n, np.nan)
        for t, x in d[k]:
            a[int((t - t0).total_seconds())] = x
        for i in range(1, n):
            if np.isnan(a[i]):
                a[i] = a[i - 1]
        a[np.isnan(a)] = a[~np.isnan(a)][0]
        out.append(a)
    return out


# Mediana movel: tira os picos do SO
def mediana_movel(x, w=15):
    h = w // 2
    p = np.pad(x, (h, h), mode="edge")
    return np.array([np.median(p[i : i + w]) for i in range(len(x))])


# RMS e erro maximo entre duas curvas
def metricas(a, b):
    d = a - b
    return np.sqrt(np.mean(d**2)), np.max(np.abs(d))


# Teste rapido: itens 1.1 e 4.1 na FT completa (valores esperados no texto impresso)
def autoteste():
    sp = np.where(np.arange(600) < 50, 20.0, 30.0)
    t, vp, sc = simula(sp, 20 / 0.397146, 3.523, 90.99, 11.114)
    print(
        "Item 1.1, FT completa: VP final %.2f | pico SC %.1f (esperado 87.8) | SC final %.1f (esperado 75.5)"
        % (vp[-1], sc.max(), sc[-1])
    )
    sp = np.where(np.arange(600) < 50, 10.0, 12.0)
    t, vp, sc = simula(sp, 10 / 0.397146, 28.654, 43.031, 6.885)
    print("Item 4.1, FT completa: sobressinal %.0f %% (esperado 62-65)" % ((vp.max() - 12) / 2 * 100))


# Programa principal: le os argumentos, simula e compara com o CSV
if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd")
    ap.add_argument("csv", nargs="?")
    ap.add_argument("--kp", type=float)
    ap.add_argument("--ti", type=float)
    ap.add_argument("--td", type=float)
    ap.add_argument("--mu", type=float, default=0.1)
    ap.add_argument("--alpha", type=float, default=0.0)
    ap.add_argument("--modo", default="PI_D")
    ap.add_argument("--sat", action="store_true")
    ap.add_argument("--aw", default="none")
    ap.add_argument("--rp", type=float)
    ap.add_argument("--rp-t", type=float)
    ap.add_argument("--inicio", type=int, default=0)
    ap.add_argument("--umin", type=float, default=10.0)
    ap.add_argument("--umax", type=float, default=99.940875)
    a = ap.parse_args()
    if a.cmd == "autoteste":
        autoteste()
        sys.exit()
    SO, SP, VP, VP1, VP2 = [v[a.inicio :] for v in le_csv(a.csv)]
    gp = 1 / a.rp if a.rp else 0.0
    # Roda a simulacao com o SP real do ensaio
    t, vps, scs = simula(
        SP,
        SO[0],
        a.kp,
        a.ti,
        a.td,
        mu=a.mu,
        alpha=a.alpha,
        modo=a.modo,
        sat=a.sat,
        aw=a.aw,
        gp=gp,
        gp_t=a.rp_t,
        umin=a.umin,
        umax=a.umax,
    )
    # Alinha simulacao (passo 0,05 s) com o ensaio (1 s) e calcula os erros
    idx = (np.arange(len(SO)) / 0.05).astype(int)
    idx = np.minimum(idx, len(vps) - 1)
    r1 = metricas(vps[idx], VP)
    r2 = metricas(scs[idx], SO)
    r3 = metricas(scs[idx], mediana_movel(SO, 15))
    print(
        "VP: RMS %.2f %%, max %.2f %% | SC bruto: RMS %.2f %%, max %.2f %% | SC (SO com mediana movel de 15 s): RMS %.2f %%, max %.2f %%"
        % (*r1, *r2, *r3)
    )
    # Grafico VP e SC: experimento x simulacao
    import matplotlib.pyplot as plt

    f, ax = plt.subplots(1, 2, figsize=(11, 3.5))
    ax[0].plot(SP, "k:", label="SP")
    ax[0].plot(VP, "b", label="VP exp.")
    ax[0].plot(t, vps, "r--", label="VP sim.")
    ax[0].legend()
    ax[0].grid()
    ax[1].plot(SO, color="#9ecae1", lw=0.7, label="SC exp. (SO bruto)")
    ax[1].plot(mediana_movel(SO, 15), "b", label="SO mediana 15 s")
    ax[1].plot(t, scs, "r--", label="SC sim.")
    ax[1].legend()
    ax[1].grid()
    plt.tight_layout()
    plt.savefig("comparacao.png", dpi=150)
    print("salvo: comparacao.png")
