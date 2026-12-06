"""plc_sim.py - SIMULADOR "FIEL AO PLC": repete, passo a passo, o que o programa do OpenPLC faz no Arduino.

Diferencas em relacao ao simulador ideal (simexp.py):
  * roda a cada 20 ms (task do OpenPLC);
  * a VP passa por um conversor AD de 10 bits (degraus de 0,0976 %) com um pouco de ruido;
  * a derivada e a do bloco DERIVATIVE do OpenPLC (4 pontos, SEM filtro)  -> causa dos picos no SO;
  * integral com STOP_INTGR (anti-windup), bias SO_AUX, LIMIT(10, u, 100), zona morta de 0,09 e FF2GL (alfa).
Tambem simula as correcoes: passa-baixa na VP (vpf_tau) e o NOVO bloco DERIV_FILT (deriv='filt2').
"""
import numpy as np
from scipy.linalg import expm
from simexp import A, B, OFF            # circuito e offset: os mesmos do simulador ideal

LSB = 100.0 / 1024.0                    # 1 degrau do AD em % (0,0977; o programa usa 0,0976)


def plc(SP, so0, vp0, kp=3.523, ki=0.03872, kd=39.16, alfa=1.0, Ts=0.02, sigma_lsb=0.25,
        stop_aw=True, umin=10.0, umax=100.0, dead=0.09, seed=1, x0=None,
        Rp_gp=0.0, gp_t=None, vpf_tau=0.0, d_init_auto=False, deriv='4pt', tf=1.0):
    """SP: setpoint do operador (1 valor por segundo).  so0: SO manual (bias).  vp0: VP em regime.
       kp, ki, kd: ganhos PARALELOS (Ki = Kp/Ti, Kd = Kp*Td).   alfa: peso do SP (1 = PI_D, 0 = I_PD).
       sigma_lsb: ruido do AD em degraus (0,15 reproduziu os ensaios).   stop_aw: STOP_INTGR ligado?
       Rp_gp / gp_t: condutancia da perturbacao Rp e instante em que e ligada (item 2.2).
       vpf_tau > 0: passa-baixa na VP antes da derivada (correcao 1).
       d_init_auto=True: derivada ja 'armada' em manual (sem o pulso ao fechar a malha).
       deriv = '4pt' (programa original)  ou  'filt2' (novo bloco DERIV_FILT, s/(tf s+1)^2).
       Retorna t, SC, VP lida pelo AD, VP real."""
    rng = np.random.default_rng(seed)                       # sorteio do ruido (semente fixa)
    n = int(len(SP) / Ts)
    Phi = expm(A * Ts)                                      # circuito discretizado em Ts = 20 ms
    Gam = np.linalg.solve(A, Phi - np.eye(3)) @ B
    Phi2 = Gam2 = None
    if Rp_gp > 0:                                           # circuito com a perturbacao Rp ligada
        A2 = A.copy(); A2[2, 2] -= Rp_gp / 955e-6
        Phi2 = expm(A2 * Ts); Gam2 = np.linalg.solve(A2, Phi2 - np.eye(3)) @ B
    x = np.linalg.solve(-A, B) * so0                        # estado inicial: regime para so0
    x = x * (vp0 - OFF) / x[2]
    if x0 is not None:
        x = np.array(x0, float)
    I = 0.0                                                 # integral (INTEGRAL_SEM_CI); o bias entra por SO_PERC
    X1 = X2 = X3 = -kd * vp0                                # memoria do bloco DERIVATIVE (4 pontos)
    if not d_init_auto:
        X1 = X2 = X3 = 0.0                                  # original: derivada zerada em manual -> "chute" ao fechar
    stop = False                                            # STOP_INTGR
    ff = 0.0                                                # FF2GL (correcao do peso do SP)
    sp_ant = SP[0]
    vpf = vp0                                               # VP filtrada
    xf = -kd * vp0; xf_ant = xf; xout = 0.0                 # estados do DERIV_FILT
    sc = np.zeros(n); vpa = np.zeros(n); vpr = np.zeros(n)
    for k in range(n):
        spk = SP[min(int(k * Ts), len(SP) - 1)]
        y = x[2] + OFF                                      # VP real (analogica)
        vp = round((y + sigma_lsb * LSB * rng.standard_normal()) / LSB) * LSB   # AD de 10 bits com ruido
        e = spk - vp                                        # erro
        if abs(e) < dead:                                   # zona morta do programa
            e = 0.0
        xin_i = 0.0 if stop else ki * e                     # STOP_INTGR zera a entrada do integrador
        I += xin_i * Ts                                     # integral
        # ---- derivada ----
        vpf += (Ts / (vpf_tau + Ts)) * (vp - vpf) if vpf_tau > 0 else (vp - vpf)   # filtro opcional da VP
        xin_d = -kd * vpf                                   # entrada da derivada: -kd*VP
        if deriv == '4pt':                                  # DERIVATIVE original (4 pontos, sem filtro)
            d = (3.0 * (xin_d - X3) + X1 - X2) / (10.0 * Ts)
            X3, X2, X1 = X2, X1, xin_d
        else:                                               # DERIV_FILT: s/(tf s+1)^2
            xf += Ts / (tf + Ts) * (xin_d - xf)             # 1o passa-baixa
            xout = tf / (tf + Ts) * xout + (xf - xf_ant) / (tf + Ts)   # derivada do sinal filtrado, + 2o passa-baixa
            xf_ant = xf
            d = xout
        # ---- FF2GL: subtrai kp*(1-alfa)*variacao do SP ----
        if spk != sp_ant:
            ff += kp * (1.0 - alfa) * (spk - sp_ant); sp_ant = spk
        u = kp * e + I + d + so0 - ff                       # SOMA: P + I + D + bias - FF2GL
        stop = (u >= umax or u <= umin) if stop_aw else False   # STOP_INTGR: saturou -> congela o integrador
        uc = min(max(u, umin), umax)                        # LIMIT(10, u, 100)
        if gp_t is not None and k * Ts >= gp_t:             # liga a perturbacao Rp
            Phi, Gam = Phi2, Gam2
        x = Phi @ x + Gam * uc                              # circuito avanca 20 ms
        sc[k] = uc; vpa[k] = vp; vpr[k] = y
    return np.arange(n) * Ts, sc, vpa, vpr
