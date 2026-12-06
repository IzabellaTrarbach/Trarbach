"""simexp.py - SIMULADOR IDEAL DA MALHA FECHADA (circuito RC de 3a ordem + controlador PID).

"Ideal" = sem ruido do conversor AD e sem as particularidades do programa do PLC.
E o simulador usado na Parte A (Questao 1) do relatorio.

Ideia: a cada passo de 0,05 s
   1) le a saida do circuito (VP)            2) calcula o erro e o PID (PI_D)
   3) limita o sinal de controle (10 a 100 %)  4) aplica ao circuito e avanca 0,05 s
"""
import numpy as np
from scipy.linalg import expm

# ---------------- circuito RC (valores medidos) ----------------
R = np.array([22000, 46800, 32600, 66800.])     # ohm
C = np.array([947e-6, 947e-6, 955e-6])          # farad
g = 1 / R                                       # condutancias (1/R)
# Equacoes de estado  dx/dt = A x + B u,  x = [Vc1, Vc2, Vc3],  u = tensao de entrada (SO)
A = np.array([[-(g[0] + g[1]) / C[0], g[1] / C[0], 0],
              [g[1] / C[1], -(g[1] + g[2]) / C[1], g[2] / C[1]],
              [0, g[2] / C[2], -(g[2] + g[3]) / C[2]]])
B = np.array([g[0] / C[0], 0, 0])

OFF = -0.262                      # offset medido: VP = K*SO + OFF (ajuste linear dos patamares)
SOMIN, SOMAX = 9.99485, 99.940875  # limites do SO observados nos arquivos (LIMIT 10..100 do programa)


def simula(SP, so0, vp0, Kp, Ti, Td, mu=0.1, dt=0.05, sat=True, aw='clamp',
           modo='PI_D', off=OFF, x0=None, pre=None):
    """SP : vetor do setpoint, 1 valor por segundo, a partir do instante em que a malha FECHA.
       so0: valor do SO (manual) imediatamente antes de fechar.   vp0: VP nesse instante.
       Kp, Ti, Td: sintonia.  mu: filtro da derivada (Tf = mu*Td).
       sat: aplica o LIMIT 10..100.   aw: 'clamp' = anti-windup (para de integrar saturado), 'none' = sem.
       modo: 'PI_D' (P e I no erro, D na VP)  ou  'I_PD' (so o I no erro).
       x0 : estado inicial do circuito (opcional).  pre: SO medido antes do fechamento (opcional).
       Retorna t, VP, SC (SC = sinal de controle aplicado)."""
    Ki, Kd = Kp / Ti, Kp * Td                     # ganhos paralelos: Ki = Kp/Ti,  Kd = Kp*Td
    Tf = mu * Td if Td > 0 else 1.0               # constante do filtro da derivada
    # discretizacao exata do circuito para o passo dt:  x[k+1] = Phi x[k] + Gam u[k]
    Phi = expm(A * dt)
    Gam = np.linalg.solve(A, Phi - np.eye(3)) @ B
    # estado inicial: regime permanente para so0, ajustado para que VP(0) = vp0
    x = np.linalg.solve(-A, B) * so0
    x = x * (vp0 - off) / x[2]
    if x0 is not None:
        x = np.array(x0, float)
    npre = 0 if pre is None else len(pre)
    # estado inicial da parte integral (bias): o PID comeca "sem pulo", u = so0
    I = so0 if modo == 'PI_D' else so0 + Kp * vp0
    if pre is not None:
        I = pre[-1] if modo == 'PI_D' else pre[-1] + Kp * vp0
    xf = vp0                                      # VP filtrada (para a derivada)
    n = int(len(SP) / dt)
    VP = np.zeros(n)
    SC = np.zeros(n)
    for k in range(n):
        sp = SP[min(int(k * dt), len(SP) - 1)]    # SP vigente neste instante
        y = x[2] + off                            # VP = saida do circuito + offset
        if k * dt < npre:                         # trecho "antes" repetido do experimento (manual)
            u = pre[int(k * dt)]
            VP[k] = y; SC[k] = u
            x = Phi @ x + Gam * u; xf = y
            continue
        xf += (1 - np.exp(-dt / Tf)) * (y - xf)   # passa-baixa da VP
        der = Kd * (y - xf) / Tf if Td > 0 else 0.0   # derivada filtrada da VP
        e = sp - y                                # erro
        u = (Kp * e + I - der) if modo == 'PI_D' else (I - Kp * y - der)   # lei de controle
        uc = min(max(u, SOMIN), SOMAX) if sat else u                      # saturacao
        if aw == 'clamp':                         # anti-windup: nao integra se saturado empurrando mais
            if not ((u > SOMAX and e > 0) or (u < SOMIN and e < 0)):
                I += Ki * e * dt
        else:
            I += Ki * e * dt                      # integra sempre (windup)
        VP[k] = y; SC[k] = uc
        x = Phi @ x + Gam * uc                    # circuito avanca um passo
    t = np.arange(n) * dt
    return t, VP, SC


def amostra(t, v, n):
    """Reamostra a simulacao (passo 0,05 s) para 1 amostra por segundo, como o ScadaBR."""
    return np.interp(np.arange(n), t, v)


def mediana_movel(x, w=15):
    """Mediana movel de w amostras: tira os picos do SO e mostra o valor 'medio' do sinal."""
    h = w // 2
    p = np.pad(x, (h, h), mode='edge')
    return np.array([np.median(p[i:i + w]) for i in range(len(x))])
