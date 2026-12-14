% q11.m - ITEM 1.1: PID por sintese direta (Tabela 7-4.1, Dahlin) para Vc3/Vin, tau_c = 40 s.
clear; clc;
R = load('reduzidas.txt');  K = R(1, 3);  tau = R(2, 3);  t0 = R(3, 3);   % FOPDT de Vc3 (p0_reducao_degrau.m)
fop = [K tau t0];
tc = 40;                                                % constante de tempo desejada de malha fechada

% ---------- 1) SINTONIA (contas por extenso) ----------
Kc_s  = tau / (K * (t0 + tc));                          % forma real/serie (Tabela 7-4.1)
tauI_s = tau;   tauD_s = t0 / 2;
kp = Kc_s * (1 + tauD_s / tauI_s);                      % conversao para a forma ideal
Ti = tauI_s + tauD_s;   Td = tauI_s * tauD_s / (tauI_s + tauD_s);
ki = kp / Ti;   kd = kp * Td;
printf('Kc'' = %.3f  tauI'' = %.2f  tauD'' = %.2f\n', Kc_s, tauI_s, tauD_s);
printf('Kp = %.3f  Ti = %.2f s  Td = %.2f s  ->  Ki = %.5f  Kd = %.2f\n', kp, Ti, Td, ki, kd);

% ---------- 2) SIMULACAO: degrau de SP 20 -> 30 % em t = 50 s ----------
SP = [20 * ones(50, 1); 30 * ones(450, 1)];
c = struct('kp', kp, 'ki', ki, 'kd', kd);
[t, vpA, scA] = simula_fopdt(fop, SP, c);
[~, vpB, scB] = simula_ideal(SP, c);
figure('visible', 'off', 'Position', [50 50 1000 720]);
subplot(2, 1, 1); plot(t, vpA, 'r--', t, vpB, 'k', [0 500], [30 30], 'k:'); grid on; xlabel('t [s]'); ylabel('VP [%]'); title('Item 1.1 - VP simulada');
legend('FOPDT', 'planta completa', 'Location', 'southeast');
subplot(2, 1, 2); plot(t, scA, 'r--', t, scB, 'k'); grid on; xlabel('t [s]'); ylabel('SC [%]'); title('Sinal de controle simulado');
print('../figuras/q11_sim.png', '-dpng', '-r110'); close;
for m = 1:2
  if m == 1, y = vpA; u = scA; rot = 'FOPDT   '; else, y = vpB; u = scB; rot = 'completa'; end
  [ov, t63, ts] = metricas_degrau(y(1:20:end), 20, 30, 51);
  printf('%s: sobressinal %.1f %% | t63 %d s | acomodacao %d s | pico SC %.1f %% | SC final %.1f %%\n', rot, ov, t63, ts, max(u), u(end));
end

% ---------- 3) EXPERIMENTO (Q11.csv) x SIMULACAO IDEAL ----------
d = carrega_csv('../dados/Q11.csv');
i0 = 1606;                                              % malha fechada em t = 1606 s no ScadaBR (SO manual de 50 % ate aqui)
SO = d.SO(i0:end);  SPe = d.SP(i0:end);  VP = d.VP(i0:end);
% simulacao ideal da planta completa, com o SO manual de 50 % e a VP inicial do experimento
[~, vp, sc] = simula_ideal(SPe, struct('kp', kp, 'ki', ki, 'kd', kd, 'so0', d.SO(i0-1), 'vp0', VP(1), 'umin', 10));
ix = (1:20:20*numel(SPe))';               % reamostra de 20 ms para 1 s
vp = vp(ix);  sc = sc(ix);  t = (0:numel(SPe)-1)';
k = find(abs(diff(SPe)) > 0.5, 1) + 1;                  % instante do degrau de SP
[ov_e, t63_e] = metricas_degrau(movmedian(VP, 9), SPe(1), SPe(end), k);
[ov_s, t63_s] = metricas_degrau(vp, SPe(1), SPe(end), k);
printf('\nEXPERIMENTO x SIMULACAO (degrau em t = %d s):\n', k - 1);
printf('  salto do SC no degrau: previsto Kp*dSP = %.1f   medido %.1f\n', kp * (SPe(end) - SPe(1)), median(SO(k+1:k+3)) - median(SO(k-6:k-1)));
printf('  sobressinal: experimento %.1f %% | simulacao %.1f %%      t63: experimento %d s | simulacao %d s\n', ov_e, ov_s, t63_e, t63_s);
printf('  erro da VP: RMS %.2f %%  maximo %.2f %%      erro do SC (medianas de 15 s): RMS %.1f %%\n', ...
       sqrt(mean((vp - VP).^2)), max(abs(vp - VP)), sqrt(mean((movmedian(sc, 15) - movmedian(SO, 15)).^2)));
grafico_malha(t, SPe, VP, vp, SO, sc, 'Item 1.1 - experimento Q11', 'q11_experimento');
