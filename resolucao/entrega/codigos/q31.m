% q31.m - ITEM 3.1: PID DE INTEGRAL DO ERRO MINIMO (IAE) - tabela 7-2.3 (ponto fixo, Rovira) da secao 7-2.3.
clear; clc;
R = load('reduzidas.txt');  K = R(1, 3);  tau = R(2, 3);  t0 = R(3, 3);  r = t0 / tau;   % FOPDT de Vc3 (p0_reducao_degrau.m) e razao t0/tau (valido para 0,1 < r < 1)
% ---------- 1) SINTONIA (formas ideais: nao ha conversao serie -> ideal) ----------
printf('r = t0/tau = %.4f ; ln r = %.4f\n', r, log(r));
Kc = 1.086 / K * r^(-0.869);          Ti = tau / (0.740 - 0.130 * r);          Td = 0.348 * tau * r^0.914;
printf('Ponto fixo (7-2.3): r^-0,869 = %.4f ; Kp = %.4f ; Ti = %.2f s ; Td = %.2f s\n', r^(-0.869), Kc, Ti, Td);
ki = Kc / Ti;  kd = Kc * Td;
printf('                    Ki = %.5f ; Kd = %.2f\n', ki, kd);
kp = 7.222;  ki = 0.06449;  kd = 71.63;                 % valores digitados no PLC
Kc2 = 1.435 / K * r^(-0.921);  Ti2 = tau / 0.878 * r^0.749;  Td2 = 0.482 * tau * r^1.137;   % tabela 7-2.2 (disturbio), so para comparar
printf('Disturbio (7-2.2) : Kp = %.2f ; Ti = %.2f s ; Td = %.2f s ; Ki = %.4f ; Kd = %.1f\n', Kc2, Ti2, Td2, Kc2/Ti2, Kc2*Td2);
% ---------- 2) SIMULACAO: degrau 20 -> 25 % em t = 50 s, FOPDT e completa, e Dahlin do item 1.1 para comparar ----------
SP = [20 * ones(50, 1); 25 * ones(450, 1)];
c = struct('kp', kp, 'ki', ki, 'kd', kd);
cD = struct('kp', 3.523, 'ki', 0.03872, 'kd', 39.16);
[t, vpA, scA] = simula_ideal('fopdt', SP, c);
[~, vpB, scB] = simula_ideal('completa', SP, c);
[~, vpD, scD] = simula_ideal('completa', SP, cD);
figure('visible', 'off', 'Position', [50 50 1000 720]);
subplot(2, 1, 1); plot(t, vpA, 'r--', t, vpB, 'k', t, vpD, 'g:'); grid on; xlabel('t [s]'); ylabel('VP [%]'); title('Item 3.1 - VP simulada');
legend('IAE, FOPDT', 'IAE, completa', 'Dahlin (item 1.1)', 'Location', 'southeast');
subplot(2, 1, 2); plot(t, scA, 'r--', t, scB, 'k', t, scD, 'g:'); grid on; xlabel('t [s]'); ylabel('SC [%]'); title('Sinal de controle simulado');
print('../figuras/q31_sim.png', '-dpng', '-r110'); close;
for m = 1:3
  if m == 1, y = vpA; u = scA; rot = 'IAE FOPDT    '; elseif m == 2, y = vpB; u = scB; rot = 'IAE completa  '; else, y = vpD; u = scD; rot = 'Dahlin compl. '; end
  [ov, t63, ts] = metricas_degrau(y(1:20:end), 20, 25, 51);
  printf('%s: sobressinal %.1f %% | t63 %d s | acomodacao %d s | pico SC %.1f %% | SC final %.1f %%\n', rot, ov, t63, ts, max(u), u(end));
end
% ---------- 3) EXPERIMENTO (Q31.csv): VP lida = Vc3, degrau 7,7 -> 25 % ----------
% Este experimento foi feito com o primeiro programa do PLC (derivada sem filtro): o SO oscila entre 10 e 100 %.
d = carrega_csv('../dados/Q31.csv');
i0 = 520;                                               % amostra logo antes de fechar a malha (SO manual = 20 %)
SO = d.SO(i0:end);  SPe = d.SP(i0:end);  VP = d.VP(i0:end);
% simulacao ideal da planta completa, com o SO manual e a VP do experimento
[~, vp, sc] = simula_ideal('completa', SPe, struct('kp', kp, 'ki', ki, 'kd', kd, 'so0', d.SO(i0-1), 'vp0', VP(1), 'umin', 10));
ix = (1:20:20*numel(SPe))';  vp = vp(ix);  sc = sc(ix);  t = (0:numel(SPe)-1)';
k = find(diff(SPe) > 10, 1) + 1;                        % instante do degrau de SP
[ove, t63e, tse] = metricas_degrau(movmedian(VP, 9), SPe(1), SPe(end), k);
[ovs, t63s, tss] = metricas_degrau(vp, SPe(1), SPe(end), k);
printf('\nEXPERIMENTO x SIMULACAO (degrau %.1f -> %.1f em t = %d s)\n', SPe(1), SPe(end), k - 1);
printf('  sobressinal: experimento %.1f %% | simulacao %.1f %%   t63: %d | %d s   acomodacao: %d | %d s\n', ove, ovs, t63e, t63s, tse, tss);
printf('  VP no fim (media dos ultimos 200 s): experimento %.2f | simulacao %.2f (SP = %.0f)\n', mean(VP(end-199:end)), mean(vp(end-199:end)), SPe(end));
printf('  SO: experimento oscila entre %.1f e %.1f (desvio padrao %.1f) | simulacao fica em %.1f (desvio %.2f)\n', min(SO(k+60:end)), max(SO(k+60:end)), std(SO(k+60:end)), mean(sc(end-199:end)), std(sc(end-199:end)));
printf('  salto previsto Kp*dSP = %.3f*%.1f = %.1f pontos\n', kp, SPe(end)-SPe(1), kp*(SPe(end)-SPe(1)));
printf('  erro da VP: RMS %.2f %%  maximo %.2f %%\n', sqrt(mean((vp-VP).^2)), max(abs(vp-VP)));
grafico_malha(t, SPe, VP, vp, SO, sc, 'Item 3.1 - experimento Q31 (IAE, Vc3)', 'q31_experimento');
