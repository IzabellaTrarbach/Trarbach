% q21.m - ITEM 2.1: PID 2GL (escolha do alfa pelo metodo do TCC de Juliana Dalmaso) e degrau no SP.
% Alfa do TCC: filtro de SP Cf = ((1-alfa) Ti s + 1)/(Ti s + 1).  No programa do PLC: alfa_PLC = 1 - alfa_TCC.
clear; clc;
R = load('reduzidas.txt');
K = R(1, 3);
tau = R(2, 3);
t0 = R(3, 3);   % FOPDT de Vc3 (p0_reducao_degrau.m)
fop = [K tau t0];
% ---------- 1) SINTONIAS REGULATORIA (tc = 20 s) e SERVO (tc = tau) - mesma conta do item 1.1 ----------
for m = 1:2
  if m == 1, tc = 20; rot = 'regulatoria'; else, tc = tau; rot = 'servo      '; end
  Kc_s = tau / (K * (t0 + tc));
  tauI = tau;
  tauD = t0 / 2;
  S(m).kp = Kc_s * (1 + tauD / tauI);
  S(m).Ti = tauI + tauD;
  S(m).Td = tauI * tauD / (tauI + tauD);
  S(m).ki = S(m).kp / S(m).Ti;
  S(m).kd = S(m).kp * S(m).Td;
  printf('%s (tc = %5.2f): Kc'' = %.3f  Kp = %.3f  Ti = %.2f  Td = %.2f  Ki = %.5f  Kd = %.2f\n', rot, tc, Kc_s, S(m).kp, S(m).Ti, S(m).Td, S(m).ki, S(m).kd);
end
% ---------- 2) ESCOLHA DO ALFA: o 2GL (regulatorio + filtro de SP) deve imitar a resposta do servo ----------
SP = [20 * ones(50, 1); 30 * ones(500, 1)];   % degrau de 10 % em t = 50 s
[t, vp_servo, sc_servo] = simula_fopdt(fop, SP, struct('kp', S(2).kp, 'ki', S(2).ki, 'kd', S(2).kd));
alfas = 0:0.01:0.99;
erro = zeros(size(alfas));
for i = 1:numel(alfas)
  c = struct('kp', S(1).kp, 'ki', S(1).ki, 'kd', S(1).kd, 'b', 1 - alfas(i));   % peso do SP no P: b = 1 - alfa
  [~, vp] = simula_fopdt(fop, SP, c);
  erro(i) = 100 / 10 * sqrt(mean((vp - vp_servo).^2));   % % do degrau
end
[emin, imin] = min(erro);
alfa = alfas(imin);
printf('\nMelhor alfa (TCC) = %.2f  com erro RMS %.2f %% do degrau\n', alfa, emin);
printf('alfa = 0,40: %.2f %%   alfa = 0,70: %.2f %%   alfa = 0,99: %.2f %%\n', erro(41), erro(71), erro(100));
alfa_plc = 1 - alfa;  printf('No programa do PLC: alfa = 1 - %.2f = %.2f\n', alfa, alfa_plc);
[~, vp_reg, sc_reg] = simula_fopdt(fop, SP, struct('kp', S(1).kp, 'ki', S(1).ki, 'kd', S(1).kd));
[~, vp_2gl, sc_2gl] = simula_fopdt(fop, SP, struct('kp', S(1).kp, 'ki', S(1).ki, 'kd', S(1).kd, 'b', alfa_plc));
if ~exist('../figuras', 'dir'), mkdir('../figuras'); end
figure('Position', [50 50 900 450]);
plot(t, vp_servo, 'g', t, vp_reg, 'r:', t, vp_2gl, 'k', 'linewidth', 1.2); grid on;
xlabel('t (s)'); ylabel('VP (%)'); title('Item 2.1 - VP simulada (FOPDT)');
legend('servo', 'regulatorio', '2GL alfa = 0,64', 'location', 'southeast');
print('../figuras/q21_sim_vp.png', '-dpng', '-r110');
figure('Position', [50 50 900 450]);
plot(alfas, erro, 'k', 'linewidth', 1.2); grid on;
xlabel('alfa (TCC)'); ylabel('erro RMS contra o servo (%)'); title('Item 2.1 - escolha do alfa');
print('../figuras/q21_sim_erro.png', '-dpng', '-r110');
for m = 1:3
  if m == 1, y = vp_servo; u = sc_servo; r = 'servo      '; elseif m == 2, y = vp_reg; u = sc_reg; r = 'regulatorio'; else, y = vp_2gl; u = sc_2gl; r = '2GL        '; end
  [ov, t63] = metricas_degrau(y(1:20:end), 20, 30, 51);
  printf('%s: sobressinal %.1f %% | t63 %d s | pico do SC %.1f %% | SC final %.1f %%\n', r, ov, t63, max(u), u(end));
end

% ---------- 3) EXPERIMENTO (Q21.csv): a VP lida foi Vc3 (no = 3), degrau de SP de 19,7 para 25,7 % ----------
kp = 5.057;
ki = 0.0558;
kd = 56.21;
alfa_plc = 0.36;   % alfa do PLC (peso do SP no P)
d = carrega_csv('../dados/Q21.csv');
i0 = 970;   % malha fechada em t = 970 s no ScadaBR (SO manual de 50 % ate aqui)
SO = d.SO(i0:end);
SP = d.SP(i0:end);
VP = d.VP(i0:end);
t = (0:numel(SP)-1)';
for a = [alfa_plc 1]
  c.kp = kp;
  c.ki = ki;
  c.kd = kd;
  c.b = a;
  c.so0 = d.SO(i0-1);
  c.vp0 = VP(1);
  c.umin = 10;
  [~, vp, sc] = simula_ideal(SP, c);
  vp = vp(1:20:end);   % 1 valor por segundo
  sc = sc(1:20:end);
  k = find(abs(diff(SP)) > 0.5, 1) + 1;
  [ov, t63, ts] = metricas_degrau(vp, SP(1), SP(end), k);
  printf('\nSimulacao ideal com alfa = %.2f: sobressinal %.1f %% | t63 %d s | acomodacao %d s | pico SC %.1f %% | SC final %.1f %%\n', a, ov, t63, ts, max(sc(k:end)), mean(sc(end-99:end)));
  if a == alfa_plc
    [ove, t63e, tse] = metricas_degrau(movmedian(VP, 9), SP(1), SP(end), k);
    printf('Experimento (alfa = %.2f): sobressinal %.1f %% | t63 %d s | acomodacao %d s | pico SO %.1f %% | SO final %.1f %%\n', a, ove, t63e, tse, max(SO(k:end)), mean(SO(end-99:end)));
    printf('Erro da VP: RMS %.2f %%  maximo %.2f %% | erro do SC (medianas): RMS %.2f %%\n', sqrt(mean((vp-VP).^2)), max(abs(vp-VP)), sqrt(mean((movmedian(sc,15)-movmedian(SO,15)).^2)));
    printf('Salto previsto do SC = Kp*alfa*dSP = %.3f*%.2f*%.1f = %.1f pontos\n', kp, a, SP(end)-SP(1), kp*a*(SP(end)-SP(1)));
    grafico_malha(t, SP, VP, vp, SO, sc, 'Item 2.1 - experimento Q21 (alfa = 0,36)', 'q21_experimento');
  end
end
