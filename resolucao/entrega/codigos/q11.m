% q11.m - ITEM 1.1: PID por sintese direta (Tabela 7-4.1, Dahlin) para Vc3/Vin, tau_c = 40 s.
clear; clc;
R = load('reduzidas.txt');
K = R(1, 3);
tau = R(2, 3);
t0 = R(3, 3);   % FOPDT de Vc3 (p0_reducao_degrau.m)
fop = [K tau t0];
tc = 40;   % constante de tempo desejada de malha fechada

% ---------- 1) SINTONIA (contas por extenso) ----------
Kc_s  = tau / (K * (t0 + tc));   % forma real/serie (Tabela 7-4.1)
tauI_s = tau;
tauD_s = t0 / 2;
kp = Kc_s * (1 + tauD_s / tauI_s);   % conversao para a forma ideal
Ti = tauI_s + tauD_s;
Td = tauI_s * tauD_s / (tauI_s + tauD_s);
ki = kp / Ti;
kd = kp * Td;
printf('Kc'' = %.3f  tauI'' = %.2f  tauD'' = %.2f\n', Kc_s, tauI_s, tauD_s);
printf('Kp = %.3f  Ti = %.2f s  Td = %.2f s  ->  Ki = %.5f  Kd = %.2f\n', kp, Ti, Td, ki, kd);

% ---------- 2) SIMULACAO: degrau de SP 20 -> 30 % em t = 50 s ----------
SP = [20 * ones(50, 1); 30 * ones(450, 1)];
c = struct('kp', kp, 'ki', ki, 'kd', kd);
[t, vpA, scA] = simula_fopdt(fop, SP, c);
[~, vpB, scB] = simula_ideal(SP, c);
if ~exist('../figuras', 'dir'), mkdir('../figuras'); end
figure('Position', [50 50 900 450]);
plot(t, vpA, 'r--', t, vpB, 'k', [0 500], [30 30], 'k:', 'linewidth', 1.2); grid on;
xlabel('t (s)'); ylabel('VP (%)'); title('Item 1.1 - VP simulada');
legend('FOPDT', 'planta completa', 'SP', 'location', 'southeast');
print('../figuras/q11_sim_vp.png', '-dpng', '-r110');
figure('Position', [50 50 900 450]);
plot(t, scA, 'r--', t, scB, 'k', 'linewidth', 1.2); grid on;
xlabel('t (s)'); ylabel('SC (%)'); title('Item 1.1 - sinal de controle simulado');
legend('FOPDT', 'planta completa', 'location', 'northeast');
print('../figuras/q11_sim_sc.png', '-dpng', '-r110');
for m = 1:2
  if m == 1, y = vpA; u = scA; rot = 'FOPDT   '; else, y = vpB; u = scB; rot = 'completa'; end
  [ov, t63, ts] = metricas_degrau(y(1:20:end), 20, 30, 51);
  printf('%s: sobressinal %.1f %% | t63 %d s | acomodacao %d s | pico SC %.1f %% | SC final %.1f %%\n', rot, ov, t63, ts, max(u), u(end));
end

% ---------- 3) EXPERIMENTO (Q11.csv) x SIMULACAO IDEAL ----------
d = carrega_csv('../dados/Q11.csv');
i0 = 1606;   % malha fechada em t = 1606 s no ScadaBR (SO manual de 50 % ate aqui)
SO = d.SO(i0:end);
SP = d.SP(i0:end);
VP = d.VP(i0:end);
% simulacao com o mesmo SP, o mesmo SO manual (50 %) e a mesma VP inicial do experimento
c.kp = kp;
c.ki = ki;
c.kd = kd;
c.so0 = d.SO(i0-1);
c.vp0 = VP(1);
c.umin = 10;
[~, vp, sc] = simula_ideal(SP, c);
vp = vp(1:20:end);   % a simulacao tem um valor a cada 0,05 s; fica 1 valor por segundo
sc = sc(1:20:end);
t = (0:numel(SP)-1)';
k = find(abs(diff(SP)) > 0.5, 1) + 1;   % instante do degrau de SP
[ov_e, t63_e] = metricas_degrau(movmedian(VP, 9), SP(1), SP(end), k);
[ov_s, t63_s] = metricas_degrau(vp, SP(1), SP(end), k);
salto_prev = kp * (SP(end) - SP(1));
salto_med = median(SO(k+1:k+3)) - median(SO(k-6:k-1));   % SO logo depois do degrau menos SO antes
printf('\nEXPERIMENTO x SIMULACAO (degrau em t = %d s)\n', k - 1);
printf('Salto do SC: previsto %.1f, medido %.1f\n', salto_prev, salto_med);
printf('Sobressinal: experimento %.1f %%, simulacao %.1f %%\n', ov_e, ov_s);
printf('t63: experimento %d s, simulacao %d s\n', t63_e, t63_s);
printf('Erro RMS da VP: %.2f %%\n', sqrt(mean((vp - VP).^2)));
printf('Erro maximo da VP: %.2f %%\n', max(abs(vp - VP)));
printf('Erro RMS do SC (medianas de 15 s): %.1f %%\n', sqrt(mean((movmedian(sc, 15) - movmedian(SO, 15)).^2)));
grafico_malha(t, SP, VP, vp, SO, sc, 'Item 1.1 - experimento Q11', 'q11_experimento');
