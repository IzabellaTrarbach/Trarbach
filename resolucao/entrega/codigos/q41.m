% q41.m - ITEM 4.1: PID DE ZIEGLER-NICHOLS (tabela 7-1.1, razao de decaimento 1/4) para Vc3/Vin.
clear; clc;
% ---------- 1) GANHO E PERIODO CRITICOS (Routh na FT completa de Vc3) ----------
D = [11416.68 1978.65 95.0708];
K3 = 0.39715;   % D(s) = D(1) s^3 + D(2) s^2 + D(3) s + 1
Kcu = (D(2) * D(3) / D(1) - 1) / K3;
wu = sqrt(D(3) / D(1));
Tu = 2 * pi / wu;
printf('Routh: a2*a1 = a3*(1 + Kcu*K3)  ->  Kcu = (%.2f*%.4f/%.2f - 1)/%.5f = %.2f\n', D(2), D(3), D(1), K3, Kcu);
printf('       wu = sqrt(a1/a3) = %.5f rad/s  ->  Tu = 2*pi/wu = %.2f s\n', wu, Tu);
% ---------- 2) SINTONIA (forma real/serie -> ideal) ----------
Kc_s = Kcu / 1.7;
tauI_s = Tu / 2;
tauD_s = Tu / 8;
kp = Kc_s * (1 + tauD_s / tauI_s);
Ti = tauI_s + tauD_s;
Td = tauI_s * tauD_s / (tauI_s + tauD_s);
ki = kp / Ti;
kd = kp * Td;
printf('Kc'' = %.2f  tauI'' = %.2f  tauD'' = %.3f\n', Kc_s, tauI_s, tauD_s);
printf('Kp = %.3f  Ti = %.2f s  Td = %.3f s  ->  Ki = %.4f  Kd = %.1f\n', kp, Ti, Td, ki, kd);
% ---------- 3) SIMULACAO: degrau 10 -> 12 % em t = 50 s ----------
SP = [10 * ones(50, 1); 12 * ones(450, 1)];
c = struct('kp', kp, 'ki', ki, 'kd', kd);
[t, vpB, scB] = simula_ideal(SP, c);
R = load('reduzidas.txt');
fop = R(:, 3)';   % FOPDT de Vc3 (K, tau, t0)
[~, vpA, scA] = simula_fopdt(fop, SP, c);
[ov, t63, ts] = metricas_degrau(vpB(1:20:end), 10, 12, 51);
printf('\nPlanta completa: sobressinal %.1f %% | t63 %d s | acomodacao %d s | pico SC %.1f %%\n', ov, t63, ts, max(scB));
% razao de decaimento: 2o excesso / 1o excesso acima do SP final
pk = picos_acima(vpB - 12);
pk = pk(pk > 0);
printf('Razao de decaimento = %.3f / %.3f = %.2f (projeto: 1/4)\n', pk(2), pk(1), pk(2) / pk(1));
printf('FOPDT com o mesmo PID: VP %s (Kcu da FOPDT = 13,8 < Kp = %.1f)\n', 'diverge (malha instavel)', kp);
if ~exist('../figuras', 'dir'), mkdir('../figuras'); end
figure('Position', [50 50 900 450]);
plot(t, vpB, 'k', t, min(vpA, 40), 'r--', 'linewidth', 1.2); grid on;
xlabel('t (s)'); ylabel('VP (%)'); title('Item 4.1 - VP simulada');
legend('planta completa', 'FOPDT (instavel)', 'location', 'northeast');
print('../figuras/q41_sim_vp.png', '-dpng', '-r110');
figure('Position', [50 50 900 450]);
plot(t, scB, 'k', 'linewidth', 1.2); grid on;
xlabel('t (s)'); ylabel('SC (%)'); title('Item 4.1 - SC simulado (planta completa)');
print('../figuras/q41_sim_sc.png', '-dpng', '-r110');
% ---------- 4) EXPERIMENTO (Q41.csv, com DERIV_FILT): dois degraus, 3,9 -> 10 % (t = 60 s) e 10 -> 11 % (t = 403 s) ----------
d = carrega_csv('../dados/Q41.csv');
i0 = 21;   % malha fechada em t = 21 s no ScadaBR (SO manual ate aqui)
SO = d.SO(i0:end);
SP = d.SP(i0:end);
VP = d.VP(i0:end);
SP(1:38) = SP(1);   % ignora o "piscar" do SP na digitacao em manual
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
printf('\nEXPERIMENTO x SIMULACAO\n');
k1 = 60 - 20 + 1;
k2 = 403 - 20 + 1;   % instantes dos degraus dentro do trecho
for g = 1:2
  if g == 1, ka = k1; kb = k2 - 5; sp0 = 3.9; sp1 = 10; else, ka = k2; kb = numel(VP); sp0 = 10; sp1 = 11; end
  for m = 1:2
    if m == 1, y = VP; nome = 'experimento    '; else, y = vp; nome = 'simulacao '; end
    ye = movmedian(y(1:kb), 5);
    [ov, t63] = metricas_degrau([zeros(ka-1,1)+sp0; ye(ka:end)], sp0, sp1, ka);
    pk = picos_acima(movmean(y(ka:min(ka+200, kb)), 9) - sp1);
    pk = pk(pk > 0.1);
    if numel(pk) >= 2, dec = pk(2) / pk(1); else, dec = NaN; end
    printf('  degrau %.1f -> %.0f: %s sobressinal %3.0f %% | t63 %2d s | razao de decaimento %.2f\n', sp0, sp1, nome, ov, t63, dec);
  end
end
printf('  erro da VP: RMS %.2f %%  maximo %.2f %% | erro do SC (medianas): RMS %.2f %% | SO final: experimento %.1f simulacao %.1f\n', ...
       sqrt(mean((vp-VP).^2)), max(abs(vp-VP)), sqrt(mean((movmedian(sc,15)-movmedian(SO,15)).^2)), mean(SO(end-99:end)), mean(sc(end-99:end)));
grafico_malha(t, SP, VP, vp, SO, sc, 'Item 4.1 - experimento Q41 (Ziegler-Nichols PID)', 'q41_experimento');
