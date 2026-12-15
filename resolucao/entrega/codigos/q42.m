% q42.m - ITEM 4.2: I_PD COM A SINTONIA DE ZIEGLER-NICHOLS DO ITEM 4.1 (alfa = 0 no programa do PLC).
% No I_PD so a integral atua sobre o erro; P e D atuam so sobre a VP. Mesmos polos de malha fechada, sem zero do PI.
clear; clc;
kp = 28.654;
ki = 0.6659;
kd = 197.3;
% ---------- 1) SIMULACAO: degrau 10 -> 12 % em t = 50 s, PI_D (b = 1) x I_PD (b = 0), planta completa ----------
SP = [10 * ones(50, 1); 12 * ones(450, 1)];
c.kp = kp;
c.ki = ki;
c.kd = kd;
c.b = 1;
[t, vpP, scP] = simula_ideal(SP, c);
c.kp = kp;
c.ki = ki;
c.kd = kd;
c.b = 0;
[~, vpI, scI] = simula_ideal(SP, c);
if ~exist('../figuras', 'dir'), mkdir('../figuras'); end
figure('Position', [50 50 900 450]);
plot(t, vpP, 'k', t, vpI, 'r', 'linewidth', 1.2); grid on;
xlabel('t (s)'); ylabel('VP (%)'); title('Item 4.2 - VP simulada');
legend('PI\_D', 'I\_PD', 'location', 'southeast');
print('../figuras/q42_sim_vp.png', '-dpng', '-r110');
figure('Position', [50 50 900 450]);
plot(t, scP, 'k', t, scI, 'r', 'linewidth', 1.2); grid on;
xlabel('t (s)'); ylabel('SC (%)'); title('Item 4.2 - sinal de controle simulado');
legend('PI\_D', 'I\_PD', 'location', 'northeast');
print('../figuras/q42_sim_sc.png', '-dpng', '-r110');
for m = 1:2
  if m == 1, y = vpP; u = scP; rot = 'PI_D'; else, y = vpI; u = scI; rot = 'I_PD'; end
  [ov, t63, ts] = metricas_degrau(y(1:20:end), 10, 12, 51);
  printf('%s: sobressinal %.1f %% | t63 %d s | acomodacao %d s | SC logo apos o degrau %.1f %% (antes %.1f %%) | SC max %.1f %%\n', rot, ov, t63, ts, u(1002), u(990), max(u));
end
printf('Salto de SC previsto no PI_D = Kp*dSP = %.3f*2 = %.1f pontos ; no I_PD = 0\n', kp, kp*2);
% ---------- 2) EXPERIMENTO (Q42.csv, com DERIV_FILT): degrau 7,7 -> 9,8 % ----------
d = carrega_csv('../dados/Q42.csv');
i0 = 277;   % malha fechada em t = 277 s no ScadaBR (SO manual ate aqui)
SO = d.SO(i0:end);
SP = d.SP(i0:end);
VP = d.VP(i0:end);
SP(1:5) = SP(1);
c.kp = kp;
c.ki = ki;
c.kd = kd;
c.b = 0;
c.so0 = d.SO(i0-1);
c.vp0 = d.VP(i0-1);
c.umin = 10;
[~, vp, sc] = simula_ideal(SP, c);   % I_PD: b = 0
vp = vp(1:20:end);   % a simulacao tem um valor a cada 0,05 s; fica 1 valor por segundo
sc = sc(1:20:end);
t = (0:numel(SP)-1)';
k = find(abs(diff(SP)) > 0.5, 1) + 1;
[ove, t63e, tse] = metricas_degrau(movmedian(VP, 5), SP(1), SP(end), k);
[ovs, t63s, tss] = metricas_degrau(vp, SP(1), SP(end), k);
printf('\nEXPERIMENTO x SIMULACAO (degrau %.1f -> %.2f em t = %d s)\n', SP(1), SP(end), k - 1);
printf('  sobressinal: experimento %.1f %% (pico bruto %.2f) | simulacao %.1f %%   t63: %d | %d s\n', ove, max(VP(k:end)), ovs, t63e, t63s);
printf('  salto do SO nos 3 s apos o degrau: experimento %+.1f | simulacao %+.1f pontos  (um PI_D daria +%.0f pontos)\n', median(SO(k:k+2)) - median(SO(1:k-1)), median(sc(k:k+2)) - median(sc(1:k-1)), kp*(SP(end)-SP(1)));
printf('  SO final: experimento %.1f | simulacao %.1f ; desvio do SO no fim: %.2f | %.2f\n', mean(SO(end-99:end)), mean(sc(end-99:end)), std(SO(end-199:end)), std(sc(end-199:end)));
printf('  erro da VP: RMS %.2f %%  maximo %.2f %% | erro do SC (medianas): RMS %.2f %%\n', sqrt(mean((vp-VP).^2)), max(abs(vp-VP)), sqrt(mean((movmedian(sc,15)-movmedian(SO,15)).^2)));
grafico_malha(t, SP, VP, vp, SO, sc, 'Item 4.2 - experimento Q42 (I\_PD)', 'q42_experimento');
