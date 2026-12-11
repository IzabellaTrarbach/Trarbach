% q22.m - ITEM 2.2: DISTURBIO DE CARGA COM Rp (analogo a uma valvula aberta a ~50 %) COM O PID 2GL DO ITEM 2.1.
clear; clc;
kp = 5.057;  ki = 0.05558;  kd = 56.21;                 % sintonia regulatoria do item 2.1 (alfa nao atua: SP constante)
R4 = 66800;  G4 = 1 / R4;
% ---------- 1) ESCOLHA DO Rp ----------
% valvula de saida R4 (condutancia G4). Uma valvula com 50 % da capacidade tem Gp = 0,5*G4 -> Rp = 2*R4
Gp = 0.5 * G4;  Rp = 1 / Gp;
printf('G4 = %.2f uS ; Gp = 0,5*G4 = %.2f uS ; Rp = 1/Gp = %.1f kohm\n', G4*1e6, Gp*1e6, Rp/1000);
[A, B] = planta_rc(0);  [A2, ~] = planta_rc(Gp);
K3 = -(A \ B);  K3p = -(A2 \ B);
printf('Ganho de Vc3: sem Rp %.4f ; com Rp %.4f (razao %.3f)\n', K3(3), K3p(3), K3p(3)/K3(3));
% ---------- 2) SIMULACAO: regime em VP = SP = 25 %, Rp ligado em t = 50 s (planta completa, sem ruido) ----------
SP = 25 * ones(500, 1);
c = struct('kp', kp, 'ki', ki, 'kd', kd, 'Rp', Rp, 'tRp', 50);
[t, vp, sc] = simula_ideal('completa', SP, c);
[vmin, im] = min(vp(t > 50));  tm = t(t > 50);  tm = tm(im) - 50;
volta = find(abs(vp(t > 50 + tm) - 25) < 1, 1);  tv = tm + volta * 0.05;
printf('Simulacao 2GL: queda maxima da VP %.2f pontos em %.0f s ; volta a +-1 ponto do SP em %.0f s ; SC %.1f -> %.1f %%\n', 25 - vmin, tm, tv, sc(1), sc(end));
figure('visible', 'off', 'Position', [50 50 1100 380]);
subplot(1, 2, 1); plot(t, vp, 'k', [0 500], [25 25], 'k:'); grid on; xlabel('t [s]'); ylabel('VP [%]'); title('Item 2.2 - VP simulada, Rp ligado em t = 50 s');
subplot(1, 2, 2); plot(t, sc, 'k'); grid on; xlabel('t [s]'); ylabel('SC [%]'); title('Sinal de controle simulado');
print('../relatorio/figuras/q22_sim.png', '-dpng', '-r110'); close;
% ---------- 3) EXPERIMENTO (Q22.csv): VP = Vc1 ; Rp medido = 37,5 kohm ligado em t = 257 s no no 3 ----------
Rp_e = 37500;  tRp = 257;  alfa = 0.36;
d = carrega_csv('../dados/Q22.csv');
SO = d.SO;  SPe = d.SP;  VP = d.VP;
p = struct('kp', kp, 'ki', ki, 'kd', kd, 'alfa', alfa, 'deriv', 'filt2', 'tf', 1, 'd_init_auto', true, 'no', 1, 'off', -0.30, 'Rp', Rp_e, 'tRp', tRp);
[~, sc, ~, vp] = simula_plc(SPe, 30.0, VP(1), p);
ix = floor((0:numel(SPe)-1)' / 0.02) + 1;  vp = vp(ix);  sc = sc(ix);  t = (0:numel(SPe)-1)';
printf('\nENSAIO x SIMULACAO (Rp = %.1f kohm em t = %d s)\n', Rp_e/1000, tRp);
printf('  queda maxima da VP: ensaio %.2f ponto | simulacao %.2f ponto\n', 25.67 - min(movmedian(VP(tRp:end), 5)), 25.67 - min(movmedian(vp(tRp:end), 5)));
printf('  SO antes -> depois: ensaio %.1f -> %.1f %% | simulacao %.1f -> %.1f %%\n', median(SO(200:250)), median(SO(end-60:end)), median(sc(200:250)), median(sc(end-60:end)));
printf('  VP1 (no 2): ensaio %.2f -> %.2f %%\n', median(d.VP1(200:250)), median(d.VP1(end-60:end)));
printf('  erro da VP: RMS %.2f %% | erro do SC (medianas): RMS %.2f %%\n', sqrt(mean((vp-VP).^2)), sqrt(mean((movmedian(sc,15)-movmedian(SO,15)).^2)));
grafico_malha(t, SPe, VP, vp, SO, sc, 'Item 2.2 - ensaio Q22 (Rp = 37,5 kohm)', 'q22_ensaio');
% modelo (regime) do no 2 e do no 3 com e sem Rp, para o SO medido
so1 = median(SO(200:250));  so2 = median(SO(end-60:end));
A3 = planta_rc(1 / Rp_e);
x1 = -(A \ B) * so1;  x2 = -(A3 \ B) * so2;
printf('  modelo em regime: no 2 %.1f -> %.1f %% | no 3 %.1f -> %.1f %%\n', x1(2), x2(2), x1(3), x2(3));
