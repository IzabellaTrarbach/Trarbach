% q_vc1.m - ITENS 2.1, 2.2 e 3.1 CALCULADOS PARA Vc1 (a variavel que o PLC leu nesses experimentos).
% Para cada item: (1) sintonia com o FOPDT de Vc1; (2) simulacao ideal do circuito completo (no 1) com a sintonia
% calculada para Vc1, desenhada sobre o experimento e sobre a simulacao com a sintonia que estava no PLC (Vc3).
clear; clc;
1;                                                           % (arquivo de script com funcao: a funcao vem primeiro)
% ---------- funcao da figura: VP e SC, experimento x simulacao usada x simulacao calculada para Vc1 ----------
function graf_vc1(t, SP, VP, vpU, vpN, SO, scU, scN, titulo, arq)
  figure('visible', 'off', 'Position', [50 50 1000 720]);
  subplot(2, 1, 1);  plot(t, SP, 'k:', t, VP, 'b', t, vpU, 'r--', t, vpN, 'g');  grid on;
  legend('SP', 'experimento', 'sim. com a sintonia usada', 'sim. com a sintonia de Vc1', 'Location', 'southeast');
  xlabel('t [s]');  ylabel('VP = Vc1 [%]');  title(titulo, 'Interpreter', 'none');
  subplot(2, 1, 2);  plot(t, movmedian(SO, 15), 'b', t, movmedian(scU, 15), 'r--', t, movmedian(scN, 15), 'g');  grid on;
  xlabel('t [s]');  ylabel('SC [%] (mediana 15 s)');  title('Sinal de controle');
  print(['../figuras/' arq '.png'], '-dpng', '-r110');  close;
end

R = load('reduzidas.txt');  K = R(1, 1);  tau = R(2, 1);  t0 = R(3, 1);     % FOPDT de Vc1 (curva tipo C: sem atraso)
printf('FOPDT de Vc1: K = %.4f  tau = %.2f s  t0 = %.2f s\n', K, tau, t0);
fop = [K tau t0];

% =============== ITEM 2.1: PID 2GL (Dahlin regulatorio e servo; alfa pelo metodo do TCC) ===============
% Com t0 = 0 a Tabela 7-4.1 fica Kc = tau/(K*tc), Ti = tau e Td = 0 (um PI).
tc_reg = 6;  tc_servo = tau;                              % tc regulatorio = tau/4 (mesma proporcao do Vc3: 20/78); servo: tc = tau
Kp1 = tau / (K * tc_reg);  Ti1 = tau;  Ki1 = Kp1 / Ti1;  Kd1 = 0;
Kps = tau / (K * tc_servo);  Kis = Kps / tau;
printf('\n2.1  regulatorio (tc = %g): Kp = %.3f  Ti = %.2f s  Ki = %.4f  Kd = 0\n', tc_reg, Kp1, Ti1, Ki1);
printf('     servo       (tc = %.2f): Kp = %.3f  Ti = %.2f s  Ki = %.4f\n', tc_servo, Kps, tau, Kis);
SP = [20 * ones(50, 1); 30 * ones(300, 1)];               % degrau de 10 % em t = 50 s
[~, vp_servo] = simula_ideal('fopdt', SP, struct('kp', Kps, 'ki', Kis, 'kd', 0, 'fopdt', fop));
alfas = 0:0.01:0.99;  erro = zeros(size(alfas));
for i = 1:numel(alfas)                                    % alfa do TCC: o 2GL deve imitar a resposta servo
  [~, vp] = simula_ideal('fopdt', SP, struct('kp', Kp1, 'ki', Ki1, 'kd', 0, 'b', 1 - alfas(i), 'fopdt', fop));
  erro(i) = 100 / 10 * sqrt(mean((vp - vp_servo).^2));
end
[emin, imin] = min(erro);  alfa1 = alfas(imin);  alfa_plc1 = 1 - alfa1;
printf('     alfa (TCC) = %.2f (erro RMS %.2f %% do degrau)  ->  alfa no PLC = %.2f\n', alfa1, emin, alfa_plc1);
% experimento Q21 x simulacao com a sintonia usada (Vc3) e com a calculada para Vc1
d = carrega_csv('../dados/Q21.csv');  i0 = 1101;
SO = d.SO(i0:end);  SPe = d.SP(i0:end);  VP = d.VP(i0:end);  t = (0:numel(SPe)-1)';  ix = (1:20:20*numel(SPe))';
base = struct('so0', d.SO(i0-1), 'vp0', VP(1), 'no', 1, 'umin', 10);
cU = base;  cU.kp = 5.057;  cU.ki = 0.05558;  cU.kd = 56.21;  cU.b = 0.36;      % usada no PLC (calculada para Vc3)
cN = base;  cN.kp = Kp1;    cN.ki = Ki1;      cN.kd = 0;        cN.b = alfa_plc1; % calculada para Vc1
[~, vpU, scU] = simula_ideal('completa', SPe, cU);  vpU = vpU(ix);  scU = scU(ix);
[~, vpN, scN] = simula_ideal('completa', SPe, cN);  vpN = vpN(ix);  scN = scN(ix);
k = find(abs(diff(SPe)) > 0.5, 1) + 1;
[ov(1), t63(1), ts(1)] = metricas_degrau(movmedian(VP, 9), SPe(1), SPe(end), k);
[ov(2), t63(2), ts(2)] = metricas_degrau(vpU, SPe(1), SPe(end), k);
[ov(3), t63(3), ts(3)] = metricas_degrau(vpN, SPe(1), SPe(end), k);
printf('     degrau %.1f -> %.1f em t = %d s\n', SPe(1), SPe(end), k - 1);
printf('     experimento:         sobressinal %.1f %% | t63 %d s | acomodacao %d s | pico SO %.1f %%\n', ov(1), t63(1), ts(1), max(SO(k:end)));
printf('     simulacao usada:    sobressinal %.1f %% | t63 %d s | acomodacao %d s | pico SC %.1f %%\n', ov(2), t63(2), ts(2), max(scU(k:end)));
printf('     simulacao Vc1:      sobressinal %.1f %% | t63 %d s | acomodacao %d s | pico SC %.1f %%\n', ov(3), t63(3), ts(3), max(scN(k:end)));
graf_vc1(t, SPe, VP, vpU, vpN, SO, scU, scN, 'Item 2.1 - Vc1', 'vc1_q21');

% =============== ITEM 2.2: disturbio com Rp em paralelo com R4 (efeito em Vc1) ===============
Rp = 37500;  G4 = 1 / 66800;  Gp = 1 / Rp;
[A, B] = planta_rc(0);  [Ap, ~] = planta_rc(Gp);
xs = -(A \ B);  xp = -(Ap \ B);                           % ganhos estaticos (por 1 % de SO) sem e com o Rp
printf('\n2.2  Gp = 1/Rp = %.2f uS (G4 = %.2f uS)\n', Gp * 1e6, G4 * 1e6);
printf('     ganho de Vc1: sem Rp %.4f | com Rp %.4f (razao %.3f)   Vc2: %.4f -> %.4f   Vc3: %.4f -> %.4f\n', xs(1), xp(1), xp(1) / xs(1), xs(2), xp(2), xs(3), xp(3));
d = carrega_csv('../dados/Q22.csv');  t = (0:numel(d.VP)-1)';  ix = (1:20:20*numel(d.VP))';  t0r = 257;  atraso = 6;   % atraso de entrada do Rp (q22.m)
vp_sp = median(d.VP(1:200));  so_antes = median(d.SO(t0r-50:t0r));  so_depois = median(d.SO(end-60:end));
printf('     SO necessario para manter a VP: antes %.1f %% | depois = antes * %.3f = %.1f %%   (experimento: %.1f -> %.1f %%)\n', ...
       so_antes, xs(1) / xp(1), so_antes * xs(1) / xp(1), so_antes, so_depois);
base = struct('so0', d.SO(1), 'vp0', d.VP(1), 'no', 1, 'umin', 10, 'Rp', Rp, 'tRp', t0r + atraso);
cU = base;  cU.kp = 5.057;  cU.ki = 0.05558;  cU.kd = 56.21;  cU.b = 0.36;
cN = base;  cN.kp = Kp1;    cN.ki = Ki1;      cN.kd = 0;        cN.b = alfa_plc1;
[~, vpU, scU] = simula_ideal('completa', d.SP, cU);  vpU = vpU(ix);  scU = scU(ix);
[~, vpN, scN] = simula_ideal('completa', d.SP, cN);  vpN = vpN(ix);  scN = scN(ix);
printf('     queda maxima da VP (Vc1): experimento %.2f | simulacao usada %.2f | simulacao Vc1 %.2f pontos\n', ...
       vp_sp - min(movmedian(d.VP(t0r:end), 5)), vp_sp - min(vpU(t0r:end)), vp_sp - min(vpN(t0r:end)));
printf('     SO final: experimento %.1f | simulacao usada %.1f | simulacao Vc1 %.1f %%\n', so_depois, median(scU(end-60:end)), median(scN(end-60:end)));
graf_vc1(t, d.SP, d.VP, vpU, vpN, d.SO, scU, scN, 'Item 2.2 - Vc1 (Rp = 37,5 kohm)', 'vc1_q22');

% =============== ITEM 3.1: IAE (Tabela 7-2.3, ponto fixo) ===============
% A tabela vale para 0,1 < t0/tau < 1; o Vc1 tem t0 = 0, entao uso o limite inferior r = 0,1 (extrapolacao).
r = 0.1;
Kc = 1.086 / K * r^(-0.869);  Ti = tau / (0.740 - 0.130 * r);  Td = 0.348 * tau * r^0.914;
Ki = Kc / Ti;  Kd = Kc * Td;
printf('\n3.1  IAE com r = %.1f: Kp = %.3f  Ti = %.2f s  Td = %.2f s  Ki = %.4f  Kd = %.3f\n', r, Kc, Ti, Td, Ki, Kd);
d = carrega_csv('../dados/Q31_1.csv');  i0 = 961;
SO = d.SO(i0:end);  SPe = d.SP(i0:end);  VP = d.VP(i0:end);  t = (0:numel(SPe)-1)';  ix = (1:20:20*numel(SPe))';
base = struct('so0', d.SO(i0-1), 'vp0', VP(1), 'no', 1, 'umin', 10);
cU = base;  cU.kp = 7.222;  cU.ki = 0.06449;  cU.kd = 71.63;
cN = base;  cN.kp = Kc;     cN.ki = Ki;       cN.kd = Kd;
[~, vpU, scU] = simula_ideal('completa', SPe, cU);  vpU = vpU(ix);  scU = scU(ix);
[~, vpN, scN] = simula_ideal('completa', SPe, cN);  vpN = vpN(ix);  scN = scN(ix);
k = find(abs(diff(SPe)) > 0.5, 1) + 1;
[ov(1), t63(1), ts(1)] = metricas_degrau(movmedian(VP, 9), SPe(1), SPe(end), k);
[ov(2), t63(2), ts(2)] = metricas_degrau(vpU, SPe(1), SPe(end), k);
[ov(3), t63(3), ts(3)] = metricas_degrau(vpN, SPe(1), SPe(end), k);
printf('     degrau %.1f -> %.1f em t = %d s\n', SPe(1), SPe(end), k - 1);
printf('     experimento:         sobressinal %.1f %% | t63 %d s | acomodacao %d s | pico SO %.1f %%\n', ov(1), t63(1), ts(1), max(SO(k:end)));
printf('     simulacao usada:    sobressinal %.1f %% | t63 %d s | acomodacao %d s | pico SC %.1f %%\n', ov(2), t63(2), ts(2), max(scU(k:end)));
printf('     simulacao Vc1:      sobressinal %.1f %% | t63 %d s | acomodacao %d s | pico SC %.1f %%\n', ov(3), t63(3), ts(3), max(scN(k:end)));
graf_vc1(t, SPe, VP, vpU, vpN, SO, scU, scN, 'Item 3.1 - Vc1', 'vc1_q31');

