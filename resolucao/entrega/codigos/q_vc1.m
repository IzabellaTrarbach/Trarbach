% q_vc1.m - ITENS 2.1 e 2.2 CALCULADOS PARA Vc1 (a variavel que o PLC leu nesses experimentos).
% Para cada item: (1) sintonia com o FOPDT de Vc1; (2) simulacao ideal do circuito completo (no 1) com a sintonia
% calculada para Vc1, desenhada sobre o experimento e sobre a simulacao com a sintonia que estava no PLC (Vc3).
clear; clc;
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
[~, vp_servo] = simula_fopdt(fop, SP, struct('kp', Kps, 'ki', Kis, 'kd', 0));
alfas = 0:0.01:0.99;  erro = zeros(size(alfas));
for i = 1:numel(alfas)                                    % alfa do TCC: o 2GL deve imitar a resposta servo
  [~, vp] = simula_fopdt(fop, SP, struct('kp', Kp1, 'ki', Ki1, 'kd', 0, 'b', 1 - alfas(i)));
  erro(i) = 100 / 10 * sqrt(mean((vp - vp_servo).^2));
end
[emin, imin] = min(erro);  alfa1 = alfas(imin);  alfa_plc1 = 1 - alfa1;
printf('     alfa (TCC) = %.2f (erro RMS %.2f %% do degrau)  ->  alfa no PLC = %.2f\n', alfa1, emin, alfa_plc1);
% experimento Q21 x simulacao com a sintonia usada (Vc3) e com a calculada para Vc1
d = carrega_csv('../dados/Q21.csv');  i0 = 1101;   % malha fechada em t = 1101 s no ScadaBR (como em q21.m)
SO = d.SO(i0:end);  SPe = d.SP(i0:end);  VP = d.VP(i0:end);  t = (0:numel(SPe)-1)';  ix = (1:20:20*numel(SPe))';
for m = 1:2                                              % m = 1: sintonia usada no PLC (Vc3) | m = 2: sintonia calculada para Vc1
  if m == 1, kp = 5.057;  ki = 0.05558;  kd = 56.21;  b = 0.36;
  else,      kp = Kp1;    ki = Ki1;      kd = 0;      b = alfa_plc1;
  end
  [~, vp, sc] = simula_ideal(SPe, struct('kp', kp, 'ki', ki, 'kd', kd, 'b', b, 'so0', d.SO(i0-1), 'vp0', VP(1), 'no', 1, 'umin', 10));
  if m == 1, vpU = vp(ix);  scU = sc(ix);
  else,      vpN = vp(ix);  scN = sc(ix);
  end
end
k = find(abs(diff(SPe)) > 0.5, 1) + 1;
[ov(1), t63(1), ts(1)] = metricas_degrau(movmedian(VP, 9), SPe(1), SPe(end), k);
[ov(2), t63(2), ts(2)] = metricas_degrau(vpU, SPe(1), SPe(end), k);
[ov(3), t63(3), ts(3)] = metricas_degrau(vpN, SPe(1), SPe(end), k);
printf('     degrau %.1f -> %.1f em t = %d s\n', SPe(1), SPe(end), k - 1);
printf('     experimento:         sobressinal %.1f %% | t63 %d s | acomodacao %d s | pico SO %.1f %%\n', ov(1), t63(1), ts(1), max(SO(k:end)));
printf('     simulacao usada:    sobressinal %.1f %% | t63 %d s | acomodacao %d s | pico SC %.1f %%\n', ov(2), t63(2), ts(2), max(scU(k:end)));
printf('     simulacao Vc1:      sobressinal %.1f %% | t63 %d s | acomodacao %d s | pico SC %.1f %%\n', ov(3), t63(3), ts(3), max(scN(k:end)));
grafico_sim3(t, SPe, VP, vpU, vpN, SO, scU, scN, 'Item 2.1 - Vc1', 'vc1_q21');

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
for m = 1:2                                              % m = 1: sintonia usada no PLC (Vc3) | m = 2: sintonia calculada para Vc1
  if m == 1, kp = 5.057;  ki = 0.05558;  kd = 56.21;  b = 0.36;
  else,      kp = Kp1;    ki = Ki1;      kd = 0;      b = alfa_plc1;
  end
  [~, vp, sc] = simula_ideal(d.SP, struct('kp', kp, 'ki', ki, 'kd', kd, 'b', b, 'so0', d.SO(1), 'vp0', d.VP(1), 'no', 1, 'umin', 10, 'Rp', Rp, 'tRp', t0r + atraso));
  if m == 1, vpU = vp(ix);  scU = sc(ix);
  else,      vpN = vp(ix);  scN = sc(ix);
  end
end
printf('     queda maxima da VP (Vc1): experimento %.2f | simulacao usada %.2f | simulacao Vc1 %.2f pontos\n', ...
       vp_sp - min(movmedian(d.VP(t0r:end), 5)), vp_sp - min(vpU(t0r:end)), vp_sp - min(vpN(t0r:end)));
printf('     SO final: experimento %.1f | simulacao usada %.1f | simulacao Vc1 %.1f %%\n', so_depois, median(scU(end-60:end)), median(scN(end-60:end)));
grafico_sim3(t, d.SP, d.VP, vpU, vpN, d.SO, scU, scN, 'Item 2.2 - Vc1 (Rp = 37,5 kohm)', 'vc1_q22');
