% q12.m - ITEM 1.2: PROBLEMA DA TRANSFERENCIA MANUAL -> AUTOMATICO SEM VP-TRACKING (secao 5-3.3).
% Sem o tracking o SP fica diferente da VP em manual; ao passar para automatico o P gera um salto de Kp*(SP - VP) no SC.
clear; clc;
kp = 3.523;  ki = 0.03872;  kd = 39.16;                 % sintonia de Dahlin do item 1.1
d = carrega_csv('../dados/Q12.csv');
i0 = 593;                                               % amostra em que passou para automatico (SO manual = 20 %)
SO = d.SO(i0:end);  SP = d.SP(i0:end);  VP = d.VP(i0:end);
printf('Na transferencia: SP = %.2f %%  VP = %.2f %%  SP - VP = %.2f\n', SP(1), VP(1), SP(1) - VP(1));
printf('Salto previsto do SC = Kp*(SP - VP) = %.3f * %.2f = %.1f pontos  (SC logo depois = %.1f %%)\n', kp, SP(1)-VP(1), kp*(SP(1)-VP(1)), 20 + kp*(SP(1)-VP(1)));
printf('Salto medido (mediana do SO de 3 a 20 s depois, menos o SO manual de 20 %%) = %.1f pontos\n', median(SO(3:20)) - 20);
% simulacao ideal sem VP-tracking: o SP ja e diferente da VP em t = 0 e o SC manual e 20 %
[~, vp, sc] = simula_ideal('completa', SP, struct('kp', kp, 'ki', ki, 'kd', kd, 'so0', d.SO(i0-1), 'vp0', VP(1), 'umin', 10));
ix = (1:20:20*numel(SP))';  vp = vp(ix);  sc = sc(ix);  t = (0:numel(SP)-1)';
printf('Erro da VP: RMS %.2f %%  maximo %.2f %%    VP maxima: experimento %.2f  simulacao %.2f\n', sqrt(mean((vp-VP).^2)), max(abs(vp-VP)), max(VP), max(vp));
printf('SC (mediana 15 s) logo depois da transferencia: experimento %.1f %%  simulacao %.1f %%\n', median(SO(3:20)), median(sc(3:20)));
grafico_malha(t, SP, VP, vp, SO, sc, 'Item 1.2 - experimento Q12 (sem VP-tracking)', 'q12_experimento');
% comparacao com a transferencia COM tracking (Q11): SP = VP -> sem salto
d1 = carrega_csv('../dados/Q11.csv');
printf('\nCom tracking (Q11): SP - VP = %.2f ; SO antes %.1f %% e depois %.1f %% (sem salto)\n', d1.SP(1606) - d1.VP(1606), median(d1.SO(1590:1605)), median(d1.SO(1610:1640)));
