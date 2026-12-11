% confronto_q31.m - ITEM 3.1 (Q31): integral do erro minimo (IAE) - ENSAIO x SIMULACAO x PREVISAO com DERIV_FILT.
% O ensaio foi feito com o programa ORIGINAL (derivada sem filtro): o SO satura. Por isso rodamos tres vezes.
P = struct('kp', 7.222, 'ti', 111.98, 'td', 9.917, 'arquivo', '../../dados/Q31.csv', 'ini', 528, 'vp0idx', 527, ...
           'so0', 20, 'nfix', 3);
c = P;  c.nome = 'Q31_original';  c.deriv = '4pt';  c.sigma = 1.2;      % ruido do AD ajustado a este ensaio
confronta(c);
c = P;  c.nome = 'Q31_com_DERIV_FILT';  c.deriv = 'filt2';  c.tf = 1.0;  c.sigma = 1.2;   % previsao com o bloco novo
confronta(c);
