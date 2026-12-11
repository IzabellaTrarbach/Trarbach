% confronto_q41.m - ITEM 4.1 (Q41): PID de Ziegler-Nichols (razao de decaimento 1/4) - ENSAIO x SIMULACAO.
% Se ainda nao existir ../../dados/Q41.csv, roda so a PREVISAO (degrau 20 -> 21 %).
c.nome = 'Q41';  c.arquivo = '../../dados/Q41.csv';
c.ini = 1;
c.so0 = (20 + 0.262) / 0.3963;
c.kp = 28.654;  c.ti = 43.031;  c.td = 6.885;           % trocar pelos valores recalculados com Kcu e Tu medidos
c.deriv = 'filt2';  c.tf = 1.0;
c.sp0 = 20;  c.sp1 = 21;  c.tdeg = 50;  c.dur = 500;    % (so na previsao)
confronta(c);
