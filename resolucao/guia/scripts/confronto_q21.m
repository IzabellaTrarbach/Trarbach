% confronto_q21.m - ITEM 2.1 (Q21): PID 2GL (alfa do programa = 0,36) - ENSAIO x SIMULACAO.
% Se ainda nao existir ../../dados/Q21.csv, roda so a PREVISAO. Depois do ensaio, copie o CSV para dados/ e ajuste 'ini'.
c.nome = 'Q21';  c.arquivo = '../../dados/Q21.csv';
c.ini = 1;                             % amostra em que a malha foi fechada (veja o grafico do ScadaBR)
c.so0 = (20 + 0.262) / 0.3963;         % SO manual que da VP = 20 %
c.kp = 5.057;  c.ti = 90.99;  c.td = 11.115;  c.alfa = 0.36;
c.deriv = 'filt2';  c.tf = 1.0;        % bloco DERIV_FILT
c.sp0 = 20;  c.sp1 = 30;  c.tdeg = 50; % (so na previsao) degrau de SP em t = 50 s
confronta(c);
