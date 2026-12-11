% confronto_q21.m - ITEM 2.1 (Q21): PID 2GL (alfa do programa = 0,36) - ENSAIO x SIMULACAO.
% ATENCAO: neste ensaio a VP e a tensao do capacitor 1 (Vc1/Vin, ganho 0,87), por isso c.no = 1.
% Malha fechada em VP = SP = 44,1 %, degrau de SP 44,1 -> 54,1 % em t = 1183 s. Bloco DERIV_FILT, Tf = 1 s.
c.nome = 'Q21';  c.arquivo = '../../dados/Q21.csv';
c.ini = 1101;                           % amostra inicial do trecho (SO manual = 51,1; o SP acompanha a VP)
c.so0 = 51.1;
c.kp = 5.057;  c.ti = 90.99;  c.td = 11.115;    % ki = kp/ti = 0,0556 ; kd = kp*td = 56,21
c.alfa = 0.36;
c.deriv = 'filt2';  c.tf = 1.0;
c.no = 1;  c.off = -0.30;
confronta(c);
