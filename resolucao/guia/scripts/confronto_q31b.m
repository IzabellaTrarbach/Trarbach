% confronto_q31b.m - ITEM 3.1 REFEITO (Q31_1): IAE (kp 7,222; ki 0,06449; kd 71,63; alfa = 1) com o bloco DERIV_FILT.
% VP = Vc1 (c.no = 1). Malha fechada em VP = SP = 44,1 %; degrau de SP 44,1 -> 50,1 % em t = 1005 s.
c.nome = 'Q31_refeito';  c.arquivo = '../../dados/Q31_1.csv';
c.ini = 961;  c.so0 = 51.0;
c.kp = 7.222;  c.ti = 111.98;  c.td = 9.917;    % ki = kp/ti = 0,06449 ; kd = kp*td = 71,63
c.alfa = 1;  c.deriv = 'filt2';  c.tf = 1.0;
c.no = 1;  c.off = -0.30;
confronta(c);
