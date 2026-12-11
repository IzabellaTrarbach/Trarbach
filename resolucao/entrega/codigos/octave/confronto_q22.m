% confronto_q22.m - ITEM 2.2 (Q22): DISTURBIO COM Rp - ENSAIO x SIMULACAO.
% Rp = 37,5 kohm em paralelo com R4 (no 3 ao terra), ligado em t = 257 s com a malha fechada em VP = SP = 25,7 %.
% A VP e a tensao do capacitor 1 (c.no = 1): o Rp esta no no 3, por isso a VP quase nao sente o disturbio
% (o SO sobe de 30 para 31,4 % e a VP cai so 0,2 ponto); o efeito grande aparece em VP1 (no 2).
c.nome = 'Q22';  c.arquivo = '../../dados/Q22.csv';
c.ini = 1;  c.so0 = 30.0;
c.kp = 5.057;  c.ti = 90.99;  c.td = 11.115;  c.alfa = 0.36;
c.deriv = 'filt2';  c.tf = 1.0;
c.Rp = 37500;  c.tRp = 257;
c.no = 1;  c.off = -0.30;
confronta(c);
