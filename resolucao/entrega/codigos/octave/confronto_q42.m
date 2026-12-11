% confronto_q42.m - ITEM 4.2 (Q42): I_PD com a sintonia de Ziegler-Nichols - ENSAIO x SIMULACAO.
% Ensaio feito com o bloco DERIV_FILT (Tf = 1 s). I_PD: P e D atuam so na VP (alfa do programa = 0).
c.nome = 'Q42';  c.arquivo = '../../dados/Q42.csv';
c.ini = 277;  c.vp0idx = 276;  c.so0 = 20;  c.nfix = 5;
c.kp = 28.654;  c.ti = 43.031;  c.td = 6.885;
c.modo = 'I_PD';  c.alfa = 0;
c.deriv = 'filt2';  c.tf = 1.0;
confronta(c);
