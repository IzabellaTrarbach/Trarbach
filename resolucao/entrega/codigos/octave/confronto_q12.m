% confronto_q12.m - ITEM 1.2 (Q12): transferencia MANUAL -> AUTOMATICO sem VP-tracking - ENSAIO x SIMULACAO.
% Em manual o SP ficou em 0 e o operador digitou o SP antes de passar para automatico.
c.nome = 'Q12';  c.arquivo = '../../dados/Q12.csv';
c.ini = 593;  c.so0 = 20;
c.kp = 3.523;  c.ti = 90.99;  c.td = 11.114;
c.deriv = '4pt';
confronta(c);
