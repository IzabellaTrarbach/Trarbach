% confronto_q11.m - ITEM 1.1 (Q11): PID de Dahlin (tau_c = 40 s) - ENSAIO x SIMULACAO.
% Rodar:  octave confronto_q11.m      (dentro da pasta octave/)
c.nome = 'Q11';  c.arquivo = '../../dados/Q11.csv';
c.ini = 1606;                          % amostra em que a malha foi fechada (SO manual = 50 %)
c.so0 = 50;
c.kp = 3.523;  c.ti = 90.99;  c.td = 11.114;   % sintonia de Dahlin
c.deriv = '4pt';                       % programa ORIGINAL (derivada sem filtro)
confronta(c);
