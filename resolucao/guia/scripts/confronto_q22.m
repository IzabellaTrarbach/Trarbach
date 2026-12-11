% confronto_q22.m - ITEM 2.2 (Q22): DISTURBIO COM Rp - ENSAIO x SIMULACAO.
% Rp em paralelo com R4 (nó 3 ao terra), ligado com a malha fechada em VP = SP = 25 %.
% Se ainda nao existir ../../dados/Q22.csv, roda so a PREVISAO. Edite: ini, Rp (valor MEDIDO) e tRp.
c.nome = 'Q22';  c.arquivo = '../../dados/Q22.csv';
c.ini = 1;                             % amostra em que a malha foi fechada
c.so0 = (25 + 0.262) / 0.3963;
c.kp = 5.057;  c.ti = 90.99;  c.td = 11.115;  c.alfa = 0.36;
c.deriv = 'filt2';  c.tf = 1.0;
c.Rp = 133600;                         % ohm (use o valor medido: ex. 39000)
c.tRp = 50;                            % segundos APOS 'ini' em que o Rp foi ligado
c.sp0 = 25;  c.sp1 = 25;  c.tdeg = 50;  c.dur = 700;    % (so na previsao)
confronta(c);
