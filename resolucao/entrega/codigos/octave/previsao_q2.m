% previsao_q2.m - PREVISAO (so simulacao) DOS ITENS 2.1 E 2.2, para comparar com o ensaio depois.
% 2.1: PID 2GL (alfa do programa = 0,36) x PI_D comum (alfa = 1), degrau de SP 20 -> 30 %.
% 2.2: disturbio Rp ligado em paralelo com R4 (nó 3 ao terra) com a malha fechada em VP = SP = 25 %.
P = struct('kp', 5.057, 'ti', 90.99, 'td', 11.115, 'deriv', 'filt2', 'tf', 1.0, 'sigma', 0, 'dur', 900);
so20 = (20 + 0.262) / 0.3963;  so25 = (25 + 0.262) / 0.3963;   % SO manual que da VP = 20 % e 25 %
for alfa = [0.36 1.0]                                          % item 2.1
  c = P;  c.nome = sprintf('Previsao_2.1_alfa_%.2f', alfa);  c.alfa = alfa;
  c.so0 = so20;  c.sp0 = 20;  c.sp1 = 30;  c.tdeg = 50;
  confronta(c);
end
for Rp = [133600 39000]                                        % item 2.2 (planejado e o que foi usado na bancada)
  c = P;  c.nome = sprintf('Previsao_2.2_Rp_%dk', Rp/1000);  c.alfa = 0.36;
  c.so0 = so25;  c.sp0 = 25;  c.sp1 = 25;  c.tdeg = 50;  c.Rp = Rp;  c.tRp = 50;
  confronta(c);
end
