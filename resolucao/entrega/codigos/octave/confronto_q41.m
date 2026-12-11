% confronto_q41.m - ITEM 4.1 (Q41): PID de Ziegler-Nichols (razao de decaimento 1/4), VP = Vc3 - ENSAIO x SIMULACAO.
% O registro tem dois degraus de SP: 3,9 -> 10 % (t = 60 s, o SC satura em 100 %) e 10 -> 11 % (t = 403 s).
c.nome = 'Q41';  c.arquivo = '../../dados/Q41.csv';
c.ini = 21;  c.so0 = 10.4;  c.nfix = 38;               % SO manual = 10,4; ignora o "piscar" do SP em manual
c.kp = 28.654;  c.ti = 43.031;  c.td = 6.885;           % ki = 0,6659 ; kd = 197,3
c.deriv = 'filt2';  c.tf = 1.0;  c.alfa = 1;
c1 = c;  c1.nome = 'Q41_1o_degrau';  c1.fim = 400;      % so o 1o degrau (3,9 -> 10 %)
confronta(c1);
r = confronta(c);                                       % registro completo (os dois degraus)
% (neste bloco as metricas "sobressinal/t63" do confronto valem para o registro completo; use as do 1o degrau acima e as do 2o degrau abaixo)
% ---- 2o degrau (10 -> 11 %): sobressinal e t63 do ensaio e da simulacao ----
a = 403 - 20;                                           % amostra do 2o degrau dentro do trecho
for rot = {'ENSAIO', 'SIMUL.'}
  if strcmp(rot{1}, 'ENSAIO'), y = r.VP; else, y = r.vp_plc; end
  [o, t63] = metricas_degrau(movmedian(y, 5), 10, 11, a);
  fprintf('   2o degrau 10 -> 11 %%  %-7s sobressinal %3.0f %% | t63 %d s\n', rot{1}, o, t63);
end
