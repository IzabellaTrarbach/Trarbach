1;   % (marca este arquivo como SCRIPT, pois ele define uma funcao)
function v = ternario(cond, a, b)      % pequeno "se" de uma linha
  if cond, v = a; else, v = b; end
end
% previsao_dmin.m - PREVISAO COM O NOVO BLOCO DERIV_FILT: ruido do SO e desempenho para varios Tf.
% Compara o programa ORIGINAL (derivada de 4 pontos) com o DERIV_FILT para Tf = 0,5; 1; 1,5; 2 s.
% Cenarios (kp, ki, kd, alfa do programa, SP inicial, SP final): itens 1.1, 3.1, 4.1 e 4.2.
cen = {'1.1 Dahlin 20->30', 3.523, 0.03872, 39.16, 1, 20, 30;
       '3.1 IAE 20->25',    7.222, 0.06449, 71.63, 1, 20, 25;
       '4.1 Z-N PID 20->21', 28.654, 0.6659, 197.3, 1, 20, 21;
       '4.2 I_PD 20->22',   28.654, 0.6659, 197.3, 0, 20, 22};
for i = 1:rows(cen)
  for tf = [0 0.5 1.0 1.5 2.0]                         % tf = 0 -> programa original
    c.nome = sprintf('%s | %s', cen{i,1}, ternario(tf == 0, 'original (4 pontos)', sprintf('DERIV_FILT Tf=%.1f', tf)));
    c.kp = cen{i,2};  c.ti = cen{i,2} / cen{i,3};  c.td = cen{i,4} / cen{i,2};  c.alfa = cen{i,5};
    if cen{i,5} == 0, c.modo = 'I_PD'; else c.modo = 'PI_D'; end
    c.sp0 = cen{i,6};  c.sp1 = cen{i,7};  c.so0 = (cen{i,6} + 0.262) / 0.3963;  c.dur = 700;  c.tdeg = 50;
    if tf == 0, c.deriv = '4pt'; else c.deriv = 'filt2'; c.tf = tf; end
    c.grafico = false;
    confronta(c);
  end
end
