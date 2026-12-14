% grafico_sim3.m - FIGURA DOS ITENS CALCULADOS PARA Vc1: experimento x simulacao com a sintonia usada x simulacao com a sintonia de Vc1.
%   t, SP, VP : tempo, setpoint e VP do experimento       vpU, scU : simulacao com a sintonia que estava no PLC
%   vpN, scN  : simulacao com a sintonia calculada para Vc1       SO : sinal de controle do experimento
%   titulo    : titulo da figura                           arq : nome do PNG (pasta ../figuras)
function grafico_sim3(t, SP, VP, vpU, vpN, SO, scU, scN, titulo, arq)
  figure('visible', 'off', 'Position', [50 50 1000 720]);
  subplot(2, 1, 1);  plot(t, SP, 'k:', t, VP, 'b', t, vpU, 'r--', t, vpN, 'g');  grid on;      % em cima: VP
  legend('SP', 'experimento', 'sim. com a sintonia usada', 'sim. com a sintonia de Vc1', 'Location', 'southeast');
  xlabel('t [s]');  ylabel('VP = Vc1 [%]');  title(titulo, 'Interpreter', 'none');
  subplot(2, 1, 2);  plot(t, movmedian(SO, 15), 'b', t, movmedian(scU, 15), 'r--', t, movmedian(scN, 15), 'g');  grid on;   % embaixo: SC
  xlabel('t [s]');  ylabel('SC [%] (mediana 15 s)');  title('Sinal de controle');
  print(['../figuras/' arq '.png'], '-dpng', '-r110');  close;
end
