% grafico_malha.m - FIGURA PADRAO DOS EXPERIMENTOS: a esquerda VP (experimento x simulacao), a direita SC (experimento x simulacao).
%   t, SP, VP, vp_sim, SO, sc_sim : vetores com 1 amostra por segundo        arq : nome do PNG (pasta ../figuras)
function grafico_malha(t, SP, VP, vp_sim, SO, sc_sim, titulo, arq)
  figure('visible', 'off', 'Position', [50 50 1000 720]);
  subplot(2, 1, 1);  hold on;  grid on;
  plot(t, SP, 'k:', t, VP, 'b', t, vp_sim, 'r--');
  legend('SP', 'VP experimento', 'VP simulada', 'Location', 'southeast');  xlabel('t [s]');  ylabel('VP [%]');  title(titulo, 'Interpreter', 'none');
  subplot(2, 1, 2);  hold on;  grid on;
  plot(t, SO, 'Color', [.62 .79 .88]);  plot(t, movmedian(SO, 15), 'b');  plot(t, movmedian(sc_sim, 15), 'r--');
  legend('SO bruto', 'SO (mediana 15 s)', 'SC simulado (mediana 15 s)', 'Location', 'southeast');  xlabel('t [s]');  ylabel('SC [%]');
  title('Sinal de controle', 'Interpreter', 'none');
  if ~exist('../figuras', 'dir'), mkdir('../figuras'); end
  print(['../figuras/' arq '.png'], '-dpng', '-r110');  close;
end
