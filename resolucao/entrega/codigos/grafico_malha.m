% grafico_malha.m - FIGURAS PADRAO DOS EXPERIMENTOS: uma figura com a VP e outra com o SC (experimento x simulacao).
%   t, SP, VP, vp_sim, SO, sc_sim : vetores com 1 amostra por segundo
%   titulo : titulo da figura       arq : inicio do nome dos PNG (pasta ../figuras): arq_vp.png e arq_sc.png
function grafico_malha(t, SP, VP, vp_sim, SO, sc_sim, titulo, arq)
  if ~exist('../figuras', 'dir'), mkdir('../figuras'); end

  % VP: experimento x simulacao
  figure('Position', [50 50 900 450]);
  plot(t, SP, 'k:', t, VP, 'b', t, vp_sim, 'r--', 'linewidth', 1.2); grid on;
  xlabel('t (s)'); ylabel('VP (%)'); title([titulo ' - VP'], 'Interpreter', 'none');
  legend('SP', 'VP experimento', 'VP simulada', 'location', 'southeast');
  print(['../figuras/' arq '_vp.png'], '-dpng', '-r110');

  % SC: SO bruto, SO e SC simulado (medianas de 15 s)
  figure('Position', [50 50 900 450]);
  plot(t, SO, 'c', t, movmedian(SO, 15), 'b', t, movmedian(sc_sim, 15), 'r--', 'linewidth', 1.2); grid on;
  xlabel('t (s)'); ylabel('SC (%)'); title([titulo ' - sinal de controle'], 'Interpreter', 'none');
  legend('SO bruto', 'SO (mediana 15 s)', 'SC simulado (mediana 15 s)', 'location', 'southeast');
  print(['../figuras/' arq '_sc.png'], '-dpng', '-r110');
end
