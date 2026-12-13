% executa_tudo.m - roda todos os scripts na ordem do relatorio e grava os numeros em resultados.txt.
% Uso: abrir o Octave dentro da pasta codigos e digitar  executa_tudo
% As figuras vao para ../figuras. Cada script tambem pode ser rodado sozinho.
scripts = {'p0_modelo_completo', 'p0_reducao_degrau', 'p0_bode_margens', 'q11', 'q12', 'q13', 'q21', 'q22', 'q31', 'q_vc1', 'q41', 'q42'};
if exist('resultados.txt', 'file'), delete('resultados.txt'); end    % apaga o resultado anterior
for i = 1:numel(scripts)
  % cada script roda num Octave separado (os scripts usam "clear"); avisos do gnuplot sao descartados
  system(['echo "################ ' scripts{i} ' ################" >> resultados.txt']);
  system(['octave --no-gui -q ' scripts{i} '.m 2>&1 | grep -v "gnuplot\|toolkit\|iconv\|pipe\|interpreter\|reflected\|window\|notified\|limitations\|recommended\|maintained" >> resultados.txt']);
end
disp('Pronto: numeros em resultados.txt e figuras em ../figuras');
