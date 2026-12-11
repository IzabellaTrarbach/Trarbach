% executa_tudo.m - RODA TODOS OS SCRIPTS NA ORDEM DO RELATORIO e grava os numeros em resultados.txt
% (abrir o Octave dentro desta pasta e digitar:  executa_tudo ). Cada script tambem roda sozinho.
scripts = {'p0_modelo_completo', 'p0_reducao_degrau', 'p0_bode_margens', 'q11', 'q12', 'q13', 'q21', 'q22', 'q31', 'q41', 'q42'};
if exist('resultados.txt', 'file'), delete('resultados.txt'); end
for i = 1:numel(scripts)
  system(['echo "################ ' scripts{i} ' ################" >> resultados.txt']);
  system(['octave --no-gui -q ' scripts{i} '.m 2>&1 | grep -v "gnuplot\|toolkit\|iconv\|pipe\|interpreter\|reflected\|window\|notified\|limitations\|recommended\|maintained" >> resultados.txt']);
end
disp('Pronto: numeros em resultados.txt e figuras em ../relatorio/figuras');
