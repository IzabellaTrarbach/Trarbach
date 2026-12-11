% confronto_todos.m - RODA TODOS OS CONFRONTOS (Q11, Q12, Q13, Q31, Q42) e grava resultados_octave.txt.
% Demora uns 2 a 3 minutos. Os graficos ficam em figs_octave/.
diary off;  if exist('resultados_octave.txt', 'file'), delete('resultados_octave.txt'); end
diary('resultados_octave.txt');
confronto_q11;  confronto_q12;  confronto_q13;  confronto_q31;  confronto_q42;
diary off;
disp('Pronto: resultados_octave.txt e figs_octave/*.png');
