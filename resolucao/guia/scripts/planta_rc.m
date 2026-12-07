% planta_rc.m - MODELO DO CIRCUITO RC DE 3a ORDEM (Vc3/Vin) EM VARIAVEIS DE ESTADO.
%   dx/dt = A x + B u ,   x = [Vc1; Vc2; Vc3],   u = entrada (SO),   saida = Vc3 (VP)
% gp = condutancia da perturbacao Rp ligada em paralelo com C3 (item 2.2); gp = 0 -> sem Rp.
function [A, B] = planta_rc(gp)
  if nargin < 1, gp = 0; end
  R = [22000 46800 32600 66800];          % ohm (valores medidos)
  C = [947e-6 947e-6 955e-6];             % farad
  g = 1 ./ R;                             % condutancias
  A = [-(g(1)+g(2))/C(1),  g(2)/C(1),          0;
        g(2)/C(2),        -(g(2)+g(3))/C(2),   g(3)/C(2);
        0,                 g(3)/C(3),         -(g(3)+g(4)+gp)/C(3)];
  B = [g(1)/C(1); 0; 0];
end
