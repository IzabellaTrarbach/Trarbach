% metricas_degrau.m - METRICAS DE UM DEGRAU DE SETPOINT (usadas em todos os confrontos).
%   y     : VP (1 amostra por segundo)
%   sp0   : setpoint antes do degrau      sp1 : setpoint depois do degrau
%   tdeg  : indice (amostra) em que o degrau acontece
% Retorna: sobre = sobressinal [%];  t63 = tempo para chegar a 63,2 % do degrau [s];
%          ts = tempo de acomodacao (fica a +-2 % do degrau) [s]
function [sobre, t63, ts] = metricas_degrau(y, sp0, sp1, tdeg)
  dd = sp1 - sp0;
  if dd == 0, sobre = 0; t63 = 0; ts = 0; return; end   % sem degrau (ex.: item 2.2, SP constante)
  yn = (y - sp0) / dd;                               % resposta normalizada (0 -> 1)
  i = find(yn(tdeg:end) >= 0.632, 1);                % primeira vez que passa de 63,2 %
  if isempty(i), t63 = NaN; else t63 = i - 1; end
  sobre = max(0, (max(y(tdeg:end)) - sp1) / dd * 100);
  fora = find(abs(y - sp1) > 0.02 * abs(dd));        % amostras fora da faixa de +-2 %
  if isempty(fora) || fora(end) <= tdeg, ts = 0; else ts = fora(end) - tdeg; end
end
