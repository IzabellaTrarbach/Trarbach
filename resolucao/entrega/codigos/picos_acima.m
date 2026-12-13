% picos_acima.m - valores dos maximos locais de y (substitui o findpeaks, que nao existe no Octave basico).
function pk = picos_acima(y)
  y = y(:);  m = y(2:end-1);                       % pontos do meio (candidatos a pico)
  % pico = ponto maior que o anterior e maior ou igual ao seguinte
  pk = m(m > y(1:end-2) & m >= y(3:end));
end
