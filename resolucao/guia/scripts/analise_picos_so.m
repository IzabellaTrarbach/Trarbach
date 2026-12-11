% analise_picos_so.m - POR QUE O SO TEM PICOS? (prova de que e a derivada do programa original)
% A derivada do bloco original e uma diferenca de 4 pontos SEM filtro. Quando a VP muda 1 LSB do AD
% (0,0976 %), o SO da um pulo de Kd*LSB/(10*Ts) pontos. Entao todo pico deve ser MULTIPLO INTEIRO desse valor.
% Aqui medimos cada pico (SO - mediana) e dividimos por esse valor: se o resultado cai perto de inteiros, esta provado.
kd = 39.16;  LSB = 0.0976;  Ts = 0.02;
unidade = kd * LSB / (10 * Ts);                         % tamanho do degrau de 1 LSB no SO [pontos]
trechos = {'Q11', 1901, 2191; 'Q13a', 101, 560; 'Q12', 621, 1075};   % trechos em malha fechada
dev = [];
for i = 1:rows(trechos)
  d = carrega_csv(['../../dados/' trechos{i,1} '.csv']);
  SO = d.SO(trechos{i,2}:trechos{i,3});
  base = movmedian(SO, 15);                             % valor "medio" sem os picos
  ok = SO > 10.5 & SO < 99.5 & base > 10.5 & base < 99.5 & abs(SO - base) > 5;   % picos fora da saturacao
  dev = [dev; (SO(ok) - base(ok)) / unidade];
end
perto = abs(dev - round(dev)) < 0.15;
fprintf('Picos analisados: %d | unidade = Kd*LSB/(10*Ts) = %.2f pontos\n', numel(dev), unidade);
fprintf('Fracao dos picos a +-0,15 de um inteiro: %.2f (ao acaso seria 0,30)\n', mean(perto));
for k = -4:4, fprintf('  multiplo %+d: %d picos\n', k, sum(abs(dev - k) < 0.15)); end
figure('visible', 'off');  hist(dev, -4.5:0.1:4.5);  grid on;
xlabel('(SO - mediana) / [Kd*LSB/(10*Ts)]');  ylabel('amostras');  title('Picos do SO em multiplos inteiros');
if ~exist('figs_octave', 'dir'), mkdir('figs_octave'); end
print('figs_octave/histograma_picos.png', '-dpng');  close;
