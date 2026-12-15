% q22.m - ITEM 2.2: simulacao do Rp x Rp medido no experimento (Q22.csv), um grafico sobre o outro.
% O Rp (37,5 kohm, em paralelo com R4) foi ligado a mao; o instante exato nao e conhecido. Por isso a simulacao
% recebe um ATRASO NA ENTRADA do Rp (atraso entre o t0 anotado e o efeito) e escolhe-se o atraso de menor erro.
clear; clc; close all;

%% 1) dados e sintonia (PID 2GL do item 2.1; a VP lida e a Vc3)
kp = 5.057;
ki = 0.0558;
kd = 56.21;
alfa = 0.36;
Rp = 37500;   % Rp medido [ohm]
t0 = 135;   % instante anotado em que o Rp foi ligado [s]
d = carrega_csv('../dados/Q22.csv');
t = (0:numel(d.VP)-1)';
so0 = median(d.SO(1:100));   % SO antes do Rp (malha ja fechada)
vp0 = median(d.VP(1:100));   % VP antes do Rp

%% 2) varre o atraso de entrada (0 a 30 s) e fica com o de menor erro na VP (Vc3)
atrasos = 0:2:30;
erro = zeros(size(atrasos));
c.kp = kp;
c.ki = ki;
c.kd = kd;
c.b = alfa;
c.so0 = so0;
c.vp0 = vp0;
c.no = 3;   % o PID controla o no 3 (Vc3)
c.umin = 10;
c.Rp = Rp;
for i = 1:numel(atrasos)
  c.tRp = t0 + atrasos(i);   % o Rp so entra depois do atraso
  [~, vp, ~, x] = simula_ideal(d.SP, c);
  vp = vp(1:20:end);
  erro(i) = sqrt(mean((vp - d.VP).^2));
end
[~, k] = min(erro);
atraso = atrasos(k);
fprintf('Atraso de entrada do Rp: %d s (erro RMS da VP %.2f %%; sem atraso %.2f %%)\n', atraso, erro(k), erro(1));

%% 3) simulacao final (com o atraso)
c.tRp = t0 + atraso;
[~, vp, sc, x] = simula_ideal(d.SP, c);
vp = vp(1:20:end);
sc = sc(1:20:end);
vc2 = x(1:20:end, 2);   % no 2 (Vc2), lido em VP2 no experimento
fprintf('Erro RMS experimento x simulacao: VP (Vc3) %.2f %% | Vc2 %.2f %% | SO (medianas 15 s) %.2f %%\n', ...
       sqrt(mean((vp - d.VP).^2)), sqrt(mean((vc2 - d.VP2).^2)), sqrt(mean((movmedian(sc, 15) - movmedian(d.SO, 15)).^2)));
fprintf('VP (Vc3): queda maxima experimento %.2f | simulacao %.2f pontos\n', vp0 - min(movmedian(d.VP, 5)), vp0 - min(vp));
fprintf('VP (Vc3): volta a 1 ponto do SP apos o Rp em experimento %d s | simulacao %d s\n', ...
       find(movmedian(d.VP, 9)(t0+30:end) > vp0 - 1, 1) + 30, find(vp(t0+30:end) > vp0 - 1, 1) + 30);
fprintf('SO antes -> depois do Rp: experimento %.1f -> %.1f | simulacao %.1f -> %.1f\n', ...
       so0, median(d.SO(end-60:end)), so0, median(sc(end-60:end)));

%% 4) GRAFICOS: simulacao sobre o experimento (cada figura e salva em ../figuras)
if ~exist('../figuras', 'dir'), mkdir('../figuras'); end

figure('Position', [50 50 900 450]);
plot(t, d.VP, 'b', t, vp, 'r--', 'linewidth', 1.2); grid on;
xlabel('t (s)'); ylabel('VP = Vc3 (%)'); title('Item 2.2 - VP (Vc3): experimento x simulacao');
legend('experimento', 'simulacao', 'location', 'southeast');
print('../figuras/q22_vp.png', '-dpng', '-r110');

figure('Position', [50 50 900 450]);
plot(t, d.VP2, 'b', t, vc2, 'r--', 'linewidth', 1.2); grid on;
xlabel('t (s)'); ylabel('Vc2 (%)'); title('Item 2.2 - Vc2: experimento x simulacao');
legend('experimento', 'simulacao', 'location', 'southeast');
print('../figuras/q22_vc2.png', '-dpng', '-r110');

figure('Position', [50 50 900 450]);
plot(t, d.SO, 'c', t, movmedian(d.SO, 15), 'b', t, movmedian(sc, 15), 'r--', 'linewidth', 1.2); grid on;
xlabel('t (s)'); ylabel('SO (%)'); title('Item 2.2 - sinal de controle: experimento x simulacao');
legend('SO bruto', 'SO (mediana 15 s)', 'SC simulado (mediana 15 s)', 'location', 'southeast');
print('../figuras/q22_so.png', '-dpng', '-r110');

figure('Position', [50 50 900 450]);
plot(atrasos, erro, 'k-o', 'linewidth', 1.2); grid on;
xlabel('atraso de entrada do Rp (s)'); ylabel('erro RMS da VP (%)'); title('Item 2.2 - escolha do atraso de entrada do Rp');
print('../figuras/q22_atraso.png', '-dpng', '-r110');
