% q22.m - ITEM 2.2: simulacao do Rp x Rp medido no experimento (Q22.csv), um grafico sobre o outro.
% O Rp (37,5 kohm, em paralelo com R4) foi ligado a mao; o instante exato nao e conhecido. Por isso a simulacao
% recebe um ATRASO NA ENTRADA do Rp (atraso entre o t0 anotado e o efeito) e escolhe-se o atraso de menor erro.
clear; clc; close all;
kp = 5.057;
ki = 0.05558;
kd = 56.21;
alfa = 0.36;   % PID 2GL do item 2.1
Rp = 37500;
t0 = 257;   % Rp medido [ohm] e instante anotado [s]
d = carrega_csv('../dados/Q22.csv');
t = (0:numel(d.VP)-1)';

%% 1) varre o atraso de entrada (0 a 30 s) e fica com o de menor erro no no 2 (VP1) ----------
atrasos = 0:2:30;
erro = zeros(size(atrasos));
c = struct('kp', kp, 'ki', ki, 'kd', kd, 'b', alfa, 'so0', d.SO(1), 'vp0', d.VP(1), 'no', 1, 'umin', 10, 'Rp', Rp);
for i = 1:numel(atrasos)
  c.tRp = t0 + atrasos(i);   % o Rp so entra depois do atraso
  [~, ~, ~, x] = simula_ideal(d.SP, c);   % o PID controla o no 1; x = os 3 nos
  y2 = x(1:20:end, 2);
  erro(i) = sqrt(mean((y2(t0-60:end) - d.VP1(t0-60:end)).^2));
end
[~, k] = min(erro);
atraso = atrasos(k);
fprintf('Atraso de entrada do Rp: %d s (erro RMS de VP1 %.2f %%; sem atraso %.2f %%)\n', atraso, erro(k), erro(1));

%% 2) simulacao final (com o atraso) ----------
c.tRp = t0 + atraso;
[~, y1, sc, x] = simula_ideal(d.SP, c);
y1 = y1(1:20:end);
sc = sc(1:20:end);
y2 = x(1:20:end, 2);
fprintf('Erro RMS experimento x simulacao: VP (Vc1) %.2f %% | VP1 (Vc2) %.2f %% | SO (medianas 15 s) %.2f %%\n', ...
       sqrt(mean((y1 - d.VP).^2)), sqrt(mean((y2 - d.VP1).^2)), sqrt(mean((movmedian(sc,15) - movmedian(d.SO,15)).^2)));
fprintf('VP1 antes -> depois do Rp: experimento %.2f -> %.2f | simulacao %.2f -> %.2f\n', ...
       median(d.VP1(t0-50:t0)), median(d.VP1(end-60:end)), median(y2(t0-50:t0)), median(y2(end-60:end)));
fprintf('SO antes -> depois do Rp: experimento %.1f -> %.1f | simulacao %.1f -> %.1f\n', ...
       median(d.SO(t0-50:t0)), median(d.SO(end-60:end)), median(sc(t0-50:t0)), median(sc(end-60:end)));

%% 3) GRAFICOS: simulacao sobre o experimento (cada figura e salva em ../figuras)
if ~exist('../figuras', 'dir'), mkdir('../figuras'); end

figure('Position', [50 50 900 450]);
plot(t, d.VP, 'b', t, y1, 'r--', 'linewidth', 1.2); grid on;
xlabel('t (s)'); ylabel('VP = Vc1 (%)'); title('Item 2.2 - VP (no 1): experimento x simulacao');
legend('experimento', 'simulacao', 'location', 'southeast');
print('../figuras/q22_vp.png', '-dpng', '-r110');

figure('Position', [50 50 900 450]);
plot(t, d.VP1, 'b', t, y2, 'r--', 'linewidth', 1.2); grid on;
xlabel('t (s)'); ylabel('VP1 = Vc2 (%)'); title('Item 2.2 - no 2 (onde o Rp aparece): experimento x simulacao');
legend('experimento', 'simulacao', 'location', 'northeast');
print('../figuras/q22_vp1.png', '-dpng', '-r110');

figure('Position', [50 50 900 450]);
plot(t, movmedian(d.SO, 15), 'b', t, movmedian(sc, 15), 'r--', 'linewidth', 1.2); grid on;
xlabel('t (s)'); ylabel('SO (%)'); title('Item 2.2 - sinal de controle (mediana de 15 s): experimento x simulacao');
legend('experimento', 'simulacao', 'location', 'southeast');
print('../figuras/q22_so.png', '-dpng', '-r110');

figure('Position', [50 50 900 450]);
plot(atrasos, erro, 'k-o', 'linewidth', 1.2); grid on;
xlabel('atraso de entrada do Rp (s)'); ylabel('erro RMS de VP1 (%)'); title('Item 2.2 - escolha do atraso de entrada do Rp');
print('../figuras/q22_atraso.png', '-dpng', '-r110');
