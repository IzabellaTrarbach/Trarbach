% q22.m - ITEM 2.2: simulacao do Rp x Rp medido no experimento (Q22.csv), um grafico sobre o outro.
% O Rp (37,5 kohm, em paralelo com R4) foi ligado a mao; o instante exato nao e conhecido. Por isso a simulacao
% recebe um ATRASO NA ENTRADA do Rp (atraso entre o t0 anotado e o efeito) e escolhe-se o atraso de menor erro.
clear; clc;
kp = 5.057;  ki = 0.05558;  kd = 56.21;  alfa = 0.36;     % PID 2GL do item 2.1
Rp = 37500;  t0 = 257;                                    % Rp medido [ohm] e instante anotado [s]
d = carrega_csv('../dados/Q22.csv');
t = (0:numel(d.VP)-1)';  ix = (1:20:20*numel(d.VP))';      % simulacao a cada 0,05 s -> 1 amostra por segundo

% ---------- 1) varre o atraso de entrada (0 a 30 s) e fica com o de menor erro no no 2 (VP1) ----------
atrasos = 0:2:30;  erro = zeros(size(atrasos));
c = struct('kp', kp, 'ki', ki, 'kd', kd, 'b', alfa, 'so0', d.SO(1), 'vp0', d.VP(1), 'no', 1, 'umin', 10, 'Rp', Rp);
for i = 1:numel(atrasos)
  c.tRp = t0 + atrasos(i);                                  % o Rp so entra depois do atraso
  [~, ~, ~, x] = simula_ideal('completa', d.SP, c);         % o PID controla o no 1; x = os 3 nos
  y2 = x(ix, 2);
  erro(i) = sqrt(mean((y2(t0-60:end) - d.VP1(t0-60:end)).^2));
end
[~, k] = min(erro);  atraso = atrasos(k);
printf('Atraso de entrada do Rp: %d s (erro RMS de VP1 %.2f %%; sem atraso %.2f %%)\n', atraso, erro(k), erro(1));

% ---------- 2) simulacao final (com o atraso) ----------
c.tRp = t0 + atraso;
[~, y1, sc, x] = simula_ideal('completa', d.SP, c);
y1 = y1(ix);  sc = sc(ix);  y2 = x(ix, 2);
printf('Erro RMS experimento x simulacao: VP (Vc1) %.2f %% | VP1 (Vc2) %.2f %% | SO (medianas 15 s) %.2f %%\n', ...
       sqrt(mean((y1 - d.VP).^2)), sqrt(mean((y2 - d.VP1).^2)), sqrt(mean((movmedian(sc,15) - movmedian(d.SO,15)).^2)));
printf('VP1 antes -> depois do Rp: experimento %.2f -> %.2f | simulacao %.2f -> %.2f\n', ...
       median(d.VP1(t0-50:t0)), median(d.VP1(end-60:end)), median(y2(t0-50:t0)), median(y2(end-60:end)));
printf('SO antes -> depois do Rp: experimento %.1f -> %.1f | simulacao %.1f -> %.1f\n', ...
       median(d.SO(t0-50:t0)), median(d.SO(end-60:end)), median(sc(t0-50:t0)), median(sc(end-60:end)));

% ---------- 3) grafico: simulacao sobre o experimento ----------
figure('visible', 'off', 'Position', [50 50 1100 800]);
subplot(2, 2, 1); plot(t, d.VP, 'b', t, y1, 'r--'); grid on; ylabel('VP = Vc1 [%]'); title('VP (no 1)');
subplot(2, 2, 2); plot(t, d.VP1, 'b', t, y2, 'r--'); grid on; ylabel('VP1 = Vc2 [%]'); title('no 2 (onde o Rp aparece)');
subplot(2, 2, 3); plot(t, d.SO, 'Color', [.62 .79 .88]); hold on; plot(t, movmedian(d.SO, 15), 'b', t, movmedian(sc, 15), 'r--'); grid on;
ylabel('SO [%]'); xlabel('t [s]'); title('Sinal de controle (mediana de 15 s)');
subplot(2, 2, 4); plot(atrasos, erro, 'k-o'); grid on; xlabel('atraso de entrada do Rp [s]'); ylabel('erro RMS de VP1 [%]'); title('Escolha do atraso');
subplot(2, 2, 1); legend('experimento', 'simulacao', 'Location', 'southeast');
if ~exist('../figuras', 'dir'), mkdir('../figuras'); end
print('../figuras/q22_experimento.png', '-dpng', '-r110'); close;
