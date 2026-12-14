% p0_bode_margens.m - COMPARACAO ENTRE AS FTs COMPLETAS E AS REDUZIDAS (FOPDT): Bode, margens e respostas ao degrau.
clear; clc;
% ---- FTs completas (resultado de p0_modelo_completo.m) ----
D  = [11416.68 1978.65 95.0708 1];
Nc = {0.86920 * [630.443 64.7785 1], 0.59096 * [20.9224 1], 0.39715};
% ---- FTs reduzidas: K, tau e t0 gravados por p0_reducao_degrau.m em reduzidas.txt ----
R = load('reduzidas.txt');  Kr = R(1, :);  taur = R(2, :);  t0r = R(3, :);
nome = {'Vc1/Vin', 'Vc2/Vin', 'Vc3/Vin'};
w = logspace(-3, 0.5, 40000);  s = 1i * w;
Gc = zeros(3, numel(w));  Gr = Gc;
for j = 1:3
  Gc(j, :) = polyval(Nc{j}, s) ./ polyval(D, s);                  % FT completa em s = jw
  Gr(j, :) = Kr(j) * exp(-t0r(j) * s) ./ (taur(j) * s + 1);       % FT reduzida em s = jw
end
% ---- 1) Bode ----
if ~exist('../figuras', 'dir'), mkdir('../figuras'); end
cor = {'b', 'r', 'k'};                                   % uma cor por tensao: Vc1 azul, Vc2 vermelho, Vc3 preto
figure('Position', [50 50 900 450]);                     % modulo
for j = 1:3
  semilogx(w, 20*log10(abs(Gc(j,:))), cor{j}, w, 20*log10(abs(Gr(j,:))), [cor{j} '--'], 'linewidth', 1.2); hold on;
end
grid on; xlabel('w (rad/s)'); ylabel('modulo (dB)'); title('Bode - modulo (completa: cheio, reduzida: tracejado)');
legend('Vc1 completa', 'Vc1 reduzida', 'Vc2 completa', 'Vc2 reduzida', 'Vc3 completa', 'Vc3 reduzida', 'location', 'southwest');
print('../figuras/bode_modulo.png', '-dpng', '-r110');
figure('Position', [50 50 900 450]);                     % fase
for j = 1:3
  semilogx(w, unwrap(angle(Gc(j,:)))*180/pi, cor{j}, w, unwrap(angle(Gr(j,:)))*180/pi, [cor{j} '--'], 'linewidth', 1.2); hold on;
end
semilogx([w(1) w(end)], [-180 -180], 'g:', 'linewidth', 1.2);
ylim([-540 10]); grid on; xlabel('w (rad/s)'); ylabel('fase (graus)'); title('Bode - fase (completa: cheio, reduzida: tracejado)');
legend('Vc1 completa', 'Vc1 reduzida', 'Vc2 completa', 'Vc2 reduzida', 'Vc3 completa', 'Vc3 reduzida', '-180 graus', 'location', 'southwest');
print('../figuras/bode_fase.png', '-dpng', '-r110');
% ---- 2) Margens: K < 1, entao a planta sozinha nunca corta 0 dB. Fecho a malha com ganho Kc e comparo ----
printf('Ganho critico Kcu (fase = -180 graus) e margem de fase com controle proporcional Kc\n');
for j = 1:3
  for m = 1:2
    if m == 1, G = Gc(j, :); rot = 'completa'; else, G = Gr(j, :); rot = 'reduzida'; end
    ph = unwrap(angle(G)) * 180/pi;
    i = find(ph < -180, 1);
    if isempty(i), Kcu = Inf; w180 = NaN; else, Kcu = 1 / abs(G(i)); w180 = w(i); end
    printf('%s %-8s: Kcu = %6.2f (w180 = %.4f rad/s)', nome{j}, rot, Kcu, w180);
    for Kc = [3 5 10]
      k = find(Kc * abs(G) < 1, 1);                                % cruzamento de ganho
      if isempty(k), printf('  PM(Kc=%d) = ---', Kc); else, printf('  PM(Kc=%d) = %.1f', Kc, 180 + ph(k)); end
    end
    printf('\n');
  end
end
% ---- 3) Respostas ao degrau unitario: completa (espaco de estados) x reduzida ----
[A, B] = planta_rc(0);  Ts = 0.1;  t = 0:Ts:400;  Phi = expm(A*Ts);  Gam = (A \ (Phi - eye(3))) * B;
x = zeros(3, numel(t));
for k = 1:numel(t)-1, x(:, k+1) = Phi * x(:, k) + Gam; end
% pontos experimentais do teste ao degrau (resposta normalizada passando por 28,3 / 35,3 / 63,2 / 85,3 %)
tex = [7.16 9.31 23.31 58.39; 32.34 39.12 78.26 146.80; 51.93 60.55 103.95 173.70];  yex = [0.283 0.353 0.632 0.853];
figure('Position', [50 50 900 450]);
for j = 1:3
  yc = x(j, :) / x(j, end);                                          % completa, normalizada
  yr = (t >= t0r(j)) .* (1 - exp(-(t - t0r(j)) / taur(j)));          % reduzida, normalizada
  plot(t, yc, cor{j}, t, yr, [cor{j} '--'], tex(j, :), yex, [cor{j} 'o'], 'linewidth', 1.2); hold on;
  printf('%s: erro RMS entre as respostas = %.2f %% do degrau, erro maximo %.2f %%\n', nome{j}, 100*sqrt(mean((yc-yr).^2)), 100*max(abs(yc-yr)));
end
grid on; xlabel('t (s)'); ylabel('resposta normalizada'); title('Resposta ao degrau (completa: cheio, reduzida: tracejado, pontos: experimento)');
legend('Vc1 completa', 'Vc1 reduzida', 'Vc1 pontos', 'Vc2 completa', 'Vc2 reduzida', 'Vc2 pontos', 'Vc3 completa', 'Vc3 reduzida', 'Vc3 pontos', 'location', 'southeast');
print('../figuras/degrau_ft.png', '-dpng', '-r110');
% ---- 4) Ganho critico exato da FT completa de Vc3 pelo criterio de Routh ----
% a3 s^3 + a2 s^2 + a1 s + (1 + Kc K3): a linha s^1 se anula quando a2*a1 = a3*(1 + Kcu*K3)
Kcu = (D(2)*D(3)/D(1) - 1) / 0.39715;  wu = sqrt(D(3)/D(1));
printf('\nRouth, Vc3 completa: Kcu = %.2f   wu = %.5f rad/s   Tu = %.2f s\n', Kcu, wu, 2*pi/wu);
