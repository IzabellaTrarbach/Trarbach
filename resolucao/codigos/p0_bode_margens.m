% p0_bode_margens.m - COMPARACAO ENTRE AS FTs COMPLETAS E AS REDUZIDAS (FOPDT): Bode, margens e respostas ao degrau.
clear; clc;
% ---- FTs completas (resultado de p0_modelo_completo.m) ----
D  = [11416.68 1978.65 95.0708 1];
Nc = {0.86920 * [630.443 64.7785 1], 0.59096 * [20.9224 1], 0.39715};
% ---- FTs reduzidas (resultado de p0_reducao_degrau.m): K, tau, t0 ----
Kr = [0.8672 0.5861 0.3918];  taur = [23.31 68.88 78.03];  t0r = [0 9.38 25.92];
nome = {'Vc1/Vin', 'Vc2/Vin', 'Vc3/Vin'};
w = logspace(-3, 0.5, 40000);  s = 1i * w;
Gc = zeros(3, numel(w));  Gr = Gc;
for j = 1:3
  Gc(j, :) = polyval(Nc{j}, s) ./ polyval(D, s);                  % FT completa em s = jw
  Gr(j, :) = Kr(j) * exp(-t0r(j) * s) ./ (taur(j) * s + 1);       % FT reduzida em s = jw
end
% ---- 1) Bode ----
figure('visible', 'off', 'Position', [50 50 1100 520]);
for j = 1:3
  subplot(2, 3, j);  semilogx(w, 20*log10(abs(Gc(j,:))), 'k', w, 20*log10(abs(Gr(j,:))), 'r--');  grid on;  title(nome{j});
  if j == 1, ylabel('modulo [dB]'); end
  subplot(2, 3, 3 + j);  semilogx(w, unwrap(angle(Gc(j,:)))*180/pi, 'k', w, unwrap(angle(Gr(j,:)))*180/pi, 'r--');  grid on;
  hold on;  semilogx([w(1) w(end)], [-180 -180], 'b:');  ylim([-540 10]);  xlabel('w [rad/s]');
  if j == 1, ylabel('fase [graus]'); legend('completa', 'reduzida', 'Location', 'southwest'); end
end
if ~exist('../relatorio/figuras', 'dir'), mkdir('../relatorio/figuras'); end
print('../relatorio/figuras/bode.png', '-dpng', '-r110');  close;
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
figure('visible', 'off', 'Position', [50 50 1100 340]);
for j = 1:3
  yc = x(j, :) / x(j, end);                                          % completa, normalizada
  yr = (t >= t0r(j)) .* (1 - exp(-(t - t0r(j)) / taur(j)));          % reduzida, normalizada
  subplot(1, 3, j);  plot(t, yc, 'k', t, yr, 'r--', tex(j, :), yex, 'bo');  grid on;  title(nome{j});  xlabel('t [s]');
  if j == 1, legend('completa', 'reduzida', 'pontos do ensaio', 'Location', 'southeast'); end
  printf('%s: erro RMS entre as respostas = %.2f %% do degrau, erro maximo %.2f %%\n', nome{j}, 100*sqrt(mean((yc-yr).^2)), 100*max(abs(yc-yr)));
end
print('../relatorio/figuras/degrau_ft.png', '-dpng', '-r110');  close;
% ---- 4) Ganho critico exato da FT completa de Vc3 pelo criterio de Routh ----
% a3 s^3 + a2 s^2 + a1 s + (1 + Kc K3): a linha s^1 se anula quando a2*a1 = a3*(1 + Kcu*K3)
Kcu = (D(2)*D(3)/D(1) - 1) / 0.39715;  wu = sqrt(D(3)/D(1));
printf('\nRouth, Vc3 completa: Kcu = %.2f   wu = %.5f rad/s   Tu = %.2f s\n', Kcu, wu, 2*pi/wu);
