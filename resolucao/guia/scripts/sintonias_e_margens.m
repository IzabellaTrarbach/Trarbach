% sintonias_e_margens.m - CALCULA AS SINTONIAS DA PROVA E AS MARGENS DE ESTABILIDADE (Octave/MATLAB).
% Mostra tambem como o filtro Tf_D do novo bloco DERIV_FILT afeta a margem de fase e o ruido no SO.
clear; clc;
% ---- modelo FOPDT de Vc3/Vin (reducao de Smith) ----
K = 0.3918;  tau = 78.03;  t0 = 25.92;
% ---- sintonias (ganhos paralelos: Kp, Ki = Kp/Ti, Kd = Kp*Td) ----
tc = 40;                                              % Dahlin: constante de tempo desejada
Kp_d = (2*tau + t0) / (2*K*(tc + t0));  Ti_d = tau + t0/2;  Td_d = tau*t0/(2*tau + t0);
fprintf('Dahlin tc=40: Kp %.3f  Ti %.2f  Td %.2f  Ki %.5f  Kd %.2f\n', Kp_d, Ti_d, Td_d, Kp_d/Ti_d, Kp_d*Td_d);
Kcu = 38.97;  Tu = 68.85;                             % ganho e periodo criticos (Routh)
fprintf('Z-N 1/4  : Kp %.2f  Ti %.2f  Td %.3f\n', 0.735*Kcu, 0.625*Tu, 0.1*Tu);
S = struct('nome', {'Dahlin', 'IAE', 'ZN'}, 'kp', {3.523, 7.222, 28.65}, ...
           'ki', {0.03872, 0.06449, 0.6659}, 'kd', {39.16, 71.63, 197.3});
% ---- margens com o filtro s/(Tf s+1)^2 ----
w = logspace(-3, 1, 40000);  s = 1i * w;
G = K * exp(-t0 * s) ./ (tau * s + 1);               % planta FOPDT
LSB = 0.0976;                                        % 1 degrau do AD [%]
for i = 1:numel(S)
  fprintf('\n%s\n', S(i).nome);
  if strcmp(S(i).nome, 'ZN'), disp('  (com o FOPDT puro o Z-N nao fecha estavel: margem de ganho < 1; a FT completa de 3a ordem e estavel - ver Python)'); end
  for tf = [0.25 0.5 1 1.5 2 3]
    Cc = S(i).kp + S(i).ki ./ s + S(i).kd * s ./ (tf * s + 1).^2;    % PID com DERIV_FILT
    L = Cc .* G;  m = abs(L);  ph = unwrap(angle(L));
    j = find(m < 1, 1);   pm = 180 + ph(j) * 180/pi;                  % margem de fase
    q = find(ph < -pi, 1); gm = 1 / m(q);                              % margem de ganho
    pico = S(i).kd * LSB * 0.368 / tf;                                 % salto no SC por 1 LSB da VP
    fprintf('  Tf=%.2f: margem de fase %.1f graus | margem de ganho %.2f | pico no SC por 1 LSB %.2f pontos\n', tf, pm, gm, pico);
  end
end
