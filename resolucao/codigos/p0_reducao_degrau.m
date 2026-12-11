% p0_reducao_degrau.m - REDUCAO A GANHO, CONSTANTE DE TEMPO E ATRASO A PARTIR DO TESTE AO DEGRAU.
% Teste: Vin (SO) foi de 70 % para 50 % em t = 576,5 s (DeltaU = -20 %). Curva tipo C: Vc1.  Curva tipo S: Vc2 e Vc3.
% Dados medidos no ScadaBR (medias dos patamares e instantes em que a resposta normalizada passa por 28,3; 35,3; 63,2 e 85,3 %).
clear; clc;
dU  = -20;                                  % degrau da entrada [%]
yi  = [60.774 41.104 27.454];               % Vc1, Vc2, Vc3 antes do degrau (SO = 70 %)
yf  = [43.431 29.382 19.618];               % Vc1, Vc2, Vc3 depois do degrau (SO = 50 %)
t28 = [ 7.16 32.34  51.93];  t35 = [ 9.31  39.12  60.55];   % instantes [s] desde o degrau
t63 = [23.31 78.26 103.95];  t85 = [58.39 146.80 173.70];
nome = {'Vc1', 'Vc2', 'Vc3'};
K = (yf - yi) / dU;                         % ganho K = (yf - yi)/DeltaU
printf('Ganhos: K1 = %.4f  K2 = %.4f  K3 = %.4f   (teoricos 0,8692  0,5910  0,3971)\n', K);
for j = 1:3
  printf('\n--- %s/Vin ---\n', nome{j});
  % Curva tipo C: sem atraso, tau = t63,2
  tauC = t63(j);
  % Smith (curva tipo S): tau = 1,5 (t63,2 - t28,3)   e   t0 = t63,2 - tau
  tauS = 1.5 * (t63(j) - t28(j));  t0S = t63(j) - tauS;
  % Sundaresan-Krishnaswamy: tau = 0,67 (t85,3 - t35,3)  e  t0 = 1,3 t35,3 - 0,29 t85,3
  tauK = 0.67 * (t85(j) - t35(j));  t0K = 1.3 * t35(j) - 0.29 * t85(j);
  printf('  tipo C   : tau = %.2f s   t0 = 0\n', tauC);
  printf('  Smith    : tau = 1,5 (%.2f - %.2f) = %.2f s   t0 = %.2f - %.2f = %.2f s\n', t63(j), t28(j), tauS, t63(j), tauS, t0S);
  printf('  Sundares.: tau = %.2f s   t0 = %.2f s\n', tauK, t0K);
end
% ---- resultado adotado ----
% Vc1: curva tipo C (Smith daria atraso negativo)   Vc2, Vc3: curva tipo S (Smith)
red.K   = K;
red.tau = [t63(1), 1.5*(t63(2)-t28(2)), 1.5*(t63(3)-t28(3))];
red.t0  = [0,      t63(2)-red.tau(2),   t63(3)-red.tau(3)];
printf('\nFTs reduzidas adotadas:\n');
for j = 1:3, printf('  %s/Vin = %.4f exp(-%.2f s) / (%.2f s + 1)\n', nome{j}, red.K(j), red.t0(j), red.tau(j)); end
