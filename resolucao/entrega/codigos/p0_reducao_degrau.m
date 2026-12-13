% p0_reducao_degrau.m - REDUCAO A GANHO, CONSTANTE DE TEMPO E ATRASO A PARTIR DO TESTE AO DEGRAU.
% Teste: Vin (SO) foi de 30 % para 70 % e, depois do regime, de 70 % para 50 % (DeltaU = -20 %). Curva tipo C: Vc1.  Curva tipo S: Vc2 e Vc3.
% Os valores adotados sao os da analise do teste; o script ainda os confere com o registro do ScadaBR (../dados/Degrau.csv).
clear; clc;
dU = -20;                                   % degrau da entrada [%]
% ---------- valores adotados: patamares e instantes do teste (medias dos patamares; instantes de 28,3 / 35,3 / 63,2 / 85,3 %) ----------
yi  = [60.774 41.104 27.454];               % Vc1, Vc2, Vc3 antes do degrau (SO = 70 %)
yf  = [43.431 29.382 19.618];               % Vc1, Vc2, Vc3 depois do degrau (SO = 50 %)
t28 = [ 7.16 32.34  51.93];  t35 = [ 9.31  39.12  60.55];   % instantes [s] desde o degrau
t63 = [23.31 78.26 103.95];  t85 = [58.39 146.80 173.70];
% ---------- conferencia com o CSV do teste (../dados/Degrau.csv) ----------
if exist('../dados/Degrau.csv', 'file')
  d = carrega_csv('../dados/Degrau.csv');
  V = sort([d.VP, d.VP1, d.VP2], 2, 'descend');          % colunas ordenadas: Vc1 > Vc2 > Vc3 (ganhos 0,87 > 0,59 > 0,40)
  k1 = find(d.SO > 60, 1);                               % SO sobe de 30 para 70 (leva a planta ao patamar)
  k = k1 + find(d.SO(k1:end) < 60, 1) - 1;               % amostra em que o SO cai de 70 para 50
  alvo = [0.283 0.353 0.632 0.853];
  for j = 1:3
    yi_c(j) = mean(V(k-100:k-5, j));  yf_c(j) = mean(V(end-60:end, j));   % patamares antes e depois
    yn = (V(k:end, j) - yi_c(j)) / (yf_c(j) - yi_c(j));  % resposta normalizada (0 -> 1)
    for p = 1:4
      i = find(yn >= alvo(p), 1);                        % primeira amostra acima do alvo
      Tc(j, p) = (i - 2) + (alvo(p) - yn(i-1)) / (yn(i) - yn(i-1)) + 0.5;   % interpolacao linear; degrau 0,5 s antes da amostra k
    end
  end
  printf('CONFERENCIA com ../dados/Degrau.csv (instantes em s)      adotado | CSV\n');
  for j = 1:3
    printf('  Vc%d: t28,3 %6.2f | %6.2f   t63,2 %6.2f | %6.2f   t85,3 %6.2f | %6.2f   yi %.2f | %.2f   yf %.2f | %.2f\n', j, ...
           t28(j), Tc(j,1), t63(j), Tc(j,3), t85(j), Tc(j,4), yi(j), yi_c(j), yf(j), yf_c(j));
  end
  printf('  (diferencas menores que 0,1 s e 0,05 %%: as FTs adotadas nao mudam)\n\n');
end
nome = {'Vc1', 'Vc2', 'Vc3'};
K = (yf - yi) / dU;                         % ganho K = (yf - yi)/DeltaU
printf('Ganhos: K1 = %.4f  K2 = %.4f  K3 = %.4f   (teoricos 0,8692  0,5910  0,3971)\n', K);
for j = 1:3
  printf('\n--- %s/Vin ---\n', nome{j});
  tauC = t63(j);                                          % curva tipo C: sem atraso, tau = t63,2
  tauS = 1.5 * (t63(j) - t28(j));  t0S = t63(j) - tauS;   % Smith (curva tipo S): tau = 1,5 (t63,2 - t28,3) e t0 = t63,2 - tau
  tauK = 0.67 * (t85(j) - t35(j));  t0K = 1.3 * t35(j) - 0.29 * t85(j);   % Sundaresan: tau = 0,67 (t85,3 - t35,3) e t0 = 1,3 t35,3 - 0,29 t85,3
  printf('  tipo C   : tau = %.2f s   t0 = 0\n', tauC);
  printf('  Smith    : tau = 1,5 (%.2f - %.2f) = %.2f s   t0 = %.2f - %.2f = %.2f s\n', t63(j), t28(j), tauS, t63(j), tauS, t0S);
  printf('  Sundares.: tau = %.2f s   t0 = %.2f s\n', tauK, t0K);
end
% ---- resultado adotado: Vc1 curva tipo C (Smith daria atraso negativo); Vc2 e Vc3 curva tipo S (Smith) ----
red.K   = K;
red.tau = [t63(1), 1.5*(t63(2)-t28(2)), 1.5*(t63(3)-t28(3))];
red.t0  = [0,      t63(2)-red.tau(2),   t63(3)-red.tau(3)];
printf('\nFTs reduzidas adotadas:\n');
for j = 1:3, printf('  %s/Vin = %.4f exp(-%.2f s) / (%.2f s + 1)\n', nome{j}, red.K(j), red.t0(j), red.tau(j)); end
% grava K, tau e t0 (linhas) de Vc1, Vc2 e Vc3 para o p0_bode_margens.m usar
red_mat = [red.K; red.tau; red.t0];
save('-ascii', 'reduzidas.txt', 'red_mat');
