% q13.m - ITEM 1.3: PROBLEMA DO WINDUP DA INTEGRAL SEM ANTI RESET WINDUP (secao 5-3.4).
% SP vai para 55 % (inalcancavel: Vc3 maximo = 39,4 %), o SC satura em 100 %; depois o SP volta a 20 %.
% Q13a = sem anti-windup (STOP_INTGR desativado)   Q13b = com anti-windup (STOP_INTGR ativo)
clear; clc;
kp = 3.523;
ki = 0.03872;
kd = 39.16;   % sintonia de Dahlin do item 1.1
ini = [820 15];   % malha fechada em t = 820 s (Q13a) e t = 15 s (Q13b) no ScadaBR (SO manual ate aqui)
arq = {'Q13a', 'Q13b'};
aw = [false true];
rot = {'sem anti-windup', 'com anti-windup'};
for n = 1:2
  d = carrega_csv(['../dados/' arq{n} '.csv']);
  SO = d.SO(ini(n):end);
  SP = d.SP(ini(n):end);
  VP = d.VP(ini(n):end);
  % simulacao ideal, com ou sem anti-windup (aw)
  c.kp = kp;
  c.ki = ki;
  c.kd = kd;
  c.so0 = d.SO(max(ini(n)-1, 1));
  c.vp0 = VP(1);
  c.umin = 10;
  c.aw = aw(n);
  [~, vp, sc] = simula_ideal(SP, c);
  vp = vp(1:20:end);                                     % a simulacao tem um valor a cada 0,05 s; fica 1 valor por segundo
  sc = sc(1:20:end);
  t = (0:numel(SP)-1)';
  up = find(diff(SP) > 20, 1) + 1;
  dn = find(-diff(SP) > 20, 1) + 1;   % SP sobe a 55 / SP volta a 20
  printf('\n=== %s (%s): SP -> 55 %% em t = %d s, SP -> 20 %% em t = %d s ===\n', arq{n}, rot{n}, up-1, dn-1);
  % instantes medidos a partir da queda do SP
  somed = movmedian(SO, 7);
  somed_s = movmedian(sc, 7);
  for m = 1:2
    if m == 1, y = VP; s = somed; nome = 'EXPERIMENTO    '; else, y = vp; s = somed_s; nome = 'SIMULACAO '; end
    sai = find(s(dn:end) < 95, 1) - 1;   % SC sai da saturacao
    cai = find(y(dn:end) < y(dn) - 0.5, 1) - 1;   % VP comeca a cair
    dentro = find(abs(movmedian(y(dn:end), 9) - 20) > 1, 1, 'last');   % ultima vez fora de 20 +- 1
    printf('%s: SC sai da saturacao %3d s apos a queda do SP | VP cai 0,5 ponto %3d s apos | VP em 20 +- 1 apos %d s\n', nome, sai, cai, dentro);
  end
  printf('Erro da VP (simulacao x experimento): RMS %.2f %%  maximo %.2f %%\n', sqrt(mean((vp-VP).^2)), max(abs(vp-VP)));
  grafico_malha(t, SP, VP, vp, SO, sc, ['Item 1.3 - experimento ' arq{n} ' (' rot{n} ')'], ['q13_' lower(arq{n}(4)) '_experimento']);
  if n == 1                                                  % conta do windup com os dados do experimento sem anti-windup
    I = 20 + ki * sum(SP(up:dn-1) - VP(up:dn-1));   % integral acumulada ate a queda do SP
    e = 20 - VP(dn);
    P = kp * e;
    printf('Windup: I = 20 + Ki*soma(e) = %.0f pontos ; no instante da queda e = %.1f, Kp*e = %.0f\n', I, e, P);
    printf('Sai da saturacao quando I < 100 - Kp*e = %.0f -> precisa descer %.0f pontos a Ki*|e| = %.2f ponto/s -> %.0f s\n', ...
           100 - P, I - (100 - P), ki*abs(e), (I - (100 - P)) / (ki*abs(e)));
  end
end
