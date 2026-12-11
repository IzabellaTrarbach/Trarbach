% confronto_q13.m - ITEM 1.3 (Q13a e Q13b): ANTI RESET WINDUP - ENSAIO x SIMULACAO (com e sem anti-windup).
% Q13a: SP sobe para 55 % (inalcancavel, SC satura em 100 %) e depois cai para 20 %.
% Q13b: igual, mas partindo de um transitorio; usa os estados medidos e o SO manual como ponto de partida.
P = struct('kp', 3.523, 'ti', 90.99, 'td', 11.114, 'deriv', '4pt');
% ---- Q13a ----
for aw = {'none', 'clamp'}
  c = P;  c.nome = ['Q13a_' aw{1}];  c.arquivo = '../../dados/Q13a.csv';
  c.ini = 820;  c.so0 = 20;  c.aw = aw{1};
  confronta(c);
end
% ---- Q13b ----
d = carrega_csv('../../dados/Q13b.csv');
for aw = {'none', 'clamp'}
  c = P;  c.nome = ['Q13b_' aw{1}];  c.arquivo = '../../dados/Q13b.csv';
  c.ini = 15;  c.so0 = 20;  c.aw = aw{1};
  c.x0 = [d.VP2(15); d.VP1(15); d.VP(15) + 0.262];   % estado do circuito medido no inicio
  c.pre = d.SO(15:38);                                % SO manual aplicado ate fechar a malha
  c.umax = 96.5;                                      % teto do SO observado neste ensaio
  confronta(c);
end
% ---- numeros do ensaio: quanto tempo o SO demora a sair da saturacao apos a queda do SP ----
for nome = {'Q13a', 'Q13b'}
  d = carrega_csv(['../../dados/' nome{1} '.csv']);
  up = find(diff(d.SP) > 20, 1) + 1;  dn = find(-diff(d.SP) > 20, 1) + 1;   % SP sobe / SP cai
  som = movmedian(d.SO, 7);
  sat = find(som(dn:end) < 95, 1) - 1;                                       % SO sai de 100 %
  queda = find(d.VP(dn:end) < d.VP(dn) - 0.5, 1) - 1;                       % VP comeca a cair
  fprintf('%s: SP 55 em %d s, SP 20 em %d s | SO sai da saturacao %d s apos a queda | VP comeca a cair %d s apos\n', ...
          nome{1}, up, dn, sat, queda);
end
