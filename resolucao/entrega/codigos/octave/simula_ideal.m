% simula_ideal.m - SIMULADOR IDEAL DA MALHA FECHADA (sem ruido do AD) - igual ao simexp.py.
% A cada passo de 0,05 s: le a VP, calcula o PID, limita o sinal de controle e avanca o circuito.
%   SP  : setpoint, 1 valor por segundo, a partir do instante em que a malha FECHA
%   so0 : SO manual imediatamente antes de fechar    vp0 : VP nesse instante
%   p   : struct com Kp, Ti, Td (opcionais: mu=0.1, modo='PI_D' ou 'I_PD', sat=true, aw='clamp' ou 'none',
%         umax=99.940875, x0=[Vc1;Vc2;Vc3-off] estado inicial medido, pre=SO medido antes de fechar a malha)
% Retorna t, VP (do circuito) e SC (sinal de controle aplicado).
function [t, VP, SC] = simula_ideal(SP, so0, vp0, p)
  if ~isfield(p, 'mu'),   p.mu = 0.1;      end
  if ~isfield(p, 'modo'), p.modo = 'PI_D'; end
  if ~isfield(p, 'sat'),  p.sat = true;    end
  if ~isfield(p, 'aw'),   p.aw = 'clamp';  end
  if ~isfield(p, 'umax'), p.umax = 99.940875; end
  if ~isfield(p, 'x0'),   p.x0 = [];          end
  if ~isfield(p, 'pre'),  p.pre = [];         end
  if ~isfield(p, 'no'),   p.no = 3;           end   % no medido como VP: 1 = Vc1, 2 = Vc2, 3 = Vc3
  if ~isfield(p, 'off'),  p.off = -0.262;     end   % offset da reta VP = K*SO + off
  off = p.off;                            % offset: VP = K*SO + off
  umin = 9.99485;  umax = p.umax;         % limites do SO observados (LIMIT 10..100)
  dt = 0.05;
  Ki = p.Kp / p.Ti;  Kd = p.Kp * p.Td;    % ganhos paralelos
  Tf = p.mu * p.Td;                       % filtro da derivada
  [A, B] = planta_rc(0);
  Phi = expm(A * dt);                     % circuito discretizado: x[k+1] = Phi x[k] + Gam u[k]
  Gam = (A \ (Phi - eye(3))) * B;
  x = (-A \ B) * so0;                     % regime permanente para so0 ...
  x = x * (vp0 - off) / x(p.no);             % ... ajustado para VP(0) = vp0
  if ~isempty(p.x0), x = p.x0(:); end     % estado inicial medido (opcional)
  I = so0;                                % parte integral inicial (bias): comeca sem "pulo"
  if ~isempty(p.pre), I = p.pre(end); end % se houve trecho manual, a integral comeca no ultimo SO manual
  if strcmp(p.modo, 'I_PD'), I = I + p.Kp * vp0; end
  npre = numel(p.pre);
  xf = vp0;                               % VP filtrada
  n = floor(numel(SP) / dt);
  VP = zeros(n, 1);  SC = zeros(n, 1);  t = (0:n-1)' * dt;
  for k = 1:n
    sp = SP(min(floor(t(k)) + 1, numel(SP)));      % SP vigente
    y = x(p.no) + off;                                % VP
    if t(k) < npre                                 % trecho manual: aplica o SO medido, sem controlar
      VP(k) = y;  SC(k) = p.pre(floor(t(k)) + 1);  xf = y;
      x = Phi * x + Gam * SC(k);  continue
    end
    xf = xf + (1 - exp(-dt / Tf)) * (y - xf);      % passa-baixa da VP
    der = Kd * (y - xf) / Tf;                      % derivada filtrada
    e = sp - y;                                    % erro
    if strcmp(p.modo, 'PI_D'), u = p.Kp * e + I - der;
    else,                      u = I - p.Kp * y - der; end   % I_PD: P e D so na VP
    uc = u;  if p.sat, uc = min(max(u, umin), umax); end     % saturacao
    if strcmp(p.aw, 'clamp')                       % anti-windup: nao integra saturado empurrando mais
      if ~((u > umax && e > 0) || (u < umin && e < 0)), I = I + Ki * e * dt; end
    else
      I = I + Ki * e * dt;
    end
    VP(k) = y;  SC(k) = uc;
    x = Phi * x + Gam * uc;                        % circuito avanca um passo
  end
end
