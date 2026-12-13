% simula_ideal.m - SIMULACAO DA MALHA FECHADA PELO PROJETO (sem ruido, sem PLC).
% Usada nas secoes de "simulacao" de cada item (planta FOPDT ou planta completa).
%   planta : 'fopdt' (K, tau, t0 do teste ao degrau) ou 'completa' (circuito RC de 3a ordem, saida Vc3)
%   SP     : setpoint, 1 valor por segundo (a malha comeca em regime com VP = SP(1))
%   c      : struct com kp, ki, kd e opcionais  mu (filtro da derivada, 0.1)  b (peso do SP no P, 1 = PI_D, 0 = I_PD)
%            sat (true: limita o SC em 0-100 %)   Rp (ohm, so planta completa, ligado em tRp)
% A derivada age so na VP e tem filtro Kd s/(mu*Td*s+1), com Td = kd/kp.
function [t, vp, sc] = simula_ideal(planta, SP, c)
  if ~isfield(c, 'mu'),  c.mu = 0.1;   end
  if ~isfield(c, 'b'),   c.b = 1;      end
  if ~isfield(c, 'sat'), c.sat = true; end
  if ~isfield(c, 'Rp'),  c.Rp = 0;     end
  if ~isfield(c, 'tRp'), c.tRp = 0;    end
  Ts = 0.05;  n = floor(numel(SP) / Ts);  t = (0:n-1)' * Ts;
  Tf = c.mu * c.kd / c.kp;                          % constante do filtro da derivada
  if strcmp(planta, 'fopdt')
    K = 0.3918;  tau = 78.03;  t0 = 25.92;          % reducao de Smith do teste ao degrau
    atraso = round(t0 / Ts);  fila = zeros(atraso + 1, 1);
    x = 0;  y = SP(1);  u0 = SP(1) / K;  fila(:) = u0;  y_ = y;
  else
    [A, B] = planta_rc(0);  Phi = expm(A * Ts);  Gam = (A \ (Phi - eye(3))) * B;
    if c.Rp > 0, A2 = planta_rc(1 / c.Rp);  Phi2 = expm(A2 * Ts);  Gam2 = (A2 \ (Phi2 - eye(3))) * B;  end
    K = 0.3971;  u0 = SP(1) / K;  x = (-A \ B) * u0;
  end
  I = u0 + c.kp * (1 - c.b) * SP(1);                % integral inicial (sem salto no SC)
  xf = SP(1);  vp = zeros(n, 1);  sc = zeros(n, 1);
  for k = 1:n
    sp = SP(min(floor(t(k)) + 1, numel(SP)));
    if strcmp(planta, 'fopdt'), y = y_; else, y = x(3); end
    xf = xf + (1 - exp(-Ts / Tf)) * (y - xf);       % passa-baixa da VP
    d = c.kd * (y - xf) / Tf;                       % derivada filtrada
    e = sp - y;
    u = c.kp * (c.b * sp - y) + I - d;
    uc = u;  if c.sat, uc = min(max(u, 0), 100); end
    if ~(c.sat && ((u > 100 && e > 0) || (u < 0 && e < 0))), I = I + c.ki * e * Ts; end   % anti-windup
    vp(k) = y;  sc(k) = uc;
    if strcmp(planta, 'fopdt')
      fila = [fila(2:end); uc];  y_ = y_ + (1 - exp(-Ts / tau)) * (K * fila(1) - y_);
    else
      if c.Rp > 0 && t(k) >= c.tRp, Phi = Phi2;  Gam = Gam2; end
      x = Phi * x + Gam * uc;
    end
  end
end
