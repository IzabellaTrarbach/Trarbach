% simula_ideal.m - SIMULACAO IDEAL DA MALHA FECHADA COM O CIRCUITO COMPLETO (controlador continuo, sem ruido, sem AD).
% Usada no projeto e na comparacao com o experimento. O circuito e discretizado com expm, em passos de 0,05 s.
%   SP : setpoint, um valor por segundo
%   c  : struct com kp, ki, kd e, se quiser, os campos abaixo (entre colchetes, o valor padrao)
%        b [1]       peso do SP no P (1 = PI_D, 0 = I_PD; no PLC b = alfa)
%        umin [0]    limite inferior do SC (no PLC, 10)          aw [true]  congela a integral quando o SC satura
%        so0 [SP(1)/0,3971]  SC inicial, em manual [%]          vp0 [SP(1)]  VP inicial [%]
%        no [3]      no do circuito lido como VP (1 = Vc1, 2 = Vc2, 3 = Vc3)
%        Rp [0]      resistor em paralelo com R4 [ohm], ligado em tRp [s] (item 2.2)
% Saidas: t, vp e sc (um valor a cada 0,05 s) e xall (tensao dos tres capacitores em cada passo)
function [t, vp, sc, xall] = simula_ideal(SP, c)
  def = struct('b', 1, 'umin', 0, 'aw', true, 'so0', [], 'vp0', [], 'no', 3, 'Rp', 0, 'tRp', 0);
  campos = fieldnames(def);
  for i = 1:numel(campos)                              % completa os campos que nao foram informados
    if ~isfield(c, campos{i}), c.(campos{i}) = def.(campos{i}); end
  end
  Ts = 0.05;  n = floor(numel(SP) / Ts);  t = (0:n-1)' * Ts;
  Tf = max(0.1 * c.kd / c.kp, 1e-3);                   % filtro da derivada: Tf = 0,1 Td (kd = 0: sem derivada)
  if isempty(c.vp0), c.vp0 = SP(1); end
  if isempty(c.so0), c.so0 = SP(1) / 0.3971; end

  % ---------- circuito e estado inicial ----------
  [A, B] = planta_rc(0);  Phi = expm(A * Ts);  Gam = (A \ (Phi - eye(3))) * B;   % circuito em passos de Ts
  if c.Rp > 0
    A2 = planta_rc(1 / c.Rp);  Phi2 = expm(A2 * Ts);  Gam2 = (A2 \ (Phi2 - eye(3))) * B;   % circuito com o Rp ligado
  end
  x = (-A \ B) * c.so0;                                % regime permanente para o SC inicial
  x = x * c.vp0 / x(c.no);                             % ajusta para a VP inicial

  % ---------- laco de simulacao ----------
  I = c.so0;                                           % integral comeca no SC inicial (transferencia sem salto)
  xf = c.vp0;                                          % VP filtrada (para a derivada)
  vp = zeros(n, 1);  sc = zeros(n, 1);  xall = zeros(n, 3);
  for k = 1:n
    sp = SP(min(floor(t(k)) + 1, numel(SP)));
    ym = x(c.no);                                      % VP
    xf = xf + (1 - exp(-Ts / Tf)) * (ym - xf);
    d = c.kd * (ym - xf) / Tf;                         % derivada da VP (so age na VP)
    e = sp - ym;
    u = c.kp * e + I - d - c.kp * (1 - c.b) * (sp - SP(1));   % P + I - D, com o peso b no SP
    uc = min(max(u, c.umin), 100);                     % limites do SC
    saturado = (u > 100 && e > 0) || (u < c.umin && e < 0);
    if ~(c.aw && saturado), I = I + c.ki * e * Ts; end % integral (congelada se saturar e aw = true)
    vp(k) = ym;  sc(k) = uc;  xall(k, :) = x';
    if c.Rp > 0 && t(k) >= c.tRp, Phi = Phi2;  Gam = Gam2; end    % liga o Rp
    x = Phi * x + Gam * uc;                            % circuito avanca 0,05 s
  end
end
