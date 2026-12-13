% simula_plc.m - SIMULADOR "FIEL AO PLC" - repete o que o programa do OpenPLC faz a cada scan de 20 ms.
% Inclui: AD de 10 bits com ruido, derivada de 4 pontos SEM filtro (bloco DERIVATIVE) ou o novo bloco
% DERIV_FILT, STOP_INTGR (anti-windup), bias SO, LIMIT(10,u,100), zona morta 0,09 e FF2GL (alfa).
%   SP: setpoint 1 valor por segundo.  so0: SO manual (bias).  vp0: VP em regime.
%   p : struct com kp, ki, kd (ganhos paralelos: ki = Kp/Ti, kd = Kp*Td).  Opcionais:
%       alfa=1 (1 = PI_D, 0 = I_PD)   sigma=0.15 (ruido do AD em degraus)   stop_aw=true
%       deriv='4pt' ou 'filt2'   tf=1.0 (so p/ filt2)   d_init_auto=false   seed=1
%       Rp=0 (ohm; >0 liga o disturbio do item 2.2)   tRp=0 (segundo em que o Rp e ligado)
%       no=3 (no medido como VP: 1 = Vc1, 2 = Vc2, 3 = Vc3)   off=-0.262 (offset da reta VP = K*SO + off)
% Retorna t, SC, VP lida pelo AD, VP real e xall (os 3 nos Vc1..Vc3 a cada scan, sem o offset).
function [t, sc, vpa, vpr, xall] = simula_plc(SP, so0, vp0, p)
  def = struct('alfa', 1.0, 'sigma', 0.15, 'stop_aw', true, 'deriv', '4pt', 'tf', 1.0, ...
               'd_init_auto', false, 'seed', 1, 'Rp', 0, 'tRp', 0, 'no', 3, 'off', -0.262);
  campos = fieldnames(def);
  for i = 1:numel(campos), if ~isfield(p, campos{i}), p.(campos{i}) = def.(campos{i}); end, end
  randn('state', p.seed);
  Ts = 0.02;  LSB = 100 / 1024;  OFF = p.off;  umin = 10;  umax = 100;  dead = 0.09;
  [A, B] = planta_rc(0);
  Phi = expm(A * Ts);  Gam = (A \ (Phi - eye(3))) * B;       % circuito em passos de 20 ms
  if p.Rp > 0                                                % circuito com o Rp ligado (item 2.2)
    A2 = planta_rc(1 / p.Rp);  Phi2 = expm(A2 * Ts);  Gam2 = (A2 \ (Phi2 - eye(3))) * B;
  end
  x = (-A \ B) * so0;  x = x * (vp0 - OFF) / x(p.no);           % estado inicial
  n = floor(numel(SP) / Ts);
  I = 0;                                  % integral (o bias so0 entra na soma final)
  X1 = -p.kd * vp0;  X2 = X1;  X3 = X1;   % memoria do DERIVATIVE (4 pontos)
  if ~p.d_init_auto, X1 = 0; X2 = 0; X3 = 0; end   % original: derivada zerada em manual
  xf = -p.kd * vp0;  xf_ant = xf;  xout = 0;       % estados do DERIV_FILT
  stop = false;  ff = 0;  sp_ant = SP(1);
  sc = zeros(n, 1);  vpa = zeros(n, 1);  vpr = zeros(n, 1);  xall = zeros(n, 3);
  for k = 1:n
    spk = SP(min(floor((k - 1) * Ts) + 1, numel(SP)));
    y = x(p.no) + OFF;                                          % VP real
    vp = round((y + p.sigma * LSB * randn()) / LSB) * LSB;   % AD de 10 bits com ruido
    e = spk - vp;
    if abs(e) < dead, e = 0; end                             % zona morta
    if ~stop, I = I + p.ki * e * Ts; end                     % integral (STOP_INTGR congela)
    xin = -p.kd * vp;                                        % entrada da derivada: -kd*VP
    if strcmp(p.deriv, '4pt')                                % DERIVATIVE original
      d = (3 * (xin - X3) + X1 - X2) / (10 * Ts);
      X3 = X2;  X2 = X1;  X1 = xin;
    else                                                     % DERIV_FILT: s/(tf s+1)^2
      xf = xf + Ts / (p.tf + Ts) * (xin - xf);
      xout = p.tf / (p.tf + Ts) * xout + (xf - xf_ant) / (p.tf + Ts);
      xf_ant = xf;  d = xout;
    end
    if spk ~= sp_ant                                         % FF2GL: kp*(1-alfa)*variacao do SP
      ff = ff + p.kp * (1 - p.alfa) * (spk - sp_ant);  sp_ant = spk;
    end
    u = p.kp * e + I + d + so0 - ff;                         % P + I + D + bias - FF2GL
    stop = p.stop_aw && (u >= umax || u <= umin);            % STOP_INTGR
    uc = min(max(u, umin), umax);                            % LIMIT(10, u, 100)
    if p.Rp > 0 && (k - 1) * Ts >= p.tRp, Phi = Phi2; Gam = Gam2; end   % liga o Rp
    x = Phi * x + Gam * uc;                                  % circuito avanca 20 ms
    sc(k) = uc;  vpa(k) = vp;  vpr(k) = y;  xall(k, :) = x';
  end
  t = (0:n-1)' * Ts;
end
