% simula_ideal.m - SIMULACAO IDEAL DA MALHA FECHADA (controlador continuo, sem ruido, sem quantizacao do AD).
% E a simulacao usada no projeto de cada item E na comparacao com o experimento.
%
% Entradas
%   planta : 'fopdt'    -> modelo reduzido (K, tau, t0 do teste ao degrau, Vc3)
%            'completa' -> circuito RC de 3a ordem (tres capacitores)
%   SP     : setpoint, um valor por segundo
%   c      : struct com os campos (os marcados com * sao opcionais)
%            kp, ki, kd  ganhos do PID paralelo
%            b*    peso do SP na parte proporcional (1 = PI_D, 0 = I_PD; no PLC b = alfa)   [1]
%            mu*   filtro da derivada Kd s/(mu*Td s + 1), com Td = kd/kp                    [0,1]
%            umin* limite inferior do SC (o PLC usa 10; no projeto, 0)                      [0]
%            aw*   anti-windup: true = congela a integral quando o SC satura                [true]
%            so0*  SC (SO) inicial em manual [%]                                            [SP(1)/K]
%            vp0*  VP inicial [%]                                                           [SP(1)]
%            no*   no do circuito usado como VP (1 = Vc1, 2 = Vc2, 3 = Vc3)                 [3]
%            Rp*   resistor em paralelo com R4 [ohm] ligado em tRp [s] (item 2.2)           [0]
%            Ts*   passo de calculo [s]                                                     [0,05]
%            fopdt* [K tau t0] da planta reduzida (so planta 'fopdt')                       [Vc3]
% Saidas: t, vp e sc (um valor por passo) e xall (tensao dos tres capacitores em cada passo)
function [t, vp, sc, xall] = simula_ideal(planta, SP, c)
  def = struct('b', 1, 'mu', 0.1, 'umin', 0, 'aw', true, 'so0', [], 'vp0', [], 'no', 3, 'Rp', 0, 'tRp', 0, 'Ts', 0.05, 'fopdt', []);
  campos = fieldnames(def);
  for i = 1:numel(campos)                              % completa os campos que nao foram informados
    if ~isfield(c, campos{i}), c.(campos{i}) = def.(campos{i}); end
  end
  Ts = c.Ts;  n = floor(numel(SP) / Ts);  t = (0:n-1)' * Ts;
  Tf = max(c.mu * c.kd / c.kp, 1e-3);                  % constante de tempo do filtro da derivada (kd = 0: sem derivada)
  if isempty(c.vp0), c.vp0 = SP(1); end

  % ---------- estado inicial da planta ----------
  if strcmp(planta, 'fopdt')
    R = load('reduzidas.txt');  K = R(1, 3);  tau = R(2, 3);  t0 = R(3, 3);   % FOPDT de Vc3 (de p0_reducao_degrau.m)
    if ~isempty(c.fopdt), K = c.fopdt(1);  tau = c.fopdt(2);  t0 = c.fopdt(3); end   % ou outro FOPDT (ex.: Vc1)
    if isempty(c.so0), c.so0 = SP(1) / K; end
    fila = c.so0 * ones(round(t0 / Ts) + 1, 1);        % fila que representa o tempo morto
    y = c.vp0;
  else
    [A, B] = planta_rc(0);  Phi = expm(A * Ts);  Gam = (A \ (Phi - eye(3))) * B;   % circuito em passos de Ts
    if c.Rp > 0
      A2 = planta_rc(1 / c.Rp);  Phi2 = expm(A2 * Ts);  Gam2 = (A2 \ (Phi2 - eye(3))) * B;   % com o Rp ligado
    end
    if isempty(c.so0), c.so0 = SP(1) / 0.3971; end
    x = (-A \ B) * c.so0;                              % regime permanente para o SC inicial
    x = x * c.vp0 / x(c.no);                           % ajusta para a VP inicial
  end

  % ---------- laco de simulacao ----------
  I = c.so0;                                           % integral comeca no SC inicial (transferencia sem salto)
  xf = c.vp0;                                          % filtro passa-baixa da VP (para a derivada)
  vp = zeros(n, 1);  sc = zeros(n, 1);  xall = zeros(n, 3);
  for k = 1:n
    sp = SP(min(floor(t(k)) + 1, numel(SP)));
    if strcmp(planta, 'fopdt'), ym = y; else, ym = x(c.no); end
    xf = xf + (1 - exp(-Ts / Tf)) * (ym - xf);         % VP filtrada
    d = c.kd * (ym - xf) / Tf;                         % derivada da VP (so age na VP)
    e = sp - ym;
    u = c.kp * e + I - d - c.kp * (1 - c.b) * (sp - SP(1));   % P + I - D, com o peso b no SP
    uc = min(max(u, c.umin), 100);                     % limites do SC
    saturado = (u > 100 && e > 0) || (u < c.umin && e < 0);
    if ~(c.aw && saturado), I = I + c.ki * e * Ts; end % integral (congelada se saturar e aw = true)
    vp(k) = ym;  sc(k) = uc;
    if strcmp(planta, 'fopdt')
      fila = [fila(2:end); uc];  y = y + (1 - exp(-Ts / tau)) * (K * fila(1) - y);
    else
      if c.Rp > 0 && t(k) >= c.tRp, Phi = Phi2;  Gam = Gam2; end     % liga o Rp
      xall(k, :) = x';
      x = Phi * x + Gam * uc;
    end
  end
end
