% simula_fopdt.m - SIMULACAO IDEAL DA MALHA FECHADA COM A PLANTA REDUZIDA (FOPDT), usada no projeto de cada item.
%   fop : [K tau t0] da planta reduzida        SP : setpoint, um valor por segundo (a malha comeca em regime com VP = SP(1))
%   c   : struct com kp, ki, kd e, se quiser, b (peso do SP no P: 1 = PI_D, 0 = I_PD; no PLC b = alfa)
% Saidas: t, vp e sc, um valor a cada 0,05 s. O SC e limitado a 0-100 % e a integral e congelada quando satura (anti-windup).
function [t, vp, sc] = simula_fopdt(fop, SP, c)
  if ~isfield(c, 'b'), c.b = 1; end
  K = fop(1);  tau = fop(2);  t0 = fop(3);
  Ts = 0.05;  n = floor(numel(SP) / Ts);  t = (0:n-1)' * Ts;
  Tf = max(0.1 * c.kd / c.kp, 1e-3);                   % filtro da derivada: Tf = 0,1 Td (kd = 0: sem derivada)
  so0 = SP(1) / K;                                     % SC em regime no inicio
  fila = so0 * ones(round(t0 / Ts) + 1, 1);            % fila que representa o tempo morto t0
  y = SP(1);  xf = SP(1);  I = so0;
  vp = zeros(n, 1);  sc = zeros(n, 1);
  for k = 1:n
    sp = SP(min(floor(t(k)) + 1, numel(SP)));
    xf = xf + (1 - exp(-Ts / Tf)) * (y - xf);          % VP filtrada
    d = c.kd * (y - xf) / Tf;                          % derivada da VP (so age na VP)
    e = sp - y;
    u = c.kp * e + I - d - c.kp * (1 - c.b) * (sp - SP(1));   % P + I - D, com o peso b no SP
    uc = min(max(u, 0), 100);                          % limites do SC
    if ~((u > 100 && e > 0) || (u < 0 && e < 0)), I = I + c.ki * e * Ts; end   % anti-windup
    vp(k) = y;  sc(k) = uc;
    fila = [fila(2:end); uc];                          % o SC entra na fila e sai t0 depois
    y = y + (1 - exp(-Ts / tau)) * (K * fila(1) - y);  % planta de primeira ordem
  end
end
