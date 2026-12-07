% compara_malha.m - COMPARA O ENSAIO REAL (CSV do ScadaBR) COM A SIMULACAO. Funciona no Octave e no MATLAB.
% Rode dentro desta pasta:  octave compara_malha.m     (ou abra no Octave e aperte F5)
% Passos: 1) le o CSV  2) simula (ideal e fiel ao PLC)  3) calcula o erro RMS  4) desenha os graficos.
clear; clc; close all;

% ---------- 1) O QUE VOCE EDITA ----------
arquivo = '../../dados/Q11.csv';   % ensaio a comparar
inicio  = 1606;                    % segundo (1 = 1a amostra) em que a malha foi FECHADA
Kp = 3.523;  Ti = 90.99;  Td = 11.114;      % sintonia usada (Dahlin tau_c = 40 s)
alfa = 1;                          % 1 = PI_D ; 0 = I_PD ; (alfa do programa = 1 - alfa do TCC)
deriv = '4pt';                     % '4pt' = programa original ; 'filt2' = novo bloco DERIV_FILT
tf = 1.0;                          % Tf_D do DERIV_FILT [s] (so vale com 'filt2')
Rp = 0;  tRp = 0;                  % item 2.2: Rp em ohm (ex.: 133600) e segundo (apos 'inicio') em que foi ligado

% ---------- 2) LE OS DADOS ----------
d  = carrega_csv(arquivo);
SO = d.SO(inicio:end);  SP = d.SP(inicio:end);  VP = d.VP(inicio:end);
t  = (0:numel(SO)-1)';
so0 = 50;  vp0 = VP(1);            % SO manual antes de fechar (use o valor do seu ensaio) e VP inicial

% ---------- 3) SIMULACOES ----------
% (a) ideal: sem ruido, derivada filtrada ideal
p1 = struct('Kp', Kp, 'Ti', Ti, 'Td', Td);
[t1, vp1, sc1] = simula_ideal(SP, so0, vp0, p1);
% (b) fiel ao PLC: ruido do AD, derivada do programa
p2 = struct('kp', Kp, 'ki', Kp/Ti, 'kd', Kp*Td, 'alfa', alfa, 'deriv', deriv, 'tf', tf, ...
            'd_init_auto', strcmp(deriv, 'filt2'), 'Rp', Rp, 'tRp', tRp);
[t2, sc2, ~, vp2] = simula_plc(SP, so0, vp0, p2);

% ---------- 4) ERRO ----------
amostra = @(v, tv) interp1(tv, v, t, 'linear', 'extrap');   % reamostra para 1 amostra/s
vp1s = amostra(vp1, t1);  sc1s = amostra(sc1, t1);
vp2s = amostra(vp2, t2);  sc2s = amostra(sc2, t2);
somed = movmedian(SO, 15);                                  % SO sem os picos
fprintf('VP  ideal x real: RMS %.2f %% | max %.2f %%\n', sqrt(mean((vp1s-VP).^2)), max(abs(vp1s-VP)));
fprintf('VP  PLC   x real: RMS %.2f %% | max %.2f %%\n', sqrt(mean((vp2s-VP).^2)), max(abs(vp2s-VP)));
fprintf('SC  ideal x SO(mediana 15 s): RMS %.2f %%\n', sqrt(mean((sc1s-somed).^2)));
fprintf('SO  real: desvio padrao %.1f | simulado PLC: %.1f\n', std(SO(end-299:end)), std(sc2s(end-299:end)));

% ---------- 5) GRAFICOS ----------
figure('Position', [50 50 1100 400]);
subplot(1,2,1); plot(t, SP, 'k:', t, VP, 'b', t, vp1s, 'r--', t, vp2s, 'g'); grid on;
legend('SP', 'VP real', 'VP simulada ideal', 'VP simulada PLC'); xlabel('t [s]'); ylabel('%'); title('VP');
subplot(1,2,2); plot(t, SO, 'Color', [.62 .79 .88]); hold on; plot(t, somed, 'b', t, sc1s, 'r--', t, sc2s, 'g'); grid on;
legend('SO real (bruto)', 'SO mediana 15 s', 'SC ideal', 'SC PLC'); xlabel('t [s]'); title('Sinal de controle');
print -dpng comparacao_octave.png
