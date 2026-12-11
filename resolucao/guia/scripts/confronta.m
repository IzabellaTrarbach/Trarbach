% confronta.m - CONFRONTO ENSAIO x SIMULACAO (e PREVISAO, quando ainda nao ha ensaio).
% Todos os scripts confronto_*.m e previsao_*.m usam esta funcao. Ela faz 5 coisas:
%   1) le o CSV do ScadaBR (se o arquivo nao existir, so simula = previsao)
%   2) simula a malha IDEAL (sem ruido)            -> simula_ideal.m
%   3) simula a malha FIEL AO PLC (ruido do AD, derivada do programa, STOP_INTGR) -> simula_plc.m
%   4) calcula erro RMS, sobressinal, t63, tempo de acomodacao e ruido do SO
%   5) desenha VP e SO e salva a figura em figs_octave/
% c = struct com os campos abaixo (os que faltam recebem valor padrao):
%   nome, arquivo | ini (1a amostra do trecho em malha fechada) | vp0idx (amostra de onde sai a VP inicial)
%   so0 (SO manual antes de fechar) | kp, ti, td (sintonia) | modo ('PI_D' ou 'I_PD') | alfa do PLC (1 = PI_D)
%   aw ('clamp' ou 'none') | deriv ('4pt' original ou 'filt2' = DERIV_FILT) | tf | sigma (ruido do AD, em LSB)
%   nfix (amostras iniciais do SP que viram o valor inicial) | x0, pre, umax (casos especiais, Q13b)
%   no (no medido como VP: 1 = Vc1, 3 = Vc3 padrao), off (offset da reta VP = K*SO + off)
%   Rp, tRp (item 2.2) | sp0, sp1, tdeg, dur (so na previsao: degrau de SP e duracao) | grafico (false = sem figura)
function r = confronta(c)
  def = struct('nome', 'ensaio', 'arquivo', '', 'ini', 1, 'vp0idx', [], 'fim', [], 'so0', 50, 'kp', 1, 'ti', 100, ...
               'td', 0, 'modo', 'PI_D', 'alfa', 1, 'aw', 'clamp', 'deriv', '4pt', 'tf', 1.0, 'sigma', 0.15, ...
               'nfix', 0, 'x0', [], 'pre', [], 'umax', 99.940875, 'Rp', 0, 'tRp', 0, ...
               'sp0', 20, 'sp1', 30, 'tdeg', 50, 'dur', 700, 'grafico', true, 'no', 3, 'off', -0.262);
  campos = fieldnames(def);
  for i = 1:numel(campos), if ~isfield(c, campos{i}), c.(campos{i}) = def.(campos{i}); end, end
  tem_ensaio = ~isempty(c.arquivo) && exist(c.arquivo, 'file') == 2;

  % ---------- 1) dados do ensaio (ou SP sintetico na previsao) ----------
  if tem_ensaio
    d = carrega_csv(c.arquivo);
    fim = numel(d.SO);  if ~isempty(c.fim), fim = c.fim; end
    vi = c.vp0idx;  if isempty(vi), vi = c.ini; end
    SO = d.SO(c.ini:fim);  SP = d.SP(c.ini:fim);  VP = d.VP(c.ini:fim);  vp0 = d.VP(vi);
    if c.nfix > 0, SP(1:c.nfix) = SP(1); end        % ignora o "piscar" do SP na digitacao em manual
    % degrau: primeira mudanca grande do SP; se nao houver, o degrau e VP inicial -> SP
    k = find(abs(diff(SP)) > 0.5, 1);
    if isempty(k), sp0 = VP(1); sp1 = SP(end); tdeg = 1; else sp0 = SP(k); sp1 = SP(end); tdeg = k + 1; end
  else
    n = c.dur;  SP = c.sp0 * ones(n, 1);  SP(c.tdeg+1:end) = c.sp1;
    vp0 = c.sp0;  VP = [];  SO = [];
    sp0 = c.sp0;  sp1 = c.sp1;  tdeg = c.tdeg + 1;
  end
  n = numel(SP);  t = (0:n-1)';

  % ---------- 2) simulacao ideal ----------
  pi_ = struct('Kp', c.kp, 'Ti', c.ti, 'Td', c.td, 'modo', c.modo, 'aw', c.aw, 'umax', c.umax, ...
               'x0', c.x0, 'pre', c.pre, 'no', c.no, 'off', c.off);
  [t1, vp1, sc1] = simula_ideal(SP, c.so0, vp0, pi_);
  vp1 = interp1(t1, vp1, t, 'linear', 'extrap');  sc1 = interp1(t1, sc1, t, 'linear', 'extrap');

  % ---------- 3) simulacao fiel ao PLC ----------
  pp = struct('kp', c.kp, 'ki', c.kp / c.ti, 'kd', c.kp * c.td, 'alfa', c.alfa, 'sigma', c.sigma, ...
              'stop_aw', strcmp(c.aw, 'clamp'), 'deriv', c.deriv, 'tf', c.tf, ...
              'd_init_auto', strcmp(c.deriv, 'filt2'), 'Rp', c.Rp, 'tRp', c.tRp, 'no', c.no, 'off', c.off);
  [t2, sc2, ~, vp2] = simula_plc(SP, c.so0, vp0, pp);
  ix = floor(t / 0.02) + 1;                           % 1 amostra por segundo
  vp2 = vp2(ix);  sc2 = sc2(ix);

  % ---------- 4) numeros ----------
  fprintf('\n== %s  (%s)\n', c.nome, ternario(tem_ensaio, 'ensaio x simulacao', 'PREVISAO, sem ensaio'));
  [o1, a1, s1] = metricas_degrau(vp1, sp0, sp1, tdeg);
  [o2, a2, s2] = metricas_degrau(vp2, sp0, sp1, tdeg);
  fprintf('   IDEAL  : sobressinal %5.1f %% | t63 %4d s | acomodacao %4d s | SC max %5.1f | SC final %5.1f\n', ...
          o1, a1, s1, max(sc1), mean(sc1(max(1, end-99):end)));
  fprintf('   PLC    : sobressinal %5.1f %% | t63 %4d s | acomodacao %4d s | SC max %5.1f | SC final %5.1f | desvio do SC %.1f\n', ...
          o2, a2, s2, max(sc2), mean(sc2(max(1, end-99):end)), std(sc2(max(1, end-299):end)));
  if c.Rp > 0
    j = c.tRp + 1;                                    % queda da VP depois de ligar o Rp
    % (o simulador ideal nao inclui o Rp: so a simulacao fiel ao PLC vale neste item)
    [vmin, im] = min(vp2(j:end));                     % ponto mais baixo da VP depois de ligar o Rp
    volta = find(abs(vp2(j+im-1:end) - sp1) < 1, 1);  % primeiro instante de volta a +-1 do SP
    if isempty(volta), txt = 'nao volta'; else, txt = sprintf('%d s', im + volta - 2); end
    fprintf('   Rp %.1f kohm ligado em %d s: queda maxima da VP (PLC) %.2f pontos em %d s | VP a +-1 do SP: %s\n', ...
            c.Rp/1000, c.tRp, sp1 - vmin, im - 1, txt);
  end
  r = struct('t', t, 'SP', SP, 'vp_ideal', vp1, 'sc_ideal', sc1, 'vp_plc', vp2, 'sc_plc', sc2, 'VP', VP, 'SO', SO);
  if tem_ensaio
    somed = movmedian(SO, 15);                        % SO sem os picos
    [oe, ae, se] = metricas_degrau(movmedian(VP, 9), sp0, sp1, tdeg);
    fprintf('   ENSAIO : sobressinal %5.1f %% | t63 %4d s | acomodacao %4d s | SO max %5.1f | SO final %5.1f | desvio do SO %.1f\n', ...
            oe, ae, se, max(SO), mean(SO(end-99:end)), std(SO(end-299:end)));
    fprintf('   RMS da VP:  ideal x ensaio %.2f %% (max %.2f) | PLC x ensaio %.2f %% (max %.2f)\n', ...
            sqrt(mean((vp1-VP).^2)), max(abs(vp1-VP)), sqrt(mean((vp2-VP).^2)), max(abs(vp2-VP)));
    fprintf('   RMS do SC ideal x SO (mediana 15 s): %.2f %%\n', sqrt(mean((sc1-somed).^2)));
    r.somed = somed;  r.rms_ideal = sqrt(mean((vp1-VP).^2));  r.rms_plc = sqrt(mean((vp2-VP).^2));
  end

  % ---------- 5) graficos ----------
  if ~c.grafico, return; end
  figure('visible', 'off', 'Position', [50 50 1100 400]);
  subplot(1,2,1); hold on; grid on; plot(t, SP, 'k:');
  if tem_ensaio, plot(t, VP, 'b'); end
  plot(t, vp1, 'r--', t, vp2, 'g');
  legend(ternario(tem_ensaio, {'SP', 'VP ensaio', 'VP ideal', 'VP PLC'}, {'SP', 'VP ideal', 'VP PLC'}), 'Location', 'southeast');
  xlabel('t [s]'); ylabel('%'); title([c.nome ' - VP'], 'Interpreter', 'none');
  subplot(1,2,2); hold on; grid on;
  if tem_ensaio, plot(t, SO, 'Color', [.62 .79 .88]); plot(t, r.somed, 'b'); end
  plot(t, sc1, 'r--', t, sc2, 'g');
  legend(ternario(tem_ensaio, {'SO bruto', 'SO mediana 15 s', 'SC ideal', 'SC PLC'}, {'SC ideal', 'SC PLC'}), 'Location', 'southeast');
  xlabel('t [s]'); title([c.nome ' - sinal de controle'], 'Interpreter', 'none');
  if ~exist('figs_octave', 'dir'), mkdir('figs_octave'); end
  print(['figs_octave/' strrep(c.nome, ' ', '_') '.png'], '-dpng');  close;
end

function v = ternario(cond, a, b)      % pequeno "se" de uma linha
  if cond, v = a; else, v = b; end
end
