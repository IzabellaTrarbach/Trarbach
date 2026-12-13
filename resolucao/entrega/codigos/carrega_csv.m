% carrega_csv.m - LE O CSV DO SCADABR E COLOCA TUDO NUMA GRADE DE 1 SEGUNDO.
% O arquivo e "longo": cada linha = uma leitura de uma variavel (nome, data/hora, valor).
% Como cada variavel tem numero de linhas diferente, separamos pelo NOME (uno - SO, uno - SP ...).
% Uso:  d = carrega_csv('../../dados/Q11.csv');   d.SO, d.SP, d.VP, d.VP1, d.VP2
function d = carrega_csv(arquivo)
  fid = fopen(arquivo, 'r');
  C = textscan(fid, '%s %s %f %*[^\n]', 'Delimiter', ',', 'HeaderLines', 1);  % nome, data/hora, valor
  fclose(fid);
  nomes = strtrim(C{1});  datas = C{2};  valor = C{3};
  ok = strncmp(nomes, 'uno', 3);                       % so linhas do Arduino
  nomes = nomes(ok);  datas = datas(ok);  valor = valor(ok);
  tempo = zeros(size(valor));
  for i = 1:numel(valor)
    tempo(i) = datenum(datas{i}, 'yyyy/mm/dd HH:MM:SS') * 86400;   % instante em segundos
  end
  t0 = min(tempo);
  n = round(max(tempo) - t0) + 1;                      % duracao do experimento em segundos
  variaveis = {'SO', 'SP', 'VP', 'VP1', 'VP2'};
  for k = 1:numel(variaveis)
    v = nan(n, 1);
    idx = strcmp(strtrim(nomes), ['uno - ' variaveis{k}]);
    if ~any(idx), d.(variaveis{k}) = zeros(n, 1); continue; end   % variavel que nao esta no arquivo
    v(round(tempo(idx) - t0) + 1) = valor(idx);        % coloca cada leitura no seu segundo
    for i = 2:n                                        % segundo sem leitura: repete o anterior
      if isnan(v(i)), v(i) = v(i-1); end
    end
    v(isnan(v)) = v(find(~isnan(v), 1));               % se o 1o estiver vazio, usa a 1a leitura
    d.(variaveis{k}) = v;
  end
end
