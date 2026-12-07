# Prova 2 de Controle de Processos: circuito RC de 3ª ordem (circuito G, Vc3/Vin)

- `entrega/` : documento a entregar (LaTeX em `main.tex` + `parte1..4.tex`, PDF `Resolucao_Prova2_entrega.pdf`),
  com cálculos por extenso, resultados experimentais da Questão 1 (Q11, Q12, Q13a, Q13b), dados (`dados/`),
  figuras (`figs/`, `figs_exp/`), códigos de simulação/comparação (`codigos/python`, `codigos/octave`; ver `codigos/LEIA-ME.txt`) e arquivos do OpenPLC (`openplc/`).
- `guia/` : `Guia_estudos_apresentacao.pdf` (estudo geral para a apresentação), `Guia_teste_Questao2.pdf` (passo a passo dos itens 2.1 e 2.2) e o guia completo anterior (`Guia_estudo_e_bancada.pdf`); guia de estudo e roteiro de bancada (LaTeX em `guia.tex`, PDF `Guia_estudo_e_bancada.pdf`), com o programa `Prova2.st` explicado, e scripts (`scripts/`).

Compilar: `cd entrega && pdflatex main.tex` (3x) ; `cd guia && pdflatex guia.tex` (3x).
Reproduzir a análise: `cd entrega && python3 codigos/python/analise_experimentos.py` (numpy, scipy, matplotlib).
