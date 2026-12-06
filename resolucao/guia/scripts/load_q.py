"""load_q.py - LE O ARQUIVO CSV DO SCADABR.

O ScadaBR grava tudo num arquivo "longo": cada linha e UMA leitura de UMA variavel
    nome do ponto , data e hora , valor , ...
    uno - SO       , 2024/05/10 14:03:22 , 51.2 , ...
Como cada variavel (SO, SP, VP, VP1, VP2) tem quantidade de linhas diferente, nao da para
simplesmente "dividir por 5". Aqui separamos pelo NOME e colocamos todas numa grade de 1 segundo.

Uso:  d = load('dados/Q11.csv');  d['VP'], d['SO'], d['SP'] ...  (vetores de mesmo tamanho)
"""
import numpy as np
import datetime as dt


def load(nome):
    dados = {}                                   # {nome da variavel: lista de (instante, valor)}
    for linha in open(nome, encoding='latin-1'):
        p = linha.strip().split(',')             # separa as colunas
        if len(p) < 3 or not p[0].startswith('uno'):
            continue                             # ignora cabecalho e linhas que nao sao do Arduino
        var = p[0].split('-')[1].strip()         # "uno - SO" -> "SO"
        t = dt.datetime.strptime(p[1], '%Y/%m/%d %H:%M:%S')
        dados.setdefault(var, []).append((t, float(p[2])))

    # instante inicial e final de todas as variaveis juntas
    t0 = min(v[0][0] for v in dados.values())
    t1 = max(v[-1][0] for v in dados.values())
    n = int((t1 - t0).total_seconds()) + 1       # numero de segundos do ensaio

    saida = {'t0': t0}
    for var, lista in dados.items():
        a = np.full(n, np.nan)                   # vetor de 1 amostra por segundo, vazio
        for t, x in lista:
            a[int((t - t0).total_seconds())] = x # coloca cada leitura no seu segundo
        for i in range(1, n):                    # segundo sem leitura: repete o valor anterior
            if np.isnan(a[i]):
                a[i] = a[i - 1]
        if np.isnan(a[0]):                       # se o primeiro segundo estiver vazio, usa a 1a leitura
            a[0] = a[~np.isnan(a)][0]
        saida[var] = a
    saida['t'] = np.arange(n)                    # eixo do tempo em segundos
    return saida
