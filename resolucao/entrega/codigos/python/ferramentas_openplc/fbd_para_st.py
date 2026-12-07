#!/usr/bin/env python3
"""fbd_para_st.py - TRADUZ O DIAGRAMA DE BLOCOS (plc.xml do OpenPLC Editor) PARA TEXTO (expressoes ST).

Para que serve: conferir, por texto, o que cada saida do diagrama calcula
(ex.: "Kd_VP_PERC := MUL(-1.0, VP_PERC, kd, M_ACAO)"). Usei para validar que o projeto corrigido
muda so o que eu queria mudar, comparando a saida do projeto original com a do corrigido.

Ideia: o plc.xml e uma lista de elementos (variaveis de entrada, blocos, variaveis de saida) ligados
por "refLocalId". Partindo de cada variavel de SAIDA, seguimos as ligacoes para tras, ate as entradas.

Uso:  python3 fbd_para_st.py plc.xml
"""

import sys
import xml.etree.ElementTree as ET

NS = {"p": "http://www.plcopen.org/xml/tc6_0201"}  # espaco de nomes do formato PLCopen


def traduz(caminho):
    raiz = ET.parse(caminho).getroot()
    diagrama = raiz.find(".//p:pou/p:body/p:LD", NS)  # o diagrama do programa principal
    elementos = {e.get("localId"): e for e in diagrama if e.get("localId")}  # id -> elemento

    def expressao(id_, saida=None):
        """Texto do que alimenta o elemento 'id_' (segue as ligacoes para tras)."""
        e = elementos[str(id_)]
        tipo = e.tag.split("}")[1]
        if tipo == "inVariable":  # variavel de entrada: devolve o nome
            return e.find("p:expression", NS).text
        if tipo == "block":  # bloco: nome(arg1, arg2, ...)
            args = []
            for v in e.findall("p:inputVariables/p:variable", NS):
                lig = v.find("p:connectionPointIn/p:connection", NS)
                valor = expressao(lig.get("refLocalId"), lig.get("formalParameter"))
                # bloco com instancia (ex. INTEGRAL, DERIVATIVE) mostra "param := valor"
                args.append(
                    "%s := %s" % (v.get("formalParameter"), valor) if e.get("instanceName") else valor
                )
            if e.get("instanceName"):
                return "%s.%s" % (e.get("instanceName"), saida or "OUT")
            return "%s(%s)" % (e.get("typeName"), ", ".join(args))
        return "?"

    resultado = {}
    for e in diagrama:
        tipo = e.tag.split("}")[1]
        if tipo == "outVariable":  # variavel de saida: "nome := expressao"
            lig = e.find("p:connectionPointIn/p:connection", NS)
            nome = e.find("p:expression", NS).text
            resultado[nome] = expressao(lig.get("refLocalId"), lig.get("formalParameter"))
        if tipo == "block" and e.get("instanceName"):  # chamada de bloco de funcao (INTEGRAL, DERIVATIVE...)
            args = []
            for v in e.findall("p:inputVariables/p:variable", NS):
                lig = v.find("p:connectionPointIn/p:connection", NS)
                args.append(
                    "%s := %s"
                    % (v.get("formalParameter"), expressao(lig.get("refLocalId"), lig.get("formalParameter")))
                )
            resultado["CALL " + e.get("instanceName")] = "%s(%s)" % (e.get("instanceName"), ", ".join(args))
    return resultado


if __name__ == "__main__":
    for chave, texto in sorted(traduz(sys.argv[1]).items()):
        print("%s := %s;" % (chave, texto) if not chave.startswith("CALL") else texto + ";")
