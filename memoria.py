"""
memoria.py - memória de cálculo eletrotérmica de condutores de linhas de transmissão aéreas

Ferramenta do Trabalho de Conclusão de Curso de Renata Tavares Giraux Pinheiro (Engenharia Elétrica - UFF, 2026).
As funções seguem as equações e as tabelas do TCC, com a mesma numeração:
  capacidade de corrente ...... Equações (1) a (26) e Tabelas 1 e 2 (ANEEL, 2025; CIGRE, 1992)
  curto-circuito .............. Equações (27) a (35) e Tabela 3 (CIGRE, 2002; IEEE, 2015)
  efeito corona visual ........ Equações (36) a (48) (RODRIGUES, 2014; EPRI, 2005; IEEE, 1979)

A função memoria_de_calculo() lê o arquivo de dados (.json), faz as contas e grava na pasta de saída:
  memoria_calculo.txt ......... todas as contas, passo a passo, para conferência
  resumo_resultados.png ....... tabela com o resultado de cada verificação (atende ou não atende)
  resumo_premissas.png ........ tabela com as premissas adotadas
  demais *.png ................ disposição dos cabos, feixe no meio do vão e curva de ampacidade
Exemplo de uso: estudo_de_caso.py.
"""
import cmath
import datetime
import json
import math
import os
import textwrap

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

# =====================================================================================================================
# CONSTANTES, TABELAS E REFERÊNCIAS
# =====================================================================================================================
SIGMA = 5.67e-8      # constante de Stefan-Boltzmann (W/m²K⁴)
G = 9.807            # aceleração da gravidade (m/s²)
EPS0 = 8.854e-12     # permissividade do vácuo (F/m)

# Tabela 3 do TCC (CIGRE, 2002): gama (kg/m³), c (J/kg°C), rho a 20 °C (ohm.m), alfa a 20 °C (1/°C)
MATERIAIS = {
    'aluminio':      {'nome': 'alumínio', 'gama': 2703, 'c': 897, 'rho': 28.264e-9, 'alfa': 0.00403, 'aco': False},
    'liga_aluminio': {'nome': 'liga de alumínio', 'gama': 2703, 'c': 909, 'rho': 32.7e-9, 'alfa': 0.0036, 'aco': False},
    'aco':           {'nome': 'aço', 'gama': 7780, 'c': 481, 'rho': 287.36e-9, 'alfa': 0.0045, 'aco': True},
    'aco_6':         {'nome': 'aço 6 % IACS', 'gama': 7780, 'c': 481, 'rho': 287.36e-9, 'alfa': 0.0045, 'aco': True},
    'aco_9':         {'nome': 'aço 9 % IACS', 'gama': 7780, 'c': 481, 'rho': 191.57e-9, 'alfa': 0.0045, 'aco': True},
    'acs_20':        {'nome': 'aço aluminizado 20 % IACS', 'gama': 6590, 'c': 518, 'rho': 84.80e-9, 'alfa': 0.0036,
                      'aco': True},
    'acs_27':        {'nome': 'aço aluminizado 27 % IACS', 'gama': 5910, 'c': 551, 'rho': 63.86e-9, 'alfa': 0.0036,
                      'aco': True},
    'acs_30':        {'nome': 'aço aluminizado 30 % IACS', 'gama': 5610, 'c': 566, 'rho': 57.47e-9, 'alfa': 0.0038,
                      'aco': True},
    'acs_40':        {'nome': 'aço aluminizado 40 % IACS', 'gama': 4640, 'c': 630, 'rho': 43.10e-9, 'alfa': 0.0040,
                      'aco': True},
}
T_LIMITE = {'opgw': (180, 'ABNT, 2023'), 'aco': (300, 'CIGRE, 2002'), 'aluminio': (200, 'CIGRE, 2002')}   # °C
V_MAXIMA = {230: 242, 345: 362, 440: 460, 500: 550, 525: 550, 765: 800}   # kV (ONS, 2026)

REFERENCIAS = {      # iguais às referências do TCC
    'ABNT, 2023': 'ASSOCIAÇÃO BRASILEIRA DE NORMAS TÉCNICAS (ABNT). NBR 17140: aterramento de estruturas e '
                  'dimensionamento de cabos para-raios de linha de transmissão aérea de energia elétrica. Rio de '
                  'Janeiro: ABNT, 2023.',
    'ANEEL, 2025': 'AGÊNCIA NACIONAL DE ENERGIA ELÉTRICA (ANEEL). Regras dos Serviços de Transmissão de Energia '
                   'Elétrica: Módulo 4 – Prestação dos Serviços. Revisão 2. Brasília: ANEEL, 2025. Aprovada pela '
                   'Resolução Normativa nº 1.137, de 21 de outubro de 2025.',
    'CIGRE, 1992': 'CIGRE. The thermal behaviour of overhead conductors: section 1 and 2: mathematical model for '
                   'evaluation of conductor temperature in the steady state and the application thereof. Electra, '
                   'Paris, n. 144, p. 107-125, out. 1992.',
    'CIGRE, 2002': 'CIGRE. Thermal behaviour of overhead conductors. Paris: CIGRE, 2002. (Technical Brochure, 207).',
    'EPE, 2022': 'EMPRESA DE PESQUISA ENERGÉTICA (EPE). Definição de parâmetros iniciais para o planejamento de linhas '
                 'de transmissão aéreas. Rio de Janeiro: EPE, 2022. (Estudos para a Expansão da Transmissão, Nota '
                 'Técnica EPE-DEE-NT-012/2018-rev1).',
    'EPRI, 2005': 'ELECTRIC POWER RESEARCH INSTITUTE (EPRI). EPRI AC transmission line reference book: 200 kV and '
                  'above. 3. ed. Palo Alto: EPRI, 2005. (Relatório 1011974).',
    'GRAINGER; STEVENSON, 1994': 'GRAINGER, J. J.; STEVENSON JR., W. D. Power system analysis. New York: McGraw-Hill, '
                                 '1994.',
    'IEEE, 1979': 'INSTITUTE OF ELECTRICAL AND ELECTRONICS ENGINEERS (IEEE). A survey of methods for calculating '
                  'transmission line conductor surface voltage gradients. IEEE Transactions on Power Apparatus and '
                  'Systems, v. PAS-98, n. 6, p. 1996-2014, nov./dez. 1979.',
    'IEEE, 2015': 'INSTITUTE OF ELECTRICAL AND ELECTRONICS ENGINEERS (IEEE). IEEE Std 80-2013: IEEE guide for '
                  'safety in AC substation grounding. New York: IEEE, 2015.',
    'ONS, 2026': 'OPERADOR NACIONAL DO SISTEMA ELÉTRICO (ONS). Procedimentos de Rede: Módulo 2 – Critérios e '
                 'Requisitos; Submódulo 2.7 – Requisitos mínimos para linhas de transmissão. Revisão 2026.04. Rio de '
                 'Janeiro: ONS, 2026.',
    'PINHEIRO, 2026': 'PINHEIRO, Renata Tavares Giraux. Desenvolvimento de ferramenta computacional para memória de '
                      'cálculo eletrotérmica de condutores de linhas de transmissão aéreos. 2026. Trabalho de '
                      'Conclusão de Curso (Graduação em Engenharia Elétrica) – Escola de Engenharia, Universidade '
                      'Federal Fluminense, Niterói, 2026.',
    'RODRIGUES, 2014': 'RODRIGUES, Diego Coutinho. Efeito Corona: caracterização e cálculo do gradiente crítico '
                       'visual. 2014. Trabalho de Conclusão de Curso (Graduação em Engenharia Elétrica) – Centro de '
                       'Tecnologia e Geociências, Universidade Federal de Pernambuco (UFPE), Recife, 2014.',
}


# =====================================================================================================================
# LEITURA DOS DADOS
# =====================================================================================================================
def erro(dado):
    """Para a execução quando falta um dado obrigatório ou um dado está incoerente."""
    raise SystemExit('ERRO NOS DADOS DE ENTRADA: ' + dado)


def obrigatorio(dic, chave, descricao):
    if dic.get(chave) is None:
        erro(f'informe {descricao} ("{chave}").')
    return dic[chave]


def valor_ou_padrao(mem, dic, chave, padrao, descricao, unidade, origem, premissas, item='', obs=''):
    """Lê o dado; se não foi informado, usa o valor padrão e anota a premissa com a sua origem."""
    if dic.get(chave) is not None:
        return dic[chave]
    
    # origem: referência citada e, se houver (if), o item da referência
    if origem in REFERENCIAS:
        origem = mem.cita(origem)
        if item:
            origem = origem + ', ' + item

    # valor adotado: o grau vai colado no número; as outras unidades, com espaço
    valor = f'{padrao:g}'.replace('.', ',')
    if unidade == '°':
        valor = valor + '°'
    elif unidade:
        valor = valor + ' ' + unidade

    # observação, se houver
    if obs:
        complemento = ', ' + obs
    else:
        complemento = ''

    premissas.append(f'{descricao}: valor não informado, adotado {valor}{complemento} ({origem}).')
    return padrao

# =====================================================================================================================
# AJEITANDO FORMATACAO DE NUMERO/UNIDADE
# =====================================================================================================================

SOBRESCRITO = {'0': '⁰', '1': '¹', '2': '²', '3': '³', '4': '⁴',
               '5': '⁵', '6': '⁶', '7': '⁷', '8': '⁸', '9': '⁹', '-': '⁻'}


def sobrescrito(texto):
    """Escreve o texto sobrescrito da potência de 10."""
    resultado = ''
    for letra in texto:
        resultado = resultado + SOBRESCRITO[letra]
    return resultado


def numero_br(x, casas=2):
    """Número muito pequeno ou muito grande vira numero com potência de 10."""
    if x != 0 and (abs(x) < 1e-3 or abs(x) >= 1e6):
        numero, expoente = f'{x:.3e}'.split('e')
        return numero.replace('.', ',') + '×10' + sobrescrito(str(int(expoente)))
    return f'{x:.{casas}f}'.replace('.', ',')

UNIDADES = ['°C', '%', 'A', 'kA', 'kV', 'kV/cm', 'm', 'mm', 'mm²', 'm/s', 'W/m', 'W/m²', 'Ω/km', 'Ω/m', 's', 'Hz',
            'kA²·s', 'ciclos']

def comeca_com_unidade(palavra):
    """Verdadeiro se a palavra é uma unidade da lista, sozinha ou seguida de pontuação (ex.: '°C', '°C)', 'A;')."""
    for unidade in UNIDADES:
        if palavra.startswith(unidade):
            resto = palavra[len(unidade):]
            if resto == '' or not resto[0].isalnum():
                return True
    return False

def cola_numero_e_unidade(txt):
    """Troca por um espaço não separável (\\u00a0) o espaço entre um número e a sua unidade."""
    palavras = txt.split(' ')
    resultado = palavras[0]
    for i in range(1, len(palavras)):
        anterior = palavras[i - 1]
        atual = palavras[i]
        if anterior != '' and anterior[-1].isdecimal() and comeca_com_unidade(atual):
            resultado = resultado + '\u00a0' + atual
        else:
            resultado = resultado + ' ' + atual
    return resultado

# =====================================================================================================================
# MEMÓRIA DETALHADA (Txt)
# =====================================================================================================================
LARGURA = 100        # largura das linhas da memória em texto

def quebra(txt, inicio='', recuo='', largura=LARGURA):
    """Quebra o texto em linhas da largura da memória, sem separar o número da unidade."""
    txt = cola_numero_e_unidade(txt)
    linhas = textwrap.wrap(txt, largura, initial_indent=inicio, subsequent_indent=recuo, break_on_hyphens=False)
    resultado = []
    for linha in linhas:
        resultado.append(linha.replace('\u00a0', ' '))
    return resultado


def frase(nome, resultado, criterio, atende):
    """Uma linha do resumo das verificações."""
    if atende is None:
        return f'{nome}: {resultado} ({criterio})'
    if atende:
        situacao = 'ATENDE'
    else:
        situacao = 'NÃO ATENDE'
    return f'{nome}: {resultado}; critério: {criterio} -> {situacao}'


def eh_numero(valor):
    """Verdadeiro se o texto começa com algarismo (ou com sinal de menos e algarismo), para alinhar à direita."""
    texto = str(valor)
    if texto.startswith('-'):
        texto = texto[1:]                     # tira o sinal de menos
    return texto != '' and texto[0].isdigit()


def linha_da_tabela(valores, larguras):
    """Uma linha das tabelas do .txt: cada valor completado com espaços até a largura da coluna."""
    celulas = []
    for i in range(len(valores)):
        texto = str(valores[i])
        if eh_numero(texto):
            celulas.append(texto.rjust(larguras[i]))      # rjust: espaços à esquerda (número alinhado à direita)
        else:
            celulas.append(texto.ljust(larguras[i]))      # ljust: espaços à direita (texto alinhado à esquerda)
    return '  ' + '   '.join(celulas)                    # 3 espaços entre as colunas


class Memoria:
    """Guarda as linhas da memória de cálculo e o que vai para as tabelas-resumo (premissas e resultados)."""

    def __init__(self):
        self.linhas = []             # linhas do txt
        self.premissas = []          # (módulo, premissa) para a tabela resumo de premissa
        self.resultados = []         # (verificação, resultado, critério, atende) para a tabela resumo de resultado
        self.refs = {'PINHEIRO, 2026'} #referencias
        self.modulo = ''               # módulo atual
        self.n_sec = 0                  # seção atual 
        self.n_sub = 0                  # subseçao atual 

    def cita(self, *refs):
        """Anota as referências usadas (para a lista do final) e devolve o texto da citação."""
        self.refs.update(refs)
        return '; '.join(refs)

    def secao(self, titulo):
        self.n_sec += 1
        self.n_sub = 0
        self.modulo = titulo
        self.linhas += ['', '', '=' * LARGURA, f'{self.n_sec} {titulo.upper()}', '=' * LARGURA]

    def subsecao(self, titulo):
        self.n_sub += 1
        titulo = f'{self.n_sec}.{self.n_sub} {titulo}'
        self.linhas += ['', titulo, '-' * len(titulo)]

    def texto(self, txt):
        self.linhas += [''] + quebra(txt)

    def lista(self, titulo, itens):
        if itens:
            self.linhas += ['', titulo]
            for item in itens:
                self.linhas += quebra(item, '  - ', '    ')

    def premissas_do_modulo(self, itens):
        self.lista('Premissas:', itens)
        for item in itens:
            self.premissas.append((self.modulo, item))

    def dados(self, linhas):
        """Dados de entrada, um por linha: (descrição, símbolo, valor, unidade)."""
        self.linhas += ['', 'Dados:']
        for nome, simbolo, valor, unid in linhas:
            esquerda = '  ' + nome + ' '
            if unid == '°':
                valor += '°'
            elif unid:
                valor += ' ' + unid
            if simbolo:
                direita = ' ' + simbolo + ' = ' + valor
            else:
                direita = ' ' + valor
            self.linhas.append(esquerda + '.' * max(3, 62 - len(esquerda)) + direita)

    def conta(self, eq, nome, lado, formula, valores=None, resultado=None, unid='', casas=2, ref=None):
        """Um passo do cálculo: número da equação no TCC, nome e a conta (fórmula = valores = resultado)."""
        # titulo = "Eq. (numero) - Parametro calculado (referência)"
        titulo = '  '
        if eq:
            titulo = titulo + f'Eq. ({eq}) - '
        titulo = titulo + nome
        if ref:
            titulo = titulo + f' ({self.cita(ref)})'
        self.linhas.append('')
        self.linhas += quebra(titulo, '', '    ')

        # partes da conta: fórmula, valores substituídos e resultado (as que existirem)
        partes = []
        if formula:
            partes.append(formula)
        if valores:
            partes.append(valores)
        if resultado is not None:
            texto_resultado = numero_br(resultado, casas)
            if unid:
                texto_resultado = texto_resultado + ' ' + unid
            partes.append(texto_resultado)

        # primeira parte com o símbolo (ex.: "Tf = ..."); as outras com o "=" alinhado embaixo
        self.linhas.append('      ' + lado + ' = ' + partes[0])
        recuo = ' ' * len(lado)
        for i in range(1, len(partes)):
            self.linhas.append('      ' + recuo + ' = ' + partes[i])

    def tabela(self, titulo, cabecalho, linhas):
        """Tabela com as colunas alinhadas: números à direita, textos à esquerda."""
        # largura de cada coluna = tamanho do maior texto da coluna, contando o cabeçalho
        todas = [cabecalho] + linhas
        larguras = []
        for i in range(len(cabecalho)):
            maior = 0
            for lin in todas:
                tamanho = len(str(lin[i]))
                if tamanho > maior:
                    maior = tamanho
            larguras.append(maior)

        self.linhas.append('')
        self.linhas.append('  ' + titulo)
        self.linhas.append(linha_da_tabela(cabecalho, larguras))
        total = sum(larguras) + 3 * (len(larguras) - 1)          # colunas + 3 espaços entre uma coluna e outra
        self.linhas.append('  ' + '-' * total)
        for lin in linhas:
            self.linhas.append(linha_da_tabela(lin, larguras))

    def figura(self, arquivo, legenda):
        nome_arquivo = os.path.basename(arquivo)                  # só o nome do arquivo, sem a pasta
        self.linhas.append('')
        self.linhas += quebra(f'Figura: {legenda} (arquivo {nome_arquivo}).', '  ', '  ')

    def verificacao(self, nome, resultado, criterio, atende):
        self.linhas.append('')
        self.linhas += quebra('VERIFICAÇÃO - ' + frase(nome, resultado, criterio, atende), '  ', '    ')
        self.resultados.append((nome, resultado, criterio, atende))

    def salvar_txt(self, arquivo, titulo, subtitulo, data):
        """Grava o .txt: cabeçalho, linhas da memória, resumo das verificações e referências."""
        texto = ['=' * LARGURA, titulo, subtitulo, f'Gerada em {data} pela ferramenta memoria.py', '=' * LARGURA]
        texto += self.linhas

        # resumo das verificações
        texto += ['', '', '=' * LARGURA, 'RESUMO DAS VERIFICAÇÕES', '=' * LARGURA, '']
        for nome, resultado, criterio, atende in self.resultados:
            texto += quebra(frase(nome, resultado, criterio, atende), '  - ', '    ')

        # referências citadas, em ordem alfabética
        referencias = []
        for r in self.refs:
            referencias.append(REFERENCIAS[r])
        referencias.sort()
        texto += ['', '', '=' * LARGURA, 'REFERÊNCIAS', '=' * LARGURA]
        for ref in referencias:
            texto.append('')
            texto += quebra(ref)

        # grava o arquivo: cada item da lista é uma linha
        with open(arquivo, 'w', encoding='utf-8') as arq:
            for linha in texto:
                arq.write(linha + '\n')


# =====================================================================================================================
# 1) CAPACIDADE DE CORRENTE
# =====================================================================================================================
def coef_tabela1(Re, RR):
    """Retorna B2 e m2 da Equação (19) - Tabela 1."""
    if Re <= 2650:
        return 0.641, 0.471, 'Re ≤ 2650'
    if RR <= 0.05:
        return 0.178, 0.633, 'Re > 2650 e RR ≤ 0,05'
    return 0.048, 0.800, 'Re > 2650 e RR > 0,05'


def coef_tabela2_angulo(phi):
    """Retorna A1, B2 e m1 da Equação (21) - Tabela 2."""
    if phi <= 24:
        return 0.42, 0.68, 1.08
    return 0.42, 0.58, 0.90


def coef_tabela2_natural(GrNpra):
    """Coeficientes A2 e m2 da Equação (23) - Tabela 2."""
    if GrNpra <= 1e4:
        return 0.850, 0.188
    return 0.480, 0.250


def balanco_termico(Tc, cond, amb):
    """Parcelas do balanço térmico na temperatura Tc - Equações (4), (6) e (13) a (25).
    Devolve o dicionário r com todos os valores calculados, que depois são escritos na memória."""
    D = cond['D']
    d = cond['d']
    Ta = amb['Ta']
    V = amb['V']
    r = {'Tc': Tc}
    r['Tf'] = (Tc + Ta) / 2                                   # (13)
    r['lam'] = 2.42e-2 + 7.2e-5 * r['Tf']                     # (14)
    r['nu'] = 1.32e-5 + 9.5e-8 * r['Tf']                      # (15)
    r['DRA'] = math.exp(-1.16e-4 * amb['H'])                  # (16)
    r['Re'] = r['DRA'] * V * D / r['nu']                      # (18)
    r['RR'] = d / (2 * (D - 2 * d))                           # (20)
    # a função devolve três valores, que vão para três chaves do dicionário
    r['B2'], r['m2'], r['faixa'] = coef_tabela1(r['Re'], r['RR'])
    r['Nu90'] = r['B2'] * r['Re'] ** r['m2']                  # (19)
    r['Gr'] = D ** 3 * (Tc - Ta) * G / ((r['Tf'] + 273) * r['nu'] ** 2)       # (22)
    r['Npra'] = 0.715 - 2.5e-4 * r['Tf']                                      # (22)
    r['A2'], r['m2n'] = coef_tabela2_natural(r['Gr'] * r['Npra'])
    r['Nu_nat'] = r['A2'] * (r['Gr'] * r['Npra']) ** r['m2n']                 # (23)
    if V >= 0.5:
        r['phi'] = amb['phi']
    else:
        r['phi'] = 45.0                                       # vento abaixo de 0,5 m/s: ângulo de 45°
    r['A1'], r['B2a'], r['m1'] = coef_tabela2_angulo(r['phi'])
    r['Nu_phi'] = r['Nu90'] * (r['A1'] + r['B2a'] * math.sin(math.radians(r['phi'])) ** r['m1'])    # (21)
    if V >= 0.5:
        r['Nu'] = r['Nu_phi']
    else:                                       # o maior entre Nu45, 0,55·Nu90 e o da convecção natural
        r['Nu_055'] = 0.55 * r['Nu90']
        r['Nu'] = max(r['Nu_phi'], r['Nu_055'], r['Nu_nat'])
    r['Pc'] = math.pi * r['lam'] * (Tc - Ta) * r['Nu']                                               # (17)
    r['Pr'] = math.pi * D * amb['eps'] * SIGMA * ((Tc + 273) ** 4 - (Ta + 273) ** 4)                 # (24)
    r['Qs'] = amb['alfa_s'] * amb['RS'] * D                                                           # (25)
    r['R'] = cond['R20'] * (1 + cond['alfa'] * (Tc - 20))                                            # (4) ou (6)
    return r


# conversão da corrente contínua em corrente alternada - Equações (7) a (12) (ANEEL, 2025)
POLI_10 = [25.62, -133.9, 288.8, -334.5, 226.5, -89.73, 19.31, -1.744]   # Equação (10): 0,742 < Ik <= 2,486
POLI_11 = [2.978, -22.02, 24.87, -11.64, 2.973, -0.4135, 0.02445]          # Equação (11): 2,486 < Ik <= 3,908


def polinomio(coef, x):
    """Polinômio coef[0] + coef[1]·x + coef[2]·x² + ..."""
    soma = 0
    for k in range(len(coef)):
        soma += coef[k] * x ** k
    return soma


def cc_para_ca(I_cc, cond):
    """Corrente alternada a partir da contínua. Devolve 4 valores: I_ca, Ik, número da equação e valor do polinômio
    (None quando não se aplica)."""
    if cond['camadas'] == 3:
        return I_cc / math.sqrt(1.0123 + 2.36e-5), None, 7, None              # (7)
    Ik = I_cc / cond['A']                                                       # (8)
    if Ik <= 0.742:
        return I_cc, Ik, 9, None                                                # (9)
    if Ik <= 2.486:
        p = polinomio(POLI_10, Ik)
        return I_cc / math.sqrt(1 + 0.02 * p), Ik, 10, p                       # (10)
    if Ik <= 3.908:
        p = polinomio(POLI_11, Ik)
        return I_cc / math.sqrt(1 + 0.02 * p), Ik, 11, p                       # (11)
    return I_cc / math.sqrt(1.1), Ik, 12, None                                  # (12)


def ca_para_cc(I_ca, cond):
    """Inverte a conversão (para calcular a temperatura com uma corrente alternada informada)."""
    if cond['camadas'] == 3:
        return I_ca * math.sqrt(1.0123 + 2.36e-5)
    # uma e duas camadas: bisseção, procurando a corrente contínua que dá a corrente alternada I_ca
    baixo = 0.5 * I_ca
    alto = 2.0 * I_ca
    while alto - baixo > 1e-4:                 # para quando o intervalo fica menor que 10^-4 A
        meio = (baixo + alto) / 2
        I_ca_meio = cc_para_ca(meio, cond)[0]          # [0]: só o primeiro dos 4 valores devolvidos (a corrente)
        if I_ca_meio < I_ca:
            baixo = meio
        else:
            alto = meio
    return (baixo + alto) / 2


def ampacidade(Tc, cond, amb):
    """Equação (3): corrente que leva o condutor à temperatura Tc (em CC, convertida pelas Equações (7) a (12))."""
    r = balanco_termico(Tc, cond, amb)
    calor = r['Pc'] + r['Pr'] - r['Qs']
    if calor <= 0:                  # o sol já aquece o condutor acima de Tc: não existe corrente
        r['I'] = None
        r['I_ca'] = None
        return r
    r['I'] = math.sqrt(calor / r['R'])
    if cond['tipo_R'] == 'cc':
        r['I_cc'] = r['I']
        r['I_ca'], r['Ik'], r['eq_conv'], r['poli'] = cc_para_ca(r['I_cc'], cond)
    else:
        r['I_ca'] = r['I']
    return r


def funcao_26(Tc, I, cond, amb):
    """Equação (26): f(Tc) = Pc + Pr − Qs − I²·R(Tc). A temperatura do condutor é a raiz, f(Tc) = 0."""
    r = balanco_termico(Tc, cond, amb)
    return r['Pc'] + r['Pr'] - r['Qs'] - I ** 2 * r['R']


def temperatura_condutor(I_ca, cond, amb, T_max=300.0):
    """Temperatura do condutor para a corrente I_ca: raiz da Equação (26) pelo método da bisseção."""
    if cond['tipo_R'] == 'cc':
        I = ca_para_cc(I_ca, cond)
    else:
        I = I_ca
    baixo = amb['Ta'] 
    alto = T_max
    if funcao_26(baixo, I, cond, amb) * funcao_26(alto, I, cond, amb) > 0:      # f não muda de sinal: sem raiz
        erro(f'a corrente de {numero_br(I_ca, 1)} A leva o condutor acima de {numero_br(T_max, 0)} °C.')
    iteracoes = 0
    while alto - baixo > 1e-4:
        meio = (baixo + alto) / 2
        if funcao_26(baixo, I, cond, amb) * funcao_26(meio, I, cond, amb) <= 0:    # a raiz está na metade de baixo
            alto = meio
        else:                                                                    # a raiz está na metade de cima
            baixo = meio
        iteracoes += 1
    return (baixo + alto) / 2, iteracoes


def escreve_balanco(mem, r, cond, amb):
    """Escreve na memória todas as contas do balanço térmico em uma temperatura."""
    Tc = r['Tc']
    Ta = amb['Ta']
    mem.conta(13, 'Temperatura de filme', 'Tf', '(Tc + Ta)/2', f'({numero_br(Tc, 1)} + {numero_br(Ta, 1)})/2',
              r['Tf'], '°C')
    mem.conta(14, 'Condutividade térmica do ar', 'λf', '2,42×10⁻² + 7,2×10⁻⁵·Tf',
              f'2,42×10⁻² + 7,2×10⁻⁵ × {numero_br(r["Tf"])}', r['lam'], 'W/(m·°C)', 5)
    mem.conta(15, 'Viscosidade cinemática do ar', 'νf', '1,32×10⁻⁵ + 9,5×10⁻⁸·Tf',
              f'1,32×10⁻⁵ + 9,5×10⁻⁸ × {numero_br(r["Tf"])}', r['nu'], 'm²/s')
    mem.conta(16, 'Densidade relativa do ar', 'DRA', 'exp(−1,16×10⁻⁴·H)',
              f'exp(−1,16×10⁻⁴ × {numero_br(amb["H"], 0)})', r['DRA'], '', 4)
    if amb['V'] > 0:
        valores = (f'{numero_br(r["DRA"], 4)} × {numero_br(amb["V"])} × {numero_br(cond["D"], 5)} / '
                   f'{numero_br(r["nu"])}')
        mem.conta(18, 'Número de Reynolds', 'Re', 'DRA·V·D/νf', valores, r['Re'], '', 1)
        valores = (f'{numero_br(cond["d"], 5)} / [2 × ({numero_br(cond["D"], 5)} − 2 × '
                   f'{numero_br(cond["d"], 5)})]')
        mem.conta(20, 'Rugosidade do condutor', 'RR', 'd/[2·(D − 2d)]', valores, r['RR'], '', 4)
        nome = (f'Número de Nusselt com o vento perpendicular (Tabela 1, {r["faixa"]}: '
                f'B2 = {numero_br(r["B2"], 3)} e m2 = {numero_br(r["m2"], 3)})')
        valores = f'{numero_br(r["B2"], 3)} × {numero_br(r["Re"], 1)}^{numero_br(r["m2"], 3)}'
        mem.conta(19, nome, 'Nu90', 'B2·Re^m2', valores, r['Nu90'], '', 3)
        if r['Re'] <= 1e2 or r['Re'] > 5e4:
            mem.texto(f'ATENÇÃO: Re = {numero_br(r["Re"], 1)}, fora da faixa de validade da Tabela 1 '
                      f'(10² < Re ≤ 5×10⁴).')
    angulo = f'Tabela 2: A1 = {numero_br(r["A1"])}, B2 = {numero_br(r["B2a"])} e m1 = {numero_br(r["m1"])}'
    if amb['V'] >= 0.5:
        valores = (f'{numero_br(r["Nu90"], 3)} × [{numero_br(r["A1"])} + {numero_br(r["B2a"])} × '
                   f'(sen {numero_br(r["phi"], 0)}°)^{numero_br(r["m1"])}]')
        mem.conta(21, f'Número de Nusselt para o ângulo do vento ({angulo})', 'Nuφ', 'Nu90·[A1 + B2·(sen φ)^m1]',
                  valores, r['Nu'], '', 3)
    else:
        if amb['V'] > 0:
            mem.texto(f'Vento abaixo de 0,5 m/s: o número de Nusselt é o maior entre o do ângulo de 45°, 0,55 vezes o '
                      f'do vento perpendicular e o da convecção natural ({mem.cita("ANEEL, 2025")}).')
            valores = (f'{numero_br(r["Nu90"], 3)} × [{numero_br(r["A1"])} + {numero_br(r["B2a"])} × '
                       f'(sen 45°)^{numero_br(r["m1"])}]')
            mem.conta(21, f'Número de Nusselt com φ = 45° ({angulo})', 'Nu45', 'Nu90·[A1 + B2·(sen 45°)^m1]',
                      valores, r['Nu_phi'], '', 3)
            mem.conta(None, '0,55 vezes o número de Nusselt do vento perpendicular', '0,55·Nu90',
                      f'0,55 × {numero_br(r["Nu90"], 3)}', None, r['Nu_055'], '', 3)
        else:
            mem.texto('Ar parado: o número de Nusselt é o da convecção natural.')
        valores = (f'{numero_br(cond["D"], 5)}³ × ({numero_br(Tc, 1)} − {numero_br(Ta, 1)}) × {numero_br(G, 3)} / '
                   f'[({numero_br(r["Tf"])} + 273) × ({numero_br(r["nu"])})²]')
        mem.conta(22, 'Número de Grashof', 'Gr', 'D³·(Tc − Ta)·g / [(Tf + 273)·νf²]', valores, r['Gr'], '', 1)
        mem.conta(22, 'Número de Prandtl', 'Npra', '0,715 − 2,5×10⁻⁴·Tf', f'0,715 − 2,5×10⁻⁴ × {numero_br(r["Tf"])}',
                  r['Npra'], '', 4)
        nome = (f'Número de Nusselt da convecção natural (Tabela 2: A2 = {numero_br(r["A2"], 3)} e '
                f'm2 = {numero_br(r["m2n"], 3)})')
        valores = (f'{numero_br(r["A2"], 3)} × ({numero_br(r["Gr"], 1)} × {numero_br(r["Npra"], 4)})^'
                   f'{numero_br(r["m2n"], 3)}')
        mem.conta(23, nome, 'Nunat', 'A2·(Gr·Npra)^m2', valores, r['Nu_nat'], '', 3)
        GrNpra = r['Gr'] * r['Npra']
        if GrNpra < 1e2 or GrNpra > 1e6:
            mem.texto(f'ATENÇÃO: Gr·Npra = {numero_br(GrNpra, 1)}, fora da faixa de validade da Tabela 2 '
                      f'(10² ≤ Gr·Npra ≤ 10⁶).')
        mem.texto(f'Número de Nusselt adotado (o maior): Nu = {numero_br(r["Nu"], 3)}.')
    valores = (f'π × {numero_br(r["lam"], 5)} × ({numero_br(Tc, 1)} − {numero_br(Ta, 1)}) × '
               f'{numero_br(r["Nu"], 3)}')
    mem.conta(17, 'Calor perdido por convecção', 'Pc', 'π·λf·(Tc − Ta)·Nu', valores, r['Pc'], 'W/m')
    valores = (f'π × {numero_br(cond["D"], 5)} × {numero_br(amb["eps"])} × 5,67×10⁻⁸ × [({numero_br(Tc, 1)} + 273)⁴ − '
               f'({numero_br(Ta, 1)} + 273)⁴]')
    mem.conta(24, 'Calor perdido por radiação', 'Pr', 'π·D·ε·σ·[(Tc + 273)⁴ − (Ta + 273)⁴]', valores, r['Pr'], 'W/m')
    valores = f'{numero_br(amb["alfa_s"])} × {numero_br(amb["RS"], 0)} × {numero_br(cond["D"], 5)}'
    mem.conta(25, 'Calor ganho por radiação solar', 'Qs', 'αs·RS·D', valores, r['Qs'], 'W/m')
    valores_R = f'{numero_br(cond["R20"])} × [1 + {numero_br(cond["alfa"], 5)} × ({numero_br(Tc, 1)} − 20)]'
    valores_I = f'√[({numero_br(r["Pc"])} + {numero_br(r["Pr"])} − {numero_br(r["Qs"])}) / {numero_br(r["R"])}]'
    if cond['tipo_R'] == 'cc':
        mem.conta(6, 'Resistência em corrente contínua na temperatura do condutor', 'Rcc(Tc)',
                  'Rcc·[1 + αcc·(Tc − 20)]', valores_R, r['R'], 'Ω/m')
        mem.conta(3, 'Corrente contínua, com Qj pela Equação (5)', 'Icc', '√[(Pc + Pr − Qs)/Rcc(Tc)]', valores_I,
                  r['I_cc'], 'A')
        escreve_conversao(mem, r, cond)
    else:
        mem.conta(4, 'Resistência na temperatura do condutor', 'R(Tc)', 'Rca·[1 + αca·(Tc − 20)]', valores_R, r['R'],
                  'Ω/m')
        mem.conta(3, 'Ampacidade do subcondutor', 'I', '√[(Pc + Pr − Qs)/R(Tc)]', valores_I, r['I_ca'], 'A')


def escreve_conversao(mem, r, cond):
    """Conversão da corrente contínua em alternada na memória - Equações (7) a (12)."""
    eq = r['eq_conv']
    Icc = r['I_cc']
    if eq == 7:
        mem.conta(7, 'Corrente alternada, condutor de três camadas', 'Ica', 'Icc/√(1,0123 + 2,36×10⁻⁵)',
                  f'{numero_br(Icc)} / √(1,0123 + 2,36×10⁻⁵)', r['I_ca'], 'A', ref='ANEEL, 2025')
        return
    mem.conta(8, 'Densidade de corrente', 'Ik', 'Icc/A', f'{numero_br(Icc)} / {numero_br(cond["A"], 1)}', r['Ik'],
              'A/mm²', 4)
    if eq == 9:
        mem.conta(9, 'Corrente alternada, com Ik ≤ 0,742', 'Ica', 'Icc', None, r['I_ca'], 'A')
    elif eq == 12:
        mem.conta(12, 'Corrente alternada, com Ik > 3,908', 'Ica', 'Icc/(1,1)^(1/2)', f'{numero_br(Icc)} / (1,1)^(1/2)',
                  r['I_ca'], 'A')
    else:
        if eq == 10:
            faixa = '0,742 < Ik ≤ 2,486'
            coef = POLI_10
        else:
            faixa = '2,486 < Ik ≤ 3,908'
            coef = POLI_11
        # escreve o polinômio por extenso: 25,62 − 133,9·Ik + 288,8·Ik^2 ...
        termos = []
        for k in range(len(coef)):
            c = coef[k]
            numero = f'{abs(c):g}'.replace('.', ',')
            if k == 0:
                termos.append(numero)
            else:
                if c >= 0:
                    sinal = '+ '
                else:
                    sinal = '− '
                if k == 1:
                    potencia = '·Ik'
                else:
                    potencia = f'·Ik^{k}'
                termos.append(sinal + numero + potencia)
        mem.conta(eq, f'Polinômio da faixa {faixa}', 'p(Ik)', ' '.join(termos), None, r['poli'], '', 4)
        mem.conta(eq, f'Corrente alternada, com {faixa}', 'Ica', 'Icc/[1 + 0,02·p(Ik)]^(1/2)',
                  f'{numero_br(Icc)} / [1 + 0,02 × {numero_br(r["poli"], 4)}]^(1/2)', r['I_ca'], 'A', ref='ANEEL, 2025')


def modulo_ampacidade(dados, mem, pasta):
    """Ampacidade nas temperaturas de projeto, curva de ampacidade e, se houver, verificação e temperatura."""
    c_in = dados['condutor']
    a_in = dados.get('ambiente', {})          # .get com {}: se não houver o bloco "ambiente", usa um dicionário vazio
    op = dados['capacidade_corrente']
    prem = []
    mat = MATERIAIS[c_in.get('material', 'aluminio')]
    tipo_R = c_in.get('resistencia_tipo', 'ca')
    alfa = c_in.get('coeficiente_temperatura')
    if alfa is None:
        alfa = mat['alfa']
        prem.append(f'Coeficiente de temperatura da resistência: valor não informado, adotado o do {mat["nome"]}, '
                    f'{numero_br(alfa, 5)} °C⁻¹ (Tabela 3; {mem.cita("CIGRE, 2002")}).')
    R = obrigatorio(c_in, 'resistencia_ohm_km', 'a resistência do condutor') / 1000          # ohm/m
    T_R = c_in.get('resistencia_temperatura_C', 20)
    R20 = R / (1 + alfa * (T_R - 20))
    if T_R != 20:
        if tipo_R == 'ca':
            nome_R = 'corrente alternada'
            eq_R = 4
        else:
            nome_R = 'corrente contínua'
            eq_R = 6
        prem.append(f'Resistência em {nome_R} informada a {numero_br(T_R, 0)} °C ({numero_br(R * 1000, 4)} Ω/km), '
                    f'referida a 20 °C pela Equação ({eq_R}): {numero_br(R20 * 1000, 5)} Ω/km.')
    cond = {'nome': c_in.get('nome', 'condutor'),
            'D': obrigatorio(c_in, 'diametro_mm', 'o diâmetro do condutor') / 1000,
            'd': obrigatorio(c_in, 'diametro_fio_externo_mm', 'o diâmetro dos fios da camada externa') / 1000,
            'R20': R20,
            'alfa': alfa,
            'tipo_R': tipo_R,
            'camadas': c_in.get('camadas_aluminio'),
            'A': c_in.get('secao_nominal_mm2')}
    if tipo_R == 'cc':
        if cond['camadas'] not in (1, 2, 3):
            erro('com a resistência em corrente contínua, informe o número de camadas de fios de alumínio '
                 '("camadas_aluminio" = 1, 2 ou 3), que define a conversão para corrente alternada.')
        if cond['camadas'] != 3 and not cond['A']:
            erro('para condutores de uma ou duas camadas, informe a seção nominal ("secao_nominal_mm2").')
    amb = {}
    amb['Ta'] = obrigatorio(a_in, 'temperatura_C', 'a temperatura ambiente')
    amb['H'] = obrigatorio(a_in, 'altitude_m', 'a altitude')
    amb['V'] = valor_ou_padrao(mem, a_in, 'vento_m_s', 1.0, 'Velocidade do vento', 'm/s', 'ONS, 2026', prem,
                               'item 3.1.1')
    amb['RS'] = valor_ou_padrao(mem, a_in, 'radiacao_W_m2', 1000, 'Radiação solar global', 'W/m²', 'ANEEL, 2025',
                                prem, 'Anexo II, item 5.1')
    amb['eps'] = valor_ou_padrao(mem, a_in, 'emissividade', 0.5, 'Emissividade', '', 'ANEEL, 2025', prem,
                                 'Anexo II, item 4.2')
    amb['alfa_s'] = valor_ou_padrao(mem, a_in, 'absortividade', 0.5, 'Absortividade', '', 'ANEEL, 2025', prem,
                                    'Anexo II, item 5.2')
    amb['phi'] = valor_ou_padrao(mem, a_in, 'angulo_vento_graus', 90, 'Ângulo do vento', '°', 'ANEEL, 2025', prem,
                                 'Anexo II, item 3.1.5', 'vento perpendicular ao condutor')
    n = dados.get('feixe', {}).get('subcondutores', 1)
    Tn = obrigatorio(op, 'temperatura_normal_C', 'a temperatura máxima do regime normal')
    Te = obrigatorio(op, 'temperatura_emergencia_C', 'a temperatura máxima do regime de emergência')

    # coerência dos dados
    if cond['D'] <= 0 or cond['d'] <= 0 or cond['d'] >= cond['D'] / 2 or R20 <= 0:
        erro('o diâmetro e a resistência do condutor devem ser positivos, e o diâmetro dos fios da camada externa, '
             'menor que o raio do condutor.')
    if (amb['eps'] < 0 or amb['eps'] > 1 or amb['alfa_s'] < 0 or amb['alfa_s'] > 1
            or amb['phi'] < 0 or amb['phi'] > 90):
        erro('a emissividade e a absortividade devem estar entre 0 e 1, e o ângulo do vento, entre 0° e 90°.')
    if amb['V'] < 0 or amb['RS'] < 0 or amb['H'] < 0:
        erro('a velocidade do vento, a radiação solar e a altitude não podem ser negativas.')
    if Tn <= amb['Ta'] or Te < Tn:
        erro('as temperaturas de projeto devem ser maiores que a ambiente, e a de emergência, maior ou igual à normal.')

    mem.secao('Capacidade de corrente')
    mem.texto(f'Modelo da capacidade operativa da ANEEL, baseado na Electra nº 144: Equações (1) a (26) e Tabelas 1 e 2 '
              f'do TCC ({mem.cita("ANEEL, 2025", "CIGRE, 1992")}).')
    mem.premissas_do_modulo(prem)
    lista = [['Condutor', '', cond['nome'], ''],
             ['Diâmetro do condutor', 'D', numero_br(cond['D'] * 1000), 'mm'],
             ['Diâmetro dos fios da camada externa', 'd', numero_br(cond['d'] * 1000), 'mm'],
             [f'Resistência a 20 °C ({tipo_R.upper()})', f'R{tipo_R}', numero_br(R20 * 1000, 5), 'Ω/km'],
             ['Coeficiente de temperatura', f'α{tipo_R}', numero_br(alfa, 5), '°C⁻¹'],
             ['Subcondutores por fase', 'n', str(n), ''],
             ['Temperatura ambiente', 'Ta', numero_br(amb['Ta'], 1), '°C'],
             ['Altitude', 'H', numero_br(amb['H'], 0), 'm'],
             ['Velocidade do vento', 'V', numero_br(amb['V']), 'm/s'],
             ['Ângulo do vento', 'φ', numero_br(amb['phi'], 0), '°'],
             ['Radiação solar global', 'RS', numero_br(amb['RS'], 0), 'W/m²'],
             ['Emissividade', 'ε', numero_br(amb['eps']), ''],
             ['Absortividade', 'αs', numero_br(amb['alfa_s']), ''],
             ['Temperatura máxima no regime normal', 'Tc,n', numero_br(Tn, 0), '°C'],
             ['Temperatura máxima no regime de emergência', 'Tc,e', numero_br(Te, 0), '°C']]
    if tipo_R == 'cc':
        lista.append(['Camadas de fios de alumínio', '', str(cond['camadas']), ''])
        if cond['A']:
            lista.append(['Seção nominal', 'A', numero_br(cond['A'], 1), 'mm²'])
    mem.dados(lista)

    # ampacidade nos dois regimes; res['normal'] e res['de emergência'] guardam o dicionário r de cada um
    res = {}
    regimes = [['normal', Tn], ['de emergência', Te]]
    for regime, Tc in regimes:
        mem.subsecao(f'Ampacidade no regime {regime} (Tc = {numero_br(Tc, 0)} °C)')
        r = ampacidade(Tc, cond, amb)
        if r['I_ca'] is None:
            erro(f'a {numero_br(Tc, 0)} °C o calor perdido não supera o ganho solar; reveja as temperaturas de projeto.')
        escreve_balanco(mem, r, cond, amb)
        r['I_fase'] = n * r['I_ca']
        if n > 1:
            mem.conta(None, 'Capacidade de corrente da fase', 'Ifase', 'n·I', f'{n} × {numero_br(r["I_ca"])}',
                      r['I_fase'], 'A', 0)
        res[regime] = r

    # curva de ampacidade: Equação (3) de grau em grau, de Ta + 1 até o fim da curva (150 °C, se não informado)
    temps = []
    correntes = []
    T_inicio = int(amb['Ta']) + 1
    T_fim = int(op.get('curva_ate_C', 150))
    for T in range(T_inicio, T_fim + 1):
        I = ampacidade(T, cond, amb)['I_ca']
        if I is not None:
            temps.append(T)
            correntes.append(I)
    mem.subsecao('Curva de ampacidade')
    mem.texto('Equação (3) calculada de grau em grau, da temperatura ambiente até o fim da curva. A tabela mostra um '
              'ponto a cada 5 °C; a figura usa todos os pontos.')
    pontos = []
    for i in range(len(temps)):
        T = temps[i]
        I = correntes[i]
        if T % 5 == 0:                          # % é o resto da divisão: só as temperaturas múltiplas de 5
            pontos.append([numero_br(T, 0), numero_br(I, 0), numero_br(n * I, 0)])
    mem.tabela('Ampacidade em função da temperatura do condutor', ['Tc (°C)', 'Subcondutor (A)', 'Fase (A)'], pontos)
    arquivo = figura_curva_ampacidade(temps, correntes, n, Tn, res['normal']['I_ca'], Te, res['de emergência']['I_ca'],
                                      os.path.join(pasta, 'curva_ampacidade.png'))
    mem.figura(arquivo, f'Ampacidade em função da temperatura do condutor ({cond["nome"]})')

    # temperatura do condutor para uma corrente informada (opcional)
    if op.get('corrente_para_temperatura_A'):
        I = op['corrente_para_temperatura_A']
        mem.subsecao(f'Temperatura do condutor para a corrente de {numero_br(I, 1)} A')
        Tc, iteracoes = temperatura_condutor(I, cond, amb, op.get('limite_busca_C', 300))
        if cond['tipo_R'] == 'cc':
            mem.texto(f'Corrente contínua equivalente, pela inversão das Equações (7) a (12): Icc = '
                      f'{numero_br(ca_para_cc(I, cond))} A.')
        mem.texto(f'Raiz da Equação (26), f(Tc) = Pc + Pr − Qs − I²·R(Tc) = 0, pelo método da bisseção ({iteracoes} '
                  f'iterações): Tc = {numero_br(Tc)} °C.')
        mem.verificacao(f'Temperatura do condutor para {numero_br(I, 0)} A', f'Tc = {numero_br(Tc, 1)} °C',
                        'informativo', None)

    # verificação: compara a capacidade da fase com as correntes exigidas, se informadas
    In = res['normal']['I_fase']
    Ie = res['de emergência']['I_fase']
    texto_n = f'subcondutor {numero_br(res["normal"]["I_ca"], 0)} A; fase {numero_br(In, 0)} A'
    texto_e = f'subcondutor {numero_br(res["de emergência"]["I_ca"], 0)} A; fase {numero_br(Ie, 0)} A'
    mem.subsecao('Verificação')
    if op.get('corrente_longa_A') and op.get('corrente_curta_A'):
        I_LD = op['corrente_longa_A']
        I_CD = op['corrente_curta_A']
        mem.verificacao(f'Capacidade de corrente, regime normal ({numero_br(Tn, 0)} °C)', texto_n,
                        f'fase ≥ {numero_br(I_LD, 0)} A', In >= I_LD)
        mem.verificacao(f'Capacidade de corrente, regime de emergência ({numero_br(Te, 0)} °C)', texto_e,
                        f'fase ≥ {numero_br(I_CD, 0)} A', Ie >= I_CD)
    else:
        mem.texto('Correntes exigidas não informadas: a memória apresenta as ampacidades sem verificar o critério.')
        mem.verificacao(f'Capacidade de corrente, regime normal ({numero_br(Tn, 0)} °C)', texto_n,
                        'correntes exigidas não informadas', None)
        mem.verificacao(f'Capacidade de corrente, regime de emergência ({numero_br(Te, 0)} °C)', texto_e,
                        'correntes exigidas não informadas', None)
    res['n'] = n
    return res


# =====================================================================================================================
# 2) SUPORTABILIDADE DE CURTO-CIRCUITO - CIGRE TB 207 (2002) e IEEE Std 80 (2015)
# =====================================================================================================================
def fator_decremento(t, XR, f):
    """Equação (34): constante de tempo e fator de decremento."""
    tau = XR / (2 * math.pi * f)
    Df = math.sqrt(1 + tau / t * (1 - math.exp(-2 * t / tau)))
    return tau, Df


def parametros_cabo(cabo):
    """Seções, resistividade, coeficiente de temperatura e K = A·(A1·γ1·c1 + A2·γ2·c2) de um cabo (CIGRE, 2002).
    Material 1: não ferroso (alumínio ou liga). Material 2: aço ou aço aluminizado."""
    if cabo.get('mat1'):
        m1 = MATERIAIS[cabo['mat1']]
    else:
        m1 = None
    if cabo.get('mat2'):
        m2 = MATERIAIS[cabo['mat2']]
    else:
        m2 = None

    # A: seção por onde passa a corrente; cond: material que conduz a corrente
    if cabo['tipo'] == 'alma_aco':              # cabo com alma de aço: a corrente circula só no alumínio
        A = cabo['A1']
        A1 = cabo['A1']
        A2 = cabo['A2']
        cond = m1
    elif m2 is not None:                        # cabo só de aço
        A = cabo['A2']
        A1 = 0.0
        A2 = cabo['A2']
        cond = m2
        m1 = None
    else:                                       # cabo só de alumínio ou de liga
        A = cabo['A1']
        A1 = cabo['A1']
        A2 = 0.0
        cond = m1
        m2 = None

    p = {'A': A, 'A1': A1, 'A2': A2}
    if cabo.get('alfa'):
        p['alfa'] = cabo['alfa']
    else:
        p['alfa'] = cond['alfa']

    if cabo.get('rho'):
        p['rho'] = cabo['rho']
        p['origem_rho'] = 'informada'
    elif cabo.get('R20'):
        p['rho'] = cabo['R20'] * A
        p['origem_rho'] = 'obtida da resistência do fabricante, ρ = R·A'
    else:
        p['rho'] = cond['rho']
        p['origem_rho'] = f'do material ({cond["nome"]})'

    # massa específica e calor específico de cada material (zero se o material não existe no cabo)
    if m1 is not None:
        p['g1'] = m1['gama']
        p['c1'] = m1['c']
    else:
        p['g1'] = 0
        p['c1'] = 0
    if m2 is not None:
        p['g2'] = m2['gama']
        p['c2'] = m2['c']
    else:
        p['g2'] = 0
        p['c2'] = 0
    p['K'] = A * (A1 * p['g1'] * p['c1'] + A2 * p['g2'] * p['c2'])
    return p


def temperatura_final(I, t, T1, p):
    """Equação (32)."""
    expoente = I ** 2 * p['rho'] * p['alfa'] * t / p['K']
    return ((1 + p['alfa'] * (T1 - 20)) * math.exp(expoente) - 1) / p['alfa'] + 20


def corrente_admissivel(t, T1, T2, p):
    """Equação (33)."""
    a = p['alfa']
    return math.sqrt(p['K'] / (p['rho'] * a * t) * math.log((1 + a * (T2 - 20)) / (1 + a * (T1 - 20))))


def modulo_curto(dados, mem):
    """Verificação de cada cabo à corrente de falta."""
    d = dados['curto_circuito']
    a_in = dados.get('ambiente', {})
    falta = d['falta']
    prem = []
    If = obrigatorio(falta, 'corrente_kA', 'a corrente de falta') * 1000
    t = obrigatorio(falta, 'duracao_s', 'a duração da falta')
    f = valor_ou_padrao(mem, falta, 'frequencia_Hz', 60, 'Frequência', 'Hz', 'frequência nominal do SIN', prem)
    if If <= 0 or t <= 0:
        erro('a corrente e a duração da falta devem ser positivas.')
    if falta.get('observacao'):
        prem.append(falta['observacao'])
    XR = falta.get('relacao_X_R')
    if XR is None:
        prem.append(f'Relação X/R: valor não informado, adotado Df = 1, admitido pelo IEEE Std 80 para faltas de 30 '
                    f'ciclos ou mais ({mem.cita("IEEE, 2015")}, item 15.10).')
        if t * f < 30:
            prem.append(f'ATENÇÃO: a falta dura {numero_br(t * f, 1)} ciclos, menos que 30; informe a relação X/R.')
    elif XR <= 0:
        erro('a relação X/R deve ser positiva.')

    mem.secao('Suportabilidade de curto-circuito')
    mem.texto(f'Aquecimento adiabático da CIGRE TB 207 e fator de decremento do IEEE Std 80: Equações (27) a (35) do '
              f'TCC ({mem.cita("CIGRE, 2002", "IEEE, 2015")}), com os critérios do ONS e da ABNT NBR 17140 '
              f'({mem.cita("ONS, 2026", "ABNT, 2023")}).')
    mem.premissas_do_modulo(prem)
    if XR:
        texto_XR = numero_br(XR, 1)
    else:
        texto_XR = 'não informada'
    mem.dados([['Corrente simétrica de falta', 'If', numero_br(If / 1000), 'kA'],
               ['Duração da falta', 't', numero_br(t), 's'],
               ['Relação X/R', 'X/R', texto_XR, ''],
               ['Frequência', 'f', numero_br(f, 0), 'Hz']])

    mem.subsecao('Corrente de falta equivalente')
    if XR:
        tau, Df = fator_decremento(t, XR, f)
        mem.conta(34, 'Constante de tempo', 'τ', '(X/R)/(2π·f)', f'{numero_br(XR, 1)} / (2π × {numero_br(f, 0)})', tau,
                  's', 5)
        valores = f'√[1 + ({numero_br(tau, 5)}/{numero_br(t)}) × (1 − e^(−2 × {numero_br(t)}/{numero_br(tau, 5)}))]'
        mem.conta(34, 'Fator de decremento', 'Df', '√[1 + (τ/t)·(1 − e^(−2t/τ))]', valores, Df, '', 4,
                  ref='IEEE, 2015')
    else:
        Df = 1.0
    Ieq = Df * If
    mem.conta(35, 'Corrente de falta equivalente', 'Ieq', 'Df·If', f'{numero_br(Df, 4)} × {numero_br(If, 0)}', Ieq,
              'A', 0)
    mem.conta(None, 'Integral de Joule da falta', 'Ieq²·t', f'({numero_br(Ieq / 1000, 3)} kA)² × {numero_br(t)} s',
              None, (Ieq / 1000) ** 2 * t, 'kA²·s', 2)

    resultados = []
    for c in d['cabos']:
        nome = c['nome']
        prem = []

        # temperatura inicial: para-raios na temperatura ambiente máxima; fase na temperatura máxima de operação
        T1 = c.get('temperatura_inicial_C')
        funcao = c.get('funcao', 'para-raios')
        if T1 is None and funcao == 'para-raios':
            T1 = a_in.get('temperatura_maxima_C')
            if T1 is None:
                T1 = a_in.get('temperatura_C')
            if T1 is None:
                erro('informe a temperatura ambiente máxima do projeto ("temperatura_maxima_C").')
            prem.append(f'Temperatura inicial: temperatura ambiente máxima do projeto, {numero_br(T1, 1)} °C '
                        f'({mem.cita("ABNT, 2023")}, item 13.7).')
        elif T1 is None:
            T1 = dados['capacidade_corrente']['temperatura_normal_C']
            prem.append(f'Temperatura inicial: temperatura máxima de operação, {numero_br(T1, 0)} °C '
                        f'({mem.cita("ABNT, 2023")}, item 13.7).')

        # temperatura limite: informada ou pela classe do cabo (tabela T_LIMITE)
        if c.get('temperatura_limite_C') is not None:
            T_lim = c['temperatura_limite_C']
            origem = 'informada'
        elif c.get('classe_limite') in T_LIMITE:
            T_lim = T_LIMITE[c['classe_limite']][0]                   # [0]: temperatura; [1]: referência
            origem = mem.cita(T_LIMITE[c['classe_limite']][1])
        else:
            erro(f'informe a temperatura limite ou a classe ("classe_limite") do cabo {nome}.')
        if T1 >= T_lim:
            erro(f'a temperatura inicial do cabo {nome} deve ser menor que a temperatura limite.')
        mem.subsecao(f'Cabo {nome}')
        mem.modulo = f'Curto-circuito, cabo {nome}'
        r = {'cabo': nome, 'T1': T1, 'T_lim': T_lim, 'I2t': Ieq ** 2 * t}

        # cabo verificado pela suportabilidade do fabricante (OPGW)
        if c.get('tipo') == 'fabricante':
            I2t_fab = obrigatorio(c, 'I2t_kA2s', f'a suportabilidade do cabo {nome}') * 1e6
            T1f = c.get('temperatura_inicial_fabricante_C')
            premissa = f'Suportabilidade informada pelo fabricante: {numero_br(I2t_fab / 1e6, 1)} kA²·s'
            if T1f:
                premissa = premissa + f', a partir de {numero_br(T1f, 0)} °C'
            premissa = premissa + f' ({mem.cita("ABNT, 2023")}).'
            prem.append(premissa)
            mem.premissas_do_modulo(prem)
            r['I_adm'] = math.sqrt(I2t_fab / t)
            # atende se a integral de Joule não passa a do fabricante e se a temperatura inicial não é maior que a dele
            temperatura_ok = True
            if T1f is not None and T1 > T1f:
                temperatura_ok = False
                mem.texto(f'ATENÇÃO: a temperatura inicial do projeto ({numero_br(T1, 0)} °C) é maior que a considerada '
                          f'pelo fabricante ({numero_br(T1f, 0)} °C).')
            r['atende'] = r['I2t'] <= I2t_fab and temperatura_ok
            mem.conta(None, 'Corrente admissível para a duração da falta', 'Iadm', '√[(I²t)fab/t]',
                      f'√[{numero_br(I2t_fab / 1e6, 1)}×10⁶ / {numero_br(t)}]', r['I_adm'], 'A', 0)
            resultado = (f'Ieq²·t = {numero_br(r["I2t"] / 1e6)} kA²·s ({numero_br(100 * r["I2t"] / I2t_fab, 0)} % da '
                         f'suportabilidade)')
            mem.verificacao(f'Curto-circuito, cabo {nome}', resultado,
                            f'Ieq²·t ≤ {numero_br(I2t_fab / 1e6, 1)} kA²·s (fabricante)', r['atende'])
            resultados.append(r)
            continue                            # passa para o próximo cabo

        # cabo com alma de aço ('alma_aco') ou de um só material ('homogeneo')
        if c.get('tipo') not in ('alma_aco', 'homogeneo'):
            erro(f'tipo do cabo {nome}: use "alma_aco", "homogeneo" ou "fabricante".')
        material = c.get('material', 'aluminio')
        ferroso = MATERIAIS[material]['aco']
        A = c.get('secao_mm2', 0)
        # seções e materiais: os informados ou, num cabo homogêneo, a seção inteira no material do cabo
        if c.get('secao_nao_ferrosa_mm2'):
            A1 = c['secao_nao_ferrosa_mm2']
        elif ferroso:
            A1 = 0
        else:
            A1 = A
        if c.get('secao_aco_mm2'):
            A2 = c['secao_aco_mm2']
        elif ferroso:
            A2 = A
        else:
            A2 = 0
        if c.get('material_nao_ferroso'):
            mat1 = c['material_nao_ferroso']
        elif ferroso:
            mat1 = None
        else:
            mat1 = material
        if c.get('material_aco'):
            mat2 = c['material_aco']
        elif ferroso:
            mat2 = material
        else:
            mat2 = None
        if c.get('resistividade_nohm_m'):
            rho = c['resistividade_nohm_m'] * 1e-9
        else:
            rho = None
        cabo = {'tipo': c['tipo'], 'A1': A1 / 1e6, 'A2': A2 / 1e6, 'mat1': mat1, 'mat2': mat2,
                'alfa': c.get('coeficiente_temperatura'), 'rho': rho}
        if cabo['A1'] + cabo['A2'] <= 0:
            erro(f'informe as seções do cabo {nome}.')

        # resistência informada: referida a 20 °C com o coeficiente de temperatura do material que conduz
        if c.get('resistencia_ohm_km') is not None:
            if c['resistencia_ohm_km'] <= 0:
                erro(f'a resistência do cabo {nome} deve ser positiva.')
            if c['tipo'] == 'alma_aco' or not cabo['mat2']:
                mat_R = cabo['mat1']
            else:
                mat_R = cabo['mat2']
            if cabo['alfa']:
                alfa_R = cabo['alfa']
            else:
                alfa_R = MATERIAIS[mat_R]['alfa']
            T_R = c.get('resistencia_temperatura_C', 20)
            cabo['R20'] = c['resistencia_ohm_km'] / 1000 / (1 + alfa_R * (T_R - 20))
            if T_R != 20:
                prem.append(f'Resistência informada a {numero_br(T_R, 0)} °C, referida a 20 °C pela variação linear com '
                            f'a temperatura: {numero_br(cabo["R20"] * 1000, 5)} Ω/km.')
        elif not cabo['rho']:
            erro(f'informe a resistência em corrente contínua do cabo {nome} ("resistencia_ohm_km").')

        p = parametros_cabo(cabo)
        prem.append(f'A = {numero_br(p["A"] * 1e6)} mm², A1 = {numero_br(p["A1"] * 1e6)} mm², '
                    f'A2 = {numero_br(p["A2"] * 1e6)} mm²; ρ = {numero_br(p["rho"] * 1e9, 3)} nΩ·m ({p["origem_rho"]}); '
                    f'α = {numero_br(p["alfa"], 4)} °C⁻¹ ({mem.cita("CIGRE, 2002")}).')
        prem.append(f'γ1 = {numero_br(p["g1"], 0)} kg/m³, c1 = {numero_br(p["c1"], 0)} J/(kg·°C), '
                    f'γ2 = {numero_br(p["g2"], 0)} kg/m³, c2 = {numero_br(p["c2"], 0)} J/(kg·°C) '
                    f'(Tabela 3; {mem.cita("CIGRE, 2002")}).')
        prem.append(f'Temperatura limite: {numero_br(T_lim, 0)} °C ({origem}).')
        mem.premissas_do_modulo(prem)

        expoente = Ieq ** 2 * p['rho'] * p['alfa'] * t / p['K']
        r['T2'] = temperatura_final(Ieq, t, T1, p)
        r['I_adm'] = corrente_admissivel(t, T1, T_lim, p)
        r['atende'] = r['T2'] <= T_lim

        # textos com os números de cada conta
        alfa_txt = numero_br(p['alfa'], 4)
        valores_K = (f'{numero_br(p["A"])} × ({numero_br(p["A1"])} × {numero_br(p["g1"], 0)} × '
                     f'{numero_br(p["c1"], 0)} + {numero_br(p["A2"])} × {numero_br(p["g2"], 0)} × '
                     f'{numero_br(p["c2"], 0)})')
        valores_32 = ('{[1 + ' + alfa_txt + ' × (' + numero_br(T1, 1) + ' − 20)] × exp(' + numero_br(expoente, 4)
                      + ') − 1} / ' + alfa_txt + ' + 20')
        valores_33 = ('√{' + numero_br(p['K'], 6) + ' / (' + numero_br(p['rho']) + ' × ' + alfa_txt + ' × '
                      + numero_br(t) + ') × ln[(1 + ' + alfa_txt + ' × (' + numero_br(T_lim, 0) + ' − 20))/(1 + '
                      + alfa_txt + ' × (' + numero_br(T1, 1) + ' − 20))]}')
        mem.conta(None, 'Termo das Equações (32) e (33)', 'K', 'A·(A1·γ1·c1 + A2·γ2·c2)', valores_K, p['K'],
                  'J·m/°C', 6)
        mem.conta(32, 'Temperatura final do cabo, com Ith = Ieq', 'T2', '{[1 + α·(T1 − 20)]·exp[Ith²·ρ·α·t/K] − 1}/α + 20',
                  valores_32, r['T2'], '°C', 1)
        mem.conta(33, 'Corrente admissível, com T2 = Tlim', 'Iadm',
                  '√{K/(ρ·α·t) · ln[(1 + α·(T2 − 20))/(1 + α·(T1 − 20))]}', valores_33, r['I_adm'], 'A', 0)
        mem.verificacao(f'Curto-circuito, cabo {nome}',
                        f'T2 = {numero_br(r["T2"], 1)} °C; Iadm = {numero_br(r["I_adm"] / 1000)} kA',
                        f'T2 ≤ Tlim = {numero_br(T_lim, 0)} °C', r['atende'])
        resultados.append(r)
    return resultados


# =====================================================================================================================
# 3) EFEITO CORONA VISUAL - RODRIGUES (2014), EPRI (2005) e IEEE (1979)
# =====================================================================================================================
def densidade_relativa(H, Ta):
    """Equações (37) e (38). Devolve δ e a pressão b."""
    b = 760 - 0.086 * H
    delta = 0.386 * b / (273 + Ta)
    return delta, b


def gradiente_critico(m, delta, r_cm):
    """Equação (36) - Miller (kV/cm, valor eficaz), com r em cm."""
    return 18.11 * m * delta * (1 + 0.54187 / math.sqrt(delta * r_cm))


def raio_feixe(n, s):
    """Equação (39): raio da circunferência dos subcondutores (EPRI, 2005)."""
    if n == 1:
        return 0.0
    return s / (2 * math.sin(math.pi / n))


def raio_equivalente(n, r, Rf):
    """Equação (40) (EPRI, 2005)."""
    if n == 1:
        return r
    return (n * r * Rf ** (n - 1)) ** (1 / n)


def posicoes_feixe(n, Rf):
    """Posição de cada subcondutor em relação ao centro do feixe, no ângulo θi = θ0 + (360°/n)·i, com
    θ0 = 270° - 180°/n (assim os dois subcondutores de baixo ficam na mesma altura).
    Devolve uma lista com (ângulo, Δx, Δy) de cada subcondutor."""
    posicoes = []
    for i in range(n):
        a = (270 - 180 / n + 360 / n * i) % 360          # % 360: mantém o ângulo entre 0° e 360°
        dx = Rf * math.cos(math.radians(a))
        dy = Rf * math.sin(math.radians(a))
        posicoes.append((a, dx, dy))
    return posicoes


def gradientes(V_max, r, n, Rf, cabos):
    """Equações (41) a (47). cabos: nome, x, y no meio do vão e raio (as três fases primeiro)."""
    N = len(cabos)

    # matriz de coeficientes de potencial de Maxwell - Equações (42) e (43)
    P = np.zeros((N, N))
    for i in range(N):
        for j in range(N):
            if i == j:
                P[i, j] = math.log(2 * cabos[i]['y'] / cabos[i]['raio']) / (2 * math.pi * EPS0)
            else:
                dx = cabos[i]['x'] - cabos[j]['x']
                D = math.sqrt(dx ** 2 + (cabos[i]['y'] - cabos[j]['y']) ** 2)          # cabo i até o cabo j
                D_imagem = math.sqrt(dx ** 2 + (cabos[i]['y'] + cabos[j]['y']) ** 2)   # cabo i até a imagem de j
                P[i, j] = math.log(D_imagem / D) / (2 * math.pi * EPS0)

    # tensões fase-terra - Equação (45): fasores de módulo Vf e ângulos 0°, −120° e +120°; para-raios aterrados
    Vf = V_max * 1000 / math.sqrt(3)
    V = [cmath.rect(Vf, math.radians(0)), cmath.rect(Vf, math.radians(-120)), cmath.rect(Vf, math.radians(120))]
    for i in range(N - 3):
        V.append(0)
    V = np.array(V)

    # cargas - Equação (44): resolve o sistema [P]·[Q] = [V]
    Q = np.linalg.solve(P, V)

    # gradientes médio e máximo de cada fase - Equações (46) e (47)
    fases = []
    for i in range(3):
        Emed = abs(Q[i]) / (2 * math.pi * EPS0 * n * r) / 1e5       # /1e5: de V/m para kV/cm
        if n > 1:
            Emax = Emed * (1 + (n - 1) * r / Rf)
        else:
            Emax = Emed
        fases.append({'nome': cabos[i]['nome'], 'Q': abs(Q[i]), 'Emed': Emed, 'Emax': Emax})
    return P, fases


def adiciona_cabo(cabos, c, tipo):
    """Confere a altura e a flecha do cabo c e o acrescenta à lista com a altura no meio do vão, Equação (41)."""
    ys = c['altura_fixacao_m']
    F = c.get('flecha_m', 0)
    if ys <= 0 or F < 0 or F >= ys:
        erro(f'a altura de fixação do cabo {c["nome"]} deve ser positiva e maior que a flecha.')
    cabos.append({'nome': c['nome'], 'tipo': tipo, 'x': c['x_m'], 'ys': ys, 'F': F, 'y': ys - F,
                  'diametro': c.get('diametro_mm')})


def geometria(dados):
    """Lista com as fases e os cabos para-raios, com as alturas no meio do vão, Equação (41): y = ys - F."""
    d = dados['corona']
    cabos = []
    for c in d['fases']:
        adiciona_cabo(cabos, c, 'fase')
    for c in d.get('para_raios', []):
        adiciona_cabo(cabos, c, 'para-raios')
    if len(d['fases']) != 3:
        erro('informe as três fases no bloco "corona".')
    return cabos


def diametro_subcondutor(dados):
    """Diâmetro do subcondutor: o do bloco "corona" ou, se não houver, o do condutor (0 se nenhum)."""
    if dados['corona'].get('diametro_subcondutor_mm'):
        return dados['corona']['diametro_subcondutor_mm']
    if dados.get('condutor', {}).get('diametro_mm'):
        return dados['condutor']['diametro_mm']
    return 0


def dados_de_entrada(dados, mem, pasta):
    """Primeira seção: disposição dos cabos, para conferir os dados de entrada antes das contas."""
    if 'corona' not in dados:
        return
    cabos = geometria(dados)
    feixe = dados.get('feixe', {})
    n = feixe.get('subcondutores', 1)
    s = feixe.get('espacamento_m', 0)
    mem.secao('Dados de entrada e disposição dos cabos')
    mem.modulo = 'Dados de entrada'
    mem.texto('Posições dos cabos informadas no arquivo de entrada e alturas no meio do vão, Equação (41), para '
              'conferência antes dos cálculos.')
    linhas = []
    for c in cabos:
        linhas.append([c['nome'], c['tipo'], numero_br(c['x']), numero_br(c['ys']), numero_br(c['F']),
                       numero_br(c['y'])])
    mem.tabela('Posição dos cabos', ['Cabo', 'Tipo', 'x (m)', 'ys (m)', 'F (m)', 'y = ys − F (m)'], linhas)
    arq = figura_estrutura(cabos, os.path.join(pasta, 'disposicao_cabos.png'))
    mem.figura(arq, 'Disposição dos cabos na estrutura e no meio do vão')
    if n > 1:
        Rf = raio_feixe(n, s)
        r = diametro_subcondutor(dados) / 2000                      # raio em m
        arq = figura_feixe(n, s, Rf, r, os.path.join(pasta, 'feixe_meio_vao.png'))
        mem.figura(arq, 'Posição dos subcondutores em relação ao centro do feixe, na fase no meio do vão')


def modulo_corona(dados, mem):
    """Gradiente crítico visual e gradiente superficial de cada fase."""
    d = dados['corona']
    a_in = dados.get('ambiente', {})
    prem = []
    V_max = d.get('tensao_maxima_kV')
    if V_max is None:
        Vn = dados.get('projeto', {}).get('tensao_nominal_kV')
        if Vn not in V_MAXIMA:
            erro('informe a tensão máxima operativa ("tensao_maxima_kV").')
        V_max = V_MAXIMA[Vn]
        prem.append(f'Tensão máxima operativa: valor não informado, adotado {numero_br(V_max, 0)} kV para a classe de '
                    f'{numero_br(Vn, 0)} kV ({mem.cita("ONS, 2026")}).')
    m = valor_ou_padrao(mem, d, 'fator_superficie', 0.82, 'Fator de superfície', '', 'EPE, 2022', prem)
    diam = diametro_subcondutor(dados)
    if not diam:
        erro('informe o diâmetro do subcondutor ("diametro_subcondutor_mm").')
    r = diam / 2000                                      # raio do subcondutor (m)
    feixe = dados.get('feixe', {})
    n = feixe.get('subcondutores', 1)
    s = feixe.get('espacamento_m', 0)
    if V_max <= 0 or r <= 0:
        erro('a tensão máxima e o diâmetro do subcondutor devem ser positivos.')
    if n > 1 and (not s or s <= 2 * r):
        erro('informe o espaçamento entre subcondutores ("espacamento_m"), maior que o diâmetro do condutor.')
    if m <= 0 or m > 1:
        erro('o fator de superfície deve estar entre 0 e 1.')
    delta = d.get('densidade_relativa_ar')
    if delta is None:
        prem.append('Densidade relativa do ar não informada: calculada pelas Equações (37) e (38).')
        texto_delta = 'calculada'
    else:
        texto_delta = numero_br(delta, 4)

    mem.secao('Efeito corona visual')
    mem.texto(f'Gradiente crítico visual pela expressão de Miller e gradiente superficial pelo método simplificado '
              f'baseado no método de Markt e Mengele, com os coeficientes de potencial de Maxwell: Equações (36) a (48) '
              f'do TCC ({mem.cita("RODRIGUES, 2014", "EPRI, 2005", "IEEE, 1979", "GRAINGER; STEVENSON, 1994")}).')
    mem.premissas_do_modulo(prem)
    mem.dados([['Tensão máxima operativa', 'Vmáx', numero_br(V_max, 0), 'kV'],
               ['Raio do subcondutor', 'r', numero_br(r * 100, 4), 'cm'],
               ['Subcondutores por fase', 'n', str(n), ''],
               ['Espaçamento entre subcondutores', 's', numero_br(s, 4), 'm'],
               ['Fator de superfície', 'm', numero_br(m), ''],
               ['Densidade relativa do ar', 'δ', texto_delta, '']])

    # gradiente crítico visual
    mem.subsecao('Gradiente crítico visual')
    if delta is None:
        H = d.get('altitude_m')
        if H is None:
            H = a_in.get('altitude_m')
        Ta = d.get('temperatura_C')
        if Ta is None:
            Ta = a_in.get('temperatura_C')
        if H is None or Ta is None:
            erro('informe a densidade relativa do ar ou a altitude e a temperatura do ar.')
        delta, b = densidade_relativa(H, Ta)
        mem.conta(38, 'Pressão atmosférica', 'b', '760 − 0,086·H', f'760 − 0,086 × {numero_br(H, 0)}', b, 'mmHg', 1)
        mem.conta(37, 'Densidade relativa do ar', 'δ', '0,386·b/(273 + Ta)',
                  f'0,386 × {numero_br(b, 1)} / (273 + {numero_br(Ta, 1)})', delta, '', 4)
    elif delta <= 0 or delta > 1.2:
        erro('a densidade relativa do ar deve estar entre 0 e 1,2.')
    Ecv = gradiente_critico(m, delta, r * 100)
    valores = (f'18,11 × {numero_br(m)} × {numero_br(delta, 4)} × [1 + 0,54187/√({numero_br(delta, 4)} × '
               f'{numero_br(r * 100, 4)})]')
    mem.conta(36, 'Gradiente crítico visual, com r em cm', 'Ecv', '18,11·m·δ·[1 + 0,54187/√(δ·r)]', valores, Ecv,
              'kV/cm', 3)

    # raio do feixe, posição dos subcondutores e raio equivalente
    mem.subsecao('Raio do feixe, posição dos subcondutores e raio equivalente')
    Rf = raio_feixe(n, s)
    req = raio_equivalente(n, r, Rf)
    if n > 1:
        mem.conta(39, 'Raio do feixe', 'Rf', 's/[2·sen(π/n)]', f'{numero_br(s, 4)} / [2 × sen(π/{n})]', Rf, 'm', 5,
                  ref='EPRI, 2005')
        mem.texto(f'Cada subcondutor i fica no ângulo θi = θ0 + (360°/n)·i em relação ao centro do feixe, com '
                  f'θ0 = 270° − 180°/n = {numero_br(270 - 180 / n, 0)}°, nas coordenadas Δxi = Rf·cos θi e '
                  f'Δyi = Rf·sen θi.')
        posicoes = posicoes_feixe(n, Rf)
        linhas = []
        for i in range(len(posicoes)):
            a, x, y = posicoes[i]
            linhas.append([str(i), numero_br(a, 1), numero_br(x, 4), numero_br(y, 4)])
        mem.tabela('Posição dos subcondutores em relação ao centro do feixe', ['i', 'θi (°)', 'Δxi (m)', 'Δyi (m)'],
                   linhas)
        mem.conta(40, 'Raio equivalente do feixe', 'req', '(n·r·Rf^(n−1))^(1/n)',
                  f'({n} × {numero_br(r, 5)} × {numero_br(Rf, 5)}^{n - 1})^(1/{n})', req, 'm', 5, ref='EPRI, 2005')
    else:
        mem.texto('Fase com um único condutor: o raio equivalente é o próprio raio do condutor.')

    # gradiente superficial
    mem.subsecao('Gradiente superficial')
    cabos = geometria(dados)
    for c in cabos:
        if c['tipo'] == 'fase':
            c['raio'] = req
        elif c['diametro']:
            c['raio'] = c['diametro'] / 2000
        else:
            c['raio'] = 0
        if c['raio'] <= 0:
            erro(f'informe o diâmetro do cabo para-raios {c["nome"]} ("diametro_mm").')
    mem.texto('Alturas no meio do vão pela Equação (41), conforme a primeira seção desta memória.')
    P, fases = gradientes(V_max, r, n, Rf, cabos)
    mem.texto('Coeficientes de potencial de Maxwell, Equações (42) e (43): Pii = ln(2·yi/req,i)/(2π·ε0) e '
              'Pij = ln(D\'ij/Dij)/(2π·ε0), sendo D\'ij a distância entre o cabo i e a imagem do cabo j.')
    # tabela da matriz [P]: cabeçalho com os nomes dos cabos; cada linha começa com o nome do cabo
    cabecalho = ['']
    for c in cabos:
        cabecalho.append(c['nome'])
    linhas = []
    for i in range(len(cabos)):
        linha = [cabos[i]['nome']]
        for j in range(len(cabos)):
            linha.append(numero_br(P[i, j] / 1e9, 4))
        linhas.append(linha)
    mem.tabela('Matriz de coeficientes de potencial (10⁹ m/F)', cabecalho, linhas)
    mem.texto(f'Cargas, Equações (44) e (45): [Q] = [P]⁻¹·[V], com as tensões fase-terra de módulo Vmáx/√3 = '
              f'{numero_br(V_max, 0)}/√3 = {numero_br(V_max / math.sqrt(3))} kV, defasadas de 120°, e tensão nula nos '
              f'cabos para-raios.')
    mem.texto('Gradientes médio e máximo de cada fase, Equações (46) e (47): Emed = |Q|/(2π·ε0·n·r) e '
              'Emáx = Emed·[1 + (n − 1)·r/Rf].')
    linhas = []
    for f in fases:
        linhas.append([f['nome'], numero_br(f['Q'] * 1e6, 4), numero_br(f['Emed']), numero_br(f['Emax']),
                       numero_br(f['Emax'] / Ecv, 3)])
    mem.tabela('Gradientes superficiais', ['Fase', '|Q| (μC/m)', 'Emed (kV/cm)', 'Emáx (kV/cm)', 'Emáx/Ecv'], linhas)

    # verificação: a fase com o maior gradiente máximo
    pior = fases[0]
    for f in fases:
        if f['Emax'] > pior['Emax']:
            pior = f
    atende = pior['Emax'] <= Ecv
    mem.subsecao('Verificação')
    mem.verificacao('Corona visual', f'Emáx = {numero_br(pior["Emax"])} kV/cm, na fase {pior["nome"]} '
                    f'(Emáx/Ecv = {numero_br(pior["Emax"] / Ecv, 3)})',
                    f'Emáx ≤ Ecv = {numero_br(Ecv)} kV/cm, Equação (48)', atende)
    return {'Ecv': Ecv, 'pior': pior, 'atende': atende}


# =====================================================================================================================
# FIGURAS
# =====================================================================================================================
plt.rcParams.update({'font.family': 'serif', 'font.serif': ['Times New Roman', 'Liberation Serif', 'DejaVu Serif'],
                     'font.size': 10, 'axes.grid': True, 'grid.linestyle': ':', 'grid.color': '0.6',
                     'grid.alpha': 0.8, 'mathtext.fontset': 'stix'})      # aparencia das figuras
AZUL = 'tab:blue'
VERMELHO = 'tab:red'
LARANJA = 'tab:orange'
AZUL2 = '#0077b6'                      # cabeçalho 
AZUL3 = '#90e0ef'                           # divisao das linhas


def numero_eixo(valor, posicao):
    """Texto de cada número dos eixos, com vírgula. O matplotlib chama esta função para cada marca do eixo,
    passando o valor e a posição da marca (a posição não é usada)."""
    return f'{valor:g}'.replace('.', ',')


def virgula(ax):
    """Números dos eixos x e y com vírgula decimal."""
    formato = matplotlib.ticker.FuncFormatter(numero_eixo)
    ax.xaxis.set_major_formatter(formato)
    ax.yaxis.set_major_formatter(formato)


def adiciona_altura(alturas, h, nome, cor):
    """Acrescenta [altura, 'y_s' ou 'y', cor] à lista, se essa altura com esse nome ainda não estiver nela."""
    for item in alturas:
        if item[0] == h and item[1] == nome:
            return
    alturas.append([h, nome, cor])


def coordenada_x(cabo):
    """Usada para ordenar os cabos da esquerda para a direita."""
    return cabo['x']


def figura_estrutura(cabos, arquivo):
    """Disposição dos cabos na estrutura (ponto de fixação) e no meio do vão, com as flechas."""
    fig, ax = plt.subplots(figsize=(7.0, 5.0))
    xs = []
    for c in cabos:
        xs.append(c['x'])
    x_dir = max(xs) + 9                                  # borda direita, onde ficam os rotulos das alturas

    # cada cabo: linha tracejada da fixaçao ao meio do vao, marcador vazado (fixaçao), cheio (meio do vao) e nome
    for c in cabos:
        if c['tipo'] == 'fase':
            cor = AZUL
            marcador = 'o'                               # círculo
            rotulo = 'Fase ' + c['nome']
        else:
            cor = LARANJA
            marcador = 's'                               # quadrado
            rotulo = c['nome']
        ax.plot([c['x'], c['x']], [c['ys'], c['y']], color=cor, lw=0.8, ls='--', alpha=0.6)
        ax.plot(c['x'], c['ys'], marcador, ms=8, mfc='white', mec=cor, mew=1.6)
        ax.plot(c['x'], c['y'], marcador, ms=8, color=cor)
        ax.text(c['x'], c['ys'] + 1.6, rotulo, color=cor, ha='center', fontsize=10)

    # alturas: uma linha horizontal por valor, com o rótulo na borda direita
    alturas = []
    for c in cabos:
        if c['tipo'] == 'fase':
            cor = AZUL
        else:
            cor = LARANJA
        adiciona_altura(alturas, round(c['ys'], 2), 'y_s', cor)
        adiciona_altura(alturas, round(c['y'], 2), 'y', cor)
    for h, nome, cor in alturas:
        ax.axhline(h, color=cor, lw=0.7, ls=':')
        if nome == 'y_s':
            rot = r'$y_s$'
        else:
            rot = r'$y$'
        ax.text(x_dir - 0.2, h + 0.4, f'{rot} = {numero_br(h)} m', color=cor, ha='right', va='bottom', fontsize=9)

    # flecha: cotada uma vez nas fases (na fase mais à direita) e uma vez nos para-raios (no mais à esquerda)
    for tipo, lado in [['fase', 1], ['para-raios', -1]]:
        lista = []
        for c in cabos:
            if c['tipo'] == tipo and c['F'] > 0:
                lista.append(c)
        if len(lista) > 0:
            escolhido = lista[0]
            for c in lista:
                if lado * c['x'] > lado * escolhido['x']:      # lado = 1: maior x; lado = −1: menor x
                    escolhido = c
            xF = escolhido['x'] + 1.6 * lado
            ax.annotate('', xy=(xF, escolhido['y']), xytext=(xF, escolhido['ys']),
                        arrowprops=dict(arrowstyle='<->', lw=0.9))            # seta dupla do tamanho da flecha
            if lado > 0:
                alinhamento = 'left'
            else:
                alinhamento = 'right'
            ax.text(xF + 0.4 * lado, (escolhido['ys'] + escolhido['y']) / 2, f'F = {numero_br(escolhido["F"])} m',
                    rotation=90, va='center', ha=alinhamento, fontsize=9)

    # distância horizontal entre fases vizinhas (cada valor diferente cotado uma vez só)
    fases = []
    for c in cabos:
        if c['tipo'] == 'fase':
            fases.append(c)
    fases.sort(key=coordenada_x)                          # da esquerda para a direita
    alturas_fases = []
    for c in fases:
        alturas_fases.append(c['y'])
    y_cota = min(alturas_fases) - 5
    ja_cotadas = []
    for i in range(len(fases) - 1):
        c1 = fases[i]
        c2 = fases[i + 1]
        dist = round(c2['x'] - c1['x'], 2)
        if dist not in ja_cotadas:
            ja_cotadas.append(dist)
            ax.annotate('', xy=(c1['x'], y_cota), xytext=(c2['x'], y_cota), arrowprops=dict(arrowstyle='<->', lw=0.8))
            ax.text((c1['x'] + c2['x']) / 2, y_cota + 0.5, f'{numero_br(dist)} m', ha='center', fontsize=9)

    # solo, limites, eixos e legenda
    ax.axhline(0, color='saddlebrown', lw=1.2)
    maior_ys = 0
    for c in cabos:
        if c['ys'] > maior_ys:
            maior_ys = c['ys']
    ax.set_xlim(min(xs) - 6, x_dir)
    ax.set_ylim(-1, maior_ys + 5)
    ax.set_xlabel('Coordenada horizontal (m)')
    ax.set_ylabel('Altura em relação ao solo (m)')
    ax.plot([], [], 'o', ms=7, mfc='white', mec='0.3', mew=1.4, label='Ponto de fixação')    # só para a legenda
    ax.plot([], [], 'o', ms=7, color='0.3', label='Meio do vão')
    ax.legend(loc='lower right', fontsize=9, framealpha=1)
    virgula(ax)
    fig.tight_layout()
    fig.savefig(arquivo, dpi=200)
    plt.close(fig)
    return arquivo


def figura_feixe(n, s, Rf, r, arquivo):
    """Posição dos subcondutores em relação ao centro do feixe (em escala)."""
    pos = posicoes_feixe(n, Rf)
    fig, ax = plt.subplots(figsize=(5.2, 4.8))
    t = np.linspace(0, 2 * math.pi, 200)                         # 200 ângulos de 0 a 2π, para desenhar o círculo
    ax.plot(Rf * np.cos(t), Rf * np.sin(t), color='0.5', lw=0.8, ls='--')
    ax.plot(0, 0, '+', color='black', ms=10)                     # centro do feixe

    # subcondutores, com o número e o ângulo de cada um escritos um pouco para fora
    for i in range(len(pos)):
        a, x, y = pos[i]
        ax.add_patch(plt.Circle((x, y), r, color=AZUL))
        dx = math.cos(math.radians(a))
        dy = math.sin(math.radians(a))
        ax.text(x + 0.32 * Rf * dx, y + 0.32 * Rf * dy, f'$i = {i}$\n$\\theta_{i} = {numero_br(a, 0)}°$', ha='center',
                va='center', fontsize=9)

    # raio do feixe: seta do centro até o subcondutor mais alto (entre os mais altos, o mais à direita)
    a, x, y = pos[0]
    for p in pos:
        mais_alto = round(p[2], 6) > round(y, 6)
        mesma_altura_mais_a_direita = round(p[2], 6) == round(y, 6) and p[1] > x
        if mais_alto or mesma_altura_mais_a_direita:
            a, x, y = p
    ax.annotate('', xy=(x, y), xytext=(0, 0), arrowprops=dict(arrowstyle='->', lw=0.9, color=VERMELHO))
    ax.text(0.5 * x + 0.04 * Rf, 0.5 * y - 0.04 * Rf, f'$R_f$ = {numero_br(Rf, 4)} m', color=VERMELHO, fontsize=9,
            ha='left', va='top')

    # espaçamento: cota entre os dois subcondutores de baixo (i = 0 e i = 1)
    x0 = pos[0][1]
    y0 = pos[0][2]
    x1 = pos[1][1]
    y1 = pos[1][2]
    yc = max(y0, y1) + r + 0.1 * Rf
    ax.annotate('', xy=(x0, yc), xytext=(x1, yc), arrowprops=dict(arrowstyle='<->', lw=0.9))
    ax.text((x0 + x1) / 2, yc + 0.04 * Rf, f'$s$ = {numero_br(s, 4)} m', ha='center', va='bottom', fontsize=9)

    lim = 1.7 * Rf
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_aspect('equal')                                       # mesma escala em x e y: o círculo não fica oval
    ax.set_xlabel(r'$\Delta x$ em relação ao centro do feixe (m)')
    ax.set_ylabel(r'$\Delta y$ em relação ao centro do feixe (m)')
    virgula(ax)
    fig.tight_layout()
    fig.savefig(arquivo, dpi=200)
    plt.close(fig)
    return arquivo


def figura_curva_ampacidade(temps, correntes, n, Tn, In, Te, Ie, arquivo):
    """Ampacidade do subcondutor e da fase em função da temperatura do condutor, com os valores de projeto abaixo."""
    fig, ax = plt.subplots(figsize=(6.6, 4.6))
    ax.plot(temps, correntes, color=AZUL, lw=2, label='Subcondutor')
    if n > 1:
        correntes_fase = []
        for I in correntes:
            correntes_fase.append(n * I)
        ax.plot(temps, correntes_fase, color=VERMELHO, lw=2, label=f'Fase ({n} subcondutores)')

    # pontos das temperaturas de projeto
    for T, I in [[Tn, In], [Te, Ie]]:
        ax.plot([T], [I], 'o', color=AZUL, mec='black', ms=7, zorder=3)        # zorder=3: ponto por cima da curva
        if n > 1:
            ax.plot([T], [n * I], 'o', color=VERMELHO, mec='black', ms=7, zorder=3)
    ax.set_xlabel('Temperatura do condutor (°C)')
    ax.set_ylabel('Corrente (A)')
    ax.legend(loc='upper left', fontsize=9, framealpha=1)
    virgula(ax)

    # texto abaixo do gráfico com os valores de projeto
    linhas = []
    for nome, T, I in [['Regime normal', Tn, In], ['Regime de emergência', Te, Ie]]:
        txt = f'{nome} ({numero_br(T, 0)} °C): subcondutor {numero_br(I, 0)} A'
        if n > 1:
            txt += f'; fase {numero_br(n * I, 0)} A'
        linhas.append(txt)
    fig.text(0.5, 0.02, '\n'.join(linhas), ha='center', va='bottom', fontsize=9.5, linespacing=1.5)
    fig.tight_layout(rect=(0, 0.11, 1, 1))                       # deixa os 11 % de baixo da figura para o texto
    fig.savefig(arquivo, dpi=200)
    plt.close(fig)
    return arquivo


def figura_tabela(cabecalho, linhas, larguras, arquivo, situacao=False):
    """Tabela como imagem, para colar direto num relatório. larguras: número de caracteres por linha de cada coluna.
    Com situacao=True, a última coluna é pintada conforme o resultado (atende, não atende ou informativo)."""
    cores = {'atende': '#1e7b34', 'não atende': '#c1121f', 'informativo': AZUL2}

    # 1) texto de cada célula, quebrado na largura da coluna ('\n' = quebra de linha dentro da célula)
    textos = []
    for lin in [cabecalho] + linhas:
        celulas = []
        for k in range(len(lin)):
            texto = '\n'.join(quebra(str(lin[k]), largura=larguras[k]))
            texto = texto.replace('⁻¹', '$^{-1}$')        # nem toda fonte tem o ⁻: o matplotlib escreve o expoente
            celulas.append(texto)
        textos.append(celulas)

    # 2) altura de cada linha da tabela, pela célula com mais linhas de texto (em polegadas, para fonte de 9 pt)
    alturas = []
    for celulas in textos:
        maior = 0
        for texto in celulas:
            n_linhas = texto.count('\n') + 1
            if n_linhas > maior:
                maior = n_linhas
        alturas.append(0.16 * maior + 0.12)

    # 3) figura do tamanho da tabela, sem eixos, e a tabela ocupando a figura inteira
    largura_fig = 0.054 * sum(larguras) + 0.15 * len(larguras)
    fig = plt.figure(figsize=(largura_fig, sum(alturas)))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.axis('off')
    fracoes = []                                         # largura de cada coluna como fração da largura total
    for x in larguras:
        fracoes.append(x / sum(larguras))
    # textos[0] é o cabeçalho; textos[1:] são as outras linhas (da segunda em diante)
    tab = ax.table(cellText=textos[1:], colLabels=textos[0], cellLoc='left', colLoc='left', bbox=[0.005, 0, 0.99, 1],
                   colWidths=fracoes)
    tab.auto_set_font_size(False)

    # 4) formatação célula por célula; a chave de cada célula é (linha, coluna), com a linha 0 = cabeçalho
    celulas_tab = tab.get_celld()
    for chave in celulas_tab:
        i = chave[0]
        k = chave[1]
        cel = celulas_tab[chave]
        cel.set_height(alturas[i] / sum(alturas))
        cel.get_text().set_fontsize(9)
        if larguras[k] < 20:                             # margem interna da célula: maior nas colunas estreitas
            cel.PAD = 0.04
        else:
            cel.PAD = 0.02
        if i == 0:                                       # cabeçalho: fundo azul, letra branca em negrito
            cel.set_facecolor(AZUL2)
            cel.set_edgecolor(AZUL2)
            cel.get_text().set_color('white')
            cel.get_text().set_fontweight('bold')
        else:
            cel.visible_edges = 'B'                      # só a borda de baixo, como separador
            # 1ª coluna, quando a próxima linha (linhas[i]) é do mesmo módulo (nome vazio): sem separador
            if k == 0 and i < len(linhas) and linhas[i][0] == '':
                cel.visible_edges = ''
            cel.set_edgecolor(AZUL3)
            if situacao and k == len(cabecalho) - 1:     # coluna "Situação": negrito, na cor do resultado
                cel.get_text().set_color(cores[linhas[i - 1][k]])
                cel.get_text().set_fontweight('bold')
    fig.savefig(arquivo, dpi=200)
    plt.close(fig)
    return arquivo


def tabelas_resumo(mem, pasta):
    """Tabelas-resumo dos resultados e das premissas, em imagem."""
    linhas = []
    for nome, resultado, criterio, atende in mem.resultados:
        if atende is None:
            situacao = 'informativo'
        elif atende:
            situacao = 'atende'
        else:
            situacao = 'não atende'
        linhas.append([nome, resultado, criterio, situacao])
    arq1 = figura_tabela(['Verificação', 'Resultado', 'Critério', 'Situação'], linhas, [30, 30, 30, 12],
                         os.path.join(pasta, 'resumo_resultados.png'), situacao=True)

    linhas = []
    anterior = None
    for modulo, premissa in mem.premissas:
        nome = modulo.replace('Suportabilidade de curto-circuito', 'Curto-circuito').replace('Efeito corona', 'Corona')
        if modulo == anterior:                           # o nome do módulo só aparece na primeira premissa dele
            nome = ''
        linhas.append([nome, premissa])
        anterior = modulo
    arq2 = figura_tabela(['Módulo', 'Premissa adotada'], linhas, [24, 80], os.path.join(pasta, 'resumo_premissas.png'))
    return arq1, arq2


# =====================================================================================================================
# PROGRAMA PRINCIPAL
# =====================================================================================================================
def memoria_de_calculo(arquivo_dados, pasta_saida):
    """Lê o arquivo de dados (.json), faz as verificações que estiverem nele e grava a memória, as tabelas-resumo e as
    figuras."""
    with open(arquivo_dados, encoding='utf-8') as arq:
        dados = json.load(arq)                           # o .json vira um dicionário
    os.makedirs(pasta_saida, exist_ok=True)              # cria a pasta de saída (se já existir, segue em frente)
    n = dados.get('feixe', {}).get('subcondutores', 1)
    if type(n) != int or n < 1:
        erro('o número de subcondutores por fase deve ser um inteiro maior ou igual a 1.')
    proj = dados.get('projeto', {})
    titulo = 'MEMÓRIA DE CÁLCULO ELETROTÉRMICA DE CONDUTORES'
    subtitulo = proj.get('nome', '')
    descricao = proj.get('descricao', '')
    data = datetime.date.today().strftime('%d/%m/%Y')    # data de hoje no formato dia/mês/ano

    mem = Memoria()
    if descricao:
        mem.texto(descricao)
    mem.texto('Memória gerada pela ferramenta desenvolvida no Trabalho de Conclusão de Curso de Renata Tavares Giraux '
              'Pinheiro (PINHEIRO, 2026). Os números das equações e das tabelas citados nesta memória são os desse '
              'trabalho.')
    dados_de_entrada(dados, mem, pasta_saida)
    if 'capacidade_corrente' in dados:
        modulo_ampacidade(dados, mem, pasta_saida)
    if 'curto_circuito' in dados:
        modulo_curto(dados, mem)
    if 'corona' in dados:
        modulo_corona(dados, mem)

    arquivo_txt = os.path.join(pasta_saida, 'memoria_calculo.txt')
    mem.salvar_txt(arquivo_txt, titulo, subtitulo, data)
    resultados, premissas = tabelas_resumo(mem, pasta_saida)

    # resumo no terminal
    print(subtitulo)
    for nome, resultado, criterio, atende in mem.resultados:
        print('  ' + frase(nome, resultado, criterio, atende))
    print('Memória de cálculo:', arquivo_txt)
    print('Tabelas-resumo:', resultados, 'e', premissas)
