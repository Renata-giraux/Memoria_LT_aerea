# -*- coding: utf-8 -*-
"""
Validação da ferramenta refaz, com as funções do memoria.py, os exemplos resolvidos das
referências e compara com os valores publicados.

Para rodar:
    python validacao.py
"""
from memoria import (ampacidade, temperatura_condutor, parametros_cabo, temperatura_final, corrente_admissivel,
                     densidade_relativa, gradiente_critico, raio_feixe, raio_equivalente, gradientes, numero_br)


def compara(descricao, publicado, calculado, casas=2):
    diferenca = f'{100 * (calculado - publicado) / publicado:.2f}'.replace('.', ',').replace('-0,00', '0,00')
    print(f'  {descricao:<66} {numero_br(publicado, casas):>9} {numero_br(calculado, casas):>9} {diferenca:>8} %')


def cabecalho(titulo):
    print()
    print(titulo)
    print(f'  {"":<66} {"Publicado":>9} {"Calculado":>9} {"Diferença":>10}')


# Capacidade de corrente - exemplos da Electra nº 144 (CIGRE, 1992), cabo Zebra com 3 camadas de alumínio e
# resistência em corrente contínua. A ferramenta converte a corrente contínua em alternada pela Equação (7) (ANEEL); a
# Electra usa outra expressão, por isso as correntes em CA saem até cerca de 1 % maiores que as publicadas.
zebra = {'D': 28.62e-3, 'd': 3.18e-3, 'R20': 6.74e-5, 'alfa': 0.00403, 'tipo_R': 'cc', 'camadas': 3, 'A': None}


def ambiente_electra(V, phi=90.0):
    return {'Ta': 40, 'H': 1600, 'V': V, 'phi': phi, 'RS': 980, 'eps': 0.5, 'alfa_s': 0.5}


cabecalho('CAPACIDADE DE CORRENTE (CIGRE, 1992) - corrente alternada')
compara('Exemplo 1: temperatura para 600 A, vento de 2 m/s a 45° (°C)', 58.5,
        temperatura_condutor(600, zebra, ambiente_electra(2.0, 45))[0])
compara('Exemplo 2: temperatura para 600 A, vento de 0,2 m/s (°C)', 83.0,
        temperatura_condutor(600, zebra, ambiente_electra(0.2))[0])
compara('Exemplo 3: ampacidade a 75 °C, vento de 2 m/s a 45° (A)', 885.9,
        ampacidade(75, zebra, ambiente_electra(2.0, 45))['I_ca'])
compara('Exemplo 4: ampacidade a 75 °C, vento de 0,4 m/s (A)', 602.4,
        ampacidade(75, zebra, ambiente_electra(0.4))['I_ca'])

# Curto-circuito - exemplos 1 e 2 do Apêndice III da TB 207 (CIGRE, 2002)
cabecalho('SUPORTABILIDADE DE CURTO-CIRCUITO (CIGRE, 2002)')
zebra_curto = parametros_cabo({'tipo': 'alma_aco', 'A1': 428.9e-6, 'A2': 55.6e-6, 'mat1': 'aluminio', 'mat2': 'aco',
                               'rho': 28.264e-9, 'alfa': 0.00403})
compara('Exemplo 1: temperatura final do Zebra, 43 kA durante 1 s (°C)', 169.3,
        temperatura_final(43e3, 1.0, 40, zebra_curto), 1)
for rho, iacs, publicado in ((287.36e-9, '6', 3.1), (191.57e-9, '9', 3.8)):
    aco = parametros_cabo({'tipo': 'homogeneo', 'A1': 0, 'A2': 67.8e-6, 'mat2': 'aco', 'rho': rho, 'alfa': 0.0045})
    compara(f'Exemplo 2: corrente admissível da cordoalha 10-S1A-7, {iacs} % IACS (kA)', publicado,
            corrente_admissivel(1.0, 40, 300, aco) / 1000)

# Corona - situação-problema 1 de Rodrigues (2014) e configuração 6a do IEEE (1979)
cabecalho('EFEITO CORONA (RODRIGUES, 2014; IEEE, 1979)')
delta, b = densidade_relativa(800, 20)
compara('Gradiente crítico visual do cabo Oxlip (kV/cm)', 16.7954, gradiente_critico(0.60, delta, 0.6629), 4)

r, n, s = 2.959e-2 / 2, 4, 0.4572          # 765 kV, feixe de 4 subcondutores e dois cabos para-raios
Rf = raio_feixe(n, s)
req = raio_equivalente(n, r, Rf)
cabos = [{'nome': 'A', 'x': -13.72, 'y': 20.83, 'raio': req}, {'nome': 'B', 'x': 0.0, 'y': 20.83, 'raio': req},
         {'nome': 'C', 'x': 13.72, 'y': 20.83, 'raio': req},
         {'nome': 'PR1', 'x': -10.975, 'y': 31.49, 'raio': 0.978e-2 / 2},
         {'nome': 'PR2', 'x': 10.975, 'y': 31.49, 'raio': 0.978e-2 / 2}]
P, fases = gradientes(765, r, n, Rf, cabos)
compara('Configuração 6a: gradiente médio, fase central (kV/cm)', 18.53, fases[1]['Emed'])
compara('Configuração 6a: gradiente médio, fases externas (kV/cm)', 17.15, fases[0]['Emed'])
compara('Configuração 6a: gradiente máximo, fase central (kV/cm)', 21.05, fases[1]['Emax'])
compara('Configuração 6a: gradiente máximo, fases externas (kV/cm)', 19.48, fases[0]['Emax'])
