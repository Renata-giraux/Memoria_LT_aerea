# -*- coding: utf-8 -*-
"""
Estudo de caso do TCC (seção 3.3): LT 500 kV, configuração 500CSH1 da EPE (2022), feixe de 4 cabos CAA Rail.

Para rodar, abra um terminal nesta pasta e digite:
    python estudo_de_caso.py

Os dados de entrada estão em estudo_de_caso.json (Apêndice A do TCC). Na pasta "saida" ficam a memória de cálculo
completa (memoria_calculo.txt), as tabelas-resumo dos resultados e das premissas (resumo_resultados.png e
resumo_premissas.png) e as figuras. Para calcular outra linha, copie o .json, troque os dados e troque o nome do
arquivo abaixo.
"""
import os

from memoria import memoria_de_calculo

ARQUIVO_DADOS = 'estudo_de_caso.json'
PASTA_SAIDA = 'saida'

pasta = os.path.dirname(os.path.abspath(__file__))
memoria_de_calculo(os.path.join(pasta, ARQUIVO_DADOS), os.path.join(pasta, PASTA_SAIDA))
