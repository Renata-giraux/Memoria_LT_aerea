# Memória de cálculo eletrotérmica de condutores de LT aéreas

Ferramenta que verifica a capacidade de corrente, a suportabilidade de curto-circuito e o efeito corona visual e
gera a memória de cálculo completa (texto) e tabelas-resumo dos resultados e das premissas (imagens).

## Arquivos

- `memoria.py`: com a função `memoria_de_calculo`, que lê o .json, faz as contas e grava a memória, as tabelas-resumo e as figuras;
- `estudo_de_caso.py`: roda o estudo de caso completo;
- `estudo_de_caso.json`: dados do estudo de caso (Apêndice A);
- `validacao.py`: refaz os exemplos resolvidos das referências e compara com os valores publicados (seção 3.2.5);
- `saida/`: resultado do estudo de caso.

## Como rodar

Recomenda-se o Python 3 e são necessários numpy e matplotlib ('pip install numpy') ('pip install numpy matplotlib`). No terminal, dentro da pasta:

``` CODIGOS:
python estudo_de_caso.py
python validacao.py
```

O `estudo_de_caso.py` mostra um resumo no terminal e grava na pasta `saida`:

- `memoria_calculo.txt`: memória de cálculo completa, para conferência. Começa pelos dados de entrada e pela
  disposição dos cabos e segue, para cada verificação, com as premissas, os dados e cada conta (equação, 
  fórmula, valores substituídos e resultado), terminando no resumo das verificações e nas referências;
- `resumo_resultados.png`: tabela com o resultado dos módulos (atende, não atende ou informativo);
- `resumo_premissas.png`: tabela com as premissas adotadas em cada módulo;
- `disposicao_cabos.png`: disposição dos cabos na estrutura e no meio do vão (com as flechas) ;
- `feixe_meio_vao.png`: posição dos subcondutores em relação ao centro do feixe;
- `curva_ampacidade.png`: ampacidade em função da temperatura do condutor.

O `validacao.py` mostra a comparação no terminal.

Para calcular outra linha, altere o `estudo_de_caso.json` e rode o `estudo_de_caso.py`.

## Arquivo de dados

Unidades de catálogo (mm, mm², Ω/km, kA, kA²·s). Cada verificação só é feita se o seu bloco
(`capacidade_corrente`, `curto_circuito` ou `corona`) estiver no arquivo. Quando falta um dado que tem valor indicado
nas referências, a ferramenta usa esse valor e o anota nas premissas; quando falta um dado obrigatório ou um dado
está incoerente, a execução para e indica o dado. Os campos opcionais são:

- condutor: `resistencia_tipo` (`ca` ou `cc`), `resistencia_temperatura_C`, `coeficiente_temperatura`, `material`;
  com resistência em `cc`, `camadas_aluminio` e, para uma ou duas camadas, `secao_nominal_mm2`;
- ambiente: `vento_m_s`, `angulo_vento_graus`, `radiacao_W_m2`, `emissividade`,
  `absortividade`, `temperatura_maxima_C`;
- capacidade de corrente: `corrente_longa_A` e `corrente_curta_A` (correntes exigidas), `corrente_para_temperatura_A`,
  `curva_ate_C`;
- falta: `relacao_X_R` (sem ela, adota-se Df = 1, como admite o IEEE Std 80 para faltas de 30 ciclos ou mais),
  `frequencia_Hz`;
- cabos do curto-circuito: `tipo` (`alma_aco`, `homogeneo` ou `fabricante`), `funcao` (`para-raios` ou `fase`),
  `temperatura_inicial_C`, `temperatura_limite_C` ou `classe_limite` (`opgw`, `aco` ou `aluminio`);
- corona: `tensao_maxima_kV`, `fator_superficie`, `densidade_relativa_ar`, `diametro_subcondutor_mm`.
