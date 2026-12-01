# Detecção e predição do acamamento em arroz irrigado com LiDAR e imagens multiespectrais embarcados em VANT

Código em R do Trabalho de Conclusão de Curso de **Luka da Costa Bianchin** (Engenharia Agrícola, Universidade Federal do Pampa – Campus Alegrete, 2026), orientado por **Vinícius dos Santos Cunha**.

## O que o código faz

**Detecção do acamamento**
- Calcula a diferença de cota entre voos LiDAR consecutivos (Δh) numa grade comum de 0,5 m, **sem modelo digital do terreno**: o terreno se cancela na subtração.
- Remove taipas e canais com uma máscara morfológica (top-hat).
- Escolhe o limiar de Δh a partir de um intervalo-controle sem acamamento, que também fornece a taxa de falso alarme.
- Valida por censo contra a fotointerpretação, com e sem a margem das manchas.
- Compara o LiDAR com a classificação Random Forest do ortomosaico multiespectral.

**Predição do acamamento**
- Para cada data de corte, ajusta regressão logística e Random Forest usando só os dados disponíveis até aquela data.
- Avalia por validação cruzada em blocos espaciais de 150 m (AUC, precisão média e captura nos 20% de maior risco).
- Testa o vazamento espacial com blocos de 50, 100 e 150 m e com um modelo que usa só as coordenadas.
- Descreve a diferença entre áreas que acamaram e que não acamaram pelo d de Cohen.

## Dados

Lavoura comercial de arroz irrigado, safra 2025/26, SIRGAS 2000 / UTM 21S (EPSG:31981). LiDAR Livox AVIA com correção PPK e câmera MicaSense RedEdge-P, ambos em DJI Matrice 350 RTK.

Os dados brutos (nuvens de pontos e ortomosaicos) **não estão no repositório**, pelo tamanho e por pertencerem à propriedade. Eles podem ser solicitados aos autores. A estrutura de pastas e o formato esperado de cada arquivo estão em [`dados/LEIAME.md`](dados/LEIAME.md).

## Requisitos

R 4.4 ou superior e os pacotes:

```r
install.packages(c("lidR", "terra", "sf", "randomForest", "data.table"))
```

## Como rodar

O script `R/analise_acamamento.R` é dividido em seções numeradas, que devem ser rodadas nesta ordem:

| Passo | Seções | Observação |
|---|---|---|
| 1 | 0 | Ajustar `raiz` para a pasta dos dados |
| 2 | 1 a 9, com `metrica <- "z_p50"` | Rodar a seção 9 duas vezes: `borda_excl <- 1` e depois `borda_excl <- 0` |
| 3 | 10, 12 e 13 | A 13 usa o mapa de confusão com borda de 0 m |
| 4 | 14 | Classificação multiespectral; depende das seções 5, 7 e 9 |
| 5 | 15, 15b, 15c e 15d | Predição por data de corte, testes de robustez e figuras (d de Cohen e AUC) |
| 6 | 0 a 9 com `metrica <- "dsm_p95"`, depois 11 | A seção 11 junta os resultados das duas métricas e monta as Tabelas 16 e 17 |

As sementes aleatórias são fixas (`set.seed(42)`). Mesmo assim, o Random Forest pode variar levemente entre versões do R e do pacote.

## Principais saídas

| Arquivo | Conteúdo |
|---|---|
| `densidade_por_voo.csv` | Total de pontos, pontos/m² e pontos por célula em cada voo |
| `resumo_serie_dh.csv` | Mediana, percentis e % de quedas > 10 cm em cada intervalo |
| `area_acamada_limiares.csv` | Área detectada e falso alarme por limiar |
| `validacao_2702_borda1m.csv`, `..._borda0m.csv` | Matriz de confusão, PU, PP, F1 e kappa por limiar |
| `registro_residual_f1.csv` | F1 para cada deslocamento da referência |
| `comparacao_metricas.csv` | Mediana × percentil 95 da cota |
| `tabela16.csv`, `tabela17.csv` | Validação (PU, PP, F1, kappa, área, falso alarme) e matriz de confusão em % das células |
| `geometria_varredura_resumo.csv` | Distância transversal ao drone por classe de erro |
| `comparacao_lidar_espectral.csv` | LiDAR × Random Forest nas mesmas células |
| `predicao_por_data_de_corte.csv` | AUC, precisão média e captura por data de corte |
| `predicao_robustez_blocos.csv` | AUC por tamanho de bloco e do modelo só com coordenadas |
| `d_cohen_por_data_largo.csv` | d de Cohen por preditor e data (separador `;`, decimal `,`) |
| `risco_acamamento_<data>.tif` | Probabilidade de acamamento por célula de 2 m |
| `fig_*.png` | Figuras: F1 por limiar, registro residual, produtividade, d de Cohen e AUC por data de corte |

## Notas para quem for reproduzir

- As métricas de cada voo são **cotas** (altitude), não alturas; só a diferença entre voos equivale a variação de altura.
- Ordem das bandas do ortomosaico: 1 azul, 2 verde, 3 vermelho, 4 red edge, 5 infravermelho próximo.
- Os mapas de risco gravam as probabilidades do **Random Forest fora da amostra** (de cada dobra da validação cruzada).
- O d de Cohen usa o desvio-padrão de **todas as células** da data, não o desvio-padrão combinado dos dois grupos.

## Como citar

> BIANCHIN, L. C.; CUNHA, V. S. **Detecção e predição do acamamento em arroz irrigado com LiDAR e imagens multiespectrais embarcados em VANT**: código em R. Versão 1.1. 2026. Disponível em: https://github.com/viniciuscunhaitaqui-tech/acamamento-arroz-lidar.

Os metadados de citação estão em [`CITATION.cff`](CITATION.cff); o GitHub mostra o botão "Cite this repository" a partir dele.

## Licença

[MIT](LICENSE): uso, modificação e redistribuição livres, desde que mantido o aviso de direitos autorais.
