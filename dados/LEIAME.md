# Dados de entrada

Os dados brutos não estão no repositório (tamanho e propriedade). Para rodar o script, organize-os nesta estrutura e aponte `raiz` (seção 0) para esta pasta:

```
dados/
├── LiDAR/                    uma nuvem .las/.laz por voo (ex.: O2_26.11.25.las)
├── roi/
│   ├── roi2.shp              contorno da lavoura
│   └── roi2_int.shp          contorno com recuo interno de 2 m
├── offset_Lidar_multi/
│   ├── gcp_lidar.csv         pontos de solo para a checagem vertical (colunas x_lidar, y_lidar)
│   ├── Ortomosaicos/         um ortomosaico .tif de 5 bandas por data
│   └── DSM/                  criada pelo script: rasters de métricas e resultados
├── Fotointerpretação/
│   └── acam_20260227.shp     referência de 27/02; campo "classe": 1 = acamado, 9 = duvidoso
└── produtividade/
    └── prod.shp              30 pontos de colheita; campo "prod" em kg ha-1
```

## Regras de nomes

- **LiDAR:** o nome de cada nuvem, sem extensão, mais `_metricas.tif` deve bater com o vetor `voos_dsm` da seção 0 (ex.: `O2_26.11.25.las` gera `O2_26.11.25_metricas.tif`). Os voos de 06/02 e 27/02 precisam ter `06.02.26` e `27.02.26` no nome (seção 3).
- **Ortomosaicos:** cada data de `datas_ms` (seção 15) deve corresponder a **exatamente um** arquivo cujo nome contenha a data no formato `dd.mm.aa`. O ortomosaico de 27/02 é indicado em `arq_orto` (seção 0).
- **Bandas:** ordem 1 azul, 2 verde, 3 vermelho, 4 red edge, 5 infravermelho próximo, em reflectância; valores ≤ 0 são tratados como sem dado.
- **Sistema de referência:** todos os arquivos em SIRGAS 2000 / UTM 21S (EPSG:31981). Nuvens sem SRC recebem esse código sem reprojeção.
