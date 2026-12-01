# =============================================================================
# Detecção e predição do acamamento em arroz irrigado com LiDAR e imagens
# multiespectrais embarcados em VANT
# Lavoura comercial de arroz irrigado, safra 2025/26 | SRC: SIRGAS 2000 / UTM 21S
# (EPSG:31981)
#
# Código do Trabalho de Conclusão de Curso de Luka da Costa Bianchin
# (Engenharia Agrícola, UNIPAMPA, Campus Alegrete), orientado por
# Vinícius dos Santos Cunha. Licença MIT (ver LICENSE).
#
# Etapas
#   0. Pacotes, caminhos e parâmetros
#   1. Nuvens LiDAR -> rasters de métricas (grade comum de 0,5 m)
#   2. Densidade de pontos por voo (Tabela 14)
#   3. Checagem da consistência vertical entre voos (pontos de solo)
#   4. Série de Δh entre voos consecutivos
#   5. Máscara de taipas e canais (top-hat morfológico) + Δh mascarados
#   6. Limiares: intervalo-controle x intervalo do acamamento (Δh mascarado)
#   7. Detecção por limiar + área acamada
#   8. Taxa de falso alarme no intervalo-controle
#   9. Validação com a fotointerpretação de 27/02
#  10. Teste de registro residual (deslocar a referência e buscar o melhor F1) + figura
#  11. Comparação das métricas (z_p50 x dsm_p95), figura de F1 por limiar e
#      Tabelas 16 e 17 (validação e matriz de confusão)
#  12. Acamamento x produtividade nos 30 pontos de colheita (descritivo + Spearman)
#  13. Geometria de varredura (ângulo do LiDAR) x erros da detecção + horário do voo
#  14. Classificação supervisionada multiespectral (27/02) x LiDAR
#  15. Predição do acamamento: a partir de quando é possível? (datas de corte)
#  15b. Robustez da predição (blocos maiores e modelo só com posição)
#  15c. Figuras do d de Cohen (espectral e LiDAR)
#  15d. Figura da AUC por data de corte
#
# As métricas de cada voo são COTAS (altitude); não há modelo digital do
# terreno. Só a diferença entre voos (Δh) equivale a variação de altura do
# dossel, porque o terreno se cancela na subtração.
#
# Métrica principal: Δh da MEDIANA da cota (z_p50), escolhida por ter maior F1
# e falso alarme nulo. Para refazer tudo com o topo do dossel, troque
# metrica <- "dsm_p95" na seção 0; cada métrica grava em sua própria pasta.
#
# Ordem de execução e dependências entre seções: ver README.md.
# =============================================================================


# ---- 0. Pacotes, caminhos e parâmetros --------------------------------------
remove(list = ls())

library(lidR); library(terra); library(sf)

# Caminhos: ajuste apenas 'raiz', a pasta que contém as subpastas abaixo
# (estrutura descrita em dados/LEIAME.md)
raiz        <- "dados"
pasta_las   <- file.path(raiz, "LiDAR")                          # uma nuvem .las/.laz por voo
pasta_out   <- file.path(raiz, "offset_Lidar_multi", "DSM")      # rasters de métricas e resultados
metrica     <- "z_p50"                     # "z_p50" (principal) ou "dsm_p95"
pasta_dh    <- file.path(pasta_out, if (metrica == "dsm_p95") "dh" else "dh_p50")
arq_roi     <- file.path(raiz, "roi", "roi2.shp")                # contorno da lavoura
arq_roi_int <- file.path(raiz, "roi", "roi2_int.shp")            # contorno com recuo interno de 2 m
arq_gcp     <- file.path(raiz, "offset_Lidar_multi", "gcp_lidar.csv")      # pontos de solo (x_lidar, y_lidar)
arq_ref     <- file.path(raiz, "Fotointerpretação", "acam_20260227.shp")  # fotointerpretação de 27/02
arq_prod    <- file.path(raiz, "produtividade", "prod.shp")      # 30 pontos de colheita (campo prod)
pasta_orto  <- file.path(raiz, "offset_Lidar_multi", "Ortomosaicos")       # um ortomosaico de 5 bandas por data
arq_orto    <- file.path(pasta_orto, "12_27.02.26_offset_roi2.tif")        # ortomosaico de 27/02 (seção 14)

dir.create(pasta_out, recursive = TRUE, showWarnings = FALSE)
dir.create(pasta_dh,  showWarnings = FALSE)

# Parâmetros
epsg         <- 31981
res_grade    <- 0.5                       # m; tamanho da célula
area_cel     <- res_grade^2               # m² por célula
buffer_roi   <- 5                         # m; folga no recorte das nuvens
# m; limiares de Δh testados (os do p95 iam de −1,5 a −10 cm; a mediana tolera
# limiares mais fortes sem perder sensibilidade)
limiares     <- if (metrica == "dsm_p95") c(-0.015, -0.02, -0.025, -0.05, -0.10) else
  c(-0.025, -0.05, -0.10, -0.15, -0.20)
area_min_cel <- 16                        # células; 16 x 0,25 m² = 4 m² (área mínima)
refazer_dsm  <- FALSE                     # TRUE = reprocessa as nuvens mesmo se o .tif já existe

# Voos: nome = data, valor = raster de métricas; em ordem cronológica
voos_dsm <- c("26.11.25" = "O2_26.11.25_metricas.tif",
              "03.12.25" = "O3_03.12.25_metricas.tif",
              "19.12.25" = "O5_19.12.25_metricas.tif",
              "02.01.26" = "O6_02.01.26_metricas.tif",
              "15.01.26" = "O7_15.01.26_metricas.tif",
              "23.01.26" = "O8_23.01.26_metricas.tif",
              "30.01.26" = "O9_30.01.26_metricas.tif",
              "06.02.26" = "O10_06.02.26_metricas.tif",
              "27.02.26" = "O12_27.02.26_metricas.tif")

# Voos usados na série de Δh: sem 03/12 (densidade menor) e sem 23/01
# (anomalia na série de Δh)
usar <- c("26.11.25", "19.12.25", "02.01.26", "15.01.26",
          "30.01.26", "06.02.26", "27.02.26")

# Regiões de interesse
roi     <- st_read(arq_roi)         # sf: usado pelo lidR
roi_v   <- vect(roi)                # terra: usado nos rasters
roi_int <- vect(arq_roi_int)        # roi sem as bordas da lavoura


# ---- 1. Nuvens LiDAR -> rasters de métricas ---------------------------------
# Área de recorte: roi2 + folga
roi_buf <- st_buffer(roi, buffer_roi)

# Template de grade comum (origem múltipla de 0,5 m): todos os voos caem
# exatamente na mesma grade, então a subtração não exige reamostragem.
bb  <- st_bbox(roi_buf)
tpl <- rast(xmin = floor(bb["xmin"]), xmax = ceiling(bb["xmax"]),
            ymin = floor(bb["ymin"]), ymax = ceiling(bb["ymax"]),
            res = res_grade, crs = paste0("EPSG:", epsg))

# Métricas por célula
metricas <- ~list(dsm_p95 = quantile(Z, 0.95),   # topo do dossel
                  z_p50   = median(Z),
                  z_sd    = sd(Z),
                  n       = length(Z))           # nº de pontos na célula

arquivos_las <- list.files(pasta_las, pattern = "\\.la[sz]$", full.names = TRUE)

for (f in arquivos_las) {
  nome  <- tools::file_path_sans_ext(basename(f))
  saida <- file.path(pasta_out, paste0(nome, "_metricas.tif"))
  # pula o que já foi processado (é a etapa mais lenta do script)
  if (file.exists(saida) && !refazer_dsm) { cat("já existe:", nome, "\n"); next }
  
  las <- readLAS(f)
  if (is.na(st_crs(las))) st_crs(las) <- epsg    # atribui o SRC que falta (não reprojeta)
  las <- clip_roi(las, roi_buf)
  las <- classify_noise(las, ivf(res = 2, n = 6))
  las <- filter_poi(las, Classification != LASNOISE)
  
  r <- pixel_metrics(las, metricas, res = tpl)
  writeRaster(r, saida, overwrite = TRUE)
  cat("ok:", nome, "\n")
}


# ---- 2. Densidade de pontos por voo (Tabela 14) -----------------------------
# Critério: 8 pontos por CÉLULA (não por m²). Com célula de 0,25 m², equivale
# a ~32 pontos/m².
# Usa a camada n dos rasters de métricas: pontos que entraram na análise
# (recorte + filtro de ruído), contados só dentro do contorno da lavoura.
dens <- do.call(rbind, lapply(names(voos_dsm), function(v) {
  n      <- rast(file.path(pasta_out, voos_dsm[[v]]))[["n"]]
  dentro <- rasterize(roi_v, n)
  x      <- values(n)[values(dentro) == 1 & !is.na(values(dentro))]
  x0     <- ifelse(is.na(x), 0, x)                  # célula vazia = 0 pontos
  area_m2 <- length(x0) * prod(res(n))
  data.frame(voo          = v,
             res_m        = res(n)[1],              # confere a resolução: deve ser 0.5
             total_pontos = sum(x0),
             pontos_m2    = sum(x0) / area_m2,
             mediana_cel  = median(x, na.rm = TRUE),  # pontos por célula
             p05_cel      = unname(quantile(x, 0.05, na.rm = TRUE)),
             pct_vazias   = 100 * mean(is.na(x)),
             pct_abaixo8  = 100 * mean(x0 < 8))     # vazias contam como < 8
}))
dens$usado <- dens$voo %in% usar                    # 03/12 e 23/01 = FALSE
print(dens, digits = 3)
write.csv(dens, file.path(pasta_out, "densidade_por_voo.csv"), row.names = FALSE)

# Conferência: com célula de 0,5 m, mediana_cel deve ficar perto de pontos_m2 * 0,25
cbind(dens$voo, round(dens$pontos_m2 * 0.25), dens$mediana_cel)
# Resultado obtido: 362 a 466 pontos/m² nos voos usados (mediana de 89 a 118
# pontos por célula); o voo de 03/12 teve 224 pontos/m² e foi excluído.


# ---- 3. Consistência vertical entre voos (pontos de solo) -------------------
# Em pontos sem vegetação (ou com vegetação baixa), a cota não deveria mudar
# entre 06/02 e 27/02. A mediana de dz mede o desvio vertical entre os voos.
gcp <- read.csv(arq_gcp)                 # precisa das colunas x_lidar e y_lidar

arq06 <- list.files(pasta_las, pattern = "06\\.02\\.26.*\\.la[sz]$", full.names = TRUE)
arq27 <- list.files(pasta_las, pattern = "27\\.02\\.26.*\\.la[sz]$", full.names = TRUE)
stopifnot(length(arq06) == 1, length(arq27) == 1)   # exige exatamente um arquivo de cada data

ler <- function(f) { l <- readLAS(f, select = "xyz"); st_crs(l) <- epsg; l }
las06 <- ler(arq06)
las27 <- ler(arq27)

solo <- function(las, x, y) {
  p <- clip_circle(las, x, y, 0.5)
  if (npoints(p) < 5) return(NA)
  unname(quantile(p$Z, 0.05))            # retornos mais baixos = solo
}

gcp$z06 <- mapply(function(x, y) solo(las06, x, y), gcp$x_lidar, gcp$y_lidar)
gcp$z27 <- mapply(function(x, y) solo(las27, x, y), gcp$x_lidar, gcp$y_lidar)
gcp$dz  <- gcp$z27 - gcp$z06

print(gcp[, c("z06", "z27", "dz")])
median(gcp$dz, na.rm = TRUE)
# Resultado obtido: mediana de dz = 0,013 m -> sem correção vertical.

rm(las06, las27); gc()                   # libera a memória das nuvens


# ---- 4. Série de Δh entre voos consecutivos ---------------------------------
# Δh = voo posterior − voo anterior. O terreno se cancela na subtração, então
# não é preciso DTM: valores negativos = queda do topo do dossel.
dsm <- lapply(usar, function(d) rast(file.path(pasta_out, voos_dsm[[d]]))[[metrica]])
names(dsm) <- usar

# dias entre voos, para expressar o crescimento em mm/dia
dias <- as.numeric(diff(as.Date(usar, format = "%d.%m.%y")))

resumo <- data.frame()
for (i in 2:length(dsm)) {
  dh       <- mask(dsm[[i]] - dsm[[i - 1]], roi_v)        # recorte exato pela roi
  nome_par <- paste0(usar[i], "_menos_", usar[i - 1])
  writeRaster(dh, file.path(pasta_dh, paste0("dh_", nome_par, ".tif")), overwrite = TRUE)
  
  v <- values(dh, na.rm = TRUE)
  resumo <- rbind(resumo, data.frame(
    par       = nome_par,
    dias      = dias[i - 1],
    mediana   = median(v),
    mm_dia    = 1000 * median(v) / dias[i - 1],
    p05       = unname(quantile(v, 0.05)),
    p95       = unname(quantile(v, 0.95)),
    pct_neg10 = mean(v < -0.10) * 100))                   # % de células com queda > 10 cm
}
print(resumo, digits = 3)
write.csv(resumo, file.path(pasta_dh, "resumo_serie_dh.csv"), row.names = FALSE)


# ---- 5. Máscara de taipas e canais (top-hat morfológico) --------------------
# Taipas e canais são feições estreitas. A abertura (mín -> máx) apaga saliências
# mais estreitas que a janela; o fechamento (máx -> mín) apaga depressões. A
# diferença para o DSM original isola essas feições. Usa o voo de 26/11, com a
# cultura ainda baixa.
# A máscara usa SEMPRE o dsm_p95 (é geometria do terreno, não depende da métrica)
dsm1 <- rast(file.path(pasta_out, voos_dsm[["26.11.25"]]))[["dsm_p95"]]

w <- 9   # células = 4,5 m: precisa ser mais largo que a base da taipa
abertura   <- focal(focal(dsm1, w = w, fun = min, na.rm = TRUE), w = w, fun = max, na.rm = TRUE)
fechamento <- focal(focal(dsm1, w = w, fun = max, na.rm = TRUE), w = w, fun = min, na.rm = TRUE)

tophat_b <- dsm1 - abertura       # saliências estreitas (taipas)
tophat_p <- fechamento - dsm1     # depressões estreitas (canais)

masc <- (tophat_b > 0.07) | (tophat_p > 0.10)
masc <- sieve(masc, threshold = 20, directions = 8)       # remove manchas isoladas
masc <- focal(masc, w = 3, fun = max, na.rm = TRUE)       # dilata 1 célula

writeRaster(masc, file.path(pasta_out, "mascara_taipas_tophat.tif"), overwrite = TRUE)
masc <- rast(file.path(pasta_out, "mascara_taipas_tophat.tif"))

# Remove taipas/canais e bordas da lavoura
aplicar_mascaras <- function(r) {
  m <- resample(masc, r, method = "near")       # garante a mesma grade
  r <- mask(r, m, maskvalues = 1)               # remove taipas e canais
  mask(r, roi_int)                              # remove bordas da lavoura
}

# Δh mascarados: são estes que alimentam limiares, detecção e falso alarme
ctrl_r <- aplicar_mascaras(rast(file.path(pasta_dh, "dh_06.02.26_menos_30.01.26.tif")))  # controle
dh27   <- aplicar_mascaras(rast(file.path(pasta_dh, "dh_27.02.26_menos_06.02.26.tif")))  # detecção

writeRaster(ctrl_r, file.path(pasta_dh, "dh_0602_3001_mascarado.tif"), overwrite = TRUE)
writeRaster(dh27,   file.path(pasta_dh, "dh_2702_0602_mascarado.tif"), overwrite = TRUE)


# ---- 6. Limiares: controle x intervalo do acamamento ------------------------
# Controle = 30/01 -> 06/02 (sem acamamento): sua cauda negativa é o ruído do
# método. Um limiar bom fica abaixo dessa cauda.
ctrl   <- values(ctrl_r, na.rm = TRUE)
dh27_v <- values(dh27,   na.rm = TRUE)

quantis_ctrl <- quantile(ctrl, c(0.05, 0.01, 0.005, 0.001))
print(quantis_ctrl)
mean(ctrl) - 3 * sd(ctrl)

# % de células abaixo de cada limiar, antes da área mínima (controle x detecção)
print(data.frame(limiar_cm    = limiares * 100,
                 pct_controle = sapply(limiares, function(l) mean(ctrl   < l) * 100),
                 pct_deteccao = sapply(limiares, function(l) mean(dh27_v < l) * 100)))

# Histogramas com as mesmas classes de 1 cm
lim_min <- floor(min(c(ctrl, dh27_v)) * 100) / 100
lim_max <- ceiling(max(c(ctrl, dh27_v)) * 100) / 100
br <- seq(lim_min, lim_max, by = 0.01)

azul <- rgb(0, 0, 1, 0.4); verm <- rgb(1, 0, 0, 0.4)

par(mfrow = c(1, 2))
# (a) visão geral
hist(ctrl,   breaks = br, freq = FALSE, col = azul, xlim = c(-0.4, 0.4),
     main = "(a) Distribuição completa", xlab = "Δh (m)", ylab = "Densidade")
hist(dh27_v, breaks = br, freq = FALSE, col = verm, add = TRUE)
abline(v = limiares, lty = 2)

# (b) zoom na cauda negativa
hist(ctrl,   breaks = br, freq = FALSE, col = azul, xlim = c(-0.4, 0.02),
     ylim = c(0, 0.6), main = "(b) Detalhe da cauda negativa", xlab = "Δh (m)", ylab = "")
hist(dh27_v, breaks = br, freq = FALSE, col = verm, add = TRUE)
abline(v = limiares, lty = 2)
legend("topleft", c("06/02 − 30/01 (controle)", "27/02 − 06/02"),
       fill = c(azul, verm), bty = "n", cex = 0.8)
par(mfrow = c(1, 1))


# ---- 7. Detecção por limiar + área acamada -----------------------------------
# Classifica: 1 = acamado, 0 = não, NA = fora; depois aplica a área mínima
detectar <- function(r, lim) {
  d <- ifel(is.na(r), NA, r < lim)
  sieve(d, threshold = area_min_cel, directions = 8)
}

area_tab <- data.frame()
for (lim in limiares) {
  det <- detectar(dh27, lim)
  writeRaster(det, file.path(pasta_dh, paste0("det_lim", abs(lim) * 100, "cm.tif")),
              overwrite = TRUE)
  
  n_acam <- global(det == 1, "sum", na.rm = TRUE)[[1]]
  n_tot  <- global(!is.na(det), "sum")[[1]]
  area_tab <- rbind(area_tab, data.frame(limiar_cm   = lim * 100,
                                         area_m2     = n_acam * area_cel,
                                         area_ha     = n_acam * area_cel / 10000,
                                         area_tot_ha = n_tot * area_cel / 10000,
                                         pct         = 100 * n_acam / n_tot))
}


# ---- 8. Taxa de falso alarme (intervalo-controle) ---------------------------
# Mesmo procedimento aplicado a um intervalo sem acamamento: tudo que for
# "detectado" aqui é erro do método.
fa_tab <- data.frame()
for (lim in limiares) {
  det_c <- detectar(ctrl_r, lim)
  n_fa  <- global(det_c == 1, "sum", na.rm = TRUE)[[1]]
  n_tot <- global(!is.na(det_c), "sum")[[1]]
  fa_tab <- rbind(fa_tab, data.frame(limiar_cm       = lim * 100,
                                     falso_alarme_m2 = n_fa * area_cel,
                                     pct_fa          = 100 * n_fa / n_tot))
}

area_tab <- merge(area_tab, fa_tab, by = "limiar_cm")
# Quanto da área detectada o falso alarme representaria (%)
area_tab$fa_pct_detectado <- 100 * area_tab$falso_alarme_m2 / area_tab$area_m2

print(area_tab)
write.csv(area_tab, file.path(pasta_dh, "area_acamada_limiares.csv"), row.names = FALSE)
# Resultado obtido: falso alarme desprezível com máscara + área mínima.


# ---- 9. Validação com a fotointerpretação (27/02) ---------------------------
# A fotointerpretação cobre toda a área, então a validação é por CENSO: todas
# as células válidas entram na matriz de confusão (sem sorteio de pontos).
# Saem da conta: bordas dos polígonos (±1 m, resíduo do registro), polígonos
# "duvidosos" e tudo o que a seção 5 já mascarou (taipas, canais, bordas).
# arq_ref (fotointerpretação de 27/02) é definido na seção 0
campo      <- "classe"   # ajuste ao nome do campo na tabela de atributos
cod_acam   <- 1          # código "acamado"
cod_duv    <- 9          # código "duvidoso"
borda_excl <- 1          # m

ref    <- vect(arq_ref)
cls    <- ref[[campo]][, 1]
ref_ac <- ref[cls == cod_acam, ]
ref_dv <- ref[cls == cod_duv, ]

# Referência na mesma grade do Δh mascarado: 1 = acamado, 0 = não, NA = fora
r_ref <- rasterize(ref_ac, dh27, field = 1, background = 0)
r_ref <- mask(r_ref, dh27)
area_ref_ha <- global(r_ref == 1, "sum", na.rm = TRUE)[[1]] * area_cel / 10000

# Zonas excluídas: faixa de ±1 m nas bordas + duvidosos
excl <- rast(dh27); values(excl) <- NA                    # começa sem exclusões
if (borda_excl > 0)
  excl <- rasterize(buffer(as.lines(ref_ac), borda_excl), dh27, touches = TRUE)
if (nrow(ref_dv) > 0) excl <- cover(excl, rasterize(ref_dv, dh27, touches = TRUE))
r_ref <- mask(r_ref, excl, inverse = TRUE)
writeRaster(r_ref, file.path(pasta_dh, "referencia_2702_validacao.tif"), overwrite = TRUE)

val_tab <- data.frame()
for (lim in limiares) {
  det <- rast(file.path(pasta_dh, paste0("det_lim", abs(lim) * 100, "cm.tif")))
  v   <- na.omit(data.frame(m = values(det)[, 1], r = values(r_ref)[, 1]))
  
  vp <- sum(v$m == 1 & v$r == 1)   # verdadeiro positivo
  fp <- sum(v$m == 1 & v$r == 0)   # falso positivo (comissão)
  fn <- sum(v$m == 0 & v$r == 1)   # falso negativo (omissão)
  vn <- sum(v$m == 0 & v$r == 0)
  n  <- vp + fp + fn + vn
  # as somas são inteiras e n^2 estoura o limite de inteiros do R (o kappa
  # sairia NA); por isso são convertidas para numérico
  vp <- as.numeric(vp); fp <- as.numeric(fp); fn <- as.numeric(fn); vn <- as.numeric(vn)
  n  <- as.numeric(n)
  
  ea <- (vp + vn) / n                                    # exatidão global
  pe <- ((vp + fp) * (vp + fn) + (fn + vn) * (fp + vn)) / n^2
  pu <- vp / (vp + fp)                                   # precisão do usuário
  pp <- vp / (vp + fn)                                   # precisão do produtor
  val_tab <- rbind(val_tab, data.frame(
    limiar_cm = lim * 100, n_celulas = n, vp, fp, fn, vn,
    exatidao_global = ea,
    kappa           = (ea - pe) / (1 - pe),
    prec_usuario    = pu,
    prec_produtor   = pp,
    f1              = 2 * pu * pp / (pu + pp),
    area_lidar_val_ha = (vp + fp) * area_cel / 10000,   # área que entrou na validação
    area_ref_val_ha   = (vp + fn) * area_cel / 10000))
  
  # Mapa de acertos e erros: 0 = VN, 1 = omissão, 2 = comissão, 3 = VP
  writeRaster(det * 2 + r_ref,
              file.path(pasta_dh, paste0("confusao_lim", abs(lim) * 100, "cm_borda", borda_excl, "m.tif")),
              overwrite = TRUE)
}

val_tab$area_ref_ha <- area_ref_ha     # área total da referência (antes das exclusões)
val_tab$borda_excl_m <- borda_excl
print(val_tab, digits = 3)
write.csv(val_tab, file.path(pasta_dh, paste0("validacao_2702_borda", borda_excl, "m.csv")),
          row.names = FALSE)
# Sensibilidade: rodar a seção de novo com borda_excl <- 0 e comparar os dois CSVs.


# ---- 10. Registro residual ortofoto x LiDAR ----------------------------------
# No mapa de confusão, a omissão aparece de um lado das manchas e a comissão do
# outro: sinal de deslocamento entre a referência e o LiDAR. Teste: deslocar os
# polígonos da fotointerpretação de −3 a +3 m (passo de 0,5 m) em x e y e calcular o F1 de
# cada posição. O deslocamento com maior F1 estima o erro residual do registro.
# Rodar DEPOIS da seção 9 (usa ref_ac e ref_dv). Sem faixa de borda aqui.
lim_teste <- -0.05     # limiar principal da métrica escolhida
det_t <- rast(file.path(pasta_dh, paste0("det_lim", abs(lim_teste) * 100, "cm.tif")))

f1_desl <- function(dx, dy) {
  ra <- rasterize(shift(ref_ac, dx, dy), dh27, field = 1, background = 0)
  ra <- mask(ra, dh27)
  if (nrow(ref_dv) > 0)
    ra <- mask(ra, rasterize(shift(ref_dv, dx, dy), dh27), inverse = TRUE)
  v  <- na.omit(data.frame(m = values(det_t)[, 1], r = values(ra)[, 1]))
  vp <- sum(v$m == 1 & v$r == 1); fp <- sum(v$m == 1 & v$r == 0); fn <- sum(v$m == 0 & v$r == 1)
  2 * vp / (2 * vp + fp + fn)                    # F1 escrito direto pelas contagens
}

desl  <- seq(-3, 3, by = 0.5)
grade <- expand.grid(dx = desl, dy = desl)
grade$f1 <- mapply(f1_desl, grade$dx, grade$dy)   # 169 posições; leva alguns minutos

melhor <- grade[which.max(grade$f1), ]
print(melhor)                                     # deslocamento ótimo
grade[grade$dx == 0 & grade$dy == 0, ]            # F1 sem deslocamento
write.csv(grade, file.path(pasta_dh, "registro_residual_f1.csv"), row.names = FALSE)

plot(rast(grade, type = "xyz"), main = "F1 por deslocamento da referência",
     xlab = "dx (m)", ylab = "dy (m)")
points(0, 0, pch = 3, cex = 2)                    # + = posição atual
points(melhor$dx, melhor$dy, pch = 1, cex = 2)    # o = melhor posição
# Cuidado: escolher o deslocamento pelos mesmos dados da validação infla um pouco
# o F1. Reportar as duas versões e conferir se o deslocamento ótimo bate com o
# resíduo medido nos pontos homólogos (~0,75 m).

# Figura: F1 em função do deslocamento da referência. Lê o CSV, para poder
# refazer a figura sem recalcular as 169 posições.
grade  <- read.csv(file.path(pasta_dh, "registro_residual_f1.csv"))
melhor <- grade[which.max(grade$f1), ]
range(grade$f1)                                   # F1 mínimo e máximo
desl_f <- sort(unique(grade$dx))
m_f1 <- matrix(NA, length(desl_f), length(desl_f))
m_f1[cbind(match(grade$dx, desl_f), match(grade$dy, desl_f))] <- grade$f1
fig_registro <- function() {
  par(mar = c(4.5, 4.5, 1, 1), pty = "s")
  image(desl_f, desl_f, m_f1, col = hcl.colors(50, "Greens", rev = TRUE), las = 1,
        xlab = "Deslocamento da refer\u00eancia em x (m)",
        ylab = "Deslocamento da refer\u00eancia em y (m)")
  contour(desl_f, desl_f, m_f1, add = TRUE, nlevels = 8, labcex = 0.7, col = "grey30")
  points(0, 0, pch = 3, cex = 2, lwd = 2)                       # + posição original
  points(melhor$dx, melhor$dy, pch = 1, cex = 2.6, lwd = 2)     # o maior F1
}
fig_registro()
png(file.path(pasta_out, "fig_registro_residual.png"), width = 1800, height = 1800, res = 300)
fig_registro()
dev.off()
par(pty = "m")
# Resultado obtido: maior F1 (0,69) na posição original (0, 0); cai até ~0,30
# nos maiores deslocamentos, mais devagar na direção NW-SE das faixas.


# ---- 11. Comparação das métricas e figura de F1 por limiar --------------------
# Junta os CSVs de validação e de falso alarme das duas métricas (pastas "dh" e
# "dh_p50"). Pré-requisito: seções 4 a 9 rodadas para cada métrica, com a 9
# rodada duas vezes (borda_excl <- 1 e <- 0).
ler_val <- function(pasta, met) {
  arqs <- list.files(pasta, pattern = "^validacao_2702_borda.*\\.csv$", full.names = TRUE)
  v  <- do.call(rbind, lapply(arqs, read.csv))
  fa <- read.csv(file.path(pasta, "area_acamada_limiares.csv"))
  v  <- merge(v, fa[, c("limiar_cm", "area_ha", "falso_alarme_m2")], by = "limiar_cm")
  v$metrica <- met
  unique(v)                                     # remove linhas duplicadas, se houver
}
comp <- rbind(ler_val(file.path(pasta_out, "dh"),     "dsm_p95"),
              ler_val(file.path(pasta_out, "dh_p50"), "z_p50"))
comp <- comp[order(comp$metrica, comp$borda_excl_m, -comp$limiar_cm), ]

print(comp[, c("metrica", "borda_excl_m", "limiar_cm", "prec_usuario", "prec_produtor",
               "f1", "kappa", "area_ha", "area_ref_ha", "falso_alarme_m2")], digits = 3)
write.csv(comp, file.path(pasta_out, "comparacao_metricas.csv"), row.names = FALSE)

# Figura: F1 por limiar (linha cheia = borda 1 m; tracejada = borda 0 m)
cores <- c(dsm_p95 = "grey40", z_p50 = "#1b7837")
comp$borda_excl_m <- as.numeric(comp$borda_excl_m)
comp$metrica      <- trimws(comp$metrica)

desenhar <- function() {
  par(mfrow = c(1, 2), mar = c(4.5, 4.5, 2, 1))
  plot(NA, xlim = c(-20, 0), ylim = c(0.3, 0.9), xlab = "Limiar de Δh (cm)", ylab = "F1",
       main = "(a) Desempenho")
  cores_claras <- c(dsm_p95 = "grey70", z_p50 = "#7fbf7b")   # tons claros para borda 0 m
  for (m in names(cores)) for (b in c(1, 0)) {
    d <- comp[comp$metrica == m & comp$borda_excl_m == b, ]
    d <- d[order(d$limiar_cm), ]
    cor_b <- if (b == 1) cores[m] else cores_claras[m]
    lines(d$limiar_cm, d$f1, col = cor_b, lty = ifelse(b == 1, 1, 2),
          lwd = 2, type = "o", pch = ifelse(b == 1, 19, 1))
  }
  legend("bottomright", c("z_p50, borda 1 m", "z_p50, borda 0 m",
                          "dsm_p95, borda 1 m", "dsm_p95, borda 0 m"),
         col = c(cores["z_p50"], cores_claras["z_p50"], cores["dsm_p95"], cores_claras["dsm_p95"]),
         lty = c(1, 2, 1, 2), pch = c(19, 1, 19, 1), lwd = 2, bty = "n", cex = 0.75)
  
  # (b) Área detectada x referência
  plot(NA, xlim = c(-20, 0), ylim = c(0, 0.8), xlab = "Limiar de Δh (cm)", ylab = "Área (ha)",
       main = "(b) Área acamada")
  for (m in names(cores)) {
    d <- unique(comp[comp$metrica == m, c("limiar_cm", "area_ha")])
    d <- d[order(d$limiar_cm), ]
    lines(d$limiar_cm, d$area_ha, col = cores[m], lwd = 2, type = "o", pch = 19)
  }
  abline(h = comp$area_ref_ha[1], lty = 3)
  text(-20, comp$area_ref_ha[1], "fotointerpretação", adj = c(0, -0.5), cex = 0.8)
  par(mfrow = c(1, 1))
}

desenhar()                                                      # na tela
png(file.path(pasta_out, "fig_desempenho_metricas.png"), width = 2400, height = 1100, res = 300)
desenhar()                                                      # no arquivo
dev.off()


# Tabelas 16 e 17: platô de limiares, as duas métricas, com e sem faixa de borda
comp_t <- read.csv(file.path(pasta_out, "comparacao_metricas.csv"))
comp_t$limiar_cm <- round(comp_t$limiar_cm, 1)
comp_t <- comp_t[comp_t$limiar_cm %in% c(-5, -2.5), ]
comp_t <- comp_t[order(comp_t$metrica != "z_p50", comp_t$limiar_cm, -comp_t$borda_excl_m), ]

t16 <- comp_t[, c("metrica", "limiar_cm", "borda_excl_m", "prec_usuario",
                  "prec_produtor", "f1", "kappa", "area_ha", "falso_alarme_m2")]
num <- sapply(t16, is.numeric)
t16[num] <- lapply(t16[num], round, 2)   # arredonda (não trunca)
print(t16, row.names = FALSE)
write.csv2(t16, file.path(pasta_out, "tabela16.csv"), row.names = FALSE)

t17 <- comp_t[, c("metrica", "limiar_cm", "borda_excl_m", "n_celulas",
                  "exatidao_global", "vp", "fp", "fn", "vn")]
pct <- c("vp", "fp", "fn", "vn")
t17[pct] <- round(100 * t17[pct] / t17$n_celulas, 2)   # % das células
t17$exatidao_global <- round(100 * t17$exatidao_global, 2)
print(t17, row.names = FALSE)
write.csv2(t17, file.path(pasta_out, "tabela17.csv"), row.names = FALSE)
# Resultado obtido: z_p50 a -5 cm com o maior F1 (0,84 com borda de 1 m; 0,69
# sem borda) e falso alarme nulo; comissão de 0,17% e omissão de 0,80% das células.


# ---- 12. Acamamento x produtividade nos 30 pontos ----------------------------
# Para cada ponto de colheita: fração da vizinhança acamada (LiDAR e foto) em
# raios de 2 m e 5 m (cobre o erro do GNSS sem correção, 3-5 m).
# Rodar com metrica <- "z_p50" e depois da seção 9 (usa ref_ac).
# arq_prod (pontos de colheita) é definido na seção 0
pts <- vect(arq_prod)
crs(pts, describe = TRUE)$code                          # deve ser 31981

det_p <- rast(file.path(pasta_dh, "det_lim5cm.tif"))            # LiDAR, z_p50 a −5 cm
dh_p  <- rast(file.path(pasta_dh, "dh_2702_0602_mascarado.tif"))  # queda de altura
ref_p <- mask(rasterize(ref_ac, det_p, field = 1, background = 0), det_p)  # fotointerpretação

extrair <- function(r, raio, fun) extract(r, buffer(pts, raio), fun = fun, na.rm = TRUE)[, 2]

tab_prod <- data.frame(
  id            = seq_len(nrow(pts)),
  prod          = pts$prod,
  acam_lidar_2m = extrair(det_p, 2, mean),
  acam_lidar_5m = extrair(det_p, 5, mean),
  acam_foto_2m  = extrair(ref_p, 2, mean),
  acam_foto_5m  = extrair(ref_p, 5, mean),
  dh_med_5m     = extrair(dh_p,  5, median))      # m; negativo = queda

# Classes de acamamento no raio de 5 m (análise DESCRITIVA, n pequeno)
#   forte = ≥ 60% acamado no LiDAR; borda = ≥ 20% no LiDAR ou na foto; nao = o resto
tab_prod$classe <- ifelse(tab_prod$acam_lidar_5m >= 0.6, "forte",
                          ifelse(pmax(tab_prod$acam_lidar_5m, tab_prod$acam_foto_5m) >= 0.2, "borda", "nao"))
tab_prod <- tab_prod[order(-tab_prod$prod), ]
print(tab_prod, digits = 2)
table(tab_prod$classe)
aggregate(prod ~ classe, data = tab_prod, FUN = median)   # mediana por classe
write.csv(tab_prod, file.path(pasta_out, "acamamento_x_produtividade.csv"), row.names = FALSE)

# Correlação de Spearman entre produtividade e fração acamada no raio de 5 m
cor(tab_prod$prod, tab_prod$acam_lidar_5m, method = "spearman")
cor(tab_prod$prod, tab_prod$acam_foto_5m,  method = "spearman")
# Resultado obtido: 0,01 (LiDAR) e 0,10 (fotointerpretação): sem relação
# monótona; com 4 pontos por classe, a análise é só descritiva.

# Figura: produtividade x área acamada em volta de cada ponto
cores_cl <- c(nao = "grey60", borda = "#7fbf7b", forte = "#1b7837")
rot_cl   <- c(nao   = "Sem acamamento",
              borda = "Borda de mancha (\u2265 20%)",
              forte = "Acamamento intenso (\u2265 60%)")
fig_prod <- function() {
  par(mar = c(4.5, 4.8, 1, 1))
  set.seed(1)                                            # o jitter só separa pontos em x = 0
  x <- tab_prod$acam_lidar_5m * 100 + ifelse(tab_prod$acam_lidar_5m == 0, runif(nrow(tab_prod), -1.5, 1.5), 0)
  plot(x, tab_prod$prod / 1000, type = "n", xlim = c(-4, 100), ylim = c(4, 17.5), las = 1,
       xlab = "\u00c1rea acamada no raio de 5 m em torno do ponto (LiDAR, %)",
       ylab = "Produtividade de gr\u00e3os (t/ha)")
  med_nao <- median(tab_prod$prod[tab_prod$classe == "nao"]) / 1000
  abline(h = med_nao, lty = 3, col = "grey40")
  text(100, med_nao, "mediana dos pontos sem acamamento", adj = c(1, -0.5), cex = 0.75, col = "grey30")
  points(x, tab_prod$prod / 1000, pch = 21, cex = 1.6, col = "grey20", bg = cores_cl[tab_prod$classe])
  legend("topright", rot_cl, pt.bg = cores_cl, pch = 21, pt.cex = 1.4, col = "grey20", bty = "n", cex = 0.85)
}
fig_prod()                                                # na tela
png(file.path(pasta_out, "fig_acamamento_produtividade.png"), width = 2000, height = 1500, res = 300)
fig_prod()                                                # no arquivo
dev.off()


# ---- 13. Geometria de varredura x erros da detecção (27/02) -------------------
# Hipótese: as linhas de voo (≈ NNW–SSE) são quase paralelas às manchas e o
# LiDAR varre na direção transversal (≈ SW–NE). Se a omissão e a comissão vêm
# da visada oblíqua, as células de cada tipo de erro foram vistas de lados
# opostos da faixa de voo.
# O LAS não grava o ângulo de varredura (campo zerado). A posição do drone é
# reconstruída pelo tempo GPS: em janelas de 0,2 s, o centro dos pontos fica
# aproximadamente sob o drone. A distância transversal de cada ponto a esse
# centro faz o papel do ângulo de varredura.
# Rodar com metrica <- "z_p50", depois das seções 7 a 9 (borda 0 por último).
library(data.table)
arq27 <- list.files(pasta_las, pattern = "27\\.02\\.26.*\\.la[sz]$", full.names = TRUE)
las27 <- readLAS(arq27, select = "xyzt")
st_crs(las27) <- epsg

# Horário do voo (usado na estimativa da sombra na ortofoto): tempo GPS -> hora local
t_voo <- range(las27@data$gpstime)
gps0  <- as.POSIXct("1980-01-06", tz = "UTC")
utc   <- if (max(t_voo) > 1e8) gps0 + t_voo + 1e9 - 18 else      # tempo GPS padrão ajustado
         as.POSIXct("2026-02-22", tz = "UTC") + t_voo - 18          # segundos da semana GPS
format(utc, tz = "America/Sao_Paulo")
# Resultado obtido: voo LiDAR de 10:09 a 10:27; o multiespectral foi voado antes
# (~09:00-09:30), com o sol a 31-38° de elevação -> sombra de 0,4 a 0,8 m.

# 1. Trajetória aproximada: centro dos pontos a cada 0,2 s (nuvem inteira)
janela <- 0.2
traj <- las27@data[, .(xc = mean(X), yc = mean(Y), n = .N),
                   by = .(win = floor(gpstime / janela))][order(win)]
traj[, `:=`(vx = (shift(xc, -2) - shift(xc, 2)) / (4 * janela),
            vy = (shift(yc, -2) - shift(yc, 2)) / (4 * janela))]
traj[, vel := sqrt(vx^2 + vy^2)]
summary(traj$vel)                       # m/s; a mediana deve ser a velocidade de cruzeiro

# 2. Eixo das linhas de voo e direção transversal
eixo <- median((atan2(traj$vx, traj$vy) %% pi)[traj$vel > 2], na.rm = TRUE)
round(eixo * 180 / pi)                  # azimute das linhas; esperado ≈ 150–160° (NNW–SSE)
perp <- eixo + pi / 2                   # transversal (≈ ENE)
round((perp * 180 / pi) %% 360)

# 3. Distância transversal de cada ponto ao drone (só na área de estudo)
#    positiva = ponto a ENE do drone (visto a partir de WSW); negativa = o contrário
las27 <- clip_roi(las27, st_buffer(roi, buffer_roi))
i <- match(floor(las27@data$gpstime / janela), traj$win)
las27 <- add_attribute(las27, (las27@data$X - traj$xc[i]) * sin(perp) +
                         (las27@data$Y - traj$yc[i]) * cos(perp), "cross")
summary(las27@data$cross)               # m; deve ir de cerca de −40 a +40 m (meia faixa)

bb  <- st_bbox(st_buffer(roi, buffer_roi))         # mesma grade das seções 1 e 4
tpl <- rast(xmin = floor(bb["xmin"]), xmax = ceiling(bb["xmax"]),
            ymin = floor(bb["ymin"]), ymax = ceiling(bb["ymax"]),
            res = res_grade, crs = paste0("EPSG:", epsg))
geo_r <- pixel_metrics(las27, ~list(cross_med = mean(cross),        # de que lado foi vista
                                    cross_abs = mean(abs(cross)),   # obliquidade
                                    frac_ene  = mean(cross > 0)),   # fração vista de WSW
                       res = tpl)
rm(las27, traj, i); gc()

conf  <- rast(file.path(pasta_dh, "confusao_lim5cm_borda0m.tif"))  # 0 VN, 1 omissão, 2 comissão, 3 VP
geo_r <- resample(geo_r, conf, method = "near")
writeRaster(geo_r, file.path(pasta_dh, "geometria_varredura_2702.tif"), overwrite = TRUE)

tab_geo <- na.omit(data.frame(classe    = values(conf)[, 1],
                              cross_med = values(geo_r$cross_med)[, 1],
                              cross_abs = values(geo_r$cross_abs)[, 1],
                              frac_ene  = values(geo_r$frac_ene)[, 1]))
tab_geo$classe <- factor(tab_geo$classe, levels = 0:3,
                         labels = c("VN", "omissao", "comissao", "VP"))
aggregate(cbind(cross_med, cross_abs, frac_ene) ~ classe, data = tab_geo, FUN = median)
table(tab_geo$classe)

# Omissão x comissão: lados opostos sustentam a hipótese geométrica
wilcox.test(cross_med ~ classe,
            data = droplevels(tab_geo[tab_geo$classe %in% c("omissao", "comissao"), ]),
            exact = FALSE)

boxplot(cross_med ~ classe, data = droplevels(tab_geo[tab_geo$classe != "VN", ]),
        col = c("#2166ac", "#d6604d", "#1b7837"), outline = FALSE,
        ylab = "Distância transversal média ao drone (m)", xlab = "")
abline(h = 0, lty = 3)


# Resumo por classe (mediana de cada medida e nº de células)
geo_tab <- aggregate(cbind(cross_med, cross_abs, frac_ene) ~ classe, data = tab_geo, FUN = median)
geo_tab$n_celulas <- as.vector(table(tab_geo$classe)[as.character(geo_tab$classe)])
print(geo_tab, digits = 3)
write.csv(geo_tab, file.path(pasta_dh, "geometria_varredura_resumo.csv"), row.names = FALSE)
# O p-valor do Wilcoxon acima não é usado: células vizinhas são autocorrelacionadas.
# Resultado obtido: medianas de -0,5 m (omissão) e +1,7 m (comissão), com
# distribuições quase sobrepostas; obliquidade de ~30 m em todas as classes.
# A hipótese geométrica não se sustenta.


# ---- 14. Classificação supervisionada multiespectral x LiDAR (27/02) ----------
# Pergunta: um classificador espectral (Random Forest) na ortofoto de 27/02
# detecta o acamamento tão bem quanto o LiDAR? Os dois são avaliados nas MESMAS
# células e contra a MESMA referência (fotointerpretação).
# Cuidado: a referência foi desenhada nessa mesma ortofoto, o que favorece o
# método óptico. Por isso a validação é cruzada em BLOCOS espaciais: cada célula
# é classificada por um modelo que não viu o bloco dela no treino.
# Rodar com metrica <- "z_p50", depois das seções 0, 5, 7 e 9 (usa dh27, ref_ac, ref_dv).
library(randomForest)

# arq_orto (ortomosaico de 27/02) é definido na seção 0
bandas    <- c("azul", "verde", "vermelho", "rededge", "nir")   # ordem das bandas: CONFIRA
tam_bloco <- 25       # m; lado dos blocos da validação cruzada espacial
n_folds   <- 5
n_treino  <- 20000    # células sorteadas para treino em cada dobra (mantém a proporção real das classes)
set.seed(42)

# 1. Ortofoto -> atributos na grade de 0,5 m do LiDAR
orto <- rast(arq_orto)
nlyr(orto)                                         # deve ser igual a length(bandas)
stopifnot(nlyr(orto) == length(bandas))
names(orto) <- bandas
orto <- classify(orto, cbind(-Inf, 0, NA))         # nodata (≤ 0) vira NA

feat <- resample(orto, dh27, method = "average")   # média dos pixels de 0,09 m em cada célula
feat$ndvi <- (feat$nir - feat$vermelho) / (feat$nir + feat$vermelho)
feat$ndre <- (feat$nir - feat$rededge)  / (feat$nir + feat$rededge)
# Textura = desvio-padrão dos pixels de 0,09 m dentro de cada célula (~30 por
# célula), calculado como sqrt(média(x²) − média(x)²). O acamamento muda a
# textura do dossel, e a média sozinha perde essa informação.
q <- resample(orto[[c("nir", "verde")]]^2, dh27, method = "average")
feat$sd_nir   <- sqrt(clamp(q$nir   - feat$nir^2,   lower = 0, values = TRUE))
feat$sd_verde <- sqrt(clamp(q$verde - feat$verde^2, lower = 0, values = TRUE))
rm(q)
feat <- mask(feat, dh27)                           # mesmo domínio do LiDAR (sem taipas, canais, bordas)
preditores <- c(bandas, "ndvi", "ndre", "sd_nir", "sd_verde")
rm(orto); gc()

# 2. Referência (fotointerpretação): 1 = acamado, 0 = não; duvidosos fora
ref0 <- mask(rasterize(ref_ac, dh27, field = 1, background = 0), dh27)
if (nrow(ref_dv) > 0) ref0 <- mask(ref0, rasterize(ref_dv, dh27, touches = TRUE), inverse = TRUE)
names(ref0) <- "ref"
borda1 <- rasterize(buffer(as.lines(ref_ac), 1), dh27, touches = TRUE)   # faixa de ±1 m
ref1   <- mask(ref0, borda1, inverse = TRUE)

# 3. Tabela de células e blocos espaciais
dat <- as.data.frame(c(feat, ref0), cells = TRUE, xy = TRUE, na.rm = TRUE)
dat$bloco <- paste(floor(dat$x / tam_bloco), floor(dat$y / tam_bloco))
blocos    <- unique(dat$bloco)
dat$fold  <- sample(rep(seq_len(n_folds), length.out = length(blocos)))[match(dat$bloco, blocos)]
table(dat$fold, dat$ref)                           # confira: toda dobra deve ter células acamadas

# 4. Validação cruzada espacial: cada dobra é classificada por um modelo treinado nas outras
# Com 7% de células acamadas, o corte padrão de 50% dos votos deixa o RF
# "tímido" (precisão do produtor baixa). Em cada dobra, o corte é escolhido para
# maximizar o F1 nas predições OOB do próprio TREINO (sem olhar a dobra de
# teste) e só então aplicado ao teste.
f1_corte <- function(prob, y, corte) {
  m <- prob >= corte
  vp <- sum(m & y == 1); fp <- sum(m & y == 0); fn <- sum(!m & y == 1)
  2 * vp / (2 * vp + fp + fn)
}
cortes <- seq(0.05, 0.95, by = 0.05)
dat$pred <- NA_integer_
imp <- 0; corte_k <- numeric(n_folds)
for (k in seq_len(n_folds)) {
  treino <- dat[dat$fold != k, ]
  treino <- treino[sample(nrow(treino), min(n_treino, nrow(treino))), ]
  rf <- randomForest(x = treino[, preditores], y = factor(treino$ref), ntree = 300)
  prob_oob   <- rf$votes[, "1"]                                   # votos OOB do treino
  corte_k[k] <- cortes[which.max(sapply(cortes, function(c) f1_corte(prob_oob, treino$ref, c)))]
  teste <- dat$fold == k
  prob_teste <- predict(rf, dat[teste, preditores], type = "prob")[, "1"]
  dat$pred[teste] <- as.integer(prob_teste >= corte_k[k])
  imp <- imp + importance(rf)[, 1]
  cat("dobra", k, "ok | corte =", corte_k[k], "\n")
}
round(sort(imp / n_folds, decreasing = TRUE), 1)   # importância média dos preditores

# 5. Mapa espectral com a mesma área mínima do LiDAR (4 m²)
esp <- rast(dh27); values(esp) <- NA
esp[dat$cell] <- dat$pred
esp <- sieve(esp, threshold = area_min_cel, directions = 8)
writeRaster(esp, file.path(pasta_dh, "classificacao_espectral_2702.tif"), overwrite = TRUE)

# 6. LiDAR x espectral nas mesmas células
det_l <- rast(file.path(pasta_dh, "det_lim5cm.tif"))   # LiDAR, z_p50 a −5 cm
det_l <- mask(det_l, esp); esp <- mask(esp, det_l)      # só células válidas nos dois

avaliar <- function(det, ref) {
  v  <- na.omit(data.frame(m = values(det)[, 1], r = values(ref)[, 1]))
  vp <- as.numeric(sum(v$m == 1 & v$r == 1)); fp <- as.numeric(sum(v$m == 1 & v$r == 0))
  fn <- as.numeric(sum(v$m == 0 & v$r == 1)); vn <- as.numeric(sum(v$m == 0 & v$r == 0))
  n  <- vp + fp + fn + vn
  pu <- vp / (vp + fp); pp <- vp / (vp + fn); ea <- (vp + vn) / n
  pe <- ((vp + fp) * (vp + fn) + (fn + vn) * (fp + vn)) / n^2
  data.frame(n_celulas = n, prec_usuario = pu, prec_produtor = pp,
             f1 = 2 * pu * pp / (pu + pp), kappa = (ea - pe) / (1 - pe),
             area_det_ha = (vp + fp) * area_cel / 10000, area_ref_ha = (vp + fn) * area_cel / 10000)
}
comp_esp <- rbind(
  data.frame(metodo = "LiDAR (z_p50, -5 cm)",     borda_m = 1, avaliar(det_l, ref1)),
  data.frame(metodo = "Espectral (Random Forest)", borda_m = 1, avaliar(esp,   ref1)),
  data.frame(metodo = "LiDAR (z_p50, -5 cm)",     borda_m = 0, avaliar(det_l, ref0)),
  data.frame(metodo = "Espectral (Random Forest)", borda_m = 0, avaliar(esp,   ref0)))
print(comp_esp, digits = 3)
write.csv(comp_esp, file.path(pasta_out, "comparacao_lidar_espectral.csv"), row.names = FALSE)

# 7. Mapa de concordância: 0 = nenhum, 1 = só espectral, 2 = só LiDAR, 3 = os dois
conc <- det_l * 2 + esp
writeRaster(conc, file.path(pasta_dh, "concordancia_lidar_espectral.tif"), overwrite = TRUE)
freq(conc)


# ---- 15. Predição do acamamento: a partir de quando é possível? --------------
# Para cada DATA DE CORTE, o modelo usa só o que estava disponível até ela.
# Assim se vê a partir de quando o acamamento passa a ser previsível.
# - Rótulo: fotointerpretação de 27/02 (não o LiDAR, para evitar circularidade).
# - Unidade: células de 2 m (4 m², a área mínima mapeada).
# - Preditores em cada corte (sempre o mesmo formato, para comparar os cortes):
#     espectrais: NDVI, NDRE e textura relativa do NIR das DUAS últimas
#                 ortofotos até o corte (_t0 = última, _t1 = penúltima) + variação do NDVI
#     LiDAR:      rugosidade do último voo, crescimento entre os dois últimos voos
#                 e crescimento acumulado desde o primeiro voo
# - Validação cruzada em blocos de 150 m (escolha justificada na seção 15b),
#   com os MESMOS blocos em todos os cortes.
# - O acamamento começou por volta de 13/02 (rajadas de 12–15/02): cortes
#   anteriores são PREDIÇÃO; o corte de 13/02 já é DETECÇÃO PRECOCE.
# Rodar com metrica <- "z_p50", depois das seções 0, 4, 5 e 9.
library(randomForest)

# pasta_orto (ortomosaicos) é definida na seção 0
bandas      <- c("azul", "verde", "vermelho", "rededge", "nir")   # mesma ordem da seção 14
datas_ms    <- c("14.11.25", "26.11.25", "03.12.25", "12.12.25", "19.12.25",
                 "02.01.26", "15.01.26", "30.01.26", "06.02.26", "13.02.26")  # O8 (23/01) fica fora
datas_lid   <- usar                        # voos LiDAR da série (seção 0, sem O3)
data_evento <- as.Date("2026-02-13")       # início provável do acamamento
fator       <- 4                           # 4 x 0,5 m = células de 2 m
tam_bloco2  <- 150                          # m
n_folds     <- 5
frac_acam   <- 0.5                         # célula de 2 m "acamada" se ≥ 50% acamada na foto
como_data   <- function(d) as.Date(d, format = "%d.%m.%y")
set.seed(42)

# 1. Grade de 2 m e rótulo
valido <- aggregate(!is.na(dh27), fact = fator, fun = mean) >= 0.75
ref0 <- mask(rasterize(ref_ac, dh27, field = 1, background = 0), dh27)
if (nrow(ref_dv) > 0) ref0 <- mask(ref0, rasterize(ref_dv, dh27, touches = TRUE), inverse = TRUE)
rotulo <- ifel(valido, aggregate(ref0, fact = fator, fun = mean, na.rm = TRUE) >= frac_acam, NA)
names(rotulo) <- "acam"

# 2. Blocos espaciais, fixos para todos os cortes
base <- as.data.frame(rotulo, cells = TRUE, xy = TRUE, na.rm = TRUE)
base$acam  <- as.integer(base$acam)
base$bloco <- paste(floor(base$x / tam_bloco2), floor(base$y / tam_bloco2))
blocos2    <- unique(base$bloco)
base$fold  <- sample(rep(seq_len(n_folds), length.out = length(blocos2)))[match(base$bloco, blocos2)]
nrow(base); mean(base$acam)                # nº de células e prevalência
table(base$fold, base$acam)                # toda dobra precisa ter células acamadas

# 3. Atributos espectrais de cada ortofoto (lidos uma vez só)
le_orto <- function(d) {
  f <- list.files(pasta_orto, pattern = paste0(gsub("\\.", "\\\\.", d), ".*\\.tif$"), full.names = TRUE)
  if (length(f) != 1) stop("encontrei ", length(f), " arquivos")
  o <- rast(f)
  if (nlyr(o) != length(bandas)) stop("nº de bandas diferente de 'bandas'")
  names(o) <- bandas
  o <- classify(o, cbind(-Inf, 0, NA))
  m <- resample(o, rotulo, method = "average")
  q <- resample(o$nir^2, rotulo, method = "average")
  out <- c((m$nir - m$vermelho) / (m$nir + m$vermelho),
           (m$nir - m$rededge)  / (m$nir + m$rededge),
           sqrt(clamp(q - m$nir^2, lower = 0, values = TRUE)) / m$nir)
  names(out) <- c("ndvi", "ndre", "cvnir")
  out
}
ms_cache <- list()
for (d in datas_ms) {
  cat("lendo ortofoto", d, "\n")
  ms_cache[[d]] <- tryCatch(le_orto(d), error = function(e) {
    message("  sem ortofoto utilizável para ", d, ": ", conditionMessage(e)); NULL })
}
datas_ms_ok <- names(ms_cache)             # datas que de fato entraram
datas_ms_ok

# 4. Monta os preditores disponíveis até uma data de corte
z      <- function(d, m = "z_p50") rast(file.path(pasta_out, voos_dsm[[d]]))[[m]]
agrega <- function(r) aggregate(r, fact = fator, fun = mean, na.rm = TRUE)
cresc  <- function(d1, d2) agrega(aplicar_mascaras(z(d2) - z(d1)))

monta_preditores <- function(corte) {
  ms_ok <- datas_ms_ok[como_data(datas_ms_ok) <= como_data(corte)]
  ult   <- tail(ms_ok, 2)
  X <- ms_cache[[tail(ult, 1)]]; names(X) <- paste0(names(X), "_t0")
  if (length(ult) == 2) {
    X1 <- ms_cache[[ult[1]]]; names(X1) <- paste0(names(X1), "_t1")
    X  <- c(X, X1)
    X$dndvi <- X$ndvi_t0 - X$ndvi_t1
  }
  lid_ok <- datas_lid[como_data(datas_lid) <= como_data(corte)]
  n <- length(lid_ok)
  if (n >= 1) X$zsd_ult <- agrega(mask(z(lid_ok[n], "z_sd"), dh27))
  if (n >= 2) {
    X$cresc_ult  <- cresc(lid_ok[n - 1], lid_ok[n])
    X$cresc_acum <- cresc(lid_ok[1],     lid_ok[n])
  }
  X
}

# 5. Métricas
#   AUC: 0,5 = acaso, 1 = perfeito
#   AP: comparar com a prevalência (= acaso)
#   captura20: % do acamamento dentro das 20% células de maior risco previsto
auc <- function(p, y) { r <- rank(p); n1 <- sum(y == 1); n0 <- sum(y == 0)
(sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
ap  <- function(p, y) { y <- y[order(-p)]; sum((cumsum(y) / seq_along(y))[y == 1]) / sum(y) }
captura <- function(p, y, topo = 0.2) { y <- y[order(-p)]; sum(y[seq_len(ceiling(topo * length(y)))]) / sum(y) }

# 6. Validação cruzada para uma data de corte (RF e logística)
avalia_corte <- function(corte, grava = TRUE) {
  X <- monta_preditores(corte)
  preds <- names(X)
  d <- as.data.frame(X, cells = TRUE, na.rm = FALSE)
  d <- d[match(base$cell, d$cell), ]
  d$acam <- base$acam; d$fold <- base$fold
  d <- d[complete.cases(d[, preds]), ]
  p_rf <- p_lr <- rep(NA_real_, nrow(d))
  for (k in seq_len(n_folds)) {
    tr <- d[d$fold != k, ]; te <- d$fold == k
    rf <- randomForest(x = tr[, preds], y = factor(tr$acam), ntree = 300)
    p_rf[te] <- predict(rf, d[te, preds], type = "prob")[, "1"]
    mu <- sapply(tr[, preds], mean); dp <- sapply(tr[, preds], sd)
    ztr <- as.data.frame(scale(tr[, preds], mu, dp)); ztr$acam <- tr$acam
    lr  <- suppressWarnings(glm(acam ~ ., data = ztr, family = binomial))
    p_lr[te] <- predict(lr, as.data.frame(scale(d[te, preds], mu, dp)), type = "response")
  }
  if (grava) {
    risco <- rast(rotulo); values(risco) <- NA; risco[d$cell] <- p_rf
    writeRaster(risco, file.path(pasta_dh, paste0("risco_acamamento_", gsub("\\.", "", corte), ".tif")),
                overwrite = TRUE)
  }
  data.frame(corte = corte, dias_antes = as.numeric(data_evento - como_data(corte)),
             n_celulas = nrow(d), n_preditores = length(preds), prevalencia = mean(d$acam),
             auc_rf = auc(p_rf, d$acam), auc_lr = auc(p_lr, d$acam),
             ap_rf  = ap(p_rf, d$acam),  ap_lr  = ap(p_lr, d$acam),
             captura20_rf = captura(p_rf, d$acam), captura20_lr = captura(p_lr, d$acam))
}

# 7. Todas as datas de corte (leva alguns minutos)
tab_corte <- do.call(rbind, lapply(datas_ms_ok, function(cc) { cat("corte", cc, "\n"); avalia_corte(cc) }))
tab_corte$fase <- ifelse(tab_corte$dias_antes > 0, "predição", "detecção precoce")
print(tab_corte, digits = 3)
write.csv(tab_corte, file.path(pasta_out, "predicao_por_data_de_corte.csv"), row.names = FALSE)

# 8. Figura: desempenho em função da antecedência
fig_corte <- function() {
  par(mfrow = c(1, 2), mar = c(4.5, 4.5, 2, 1))
  x <- como_data(tab_corte$corte)
  plot(x, tab_corte$auc_rf, type = "o", pch = 19, ylim = c(0.4, 1), las = 1,
       xlab = "Data de corte (dados até)", ylab = "AUC", main = "(a) Capacidade de predição")
  lines(x, tab_corte$auc_lr, type = "o", pch = 1, lty = 2)
  abline(h = 0.5, lty = 3, col = "grey50"); abline(v = data_evento, lty = 2, col = "#b2182b")
  legend("topleft", c("Random Forest", "Logística"), pch = c(19, 1), lty = c(1, 2), bty = "n", cex = 0.8)
  plot(x, 100 * tab_corte$captura20_rf, type = "o", pch = 19, ylim = c(0, 100), las = 1,
       xlab = "Data de corte (dados até)", ylab = "% do acamamento nos 20% de maior risco",
       main = "(b) Captura")
  lines(x, 100 * tab_corte$captura20_lr, type = "o", pch = 1, lty = 2)
  abline(h = 20, lty = 3, col = "grey50"); abline(v = data_evento, lty = 2, col = "#b2182b")
  par(mfrow = c(1, 1))
}
fig_corte()
png(file.path(pasta_out, "fig_predicao_por_data.png"), width = 2600, height = 1100, res = 300)
fig_corte()
dev.off()

# 9. Interpretação dos efeitos numa data de corte (sentido de cada preditor)
#    razão de chances por 1 desvio-padrão (> 1 = aumenta o risco); sem p-valores
corte_interp <- "26.11.25"
Xi <- monta_preditores(corte_interp)
di <- as.data.frame(Xi, cells = TRUE, na.rm = FALSE)
di <- di[match(base$cell, di$cell), ]; di$acam <- base$acam
di <- di[complete.cases(di), ]
zi <- as.data.frame(scale(di[, names(Xi)])); zi$acam <- di$acam
round(sort(exp(coef(glm(acam ~ ., data = zi, family = binomial))[-1])), 2)
round(cor(di[, names(Xi)]), 2)            # correlações: pares acima de ~0,8 não se interpretam isolados

# ---- d de Cohen para todas as datas de corte ----------------------------------
# Para cada data de corte: quanto cada preditor difere entre células que
# acamaram e não acamaram, em desvios-padrão de TODAS as células da data
# (d > 0 = maior onde acamou;
# |d| > 0,5 = diferença média; > 0,8 = grande).
d_todas <- do.call(rbind, lapply(datas_ms_ok, function(corte) {
  cat("corte", corte, "\n")
  X  <- monta_preditores(corte)
  dd <- as.data.frame(X, cells = TRUE, na.rm = FALSE)
  dd <- dd[match(base$cell, dd$cell), ]
  dd$acam <- base$acam
  dd <- dd[complete.cases(dd), ]
  
  # datas reais por trás de _t0 (última ortofoto) e _t1 (penúltima)
  ms_ok <- datas_ms_ok[como_data(datas_ms_ok) <= como_data(corte)]
  ult   <- tail(ms_ok, 2)
  
  do.call(rbind, lapply(names(X), function(v) {
    a <- dd[dd$acam == 1, v]; n <- dd[dd$acam == 0, v]
    data.frame(corte     = corte,
               preditor  = v,
               data_t0   = tail(ult, 1),
               data_t1   = if (length(ult) == 2) ult[1] else NA,
               d_cohen   = (mean(a) - mean(n)) / sd(dd[, v]),
               media_acamado     = mean(a),
               media_nao_acamado = mean(n))
  }))
}))

# Tabela larga: uma linha por preditor, uma coluna por data de corte
d_largo <- reshape(d_todas[, c("corte", "preditor", "d_cohen")],
                   idvar = "preditor", timevar = "corte", direction = "wide")
names(d_largo) <- sub("d_cohen\\.", "", names(d_largo))
print(d_largo, digits = 2)

# write.csv2: vírgula decimal e ponto e vírgula, abre direto no Excel em português
write.csv2(d_todas, file.path(pasta_out, "d_cohen_por_data_longo.csv"), row.names = FALSE)
write.csv2(d_largo, file.path(pasta_out, "d_cohen_por_data_largo.csv"), row.names = FALSE)


# ---- 15b. Robustez: a predição antecipada é real ou efeito da posição? -------
# Os cortes de novembro e dezembro previram tão bem quanto 06/02. Dois testes:
# (a) Modelo só com coordenadas (x, y): se a posição sozinha prevê quase tão bem
#     quanto os sensores, o que o modelo aprende é "onde fica a faixa", e a
#     validação está vazando entre blocos vizinhos da mesma faixa.
# (b) Blocos maiores (100 e 150 m): se a AUC se mantém, o resultado é robusto;
#     se despenca, os blocos de 50 m eram pequenos para manchas tão longas.
refaz_folds <- function(tam) {
  b <- paste(floor(base$x / tam), floor(base$y / tam)); ub <- unique(b)
  set.seed(42); sample(rep(seq_len(n_folds), length.out = length(ub)))[match(b, ub)]
}
auc_so_posicao <- function() {
  p <- rep(NA_real_, nrow(base))
  for (k in seq_len(n_folds)) {
    tr <- base[base$fold != k, ]; te <- base$fold == k
    rf <- randomForest(x = tr[, c("x", "y")], y = factor(tr$acam), ntree = 300)
    p[te] <- predict(rf, base[te, c("x", "y")], type = "prob")[, "1"]
  }
  auc(p, base$acam)
}
cortes_teste <- c("26.11.25", "06.02.26", "13.02.26")
rob <- data.frame()
for (tam in c(50, 100, 150)) {
  base$fold <- refaz_folds(tam)
  cat("\nblocos de", tam, "m\n"); print(table(base$fold, base$acam))
  axy <- auc_so_posicao()
  r <- do.call(rbind, lapply(cortes_teste, avalia_corte, grava = FALSE))
  rob <- rbind(rob, data.frame(bloco_m = tam, corte = r$corte, auc_rf = r$auc_rf,
                               auc_lr = r$auc_lr, ap_rf = r$ap_rf, auc_so_posicao = axy))
}
base$fold <- refaz_folds(tam_bloco2)        # volta aos blocos da seção 15 (150 m)
print(rob, digits = 3)
write.csv(rob, file.path(pasta_out, "predicao_robustez_blocos.csv"), row.names = FALSE)


# ---- 15c. Figuras do d de Cohen (espectral e LiDAR) ----------------------------
# Rodar depois da seção 15 (que grava d_cohen_por_data_largo.csv). Mesmo padrão
# gráfico das outras figuras do script (R base, PNG a 300 dpi).
#   Figura A: NDVI, NDRE e textura do NIR por data de corte
#   Figura B: métricas LiDAR por VOO (cada valor aparece uma vez; nas datas de
#             corte, o mesmo voo se repetia até o voo seguinte)
arq_d       <- file.path(pasta_out, "d_cohen_por_data_largo.csv")
data_evento <- as.Date("2026-02-13")            # início provável do acamamento
como_data   <- function(d) as.Date(d, format = "%d.%m.%y")

dl <- read.csv2(arq_d, check.names = FALSE)     # gravado com write.csv2 (; e ,)
rownames(dl) <- dl$preditor
datas <- setdiff(names(dl), "preditor")
x_ms  <- como_data(datas)
pega  <- function(p) as.numeric(dl[p, datas])

# Eixo x com a data de cada ponto (dd/mm), na escala real do tempo
eixo_datas <- function(x) {
  axis(1, at = x, labels = format(x, "%d/%m"), las = 2, cex.axis = 0.8)
}
# Linhas de referência: zero e efeito grande (|d| = 0,8)
referencias <- function(xmax) {
  abline(h = 0, lty = 3, col = "grey50")
  abline(h = c(-0.8, 0.8), lty = 2, col = "grey80")
  text(as.Date("2026-01-10"), 0.8, "efeito grande", adj = c(0.5, -0.4), cex = 0.7, col = "grey45")
  abline(v = data_evento, lty = 2, col = "#b2182b")
}
xlim_ <- c(as.Date("2025-11-10"), as.Date("2026-02-17"))
ylim_ <- c(-1.4, 1.2)
rot_y <- "d de Cohen (+ = maior onde acamou)"

# ---- Figura A: índices espectrais por data de corte
fig_d_espectral <- function() {
  par(mar = c(5.5, 4.8, 1, 1))
  plot(NA, xlim = xlim_, ylim = ylim_, xaxt = "n", las = 1, xlab = "", ylab = rot_y)
  title(xlab = "Data de corte (dados at\u00e9)", line = 4)
  eixo_datas(x_ms); referencias(xlim_[2])
  lines(x_ms, pega("ndvi_t0"),  type = "o", pch = 19, lty = 1, lwd = 2, col = "#1b7837")
  lines(x_ms, pega("ndre_t0"),  type = "o", pch = 1,  lty = 2, lwd = 2, col = "#1b7837")
  lines(x_ms, pega("cvnir_t0"), type = "o", pch = 15, lty = 1, lwd = 2, col = "grey40")
  legend("topleft", c("NDVI", "NDRE", "Textura do NIR"),
         col = c("#1b7837", "#1b7837", "grey40"), pch = c(19, 1, 15), lty = c(1, 2, 1),
         lwd = 2, bty = "n", cex = 0.8)
}

# ---- Figura B: métricas LiDAR por voo
# Para cada data de corte, o voo LiDAR usado é o último até ela; fica a primeira
# data de corte de cada voo.
voo_do_corte <- sapply(datas, function(d) {
  v <- usar[como_data(usar) <= como_data(d)]
  if (length(v)) tail(v, 1) else NA })
prim <- !is.na(voo_do_corte) & !duplicated(voo_do_corte)
lid  <- data.frame(voo        = como_data(voo_do_corte[prim]),
                   rugosidade = pega("zsd_ult")[prim],
                   cresc_ult  = pega("cresc_ult")[prim],
                   cresc_acum = pega("cresc_acum")[prim])

fig_d_lidar <- function() {
  par(mar = c(5.5, 4.8, 1, 1))
  plot(NA, xlim = xlim_, ylim = ylim_, xaxt = "n", las = 1, xlab = "", ylab = rot_y)
  title(xlab = "Data do voo LiDAR", line = 4)
  eixo_datas(lid$voo); referencias(xlim_[2])
  lines(lid$voo, lid$cresc_ult,  type = "o", pch = 19, lty = 1, lwd = 2, col = "#1b7837")
  lines(lid$voo, lid$cresc_acum, type = "o", pch = 1,  lty = 2, lwd = 2, col = "#1b7837")
  lines(lid$voo, lid$rugosidade, type = "o", pch = 15, lty = 1, lwd = 2, col = "grey40")
  legend("topleft", c("Crescimento desde o voo anterior", "Crescimento acumulado desde 26/11",
                         "Rugosidade do dossel"),
         col = c("#1b7837", "#1b7837", "grey40"), pch = c(19, 1, 15), lty = c(1, 2, 1),
         lwd = 2, bty = "n", cex = 0.8)
}

fig_d_espectral()
png(file.path(pasta_out, "fig_d_cohen_espectral.png"), width = 2000, height = 1500, res = 300)
fig_d_espectral(); dev.off()

fig_d_lidar()
png(file.path(pasta_out, "fig_d_cohen_lidar.png"), width = 2000, height = 1500, res = 300)
fig_d_lidar(); dev.off()


# ---- 15d. Figura da AUC por data de corte ---------------------------------------
# Mesmo padrão das figuras do d de Cohen. Lê o CSV gravado pela seção 15.
tc <- read.csv(file.path(pasta_out, "predicao_por_data_de_corte.csv"))
x_tc <- as.Date(tc$corte, format = "%d.%m.%y")

fig_auc <- function() {
  par(mar = c(5.5, 4.8, 1, 1))
  plot(x_tc, tc$auc_lr, type = "n", ylim = c(0.4, 1), xaxt = "n", yaxt = "n",
       xlab = "", ylab = "AUC")
  axis(1, at = x_tc, labels = format(x_tc, "%d/%m"), las = 2, cex.axis = 0.8)
  yt <- seq(0.4, 1, 0.1)
  axis(2, at = yt, labels = format(yt, nsmall = 1, decimal.mark = ","), las = 1)
  title(xlab = "Data de corte (dados at\u00e9)", line = 4)
  abline(h = 0.5, lty = 3, col = "grey50")
  text(x_tc[1], 0.5, "acaso", adj = c(0, -0.5), cex = 0.8, col = "grey40")
  abline(v = data_evento, lty = 2, col = "#b2182b")
  lines(x_tc, tc$auc_lr, type = "o", pch = 19, lty = 1, lwd = 2, col = "#1b7837")
  lines(x_tc, tc$auc_rf, type = "o", pch = 1,  lty = 2, lwd = 2, col = "grey40")
  legend("bottomleft", c("Regress\u00e3o log\u00edstica", "Random Forest"),
         col = c("#1b7837", "grey40"), pch = c(19, 1), lty = c(1, 2), lwd = 2,
         bty = "n", cex = 0.85)
}
fig_auc()
png(file.path(pasta_out, "fig_auc_por_data.png"), width = 2000, height = 1500, res = 300)
fig_auc()
dev.off()
# Resultado obtido: AUC de 0,87 já em 26/11 (logística); mínimo em 30/01
# (0,55 na logística, 0,70 no Random Forest), com o dossel fechado.
