# Figuras do artigo temporal. Análise principal no desenho da orientadora (nov/2026):
# As figuras não dependem só de cor (exigência da revista): tipo de linha, forma do ponto ou contraste de claro/escuro.
#   Figura 1  mapa: ordem de vizinhança (cor), municípios com mineração (hachura), áreas mineradas, lama, B1 e localização em MG
#   Figura 2  GAM da série somada: área toda, x ordem, x mineração (colunas) e desfecho (linhas), sem AR(1) (17)
#   Figura 3  STI por ordem de vizinhança: óbitos e internações (colunas), uma linha por ordem e gráfico de floresta (21)
#   Figura 4  STI por atividade de mineração (área total, com e sem), no mesmo formato (21)
# Material suplementar (análises complementares):
#   artigo_figS_gam_ordem.png   GAM por ordem (06);
#   artigo_figS_mineracao.png   razão entre grupos de mineração, modelo por município (13)
# Lê só resultados já gerados: não reajusta modelos.
#
# Entradas: Resultados/gam_area_total_curvas.csv (17), Resultados/sti_glmmtmb_{figuras_ajuste,grupos_coeficientes}.csv (21),
#           Resultados/gam_rr_tendencia_mensal.csv (06),
#           Resultados/mineracao_grupos_gam_razao_tempo{,_brumadinho}.csv (13), Bases/mineracao_pop_distancia_10m.rds (12d),
#           Mapas/shapes/mapa_base_reprojetado/ (33 municípios), MapBiomas 10 m 2018 (12a),
#           qualidade_do_ar/semad/estacoes/Estações de monitoramento.kml (ponto do rompimento e área da lama),
#           contorno de MG (geobr, guardado em Bases/contorno_mg.rds na primeira execução)
# Saídas:   Gráficos/artigo_fig1_mapa.png ... artigo_fig4_mineracao.png
# Versão em inglês (para a revista): Rscript Script/16_figuras_artigo.R en
#           -> Gráficos/english/Figure_1..4.png e Figure_S1..S4.png

library(here)
source(here("Script", "00_parametros.R"))
library(sf)
library(terra)
library(patchwork)
terraOptions(progress = 0)

crs_utm <- 31983
ler <- function(arquivo) read_csv2(here("Resultados", arquivo), show_col_types = FALSE, progress = FALSE)
largura_cm <- 17   # largura útil de uma página A4 com margens ABNT

# ---- Idioma dos rótulos ------------------------------------------------------------------------------------------
# Os dados continuam com os nomes em português; só o texto que aparece na figura é traduzido por tr().
ingles <- "en" %in% commandArgs(trailingOnly = TRUE)
dicionario <- c(
  "Internações" = "Hospitalizations", "Óbitos" = "Deaths",
  "Área de estudo" = "Study area", "Ordem de vizinhança" = "Neighborhood order", "Atividade de mineração" = "Mining activity",
  "Área total" = "Whole area", "Brumadinho" = "Brumadinho",
  "Vizinhos de 1ª ordem" = "First-order neighbors", "Vizinhos de 2ª ordem" = "Second-order neighbors",
  "Com mineração" = "Mining", "Sem mineração" = "Non-mining",
  "Pré-rompimento" = "Before the collapse", "Pós-rompimento, antes da pandemia" = "After the collapse, before the pandemic",
  "Pandemia e após" = "Pandemic and after", "Rompimento" = "Dam collapse", "Pandemia" = "Pandemic",
  "Ordem 0 (Brumadinho)" = "Order 0 (Brumadinho)", "Ordem 1" = "Order 1", "Ordem 2" = "Order 2", "Ordem 0" = "Order 0",
  "Com mineração / sem mineração" = "Mining / non-mining", "Brumadinho / sem mineração" = "Brumadinho / non-mining",
  "Área minerada (MapBiomas 2018)" = "Mined area (MapBiomas 2018)", "Área atingida pelos rejeitos" = "Area hit by the tailings",
  "Barragem B1 (rompimento)" = "B1 dam (collapse site)",
  "Razão O/E = 1" = "Rate ratio = 1")
tr <- function(x) {
  x <- as.character(x)
  if (!ingles) return(x)
  traduzido <- unname(dicionario[x])
  ifelse(is.na(traduzido), x, traduzido)
}
texto <- function(pt, en) if (ingles) en else pt
destino <- function(arquivo_pt, arquivo_en) {
  if (!ingles) return(here("Gráficos", arquivo_pt))
  dir.create(here("Gráficos", "english"), showWarnings = FALSE)
  here("Gráficos", "english", arquivo_en)
}

tema <- theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        plot.title = element_text(face = "bold", size = 10, hjust = 0.5),
        strip.text = element_text(face = "bold", hjust = 0, size = 8.5),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 7), axis.text.y = element_text(size = 7.5))
faixa_pandemia <- function(log = FALSE) annotate("rect", xmin = pandemia_inicio, xmax = pandemia_fim %m+% months(1),
                                                 ymin = if (log) 0 else -Inf, ymax = Inf, fill = "gray88")
linha_corte <- geom_vline(xintercept = data_corte, linetype = "dashed", color = "#c0392b", linewidth = 0.4)
eixo_x <- scale_x_date(date_breaks = "2 years", date_labels = "%Y", expand = expansion(mult = 0.01))
rotulos_ordem <- c("Ordem 0" = "Ordem 0 (Brumadinho)", "Ordem 1" = "Ordem 1", "Ordem 2" = "Ordem 2")
virgula <- function(x) format(x, decimal.mark = if (ingles) "." else ",", trim = TRUE)   # marca decimal do idioma
# Eixo y comum a todos os painéis de uma mesma imagem (cada imagem tem a sua escala)
y_comum <- function(...) coord_cartesian(ylim = range(c(...), na.rm = TRUE))
# As explicações das figuras ficam só nas legendas do Word (fig.cap do .Rmd), não dentro das imagens

# ---- Figura 2 (principal): GAM da série somada -----------------------------------------------------------------
gam_area <- ler("gam_area_total_curvas.csv") %>%
  mutate(modelo = factor(modelo, levels = c("Área de estudo", "Ordem de vizinhança", "Atividade de mineração")))
stopifnot(nrow(gam_area) == 2 * 6 * 144)
cores_area <- c("Área de estudo" = "#2c5d63", "Brumadinho" = "#0b8a3e", "Vizinhos de 1ª ordem" = "#2166ac",
                "Vizinhos de 2ª ordem" = "#74add1", "Com mineração" = "#b5650f", "Sem mineração" = "#4d9221",
                "Razão O/E = 1" = "#d7191c")
tipos_area <- c("Área de estudo" = "solid", "Brumadinho" = "solid", "Vizinhos de 1ª ordem" = "42",
                "Vizinhos de 2ª ordem" = "12", "Com mineração" = "solid", "Sem mineração" = "42", "Razão O/E = 1" = "solid")
preenche_area <- replace(cores_area, "Razão O/E = 1", "white")
y_fig2 <- y_comum(gam_area$IC95_inf, gam_area$IC95_sup)
painel_area <- function(sis, mod) {
  ggplot(filter(gam_area, sistema == sis, modelo == mod), aes(mes_ano, color = grupo, fill = grupo)) +
    geom_hline(yintercept = 1, color = cores_area[["Razão O/E = 1"]], linewidth = 0.4) +
    geom_ribbon(aes(ymin = IC95_inf, ymax = IC95_sup), alpha = 0.18, color = NA) +
    geom_line(aes(y = RR, linetype = grupo), linewidth = 0.7) +
    scale_linetype_manual(values = tipos_area, breaks = names(cores_area), labels = tr) +
    scale_color_manual(values = cores_area, breaks = names(cores_area), labels = tr) +
    scale_fill_manual(values = preenche_area, breaks = names(cores_area), labels = tr) +
    eixo_x + scale_y_continuous(labels = virgula) + y_fig2 +
    labs(title = if (sis == "Internações") tr(mod) else NULL, x = NULL,
         y = if (mod == "Área de estudo") paste0(tr(sis), texto("\nRazão O/E", "\nRate ratio")) else NULL, color = NULL, fill = NULL, linetype = NULL) + tema
}
# A legenda vem de um painel auxiliar com todos os grupos (inclusive a linha da razão = 1); os painéis não têm legenda
legenda_area <- ggplot(tibble(grupo = factor(names(cores_area), levels = names(cores_area)), x = as.Date("2013-01-01"), y = 1),
                       aes(x, y, color = grupo, fill = grupo, linetype = grupo)) +
  geom_ribbon(aes(ymin = y - 0.1, ymax = y + 0.1), alpha = 0.18, color = NA) + geom_line(linewidth = 0.7) +
  scale_linetype_manual(values = tipos_area, labels = tr) + scale_color_manual(values = cores_area, labels = tr) +
  scale_fill_manual(values = preenche_area, labels = tr) +
  labs(color = NULL, fill = NULL, linetype = NULL) + theme_void(base_size = 9) +
  theme(legend.position = "bottom", legend.key.width = unit(11, "mm"), legend.text = element_text(size = 8)) +
  guides(color = guide_legend(nrow = 2, byrow = TRUE), fill = guide_legend(nrow = 2, byrow = TRUE),
         linetype = guide_legend(nrow = 2, byrow = TRUE))
paineis_area <- c(map(levels(gam_area$modelo), ~ painel_area("Internações", .x)),
                  map(levels(gam_area$modelo), ~ painel_area("Óbitos", .x)))
fig2_area <- wrap_plots(c(map(paineis_area, ~ .x + theme(legend.position = "none")), list(guide_area(), legenda_area)),
                        design = "ABC\nDEF\nGGG\nHHH", heights = c(1, 1, 0.22, 0.001)) +
  plot_layout(guides = "collect")
ggsave(destino("artigo_fig2_gam_area.png", "Figure_2.png"), fig2_area, width = largura_cm, height = 13, units = "cm", dpi = 400, bg = "white")

# ---- Figuras 3 e 4 (principais): STI por bloco de comparação ------------------------------------------------------
# Figura 3: ordem de vizinhança; Figura 4: atividade de mineração. Colunas = desfecho; linhas = categorias; a última
# linha é o gráfico de floresta com as mudanças de nível (rompimento e pandemia) dos mesmos modelos (21).
sti_aj <- ler("sti_glmmtmb_figuras_ajuste.csv")
sti_coef <- ler("sti_glmmtmb_grupos_coeficientes.csv") %>%
  mutate(sistema = c(internacoes = "Internações", obitos = "Óbitos")[desfecho],
         grupo = recode(grupo, "Brumadinho" = "Ordem 0", "1ª ordem" = "Ordem 1", "2ª ordem" = "Ordem 2"),
         termo = recode(termo, "rompimento" = "intervencao"))
cores_per <- c("Pré-rompimento" = "#2b5c8f", "Pós-rompimento, antes da pandemia" = "#d95f02", "Pandemia e após" = "#7a3e9d")
desfechos <- c("Óbitos", "Internações")
painel_sti <- function(sis, g, rotulo, primeira_linha, limites) {
  d <- filter(sti_aj, sistema == sis, grupo == g) %>% mutate(periodo = factor(periodo, levels = names(cores_per)))
  stopifnot(nrow(d) == 144)
  ggplot(d, aes(mes_ano)) +
    geom_hline(yintercept = 1, linetype = "dotted", color = "gray40") +
    geom_point(aes(y = observado), color = "gray55", size = 0.4, alpha = 0.7) +
    geom_ribbon(aes(ymin = inf, ymax = sup, group = periodo, fill = periodo), alpha = 0.25) +
    geom_line(aes(y = ajustado, group = periodo, color = periodo, linetype = periodo), linewidth = 0.6) +
    scale_linetype_manual(values = setNames(c("solid", "21", "52"), names(cores_per)), labels = tr) +
    linha_corte + geom_vline(xintercept = pandemia_inicio, linetype = "dotted", color = "#7a3e9d", linewidth = 0.4) +
    eixo_x + scale_y_continuous(labels = virgula) + limites +
    scale_color_manual(values = cores_per, labels = tr) + scale_fill_manual(values = cores_per, labels = tr) +
    labs(title = if (primeira_linha) tr(sis) else NULL, x = NULL,
         y = if (sis == desfechos[1]) paste0(tr(rotulo), texto("\nRazão O/E", "\nRate ratio")) else NULL, color = NULL, fill = NULL, linetype = NULL) + tema
}
# categorias: vetor nomeado, nome = rótulo na figura, valor = grupo nos CSVs
floresta <- function(categorias) {
  d <- sti_coef %>% filter(grupo %in% categorias, termo %in% c("intervencao", "pandemia")) %>%
    mutate(rotulo = factor(names(categorias)[match(grupo, categorias)], levels = rev(names(categorias))),
           sistema = factor(sistema, levels = desfechos),
           termo = factor(if_else(termo == "intervencao", "Rompimento", "Pandemia"), levels = c("Rompimento", "Pandemia")))
  stopifnot(nrow(d) == 2 * 2 * length(categorias))
  ggplot(d, aes(RR, rotulo, color = termo, shape = termo)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "gray50") +
    geom_pointrange(aes(xmin = IC95_inf, xmax = IC95_sup), position = position_dodge(width = 0.55), size = 0.35, linewidth = 0.5) +
    scale_shape_manual(values = c("Rompimento" = 16, "Pandemia" = 17), labels = tr) +
    scale_x_log10(breaks = c(0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 1, 1.2, 1.4), labels = virgula) +
    scale_color_manual(values = c("Rompimento" = "#c0392b", "Pandemia" = "#7a3e9d"), labels = tr) +
    scale_y_discrete(labels = tr) +
    facet_wrap(~ sistema, nrow = 1, labeller = as_labeller(tr)) +
    labs(title = texto("Mudança de nível, RR (IC 95%)", "Level change, RR (95% CI)"), x = NULL, y = NULL, color = NULL, shape = NULL) + tema +
    theme(strip.text = element_text(size = 9, hjust = 0.5), axis.text.x = element_text(angle = 0, hjust = 0.5),
          panel.spacing = unit(5, "mm"))
}
figura_bloco <- function(linhas, categorias_floresta, arquivo, arquivo_en) {
  todos <- filter(sti_aj, grupo %in% linhas)
  limites <- y_comum(todos$observado, todos$inf, todos$sup)   # eixo y comum a toda a imagem
  paineis <- list()
  for (i in seq_along(linhas)) for (sis in desfechos)
    paineis <- c(paineis, list(painel_sti(sis, linhas[[i]], names(linhas)[i], i == 1, limites)))
  series <- wrap_plots(paineis, ncol = 2) + plot_layout(guides = "collect") & theme(legend.position = "bottom", legend.key.width = unit(11, "mm"))
  fig <- wrap_elements(full = series) / wrap_elements(full = floresta(categorias_floresta)) + plot_layout(heights = c(3.1, 1.1))
  ggsave(destino(arquivo, arquivo_en), fig, width = largura_cm, height = 21, units = "cm", dpi = 400, bg = "white")
}
linhas_ordem <- c("Brumadinho" = "Ordem 0", "Vizinhos de 1ª ordem" = "Ordem 1", "Vizinhos de 2ª ordem" = "Ordem 2")
linhas_mineracao <- c("Área total" = "Área total", "Com mineração" = "Com mineração", "Sem mineração" = "Sem mineração")
figura_bloco(linhas_ordem, c("Área total" = "Área total", linhas_ordem), "artigo_fig3_sti_ordem.png", "Figure_3.png")
figura_bloco(linhas_mineracao, linhas_mineracao, "artigo_fig4_sti_mineracao.png", "Figure_4.png")

# ---- Figura 3: GAM -----------------------------------------------------------------------------------------------
gam <- ler("gam_rr_tendencia_mensal.csv") %>% mutate(ordem = factor(rotulos_ordem[ordem], levels = rotulos_ordem))
stopifnot(nrow(gam) == 2 * 3 * 144)
coluna_gam <- function(sis) {
  ggplot(filter(gam, sistema == sis), aes(mes_ano)) +
    faixa_pandemia() +
    geom_hline(yintercept = 1, linetype = "dotted", color = "gray40") +
    geom_ribbon(aes(ymin = IC95_inf, ymax = IC95_sup), fill = "#2c5d63", alpha = 0.2) +
    geom_line(aes(y = RR), color = "#2c5d63", linewidth = 0.7) +
    linha_corte + eixo_x +
    facet_wrap(~ ordem, ncol = 1, labeller = as_labeller(tr)) + y_comum(gam$IC95_inf, gam$IC95_sup) +
    scale_y_continuous(labels = virgula) +
    labs(title = tr(sis), x = NULL,
         y = if (sis == "Internações") texto("RTI", "Hospitalization rate ratio") else texto("RTM", "Mortality rate ratio")) + tema
}
fig3 <- coluna_gam("Internações") | coluna_gam("Óbitos")
ggsave(destino("artigo_figS_gam_ordem.png", "Figure_S3.png"), fig3, width = largura_cm, height = 16, units = "cm", dpi = 400, bg = "white")

# ---- Figura 4: mineração --------------------------------------------------------------------------------------------
# Com mineração (17 municípios, Brumadinho incluído) vem do modelo principal de dois grupos; Brumadinho, da análise
# própria com três grupos. Ambos em relação aos municípios sem mineração.
razao <- bind_rows(
  ler("mineracao_grupos_gam_razao_tempo.csv") %>%
    filter(definicao == "> 1% a 500 m (principal)", grupo == "Com mineração") %>%
    mutate(curva = "Com mineração / sem mineração"),
  ler("mineracao_grupos_gam_razao_tempo_brumadinho.csv") %>%
    filter(grupo == "Brumadinho") %>%
    mutate(curva = "Brumadinho / sem mineração")) %>%
  mutate(curva = factor(curva, levels = c("Com mineração / sem mineração", "Brumadinho / sem mineração")))
stopifnot(nrow(razao) == 2 * 2 * 144)
cores_curva <- c("Com mineração / sem mineração" = "#b5650f", "Brumadinho / sem mineração" = "#a3214f")
fig4 <- ggplot(razao, aes(mes_ano, color = curva, fill = curva)) +
  faixa_pandemia(log = TRUE) +
  geom_hline(yintercept = 1, linetype = "dotted", color = "gray40") +
  geom_ribbon(aes(ymin = IC95_inf, ymax = IC95_sup), alpha = 0.15, color = NA) +
  geom_line(aes(y = RR, linetype = curva), linewidth = 0.75) +
  linha_corte + eixo_x +
  facet_wrap(~ sistema, nrow = 1, labeller = as_labeller(tr)) +
  scale_y_log10(breaks = c(0.6, 0.7, 0.8, 0.9, 1, 1.2, 1.4, 1.6, 2, 2.5, 3), labels = virgula) +
  scale_color_manual(values = cores_curva, labels = tr) + scale_fill_manual(values = cores_curva, labels = tr) +
  scale_linetype_manual(values = c("solid", "longdash"), labels = tr) +
  labs(x = NULL, y = texto("Razão entre grupos (escala log)", "Ratio between groups (log scale)"), color = NULL, fill = NULL, linetype = NULL) +
  tema + theme(strip.text = element_text(size = 10, hjust = 0.5))
ggsave(destino("artigo_figS_mineracao.png", "Figure_S4.png"), fig4, width = largura_cm, height = 9, units = "cm", dpi = 400, bg = "white")

# ---- Figura 1: mapa ---------------------------------------------------------------------------------------------------
municipios <- st_read(here("Mapas", "shapes", "mapa_base_reprojetado", "mapa_base_reprojetado.shp"), quiet = TRUE) %>%
  st_transform(crs_utm) %>%
  left_join(ordem_vizinhanca, by = c("NM_MUN" = "name_muni")) %>%
  left_join(readRDS(here("Bases", "mineracao_pop_distancia_10m.rds")) %>% select(NM_MUN, grupo_mineracao), by = "NM_MUN")
stopifnot(nrow(municipios) == 33, !anyNA(municipios$ordem_vizinhança), !anyNA(municipios$grupo_mineracao))

kml <- st_read(here("qualidade_do_ar", "semad", "estacoes", "Estações de monitoramento.kml"), quiet = TRUE) %>%
  st_zm() %>% st_transform(crs_utm)
rompimento <- filter(kml, Name == "Rompimento")
lama <- filter(kml, str_detect(Name, "lama"))
stopifnot(nrow(rompimento) == 1, nrow(lama) == 1)

# Áreas mineradas (MapBiomas 2018, classe 30), agregadas a ~50 m só para desenhar
r <- rast(here("Mapas", "rasters", "mapbiomas_10m_col4", "mapbiomas_10m_col4_2018.tif"))
janela <- st_union(municipios) %>% st_buffer(1000) %>% st_transform(crs(r))
r <- crop(r, vect(janela), snap = "out")
minas <- aggregate(r == 30, fact = 5, fun = "max", na.rm = TRUE)
minas <- as.polygons(ifel(minas == 1, 1, NA), dissolve = TRUE) %>% st_as_sf() %>% st_transform(crs_utm) %>%
  st_intersection(st_union(municipios))

# Contorno de MG para o mapa de localização
arquivo_mg <- here("Bases", "contorno_mg.rds")
if (!file.exists(arquivo_mg)) saveRDS(geobr::read_state(code_state = "MG", year = 2020, showProgress = FALSE), arquivo_mg)
mg <- readRDS(arquivo_mg) %>% st_transform(crs_utm)

# Hachura dos municípios com mineração: linhas diagonais paralelas cortadas pelos polígonos (sem pacote extra)
caixa <- st_bbox(municipios)
passo <- 1800   # distância entre as linhas da hachura (m)
largura_caixa <- caixa[["xmax"]] - caixa[["xmin"]]; altura_caixa <- caixa[["ymax"]] - caixa[["ymin"]]
hachura <- map(seq(-altura_caixa, largura_caixa, by = passo), function(d) {
  x0 <- caixa[["xmin"]] + d
  st_linestring(rbind(c(x0, caixa[["ymin"]]), c(x0 + altura_caixa, caixa[["ymax"]])))
}) %>% st_sfc(crs = crs_utm) %>% st_union() %>%
  st_intersection(st_union(filter(municipios, grupo_mineracao == "Com mineração"))) %>% st_sf(geometry = .)

# Em Brumadinho (azul escuro) a hachura vai em branco para aparecer
brum <- st_union(filter(municipios, NM_MUN == "Brumadinho"))
hachura_brum <- st_intersection(hachura, brum)
hachura_fora <- st_difference(hachura, brum)

escala_km <- 20
barra <- function() {
  x0 <- caixa[["xmin"]] + 2000; y0 <- caixa[["ymin"]] + 2500
  list(annotate("rect", xmin = x0, xmax = x0 + escala_km * 500, ymin = y0, ymax = y0 + 900, fill = "black"),
       annotate("rect", xmin = x0 + escala_km * 500, xmax = x0 + escala_km * 1000, ymin = y0, ymax = y0 + 900, fill = "white", color = "black", linewidth = 0.2),
       annotate("text", x = c(x0, x0 + escala_km * 500, x0 + escala_km * 1000), y = y0 + 2600, label = c("0", "10", "20 km"), size = 2.2),
       annotate("text", x = caixa[["xmax"]] - 3000, y = caixa[["ymax"]] - 1500, label = "N", fontface = "bold", size = 3),
       annotate("segment", x = caixa[["xmax"]] - 3000, xend = caixa[["xmax"]] - 3000, y = caixa[["ymax"]] - 9000, yend = caixa[["ymax"]] - 3200,
                arrow = arrow(length = unit(1.4, "mm"), type = "closed"), linewidth = 0.4))
}
tema_mapa <- theme_void(base_size = 8.5) +
  theme(legend.position = "right", legend.key.size = unit(3.6, "mm"), legend.text = element_text(size = 7),
        legend.title = element_text(size = 7.5, face = "bold"), legend.spacing.y = unit(1, "mm"),
        panel.border = element_rect(fill = NA, color = "gray75", linewidth = 0.3))
cores_ordem <- c("Ordem 0" = "#08519c", "Ordem 1" = "#6baed6", "Ordem 2" = "#deebf7")
n_ordem <- count(st_drop_geometry(municipios), ordem_vizinhança)$n
rotulo_ordem <- c("Ordem 0 (Brumadinho)", paste0("Ordem 1 (", n_ordem[2], " municípios)"), paste0("Ordem 2 (", n_ordem[3], " municípios)"))
if (ingles) rotulo_ordem <- c("Order 0 (Brumadinho)", paste0("Order ", 1:2, " (", n_ordem[2:3], " municipalities)"))
n_com <- sum(municipios$grupo_mineracao == "Com mineração")

localizacao <- ggplot() +
  geom_sf(data = mg, fill = "gray92", color = "gray50", linewidth = 0.2) +
  geom_sf(data = st_union(municipios), fill = "#08519c", color = NA) +
  annotate("text", x = st_bbox(mg)[["xmin"]] + 1e5, y = st_bbox(mg)[["ymax"]] - 1e5, label = "MG", size = 2.2, fontface = "bold") +
  coord_sf(datum = NA) + theme_void() + theme(panel.border = element_rect(fill = "white", color = "gray60", linewidth = 0.3))

mapa <- ggplot() +
  geom_sf(data = municipios, aes(fill = ordem_vizinhança), color = "white", linewidth = 0.35) +
  geom_sf(data = hachura_fora, aes(linetype = paste0("Município com mineração (", n_com, ")")), color = "gray20", linewidth = 0.26) +
  geom_sf(data = hachura_brum, color = "white", linewidth = 0.26, alpha = 0.8) +
  geom_sf(data = minas, aes(color = "Área minerada (MapBiomas 2018)"), fill = "#1a1a1a", linewidth = 0.25) +
  geom_sf(data = lama, aes(color = "Área atingida pelos rejeitos"), fill = "#ffb000", linewidth = 0.25) +
  geom_sf(data = filter(municipios, NM_MUN == "Brumadinho"), fill = NA, color = "black", linewidth = 0.5) +
  geom_sf(data = rompimento, aes(shape = "Barragem B1 (rompimento)"), size = 2.2, color = "black", fill = "white", stroke = 0.5) +
  barra() +
  scale_fill_manual(values = cores_ordem, labels = rotulo_ordem, name = texto("Ordem de vizinhança", "Neighborhood order")) +
  scale_linetype_manual(values = "solid", name = NULL,
                        labels = texto(paste0("Município com mineração (", n_com, ")"), paste0("Mining municipality (", n_com, ")"))) +
  scale_color_manual(values = c("Área minerada (MapBiomas 2018)" = "#1a1a1a", "Área atingida pelos rejeitos" = "#ffb000"), name = NULL, labels = tr) +
  scale_shape_manual(values = c("Barragem B1 (rompimento)" = 24), name = NULL, labels = tr) +
  guides(fill = guide_legend(order = 1),
         linetype = guide_legend(order = 2, override.aes = list(color = "gray20", linewidth = 0.5)),
         color = guide_legend(order = 3, override.aes = list(fill = c("#ffb000", "#1a1a1a"))),
         shape = guide_legend(order = 4)) +
  coord_sf(datum = NA, expand = FALSE) + tema_mapa

fig1 <- mapa + inset_element(localizacao, left = 0.0, bottom = 0.7, right = 0.22, top = 1.0, align_to = "panel")
ggsave(destino("artigo_fig1_mapa.png", "Figure_1.png"), fig1, width = largura_cm, height = 10.5, units = "cm", dpi = 400, bg = "white")

# Os mapas têm proporção fixa, e o patchwork deixa faixas brancas em volta: recorta as bordas brancas (margem de 20 px)
recortar_branco <- function(arquivo, margem = 20) {
  img <- png::readPNG(arquivo)
  branco <- apply(img[, , 1:3, drop = FALSE], c(1, 2), function(p) all(p > 0.98))
  linhas <- which(!apply(branco, 1, all)); colunas <- which(!apply(branco, 2, all))
  l <- max(1, min(linhas) - margem):min(dim(img)[1], max(linhas) + margem)
  c <- max(1, min(colunas) - margem):min(dim(img)[2], max(colunas) + margem)
  png::writePNG(img[l, c, , drop = FALSE], arquivo, dpi = 400)
}
recortar_branco(destino("artigo_fig1_mapa.png", "Figure_1.png"))

# ---- Séries mensais: figuras S1 e S2 em inglês e comparação com x sem mineração (os dois idiomas) -----------------
# Em português S1 e S2 saem do 08 e do 13; aqui são redesenhadas a partir dos CSVs desses scripts, sem título dentro
# da imagem (a revista pede a legenda separada).
figura_mensal <- function(d, cores, arquivo) {
  p <- ggplot(mutate(d, grupo = factor(grupo, levels = names(cores)), sistema = factor(sistema, levels = c("Internações", "Óbitos"))),
              aes(mes_ano, color = grupo)) +
    annotate("rect", xmin = pandemia_inicio, xmax = pandemia_fim %m+% months(1), ymin = -Inf, ymax = Inf,
             fill = "gray85", alpha = 0.5) +
    linha_corte +
    geom_line(aes(y = taxa_padronizada), linewidth = 0.3, alpha = 0.35) +
    geom_point(aes(y = taxa_padronizada), size = 0.5, alpha = 0.45) +
    geom_line(aes(y = media_movel_12m), linewidth = 0.9, na.rm = TRUE) +
    facet_wrap(~ sistema, ncol = 1, scales = "free_y", labeller = as_labeller(tr)) +
    scale_color_manual(values = cores, labels = tr) + eixo_x +
    labs(x = NULL, y = texto("Taxa padronizada por 100 mil por mês", "Age-standardized rate per 100,000 per month"), color = NULL) + tema
  ggsave(arquivo, p, width = largura_cm, height = 13, units = "cm", dpi = 400, bg = "white")
}
if (ingles) {
  figura_mensal(ler("desc_series_mensais.csv") %>% rename(grupo = `ordem_vizinhança`),
                c("Ordem 0" = "#b2182b", "Ordem 1" = "#2166ac", "Ordem 2" = "#4d9221"), destino("", "Figure_S1.png"))
  figura_mensal(ler("mineracao_grupos_series_mensais_brumadinho.csv"),
                c("Sem mineração" = "#4d9221", "Com mineração" = "#8c510a", "Brumadinho" = "#b2182b"), destino("", "Figure_S2.png"))
}
# Municípios com (17, Brumadinho incluído) e sem mineração: definição principal do 13
figura_mensal(ler("mineracao_grupos_series_mensais.csv"),
              c("Sem mineração" = "#4d9221", "Com mineração" = "#8c510a"),
              destino("artigo_figS_mineracao_series.png", "Figure_mining_monthly_series.png"))
message("Figuras do artigo geradas em ", if (ingles) "Gráficos/english/Figure_*.png" else "Gráficos/artigo_fig*.png")
