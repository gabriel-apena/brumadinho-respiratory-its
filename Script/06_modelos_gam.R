# Tendência de longo prazo por ordem de vizinhança via GAM binomial negativo (descritivo, sem termo de intervenção).
#
#   resposta ~ ordem + s(tempo, by = ordem, k = 20) + s(mes, cc) + s(name_muni, re) + offset
#
#   s(tempo, by = ordem)  uma curva de tendência para cada ordem; k = 20 (~1 grau de liberdade a cada 7 meses),
#                         suficiente para variações interanuais. A suavização é penalizada (REML), então k é um teto.
#   s(mes, bs = "cc")     sazonalidade cíclica, separada da tendência
#   s(name_muni, bs="re") heterogeneidade entre municípios da mesma ordem
#
# razao: observados + offset(log(esperados))        -> razão padronizada O/E (indireta, referência MG)
# taxa:  casos_padronizados + offset(log(pop))      -> taxa padronizada por idade (direta, pop. MG 2022)
#
# Saídas: Resultados/gam_resumo.csv e gráficos em Gráficos/

library(here)
source(here("Script", "00_parametros.R"))
library(mgcv)

k_tempo <- 20

ajustar_gam <- function(serie, tipo) {
  dados <- serie %>%
    mutate(tempo = interval(min(mes_ano), mes_ano) %/% months(1) + 1,
           ordem = factor(ordem_vizinhança),
           name_muni = factor(name_muni))
  resposta <- if (tipo == "razao") "observados" else "casos_padronizados"
  offset   <- if (tipo == "razao") "offset(log(esperados))" else "offset(log(pop))"
  # Com uma única ordem (ex.: subgrupo em que só uma ordem tem casos suficientes), sem termo de ordem
  tendencia <- if (nlevels(dados$ordem) > 1) paste("ordem + s(tempo, by = ordem, k =", k_tempo, ")") else
    paste("s(tempo, k =", k_tempo, ")")
  formula <- paste(resposta, "~", tendencia, "+",
                   "s(mes, bs = 'cc', k = 12) + s(name_muni, bs = 're') +", offset)
  modelo <- gam(as.formula(formula), knots = list(mes = c(0.5, 12.5)),
                family = nb(), data = dados, method = "REML")
  list(modelo = modelo, dados = dados)
}

resumo_gam <- function(ajuste, sistema, tipo) {
  s <- summary(ajuste$modelo)$s.table
  k <- k.check(ajuste$modelo)
  tibble(sistema, desfecho = tipo, termo = rownames(s),
         edf = s[, "edf"], p_valor = s[, "p-value"],
         k_indice = k[rownames(s), "k-index"], k_p = k[rownames(s), "p-value"],
         desvio_explicado = summary(ajuste$modelo)$dev.expl)
}

# Tendência com sazonalidade média. Ordens com vários municípios: município típico (sem efeito aleatório).
# Ordem 0 tem só Brumadinho: o intercepto da ordem e o efeito aleatório não se separam, então o efeito
# de Brumadinho é mantido na predição (senão o IC fica artificialmente largo).
predizer_gam <- function(ajuste, tipo) {
  escala <- if (tipo == "razao") 1 else 1e5
  novos <- ajuste$dados %>%
    group_by(ordem) %>%
    mutate(unico = n_distinct(name_muni) == 1, municipio = first(name_muni)) %>%
    ungroup() %>%
    distinct(ordem, tempo, mes_ano, unico, municipio) %>%
    mutate(mes = 6, esperados = 1, pop = 1, name_muni = municipio)
  novos %>%
    group_split(unico) %>%
    map(function(d) {
      excluir <- if (d$unico[1]) "s(mes)" else c("s(mes)", "s(name_muni)")
      pr <- predict(ajuste$modelo, newdata = d, type = "link", se.fit = TRUE, exclude = excluir)
      d %>% mutate(pred = exp(pr$fit) * escala,
                   inf = exp(pr$fit - 1.96 * pr$se.fit) * escala,
                   sup = exp(pr$fit + 1.96 * pr$se.fit) * escala)
    }) %>%
    bind_rows()
}

grafico_gam <- function(ajuste, tipo, titulo, rotulo_y, arquivo_png) {
  novos <- predizer_gam(ajuste, tipo)
  p <- ggplot(novos, aes(x = mes_ano, color = ordem, fill = ordem)) +
    { if (tipo == "razao") geom_hline(yintercept = 1, linetype = "dashed", color = "gray40") } +
    geom_ribbon(aes(ymin = inf, ymax = sup), alpha = 0.15, color = NA) +
    geom_line(aes(y = pred), linewidth = 1) +
    geom_vline(xintercept = data_corte, linetype = "dashed", color = "red") +
    scale_x_date(date_breaks = "1 year", date_labels = "%Y") +
    labs(title = titulo,
         subtitle = "Tendência estimada por GAM (sazonalidade e efeito de município removidos), IC 95%",
         x = NULL, y = rotulo_y, color = "Ordem de vizinhança", fill = "Ordem de vizinhança") +
    theme_minimal(base_size = 11) +
    theme(legend.position = "bottom", panel.grid.minor = element_blank(),
          plot.title = element_text(face = "bold"))
  ggsave(here("Gráficos", arquivo_png), p, width = 20, height = 12, units = "cm", dpi = 300, bg = "white")
}

rodar <- function(arquivo_serie, sistema, sufixo) {
  serie <- readRDS(here("Bases", arquivo_serie))
  razao <- ajustar_gam(serie, "razao")
  taxa  <- ajustar_gam(serie, "taxa")
  grafico_gam(razao, "razao", paste(sistema, "por doenças respiratórias - razão padronizada (O/E)"),
              "Razão O/E (referência MG)", paste0("gam_razao_", sufixo, ".png"))
  grafico_gam(taxa, "taxa", paste(sistema, "por doenças respiratórias - taxa padronizada por idade"),
              "Taxa por 100 mil hab.", paste0("gam_taxa_", sufixo, ".png"))
  list(resumo = bind_rows(resumo_gam(razao, sistema, "razao"), resumo_gam(taxa, sistema, "taxa")),
       rr = rr_tendencia(razao, sistema))
}

# Termo suavizado do tempo exponenciado: razão de taxas (RR) em relação ao nível médio da própria ordem.
# Pela restrição de centramento, cada s(tempo):ordem soma zero ao longo dos meses daquela ordem, então
# RR = 1 é o nível médio (geométrico) da razão O/E da ordem em 2013-2024. A sazonalidade e o efeito de
# município não entram (outros termos). IC 95% do próprio termo suavizado.
rr_tendencia <- function(ajuste, sistema) {
  d <- ajuste$dados %>%
    distinct(ordem, tempo, mes_ano) %>%
    mutate(mes = 6, esperados = 1, pop = 1, name_muni = ajuste$dados$name_muni[1])
  pr <- predict(ajuste$modelo, newdata = d, type = "terms", se.fit = TRUE)
  idx <- cbind(seq_len(nrow(d)), match(paste0("s(tempo):ordem", d$ordem), colnames(pr$fit)))
  stopifnot(!anyNA(idx))
  d %>% transmute(sistema, ordem, mes_ano,
                  RR       = exp(pr$fit[idx]),
                  IC95_inf = exp(pr$fit[idx] - 1.96 * pr$se.fit[idx]),
                  IC95_sup = exp(pr$fit[idx] + 1.96 * pr$se.fit[idx]))
}

grafico_rr_tendencia <- function(rr) {
  cores <- c("Ordem 0" = "#b2182b", "Ordem 1" = "#2166ac", "Ordem 2" = "#4d9221")
  p <- ggplot(rr, aes(x = mes_ano, color = ordem, fill = ordem)) +
    annotate("rect", xmin = pandemia_inicio, xmax = pandemia_fim %m+% months(1),
             ymin = -Inf, ymax = Inf, fill = "gray85", alpha = 0.5) +
    geom_hline(yintercept = 1, linetype = "dotted", color = "gray30") +
    geom_vline(xintercept = data_corte, linetype = "dashed", color = "red") +
    geom_ribbon(aes(ymin = IC95_inf, ymax = IC95_sup), alpha = 0.15, color = NA) +
    geom_line(aes(y = RR), linewidth = 1) +
    facet_wrap(~ sistema, ncol = 1, scales = "free_y") +
    scale_color_manual(values = cores, labels = c("Ordem 0 (Brumadinho)", "Ordem 1", "Ordem 2")) +
    scale_fill_manual(values = cores, labels = c("Ordem 0 (Brumadinho)", "Ordem 1", "Ordem 2")) +
    scale_x_date(date_breaks = "1 year", date_labels = "%Y") +
    labs(title = "Tendência temporal das doenças respiratórias por ordem de vizinhança (GAM)",
         subtitle = paste("Razão de taxas (IC 95%) do termo suavizado do tempo, razão O/E padronizada por idade.",
                          "RR = 1: nível médio da própria ordem em 2013-2024 (sazonalidade e efeito de município removidos).",
                          sep = "\n"),
         caption = "Linha vermelha: rompimento (jan/2019). Faixa cinza: pandemia de COVID-19 (mar/2020-dez/2021).",
         x = NULL, y = "Razão de taxas (RR)", color = NULL, fill = NULL) +
    theme_minimal(base_size = 10) +
    theme(legend.position = "bottom", panel.grid.minor = element_blank(),
          plot.title = element_text(face = "bold"), strip.text = element_text(face = "bold", hjust = 0))
  ggsave(here("Gráficos", "gam_rr_tendencia_mensal.png"), p, width = 24, height = 18, units = "cm", dpi = 300, bg = "white")
}

# Execução principal (não roda quando o arquivo é carregado com source() por outro script)
if (sys.nframe() == 0) {
  resultados <- list(rodar("serie_internacoes.rds", "Internações", "int"))
  if (file.exists(here("Bases", "serie_obitos.rds"))) {
    resultados <- c(resultados, list(rodar("serie_obitos.rds", "Óbitos", "mort")))
  }
  resumo <- bind_rows(map(resultados, "resumo"))
  rr <- bind_rows(map(resultados, "rr"))

  write_csv2(resumo, here("Resultados", "gam_resumo.csv"))
  write_csv2(rr, here("Resultados", "gam_rr_tendencia_mensal.csv"))
  grafico_rr_tendencia(rr)
  print(resumo, n = Inf, width = Inf)
}
