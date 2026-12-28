# Figuras didáticas dos modelos M1 a M6 (binomial negativa).
# Entradas: Bases/sti_glmmtmb_modelos.rds, Resultados/sti_glmmtmb_*.csv
# Saídas:   Gráficos/sti_glmmtmb/*.png

library(here)
source(here("Script", "00_parametros.R"))
library(glmmTMB)
library(patchwork)

pasta <- here("Gráficos", "sti_glmmtmb")
dir.create(pasta, showWarnings = FALSE)

modelos <- readRDS(here("Bases", "sti_glmmtmb_modelos.rds"))
ajuste <- read_csv2(here("Resultados", "sti_glmmtmb_ajuste.csv"), show_col_types = FALSE)
comparacao <- read_csv2(here("Resultados", "sti_glmmtmb_comparacao.csv"), show_col_types = FALSE)
coefs <- read_csv2(here("Resultados", "sti_glmmtmb_coeficientes.csv"), show_col_types = FALSE)

nomes <- c(internacoes = "Internações", obitos = "Óbitos")
cores <- c("Observado" = "#7a7a7a", "Ajuste com efeitos aleatórios" = "#0b6e69",
           "Ajuste só com a parte fixa" = "#c2500f")
tema <- theme_minimal(base_size = 12) +
  theme(legend.position = "bottom", legend.title = element_blank(),
        panel.grid.minor = element_blank(), plot.title.position = "plot")

salvar <- function(grafico, nome, altura = 7) {
  ggsave(file.path(pasta, paste0(nome, ".png")), grafico, width = 10, height = altura, dpi = 130, bg = "white")
}

# Observado x ajustado (soma dos 33 municípios)
grafico_serie <- function(desfecho_i, etapa_i) {
  d <- filter(ajuste, desfecho == desfecho_i, etapa == etapa_i, familia == "nb2")
  tem_aleatorio <- etapa_i %in% c("M4", "M5", "M6")
  g <- ggplot(d, aes(mes_ano)) +
    geom_line(aes(y = observados, colour = "Observado"), linewidth = 0.5) +
    geom_line(aes(y = ajuste_fixo, colour = "Ajuste só com a parte fixa"), linewidth = 0.7)
  if (tem_aleatorio) g <- g + geom_line(aes(y = ajuste_conjunto, colour = "Ajuste com efeitos aleatórios"), linewidth = 0.7)
  g + geom_vline(xintercept = c(data_corte, pandemia_inicio), linetype = "dashed", colour = "grey40") +
    scale_colour_manual(values = cores) +
    labs(title = nomes[desfecho_i], x = NULL, y = "Casos no mês (33 municípios)") + tema
}

# Autocorrelação dos resíduos de Pearson, média entre os municípios
# (os resíduos vêm na ordem dos dados do ajuste: município e, dentro dele, mês)
municipio_linha <- readRDS(here("Bases", "serie_internacoes.rds")) %>%
  arrange(factor(name_muni), mes_ano) %>% pull(name_muni)

acf_media <- function(m, lags = 24) {
  por_muni <- map(split(residuals(m, type = "pearson"), municipio_linha),
                  ~ drop(acf(.x, lag.max = lags, plot = FALSE)$acf)[-1])
  tibble(lag = seq_len(lags), acf = Reduce(`+`, por_muni) / length(por_muni))
}

for (etapa in paste0("M", 1:6)) {
  serie <- grafico_serie("internacoes", etapa) / grafico_serie("obitos", etapa) +
    plot_layout(guides = "collect") & theme(legend.position = "bottom")
  salvar(serie, paste0(etapa, "_serie"))

  residuos <- imap(nomes, function(rotulo, desfecho_i) {
    acf_media(modelos[[paste(desfecho_i, etapa, "nb2", sep = "_")]]) %>% mutate(desfecho = rotulo)
  }) %>% bind_rows() %>%
    ggplot(aes(lag, acf)) +
    geom_col(fill = "#0b6e69", width = 0.6) +
    geom_hline(yintercept = 0) +
    facet_wrap(~ desfecho) +
    scale_x_continuous(breaks = c(1, 6, 12, 18, 24)) +
    coord_cartesian(ylim = c(-0.2, 0.6)) +
    labs(x = "Distância entre os meses", y = "Correlação média dos resíduos") + tema
  salvar(residuos, paste0(etapa, "_residuos"), altura = 3.5)
}

# Intercepto de cada município (M4)
interceptos <- imap(nomes, function(rotulo, desfecho_i) {
  b <- ranef(modelos[[paste0(desfecho_i, "_M4_nb2")]])$cond$name_muni
  tibble(desfecho = rotulo, municipio = rownames(b), razao = exp(b[, 1]))
}) %>% bind_rows()

salvar(
  ggplot(interceptos, aes(razao, reorder(municipio, razao))) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
    geom_point(colour = "#0b6e69", size = 2) +
    facet_wrap(~ desfecho) +
    labs(x = "exp(b): quanto o município fica acima (>1) ou abaixo (<1) do padrão", y = NULL) + tema,
  "M4_interceptos", altura = 8
)

# Comparação por AIC (diferença para o menor de cada desfecho)
salvar(
  comparacao %>%
    group_by(desfecho) %>% mutate(delta = AIC - min(AIC)) %>% ungroup() %>%
    ggplot(aes(etapa, delta, fill = familia)) +
    geom_col(position = "dodge") +
    facet_wrap(~ desfecho, labeller = as_labeller(nomes)) +
    scale_y_continuous(trans = "pseudo_log", breaks = c(0, 10, 100, 1000, 10000, 1e5)) +
    scale_fill_manual(values = c(nb2 = "#0b6e69", poisson = "#c2500f"),
                      labels = c(nb2 = "Binomial negativa", poisson = "Poisson")) +
    labs(x = NULL, y = "Diferença de AIC para o melhor (escala log)") + tema,
  "comparacao_aic", altura = 4.5
)

# Como os efeitos das intervenções mudam de um modelo para outro
rotulos <- c(tempo = "Tendência pré (por mês)", rompimento = "Rompimento: nível",
             tempo_pos = "Rompimento: mudança de tendência", pandemia = "Pandemia: nível")
salvar(
  coefs %>% filter(termo %in% names(rotulos)) %>%
    ggplot(aes(RR, fct_rev(etapa), colour = familia)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
    geom_pointrange(aes(xmin = IC95_inf, xmax = IC95_sup), position = position_dodge(width = 0.6), size = 0.25) +
    facet_grid(desfecho ~ factor(rotulos[termo], rotulos), scales = "free_x",
               labeller = labeller(desfecho = nomes)) +
    scale_colour_manual(values = c(nb2 = "#0b6e69", poisson = "#c2500f"),
                        labels = c(nb2 = "Binomial negativa", poisson = "Poisson")) +
    scale_x_continuous(n.breaks = 3) +
    labs(x = "Razão (IC 95%)", y = NULL) + tema,
  "coeficientes", altura = 5.5
)

# Modelo principal por grupo: observado, ajustado e cenário sem rompimento (parte fixa)
grupos <- read_csv2(here("Resultados", "sti_glmmtmb_grupos_ajuste.csv"), show_col_types = FALSE) %>%
  mutate(grupo = factor(grupo, c("Área total", "Brumadinho", "1ª ordem", "2ª ordem", "Com mineração", "Sem mineração")))

for (desfecho_i in names(nomes)) {
  salvar(
    ggplot(filter(grupos, desfecho == desfecho_i), aes(mes_ano, group = 1)) +
      geom_line(aes(y = observados, colour = "Observado"), linewidth = 0.4) +
      geom_line(aes(y = ajuste_fixo, colour = "Modelo (parte fixa)"), linewidth = 0.6) +
      geom_line(data = ~ filter(.x, mes_ano >= data_corte),
                aes(y = sem_rompimento, colour = "Sem os termos do rompimento"), linewidth = 0.6) +
      geom_vline(xintercept = c(data_corte, pandemia_inicio), linetype = "dashed", colour = "grey40") +
      facet_wrap(~ grupo, ncol = 2, scales = "free_y") +
      scale_colour_manual(values = c("Observado" = "#7a7a7a", "Modelo (parte fixa)" = "#c2500f",
                                     "Sem os termos do rompimento" = "#4b3f99")) +
      labs(x = NULL, y = "Casos no mês") + tema,
    paste0("grupos_", desfecho_i), altura = 9
  )
}
