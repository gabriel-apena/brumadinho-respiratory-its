# RASCUNHO para a reunião com a orientadora (nov/2026): GAM com a série AGREGADA da área de estudo, no desenho que
# ela propôs. A unidade de observação é o mês: somam-se os casos e os esperados dos municípios de cada grupo.
#   Modelo 1 (área toda):  observados ~ s(tempo) + s(mes, cc) + offset(log(esperados))           -> 1 curva
#   Modelo 2 (vizinhança): observados ~ ordem + s(tempo, by = ordem) + s(mes, cc) + offset        -> 3 curvas
#   Modelo 3 (mineração):  observados ~ grupo + s(tempo, by = grupo) + s(mes, cc) + offset        -> 2 curvas
# Figura 2 x 3: linhas = desfecho (internações, óbitos); colunas = modelo.
# Curvas: razão O/E predita (1 = taxa esperada pelas taxas de MG por idade), sem a sazonalidade, com IC 95%; assim os
# níveis dos grupos podem ser comparados no mesmo painel. Teste de diferença entre trajetórias: termo de diferença
# s(tempo, by = grupo ordenado), como no 13.
#
# Diferenças em relação ao 06 (GAM por município com efeito aleatório): aqui cada grupo é UMA série, ponderada pela
# população; Belo Horizonte domina a ordem 1 e o grupo sem mineração. Erros AR(1) em cada série (gamm).
#
# Entradas: Bases/serie_{internacoes,obitos}.rds (04), Bases/mineracao_pop_distancia_10m.rds (12d)
# Saídas:   Gráficos/gam_area_total_2x3{,_ar1}.png, Resultados/gam_area_total_{curvas,testes}{,_ar1}.csv

library(here)
source(here("Script", "00_parametros.R"))
library(mgcv)
library(patchwork)

grupos_mineracao <- readRDS(here("Bases", "mineracao_pop_distancia_10m.rds")) %>% select(NM_MUN, grupo_mineracao)
series <- list(Internações = readRDS(here("Bases", "serie_internacoes.rds")),
               Óbitos      = readRDS(here("Bases", "serie_obitos.rds"))) %>%
  map(~ left_join(.x, grupos_mineracao, by = c("name_muni" = "NM_MUN")))
stopifnot(all(map_lgl(series, ~ !anyNA(.x$grupo_mineracao))))

rotulos <- list(ordem = c("Ordem 0" = "Brumadinho", "Ordem 1" = "Vizinhos de 1ª ordem", "Ordem 2" = "Vizinhos de 2ª ordem"),
                grupo = c("Com mineração" = "Com mineração", "Sem mineração" = "Sem mineração"))

# Soma casos e esperados por mês (e por grupo, se houver)
agregar <- function(serie, coluna = NULL) {
  serie %>%
    mutate(grupo = if (is.null(coluna)) "Área de estudo" else .data[[coluna]]) %>%
    group_by(grupo, mes_ano, mes) %>%
    summarise(observados = sum(observados), esperados = sum(esperados), .groups = "drop") %>%
    mutate(tempo = interval(min(mes_ano), mes_ano) %/% months(1) + 1)
}

ajustar <- function(d, niveis = NULL, ar1 = TRUE) {
  if (is.null(niveis)) {
    f <- observados ~ s(tempo, k = 20) + s(mes, bs = "cc", k = 12) + offset(log(esperados))
  } else {
    d <- mutate(d, grupo = factor(grupo, levels = niveis), grupo_ord = factor(grupo, levels = niveis, ordered = TRUE))
    f <- observados ~ grupo_ord + s(tempo, k = 20) + s(tempo, by = grupo_ord, k = 20) + s(mes, bs = "cc", k = 12) + offset(log(esperados))
  }
  # Erros AR(1) entre meses consecutivos de cada série (decisão do autor, nov/2026): gamm (PQL), binomial negativa com
  # theta fixo no valor do modelo sem AR(1)
  m0 <- gam(f, knots = list(mes = c(0.5, 12.5)), family = nb(), data = d, method = "REML")
  if (!ar1) return(list(m = m0, d = d, theta = m0$family$getTheta(TRUE), phi = NA_real_))
  d <- arrange(d, grupo, tempo)
  ar <- gamm(f, knots = list(mes = c(0.5, 12.5)), family = negbin(m0$family$getTheta(TRUE)), data = d,
             correlation = if (is.null(niveis)) corAR1(form = ~ tempo) else corAR1(form = ~ tempo | grupo),
             niterPQL = 300, verbosePQL = FALSE)
  list(m = ar$gam, d = d, theta = m0$family$getTheta(TRUE),
       phi = unname(coef(ar$lme$modelStruct$corStruct, unconstrained = FALSE)))
}

# Curva de cada grupo: O/E predito no mês 'médio' (sazonalidade zerada), com IC 95%
curvas <- function(a) {
  nd <- a$d %>% distinct(grupo, tempo, mes_ano) %>% mutate(mes = 1, esperados = 1)
  if ("grupo_ord" %in% names(a$d)) nd <- mutate(nd, grupo_ord = factor(grupo, levels = levels(a$d$grupo), ordered = TRUE))
  X <- predict(a$m, newdata = nd, type = "lpmatrix")
  s_mes <- a$m$smooth[[which(sapply(a$m$smooth, `[[`, "label") == "s(mes)")]]
  X[, s_mes$first.para:s_mes$last.para] <- 0
  est <- drop(X %*% coef(a$m)); se <- sqrt(rowSums((X %*% vcov(a$m)) * X))
  nd %>% transmute(grupo = as.character(grupo), mes_ano, RR = exp(est), IC95_inf = exp(est - 1.96 * se), IC95_sup = exp(est + 1.96 * se))
}

testes <- function(a, modelo, sis) {
  st <- summary(a$m)$s.table
  linhas <- grep("^s\\(tempo\\):grupo_ord", rownames(st), value = TRUE)
  tibble(sistema = sis, modelo = modelo, termo = c("s(tempo)", linhas),
         edf = st[c("s(tempo)", linhas), "edf"], p = st[c("s(tempo)", linhas), "p-value"],
         theta = a$theta, phi_ar1 = a$phi)
}

modelos <- list("Área de estudo" = list(coluna = NULL, niveis = NULL),
                "Ordem de vizinhança" = list(coluna = "ordem_vizinhança", niveis = names(rotulos$ordem)),
                "Atividade de mineração" = list(coluna = "grupo_mineracao", niveis = c("Sem mineração", "Com mineração")))
# Duas versões, para a decisão com a orientadora: com AR(1) (saídas *_ar1) e sem. Nas séries agregadas, o AR(1) disputa
# com a curva suave a variação de médio prazo (ex.: a queda da pandemia vai para os erros e a curva fica quase reta).
for (versao_ar1 in c(FALSE, TRUE)) {
sufixo <- if (versao_ar1) "_ar1" else ""
res_curvas <- list(); res_testes <- list()
for (sis in names(series)) for (nome in names(modelos)) {
  cfg <- modelos[[nome]]
  a <- ajustar(agregar(series[[sis]], cfg$coluna), cfg$niveis, ar1 = versao_ar1)
  res_curvas[[length(res_curvas) + 1]] <- curvas(a) %>% mutate(sistema = sis, modelo = nome, .before = 1)
  res_testes[[length(res_testes) + 1]] <- testes(a, nome, sis)
}
res_curvas <- bind_rows(res_curvas) %>%
  mutate(grupo = coalesce(rotulos$ordem[grupo], rotulos$grupo[grupo], grupo))
res_testes <- bind_rows(res_testes)
write_csv2(res_curvas, here("Resultados", paste0("gam_area_total_curvas", sufixo, ".csv")))
write_csv2(res_testes, here("Resultados", paste0("gam_area_total_testes", sufixo, ".csv")))

# ---- Figura 2 x 3 -------------------------------------------------------------------------------------------------------
cores <-c("Área de estudo" = "#2c5d63", "Brumadinho" = "#b2182b", "Vizinhos de 1ª ordem" = "#2166ac",
           "Vizinhos de 2ª ordem" = "#74add1", "Com mineração" = "#b5650f", "Sem mineração" = "#4d9221")
virgula <- function(x) format(x, decimal.mark = ",", trim = TRUE)
painel <- function(sis, nome) {
  d <- filter(res_curvas, sistema == sis, modelo == nome)
  ggplot(d, aes(mes_ano, color = grupo, fill = grupo)) +
    annotate("rect", xmin = pandemia_inicio, xmax = pandemia_fim %m+% months(1), ymin = -Inf, ymax = Inf, fill = "gray88") +
    geom_hline(yintercept = 1, linetype = "dotted", color = "gray40") +
    geom_vline(xintercept = data_corte, linetype = "dashed", color = "#c0392b", linewidth = 0.4) +
    geom_ribbon(aes(ymin = IC95_inf, ymax = IC95_sup), alpha = 0.18, color = NA) +
    geom_line(aes(y = RR), linewidth = 0.7) +
    scale_color_manual(values = cores, breaks = names(cores), drop = TRUE) +
    scale_fill_manual(values = cores, breaks = names(cores), drop = TRUE) +
    scale_x_date(date_breaks = "2 years", date_labels = "%Y") + scale_y_continuous(labels = virgula) +
    labs(title = if (sis == "Internações") nome else NULL, x = NULL,
         y = if (nome == "Área de estudo") paste0(sis, "\nRazão O/E") else NULL, color = NULL, fill = NULL) +
    theme_minimal(base_size = 8.5) +
    theme(panel.grid.minor = element_blank(), legend.position = "bottom", legend.direction = "vertical",
          plot.title = element_text(face = "bold", size = 9, hjust = 0.5), axis.text.x = element_text(angle = 45, hjust = 1))
}
linha <- function(sis) wrap_plots(map(names(modelos), ~ painel(sis, .x)), nrow = 1)
fig <- (painel("Internações", "Área de estudo") | painel("Internações", "Ordem de vizinhança") | painel("Internações", "Atividade de mineração")) /
       (painel("Óbitos", "Área de estudo") | painel("Óbitos", "Ordem de vizinhança") | painel("Óbitos", "Atividade de mineração")) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.direction = "horizontal") &
  guides(color = guide_legend(nrow = 2, byrow = TRUE), fill = guide_legend(nrow = 2, byrow = TRUE))
ggsave(here("Gráficos", paste0("gam_area_total_2x3", sufixo, ".png")), fig, width = 17, height = 13, units = "cm", dpi = 400, bg = "white")

cat("\n== Testes", if (versao_ar1) "COM AR(1)" else "SEM AR(1)", "(p do termo de diferença de trajetória em relação ao primeiro grupo)\n")
print(res_testes %>% mutate(across(c(edf, theta, phi_ar1), ~ round(.x, 2)), p = signif(p, 2)), n = Inf, width = Inf)
}
pop <- readRDS(here("Bases", "mineracao_pop_distancia_10m.rds"))
cat("\nPeso de Belo Horizonte (população 2022): ordem 1 =",
    round(100 * pop$pop[pop$NM_MUN == "Belo Horizonte"] / sum(pop$pop[pop$ordem_vizinhança == "Ordem 1"])), "%; sem mineração =",
    round(100 * pop$pop[pop$NM_MUN == "Belo Horizonte"] / sum(pop$pop[pop$grupo_mineracao == "Sem mineração"])), "%\n")
