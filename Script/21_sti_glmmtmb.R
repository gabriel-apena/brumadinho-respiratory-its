# STI principal com glmmTMB (protocolo de dez/2026): seis estruturas (M1 a M6), em Poisson e binomial negativa.
# Entradas: Bases/serie_{internacoes,obitos}.rds, Bases/mineracao_pop_distancia_10m.rds
# Saídas:   Resultados/sti_glmmtmb_*.csv, Resultados/sti_glmmtmb_saidas/*.txt,
#           Bases/sti_glmmtmb_modelos.rds, Gráficos/sti_glmmtmb/M6_dharma_*.png

library(here)
source(here("Script", "00_parametros.R"))
library(glmmTMB)

dir.create(here("Resultados", "sti_glmmtmb_saidas"), showWarnings = FALSE)

# 1. Dados ---------------------------------------------------------------------

mineracao <- readRDS(here("Bases", "mineracao_pop_distancia_10m.rds")) %>%
  select(name_muni = NM_MUN, grupo_mineracao)

preparar <- function(arquivo) {
  serie <- readRDS(here("Bases", arquivo))
  dados <- serie %>%
    left_join(mineracao, by = "name_muni") %>%
    mutate(
      tempo      = interval(min(mes_ano), mes_ano) %/% months(1),   # 0 a 143
      rompimento = as.integer(mes_ano >= data_corte),               # nível: 1 a partir de jan/2019
      tempo_pos  = pmax(0, tempo - interval(min(mes_ano), data_corte) %/% months(1)),  # 0 em jan/2019, 1 em fev...
      pandemia   = as.integer(mes_ano >= pandemia_inicio),          # nível: 1 a partir de mar/2020
      sen1 = sin(2 * pi * mes / 12), cos1 = cos(2 * pi * mes / 12), # ciclo de 12 meses
      sen2 = sin(4 * pi * mes / 12), cos2 = cos(4 * pi * mes / 12), # ciclo de 6 meses
      tempo_f   = factor(tempo),
      name_muni = factor(name_muni)
    ) %>%
    arrange(name_muni, tempo)
  stopifnot(nrow(dados) == nrow(serie), !anyNA(dados$grupo_mineracao))
  dados
}

series <- list(internacoes = preparar("serie_internacoes.rds"),
               obitos      = preparar("serie_obitos.rds"))

# 2. Os seis modelos -----------------------------------------------------------

formulas <- list(
  M1 = observados ~ tempo + rompimento + tempo_pos + pandemia +
    offset(log(esperados)),

  M2 = observados ~ tempo + rompimento + tempo_pos + pandemia +
    sen1 + cos1 +
    offset(log(esperados)),

  M3 = observados ~ tempo + rompimento + tempo_pos + pandemia +
    sen1 + cos1 + sen2 + cos2 +
    offset(log(esperados)),

  M4 = observados ~ tempo + rompimento + tempo_pos + pandemia +
    sen1 + cos1 + sen2 + cos2 +
    (1 | name_muni) +
    offset(log(esperados)),

  M5 = observados ~ tempo + rompimento + tempo_pos + pandemia +
    sen1 + cos1 + sen2 + cos2 +
    ar1(0 + tempo_f | name_muni) +
    offset(log(esperados)),

  M6 = observados ~ tempo + rompimento + tempo_pos + pandemia +
    sen1 + cos1 + sen2 + cos2 +
    (1 | name_muni) +
    ar1(0 + tempo_f | name_muni) +
    offset(log(esperados))
)

familias <- list(poisson = poisson(), nb2 = nbinom2())

ajustar <- function(formula, dados, familia) {
  glmmTMB(formula, data = dados, family = familia,
          control = glmmTMBControl(optCtrl = list(iter.max = 1000, eval.max = 1000)))
}

# 3. Funções para resumir um modelo --------------------------------------------

convergiu <- function(m) m$fit$convergence == 0 && m$sdr$pdHess

# média, entre municípios, da correlação entre o resíduo de um mês e o do anterior
acf1 <- function(m, dados) {
  tibble(muni = dados$name_muni, r = residuals(m, type = "pearson")) %>%
    group_by(muni) %>%
    summarise(acf = cor(r[-1], r[-n()])) %>%
    pull(acf) %>% mean()
}

resumir <- function(m, dados) {
  componentes <- VarCorr(m)$cond
  termo_ar1 <- Filter(function(x) nrow(x) > 1, componentes)
  termo_int <- Filter(function(x) nrow(x) == 1, componentes)
  tibble(
    convergiu = convergiu(m),
    parametros = attr(logLik(m), "df"),
    logLik = as.numeric(logLik(m)),
    AIC = AIC(m),
    BIC = BIC(m),
    theta = if (family(m)$family == "nbinom2") sigma(m) else NA_real_,
    dp_municipio = if (length(termo_int)) unname(attr(termo_int[[1]], "stddev")) else NA_real_,
    dp_ar1 = if (length(termo_ar1)) unname(attr(termo_ar1[[1]], "stddev")[1]) else NA_real_,
    rho = if (length(termo_ar1)) attr(termo_ar1[[1]], "correlation")[2, 1] else NA_real_,
    acf_residuos = acf1(m, dados)
  )
}

coeficientes <- function(m) {
  est <- summary(m)$coefficients$cond
  tibble(termo = rownames(est),
         RR = exp(est[, 1]),
         IC95_inf = exp(est[, 1] - 1.96 * est[, 2]),
         IC95_sup = exp(est[, 1] + 1.96 * est[, 2]),
         p = est[, 4])
}

# "conjunto" usa os efeitos aleatórios; "fixo" usa só tendência, intervenções e sazonalidade
prever <- function(m, dados, sem_rompimento = FALSE, re.form = NA) {
  if (sem_rompimento) dados <- mutate(dados, rompimento = 0L, tempo_pos = 0)
  predict(m, newdata = dados, type = "response", re.form = re.form)
}

# As seções 4 a 7 só rodam quando o script é executado diretamente; o 21c usa as seções 1 a 3 por source().
if (sys.nframe() == 0) {

# 4. Ajuste das etapas na área total -------------------------------------------

comparacao <- list(); coefs <- list(); ajustes <- list(); modelos <- list()

for (desfecho in names(series)) {
  dados <- series[[desfecho]]
  for (etapa in names(formulas)) {
    for (familia in names(familias)) {
      nome <- paste(desfecho, etapa, familia, sep = "_")
      message(nome)
      m <- ajustar(formulas[[etapa]], dados, familias[[familia]])
      modelos[[nome]] <- m

      id <- tibble(desfecho = desfecho, etapa = etapa, familia = familia)
      comparacao[[nome]] <- bind_cols(id, resumir(m, dados))
      coefs[[nome]] <- bind_cols(id, coeficientes(m))
      capture.output(summary(m), file = here("Resultados", "sti_glmmtmb_saidas", paste0(nome, ".txt")))

      ajustes[[nome]] <- dados %>%
        mutate(ajuste_conjunto = predict(m, type = "response"),
               ajuste_fixo = prever(m, dados)) %>%
        group_by(mes_ano) %>%
        summarise(across(c(observados, ajuste_conjunto, ajuste_fixo), sum), .groups = "drop") %>%
        bind_cols(id, .)
    }
  }
}

comparacao <- bind_rows(comparacao)
write_csv2(comparacao, here("Resultados", "sti_glmmtmb_comparacao.csv"))
write_csv2(bind_rows(coefs), here("Resultados", "sti_glmmtmb_coeficientes.csv"))
write_csv2(bind_rows(ajustes), here("Resultados", "sti_glmmtmb_ajuste.csv"))
saveRDS(modelos, here("Bases", "sti_glmmtmb_modelos.rds"))

print(comparacao, n = Inf, width = Inf)

# 5. Testes de razão de verossimilhança entre modelos aninhados (nb2) ----------

pares <- list(c("M1", "M2"), c("M2", "M3"), c("M3", "M4"), c("M3", "M5"), c("M4", "M6"), c("M5", "M6"))

testes <- map_dfr(names(series), function(desfecho) {
  map_dfr(pares, function(p) {
    a <- anova(modelos[[paste(desfecho, p[1], "nb2", sep = "_")]],
               modelos[[paste(desfecho, p[2], "nb2", sep = "_")]])
    tibble(desfecho = desfecho, comparacao = paste(p[1], "x", p[2]),
           qui_quadrado = a$Chisq[2], gl = a$`Chi Df`[2], p = a$`Pr(>Chisq)`[2])
  })
})
write_csv2(testes, here("Resultados", "sti_glmmtmb_testes.csv"))

# 6. Modelo principal: M6 com binomial negativa --------------------------------

# tendência mensal depois do rompimento = tendência pré + mudança de tendência
tendencia_pos <- function(m) {
  L <- c("tempo", "tempo_pos")
  est <- sum(fixef(m)$cond[L])
  ep <- sqrt(sum(vcov(m)$cond[L, L]))
  tibble(termo = "tendencia_pos", RR = exp(est), IC95_inf = exp(est - 1.96 * ep),
         IC95_sup = exp(est + 1.96 * ep), p = 2 * pnorm(-abs(est / ep)))
}

# Curva das Figuras 3 e 4 do artigo: razão O/E esperada pela tendência, interrupções, sazonalidade e nível de cada
# município. Sem o desvio AR(1) de cada mês, que entra só pela sua média (exp(variância/2)). IC 95% pelo método delta
# sobre os efeitos fixos.
curva_artigo <- function(m, dados) {
  b <- fixef(m)$cond
  X <- model.matrix(~ tempo + rompimento + tempo_pos + pandemia + sen1 + cos1 + sen2 + cos2, dados)[, names(b)]
  componentes <- VarCorr(m)$cond
  var_ar1 <- attr(Filter(function(x) nrow(x) > 1, componentes)[[1]], "stddev")[1]^2
  u <- 0
  if (nlevels(dados$name_muni) > 1) {
    ef <- ranef(m)$cond$name_muni
    u <- ef[as.character(dados$name_muni), "(Intercept)"]   # as demais colunas são o AR(1)
  }
  previsto <- dados$esperados * exp(drop(X %*% b) + u + var_ar1 / 2)
  V <- vcov(m)$cond
  map_dfr(split(seq_len(nrow(dados)), dados$mes_ano), function(i) {
    total <- sum(previsto[i]); gradiente <- colSums(previsto[i] * X[i, , drop = FALSE]); E <- sum(dados$esperados[i])
    ep <- sqrt(drop(t(gradiente) %*% V %*% gradiente)) / total
    mes_i <- dados$mes_ano[i[1]]
    tibble(mes_ano = mes_i,
           periodo = case_when(mes_i < data_corte ~ "Pré-rompimento",
                               mes_i < pandemia_inicio ~ "Pós-rompimento, antes da pandemia",
                               TRUE ~ "Pandemia e após"),
           observado = sum(dados$observados[i]) / E, ajustado = total / E,
           inf = total / E * exp(-1.96 * ep), sup = total / E * exp(1.96 * ep))
  })
}
nomes_artigo <- c("Área total" = "Área total", "Brumadinho" = "Ordem 0", "1ª ordem" = "Ordem 1", "2ª ordem" = "Ordem 2",
                  "Com mineração" = "Com mineração", "Sem mineração" = "Sem mineração")

grupos <- list(
  "Área total"    = function(d) d,
  "Brumadinho"    = function(d) filter(d, ordem_vizinhança == "Ordem 0"),
  "1ª ordem"      = function(d) filter(d, ordem_vizinhança == "Ordem 1"),
  "2ª ordem"      = function(d) filter(d, ordem_vizinhança == "Ordem 2"),
  "Com mineração" = function(d) filter(d, grupo_mineracao == "Com mineração"),
  "Sem mineração" = function(d) filter(d, grupo_mineracao == "Sem mineração")
)

coef_grupos <- list(); ajuste_grupos <- list(); curvas <- list()
for (desfecho in names(series)) {
  for (g in names(grupos)) {
    dados <- droplevels(grupos[[g]](series[[desfecho]]))
    message(desfecho, " | ", g)
    # com um município só (Brumadinho) não há intercepto aleatório: vale o M5
    formula <- if (nlevels(dados$name_muni) > 1) formulas$M6 else formulas$M5
    familia <- "nb2"
    m <- ajustar(formula, dados, nbinom2())
    if (!convergiu(m)) {   # theta tende ao infinito: a binomial negativa vira Poisson
      familia <- "poisson"
      m <- ajustar(formula, dados, poisson())
    }

    id <- tibble(desfecho = desfecho, grupo = g, municipios = nlevels(dados$name_muni), familia = familia)
    coef_grupos[[paste(desfecho, g)]] <- bind_cols(id, bind_rows(coeficientes(m), tendencia_pos(m)),
                                                   resumir(m, dados) %>% select(convergiu, theta, rho))
    curvas[[paste(desfecho, g)]] <- curva_artigo(m, dados) %>%
      mutate(sistema = c(internacoes = "Internações", obitos = "Óbitos")[[desfecho]], grupo = nomes_artigo[[g]], .before = 1)
    ajuste_grupos[[paste(desfecho, g)]] <- dados %>%
      mutate(ajuste_fixo = prever(m, dados),
             sem_rompimento = prever(m, dados, sem_rompimento = TRUE),
             ajuste_conjunto = predict(m, type = "response")) %>%
      group_by(mes_ano) %>%
      summarise(across(c(observados, esperados, ajuste_fixo, sem_rompimento, ajuste_conjunto), sum),
                .groups = "drop") %>%
      bind_cols(id, .)
  }
}
write_csv2(bind_rows(coef_grupos), here("Resultados", "sti_glmmtmb_grupos_coeficientes.csv"))
write_csv2(bind_rows(ajuste_grupos), here("Resultados", "sti_glmmtmb_grupos_ajuste.csv"))
write_csv2(bind_rows(curvas), here("Resultados", "sti_glmmtmb_figuras_ajuste.csv"))

# 7. Diagnóstico do modelo principal (resíduos simulados) ----------------------

dir.create(here("Gráficos", "sti_glmmtmb"), showWarnings = FALSE)
set.seed(2026)
for (desfecho in names(series)) {
  res <- DHARMa::simulateResiduals(modelos[[paste0(desfecho, "_M6_nb2")]], n = 500)
  png(here("Gráficos", "sti_glmmtmb", paste0("M6_dharma_", desfecho, ".png")), width = 1300, height = 650, res = 130)
  plot(res)
  dev.off()
}

print(testes, n = Inf)
print(bind_rows(coef_grupos) %>% filter(termo %in% c("tempo", "rompimento", "tempo_pos", "tendencia_pos", "pandemia")), n = Inf, width = Inf)

}
