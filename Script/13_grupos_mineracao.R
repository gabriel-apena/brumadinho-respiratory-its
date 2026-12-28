# Comparação de taxas e tendências temporais entre municípios com e sem mineração (substitui, no artigo, as
# análises por faixa etária, a pedido da orientadora). Brumadinho integra o grupo com mineração e tem análise própria:
#   Rscript Script/13_grupos_mineracao.R             -> dois grupos (com x sem mineração; Brumadinho em "com")
#   Rscript Script/13_grupos_mineracao.R brumadinho  -> três grupos (Brumadinho x outros com mineração x sem mineração),
#                                                       só definição e ajuste principais, saídas *_brumadinho.*
#
# Grupos: "com mineração" = área minerada no território >= 1 km² OU mais de 1% da população a < 500 m de área
#   minerada (12d, raster de 10 m). Sensibilidades da definição: limiar de 0,5% e 2% a 500 m, e 1% a 1 km.
# Ajuste: % da população a < 500 m de área minerada (principal); sensibilidade com 1, 1,5 e 2 km e sem ajuste.
#   É uma covariável fixa por município: ajusta o NÍVEL de cada município (diferenças de taxa entre grupos), não a
#   forma das tendências.
#
# Análises (desfecho principal: razão O/E, offset log(esperados); binomial negativa; REML):
#   1. Taxas padronizadas (diretas) e razão O/E por grupo: período total, pré (2013-2018) e pós (2019-2024).
#   2. GAM: observados ~ grupo + s(tempo) + s(tempo, by = grupo ordenado) + s(mes, cc) + s(municipio, re) + ajuste
#      - s(tempo): tendência do grupo de referência (sem mineração);
#      - s(tempo, by = grupo ordenado): DIFERENÇA de tendência de cada grupo em relação à referência (o p-valor testa
#        se as tendências diferem);
#      - coeficiente de grupo: diferença média de nível (RR) em relação à referência.
#      Saem as curvas de tendência por grupo e a razão entre grupos ao longo do tempo (com / sem, Brumadinho / sem).
#   3. STI (complemento): um modelo com grupo x (tempo + intervencao + tempo_pos + pandemia), sazonalidade, efeito de município
#      e ajuste -> mudança de nível por grupo e razão entre as mudanças (com vs sem). Erros AR(1) dentro de cada
#      município (gamm), como no modelo principal do 05 desde nov/2026. Os GAM de tendência (item 2) seguem sem AR(1).
#
# Entradas: Bases/serie_{internacoes,obitos}.rds (04), Bases/{sih,sim}_resp_mg_mensal_faixa.rds (02/03),
#           Bases/pop_ufrn_mg_faixa.rds (01), Bases/mineracao_pop_distancia_10m.rds (12d)
# Saídas:   Resultados/mineracao_grupos_*.csv, Gráficos/mineracao_grupos_*.png

#
# Sensibilidade sem Belo Horizonte (2,3 milhões de hab., domina as taxas do grupo sem mineração):
#   Rscript Script/13_grupos_mineracao.R sem_bh  -> mesmas análises, só a definição principal, saídas *_sem_bh.*

library(here)
source(here("Script", "00_parametros.R"))
library(mgcv)
library(patchwork)

argumentos <- commandArgs(trailingOnly = TRUE)
sem_bh <- "sem_bh" %in% argumentos
brumadinho_separado <- "brumadinho" %in% argumentos
excluidos <- if (sem_bh) "Belo Horizonte" else character()
sufixo <- paste0(if (brumadinho_separado) "_brumadinho" else "", if (sem_bh) "_sem_bh" else "")
saida <- function(nome, ext) paste0("mineracao_grupos_", nome, sufixo, ".", ext)

# O primeiro grupo é a referência principal. Na análise própria de Brumadinho, ele também é comparado aos outros
# municípios com mineração (a função de contraste troca a referência e o modelo é reajustado).
grupos_base <- c("Sem mineração", "Com mineração", if (brumadinho_separado) "Brumadinho")
referencias <- if (brumadinho_separado) c("Sem mineração", "Com mineração") else "Sem mineração"
grupos <- grupos_base
cores_grupo <- c("Sem mineração" = "#4d9221", "Com mineração" = "#8c510a", "Brumadinho" = "#b2182b")
distancias <- c(500, 1000, 1500, 2000)

# Definições do grupo "com mineração": área minerada no território >= 1 km² OU % da população a menos de uma
# distância acima de um limiar. A primeira é a principal; as outras são sensibilidades.
regras <- list(
  "> 1% a 500 m (principal)" = c(coluna = "pct_pop_500m",  limiar = 1),
  "> 0,5% a 500 m"           = c(coluna = "pct_pop_500m",  limiar = 0.5),
  "> 2% a 500 m"             = c(coluna = "pct_pop_500m",  limiar = 2),
  "> 1% a 1 km"              = c(coluna = "pct_pop_1000m", limiar = 1))
if (sem_bh || brumadinho_separado) regras <- regras[1]
mineracao <- readRDS(here("Bases", "mineracao_pop_distancia_10m.rds")) %>% filter(!NM_MUN %in% excluidos)
definicoes <- setNames(paste0("grupo_def", seq_along(regras)), names(regras))
for (i in seq_along(regras)) {
  regra <- regras[[i]]
  mineracao[[definicoes[[i]]]] <- case_when(
    brumadinho_separado & mineracao$NM_MUN == "Brumadinho" ~ "Brumadinho",
    mineracao$area_minerada_km2 >= 1 | mineracao[[regra[["coluna"]]]] > as.numeric(regra[["limiar"]]) ~ "Com mineração",
    TRUE ~ "Sem mineração")
}
composicao <- mineracao %>%
  select(NM_MUN, ordem_vizinhança, area_minerada_km2, pct_pop_500m, pct_pop_1000m, all_of(unname(definicoes))) %>%
  rename(!!!setNames(unname(definicoes), names(definicoes)))
write_csv2(composicao, here("Resultados", saida("composicao", "csv")))
cat("Municípios por grupo:\n")
print(composicao %>% pivot_longer(all_of(names(definicoes)), names_to = "definicao", values_to = "grupo") %>%
        count(definicao, grupo) %>% pivot_wider(names_from = grupo, values_from = n))

series <- list(Internações = readRDS(here("Bases", "serie_internacoes.rds")),
               Óbitos      = readRDS(here("Bases", "serie_obitos.rds"))) %>%
  map(~ filter(.x, !name_muni %in% excluidos))
stopifnot(n_distinct(series$Internações$name_muni) == 33 - length(excluidos))

preparar <- function(serie, coluna_grupo) {
  d <- serie %>%
    left_join(mineracao %>% select(NM_MUN, grupo = all_of(coluna_grupo), starts_with("pct_pop_")),
              by = c("name_muni" = "NM_MUN")) %>%
    mutate(tempo = interval(min(mes_ano), mes_ano) %/% months(1) + 1,
           grupo = factor(grupo, levels = grupos),
           grupo_ord = factor(grupo, levels = grupos, ordered = TRUE),
           name_muni = factor(name_muni),
           intervencao = as.integer(mes_ano >= data_corte),
           tempo_pos = pmax(0, tempo - (interval(min(mes_ano), data_corte) %/% months(1))),
           pandemia = as.integer(mes_ano >= pandemia_inicio & mes_ano <= pandemia_fim))
  stopifnot(!anyNA(d$grupo), !anyNA(d$pct_pop_500m))
  d
}

# ---- 1. Taxas por grupo ------------------------------------------------------------------------------------
pop <- readRDS(here("Bases", "pop_ufrn_mg_faixa.rds"))
codigos <- series$Internações %>% distinct(code_muni_6, name_muni)
periodos <- list("2013-2024" = ano_inicio:ano_fim, "Pré (2013-2018)" = ano_inicio:2018, "Pós (2019-2024)" = 2019:ano_fim)

taxas_grupo <- function(arquivo, coluna_grupo) {
  casos <- readRDS(here("Bases", arquivo)) %>%
    filter(code_muni_6 %in% codigos$code_muni_6) %>%
    mutate(ano = year(mes_ano)) %>%
    group_by(code_muni_6, ano, faixa_etaria) %>% summarise(casos = sum(casos), .groups = "drop")
  painel <- pop %>% filter(code_muni_6 %in% codigos$code_muni_6) %>%
    left_join(casos, by = c("code_muni_6", "ano", "faixa_etaria")) %>%
    mutate(casos = coalesce(casos, 0L)) %>%
    left_join(codigos, by = "code_muni_6") %>%
    left_join(mineracao %>% select(NM_MUN, grupo = all_of(coluna_grupo)), by = c("name_muni" = "NM_MUN"))
  imap(periodos, function(anos, nome) {
    painel %>% filter(ano %in% anos) %>%
      group_by(grupo, faixa_etaria) %>% summarise(casos = sum(casos), pessoas_ano = sum(pop), .groups = "drop") %>%
      left_join(df_pop_MG, by = "faixa_etaria") %>%
      group_by(grupo) %>%
      summarise(taxa_padronizada = sum(casos / pessoas_ano * pop_padrao) / sum(pop_padrao) * 1e5,
                taxa_bruta = sum(casos) / sum(pessoas_ano) * 1e5,
                casos = sum(casos), .groups = "drop") %>%
      mutate(periodo = nome)
  }) %>% bind_rows()
}

tab_taxas <- list()
for (def in names(definicoes)) {
  for (sis in names(series)) {
    arq <- if (sis == "Internações") "sih_resp_mg_mensal_faixa.rds" else "sim_resp_mg_mensal_faixa.rds"
    oe <- preparar(series[[sis]], definicoes[[def]]) %>%
      mutate(periodo = if_else(ano <= 2018, "Pré (2013-2018)", "Pós (2019-2024)")) %>%
      { bind_rows(., mutate(., periodo = "2013-2024")) } %>%
      group_by(grupo, periodo) %>% summarise(razao_OE = sum(observados) / sum(esperados), .groups = "drop")
    tab_taxas[[length(tab_taxas) + 1]] <- taxas_grupo(arq, definicoes[[def]]) %>%
      left_join(oe, by = c("grupo", "periodo")) %>%
      mutate(definicao = def, sistema = sis, .before = 1)
  }
}
tab_taxas <- bind_rows(tab_taxas)
write_csv2(tab_taxas, here("Resultados", saida("taxas", "csv")))

# ---- 2. GAM: tendências por grupo e diferenças ----------------------------------------------------------------
ajustar_gam_grupo <- function(d, ajuste) {
  termo_ajuste <- if (is.null(ajuste)) "" else paste0(" + ", ajuste)
  f <- as.formula(paste0("observados ~ grupo_ord + s(tempo, k = 20) + s(tempo, by = grupo_ord, k = 20) + ",
                         "s(mes, bs = 'cc', k = 12) + s(name_muni, bs = 're')", termo_ajuste,
                         " + offset(log(esperados))"))
  gam(f, knots = list(mes = c(0.5, 12.5)), family = nb(), data = d, method = "REML")
}

# Matriz de predição (lpmatrix) de um grupo, em todos os meses. A variável de ajuste fica em 0 em todos os grupos
# (como é linear, ela se cancela nas razões entre grupos). O efeito de município é retirado, exceto em Brumadinho:
# único município do grupo, seu efeito aleatório não se separa do nível do grupo (ver 06). Com sem_sazonalidade = TRUE,
# o termo s(mes) também é zerado (curvas e razões no tempo); senão, a média sobre os meses o inclui no nível.
matriz_grupo <- function(m, d, g, sem_sazonalidade = FALSE) {
  nd <- d %>% distinct(tempo, mes_ano, mes) %>%
    mutate(grupo_ord = factor(g, levels = grupos, ordered = TRUE), esperados = 1,
           name_muni = if (g == "Brumadinho") factor("Brumadinho", levels = levels(d$name_muni)) else d$name_muni[1])
  for (v in paste0("pct_pop_", distancias, "m")) nd[[v]] <- 0
  X <- predict(m, newdata = nd, type = "lpmatrix")
  zerar <- function(rotulo) {
    s <- m$smooth[[which(sapply(m$smooth, `[[`, "label") == rotulo)]]
    X[, s$first.para:s$last.para] <<- 0
  }
  if (g != "Brumadinho") zerar("s(name_muni)")
  if (sem_sazonalidade) zerar("s(mes)")
  list(X = X, mes_ano = nd$mes_ano)
}

# Coeficiente de grupo (diferença média de nível) e teste da diferença de tendências
resumo_gam_grupo <- function(m, d) {
  st <- summary(m)$s.table
  # Nível médio do período de cada grupo vs referência (média das linhas da lpmatrix sobre todos os meses)
  lp <- function(g) colMeans(matriz_grupo(m, d, g)$X)
  x0 <- lp(grupos[1])
  map_dfr(grupos[-1], function(g) {
    dx <- lp(g) - x0
    est <- sum(dx * coef(m)); se <- sqrt(drop(t(dx) %*% vcov(m) %*% dx))
    termo_dif <- paste0("s(tempo):grupo_ord", g)
    tibble(grupo = g,
           RR_nivel_medio = exp(est), IC95_inf = exp(est - 1.96 * se), IC95_sup = exp(est + 1.96 * se),
           p_nivel = 2 * pnorm(-abs(est / se)),
           edf_dif_tendencia = st[termo_dif, "edf"], p_dif_tendencia = st[termo_dif, "p-value"])
  })
}

# Razão entre grupos ao longo do tempo (grupo / sem mineração), sazonalidade no valor médio, sem efeito de município
razao_no_tempo <- function(m, d) {
  ref <- matriz_grupo(m, d, grupos[1], sem_sazonalidade = TRUE)
  map_dfr(grupos[-1], function(g) {
    dX <- matriz_grupo(m, d, g, sem_sazonalidade = TRUE)$X - ref$X
    est <- drop(dX %*% coef(m)); se <- sqrt(rowSums((dX %*% vcov(m)) * dX))
    tibble(grupo = g, mes_ano = ref$mes_ano, RR = exp(est), IC95_inf = exp(est - 1.96 * se), IC95_sup = exp(est + 1.96 * se))
  })
}

# Curva de tendência de cada grupo (escala O/E), centrada na média do próprio grupo
curvas_grupo <- function(m, d) {
  map_dfr(grupos, function(g) {
    mg <- matriz_grupo(m, d, g, sem_sazonalidade = TRUE)
    X <- sweep(mg$X, 2, colMeans(mg$X))   # centra na média do período (RR = 1 = nível médio do grupo)
    est <- drop(X %*% coef(m)); se <- sqrt(rowSums((X %*% vcov(m)) * X))
    tibble(grupo = g, mes_ano = mg$mes_ano, RR = exp(est), IC95_inf = exp(est - 1.96 * se), IC95_sup = exp(est + 1.96 * se))
  })
}

ajustes <- c("Sem ajuste" = NA, setNames(paste0("pct_pop_", distancias, "m"),
                                          paste0("% pop. a < ", c("500 m", "1 km", "1,5 km", "2 km"))))
principal_ajuste <- "% pop. a < 500 m"
if (brumadinho_separado) ajustes <- ajustes[principal_ajuste]

gam_resumo <- list(); gam_razao <- list(); gam_curvas <- list()
for (def in names(definicoes)) {
  for (sis in names(series)) {
    for (ref in referencias) {
      grupos <- c(ref, setdiff(grupos_base, ref))   # a referência é o primeiro nível do fator ordenado
      d <- preparar(series[[sis]], definicoes[[def]])
      for (aj in names(ajustes)) {
        # As definições alternativas entram só com o ajuste principal
        if (def != names(definicoes)[1] && aj != principal_ajuste) next
        message(def, " | ", sis, " | ", aj, " | ref: ", ref)
        m <- ajustar_gam_grupo(d, if (is.na(ajustes[[aj]])) NULL else ajustes[[aj]])
        id <- list(definicao = def, sistema = sis, ajuste = aj, referencia = ref)
        res <- resumo_gam_grupo(m, d)
        # Com os outros municípios com mineração como referência, só interessa o contraste de Brumadinho
        if (ref != grupos_base[1]) res <- filter(res, grupo == "Brumadinho")
        gam_resumo[[length(gam_resumo) + 1]] <- res %>% mutate(!!!id, .before = 1)
        if (aj == principal_ajuste && ref == grupos_base[1]) {
          gam_razao[[length(gam_razao) + 1]] <- razao_no_tempo(m, d) %>% mutate(!!!id, .before = 1)
          gam_curvas[[length(gam_curvas) + 1]] <- curvas_grupo(m, d) %>% mutate(!!!id, .before = 1)
        }
      }
    }
  }
}
grupos <- grupos_base
gam_resumo <- bind_rows(gam_resumo); gam_razao <- bind_rows(gam_razao); gam_curvas <- bind_rows(gam_curvas)
write_csv2(gam_resumo, here("Resultados", saida("gam_resumo", "csv")))
write_csv2(gam_razao, here("Resultados", saida("gam_razao_tempo", "csv")))
write_csv2(gam_curvas, here("Resultados", saida("gam_curvas", "csv")))

# ---- 3. STI com interação grupo x intervenção -------------------------------------------------------------------
sti_grupo <- list()
for (def in names(definicoes)) {
  for (sis in names(series)) {
    d <- preparar(series[[sis]], definicoes[[def]])
    # Modelo principal com erros AR(1) entre meses do mesmo município (como no 05): gamm (PQL), binomial negativa com
    # theta fixo no valor do modelo sem AR(1); o efeito de município entra como efeito aleatório do lme
    m0 <- gam(observados ~ grupo + grupo:tempo + grupo:intervencao + grupo:tempo_pos + grupo:pandemia +
                s(mes, bs = "cc", k = 12) + s(name_muni, bs = "re") + pct_pop_500m + offset(log(esperados)),
              knots = list(mes = c(0.5, 12.5)), family = nb(), data = d, method = "REML")
    d_ar1 <- arrange(d, name_muni, tempo)
    m <- gamm(observados ~ grupo + grupo:tempo + grupo:intervencao + grupo:tempo_pos + grupo:pandemia +
                s(mes, bs = "cc", k = 12) + pct_pop_500m + offset(log(esperados)),
              random = list(name_muni = ~1), correlation = corAR1(form = ~ tempo | name_muni),
              knots = list(mes = c(0.5, 12.5)), family = negbin(m0$family$getTheta(TRUE)), data = d_ar1,
              niterPQL = 300, verbosePQL = FALSE)$gam
    b <- coef(m); V <- vcov(m)
    contraste <- function(nomes_mais, nomes_menos = character()) {
      L <- setNames(rep(0, length(b)), names(b)); L[nomes_mais] <- 1; L[nomes_menos] <- -1
      est <- sum(L * b); se <- sqrt(drop(t(L) %*% V %*% L))
      c(RR = exp(est), IC95_inf = exp(est - 1.96 * se), IC95_sup = exp(est + 1.96 * se), p = 2 * pnorm(-abs(est / se)))
    }
    linhas <- list()
    for (g in grupos) linhas[[g]] <- c(efeito = "Mudança de nível", grupo = g, contraste(paste0("grupo", g, ":intervencao")))
    for (ref in referencias) {
      comparados <- if (ref == grupos_base[1]) grupos[-1] else "Brumadinho"
      for (g in comparados) {
        linhas[[paste("razao", g, ref)]] <- c(efeito = paste("Razão das mudanças de nível vs", tolower(ref)), grupo = g,
                                              contraste(paste0("grupo", g, ":intervencao"), paste0("grupo", ref, ":intervencao")))
      }
    }
    sti_grupo[[length(sti_grupo) + 1]] <- bind_rows(lapply(linhas, function(x) as_tibble(as.list(x)))) %>%
      mutate(across(c(RR, IC95_inf, IC95_sup, p), as.numeric), definicao = def, sistema = sis, .before = 1)
  }
}
sti_grupo <- bind_rows(sti_grupo)
write_csv2(sti_grupo, here("Resultados", saida("sti", "csv")))

# ---- Gráficos -------------------------------------------------------------------------------------------------------
tema <- theme_minimal(base_size = 10) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"),
        strip.text = element_text(face = "bold", hjust = 0))
marcas <- list(
  annotate("rect", xmin = pandemia_inicio, xmax = pandemia_fim %m+% months(1), ymin = -Inf, ymax = Inf,
           fill = "gray85", alpha = 0.5),
  geom_vline(xintercept = data_corte, linetype = "dashed", color = "red"),
  scale_x_date(date_breaks = "1 year", date_labels = "%Y"))
legenda <- paste0("Linha vermelha: rompimento (jan/2019). Faixa cinza: pandemia (mar/2020-dez/2021).",
                  if (sem_bh) " Belo Horizonte excluído." else "",
                  if (brumadinho_separado) " Com mineração: exceto Brumadinho." else "")

# (a) Curvas de tendência por grupo
p1 <- gam_curvas %>% filter(definicao == names(definicoes)[1]) %>%
  mutate(grupo = factor(grupo, levels = grupos)) %>%
  ggplot(aes(mes_ano, color = grupo, fill = grupo)) + marcas +
  geom_hline(yintercept = 1, linetype = "dotted") +
  geom_ribbon(aes(ymin = IC95_inf, ymax = IC95_sup), alpha = 0.15, color = NA) +
  geom_line(aes(y = RR), linewidth = 1) +
  facet_wrap(~ sistema, ncol = 1, scales = "free_y") +
  scale_color_manual(values = cores_grupo) + scale_fill_manual(values = cores_grupo) +
  labs(title = "Tendência temporal por grupo de municípios (GAM)",
       subtitle = paste("Razão de taxas (IC 95%) do termo de tendência, razão O/E padronizada por idade, ajustada pela",
                        "% da população a < 500 m de mineração. RR = 1: nível médio do próprio grupo.", sep = "\n"),
       caption = legenda, x = NULL, y = "Razão de taxas", color = NULL, fill = NULL) + tema
ggsave(here("Gráficos", saida("gam_tendencias", "png")), p1, width = 24, height = 18, units = "cm", dpi = 300, bg = "white")

# (b) Razão entre grupos ao longo do tempo
# Em escala log, a faixa da pandemia precisa de ymin = 0 (log de -Inf dá NaN e a faixa some)
marcas_log <- marcas
marcas_log[[1]] <- annotate("rect", xmin = pandemia_inicio, xmax = pandemia_fim %m+% months(1), ymin = 0, ymax = Inf,
                            fill = "gray85", alpha = 0.5)
p2 <- gam_razao %>% filter(definicao == names(definicoes)[1]) %>%
  mutate(grupo = factor(paste(grupo, "/ sem mineração"), levels = paste(grupos[-1], "/ sem mineração"))) %>%
  ggplot(aes(mes_ano, color = grupo, fill = grupo)) + marcas_log +
  geom_hline(yintercept = 1, linetype = "dotted") +
  geom_ribbon(aes(ymin = IC95_inf, ymax = IC95_sup), alpha = 0.15, color = NA) +
  geom_line(aes(y = RR), linewidth = 1) +
  facet_wrap(~ sistema, ncol = 1, scales = "free_y") +
  scale_color_manual(values = setNames(cores_grupo[grupos[-1]], paste(grupos[-1], "/ sem mineração"))) +
  scale_fill_manual(values = setNames(cores_grupo[grupos[-1]], paste(grupos[-1], "/ sem mineração"))) +
  # Marcas explícitas: as automáticas do log deixam parte do eixo sem rótulo
  scale_y_log10(breaks = c(0.5, 0.6, 0.7, 0.8, 0.9, 1, 1.1, 1.2, 1.3, 1.4, 1.5, 1.75, 2, 2.5, 3)) +
  labs(title = "Razão entre grupos ao longo do tempo (GAM)",
       subtitle = paste("Razão O/E do grupo dividida pela do grupo sem mineração (IC 95%), no mesmo valor do ajuste",
                        "(% da população a < 500 m = 0); sazonalidade e efeito de município removidos. Escala log.", sep = "\n"),
       caption = legenda, x = NULL, y = "Razão entre grupos", color = NULL, fill = NULL) + tema
ggsave(here("Gráficos", saida("gam_razao_tempo", "png")), p2, width = 24, height = 18, units = "cm", dpi = 300, bg = "white")

# (c) Taxa padronizada mensal por grupo (descritivo, com média móvel de 12 meses)
pesos_2x12 <- c(0.5, rep(1, 11), 0.5) / 12
mensal <- map_dfr(names(series), function(sis) {
  arq <- if (sis == "Internações") "sih_resp_mg_mensal_faixa.rds" else "sim_resp_mg_mensal_faixa.rds"
  readRDS(here("Bases", arq)) %>%
    filter(code_muni_6 %in% codigos$code_muni_6) %>%
    complete(code_muni_6 = codigos$code_muni_6, mes_ano = meses_estudo,
             faixa_etaria = factor(nomes_faixas, levels = nomes_faixas), fill = list(casos = 0L)) %>%
    mutate(ano = year(mes_ano)) %>%
    left_join(pop, by = c("code_muni_6", "ano", "faixa_etaria")) %>%
    left_join(codigos, by = "code_muni_6") %>%
    left_join(mineracao %>% select(NM_MUN, grupo = all_of(definicoes[[1]])), by = c("name_muni" = "NM_MUN")) %>%
    group_by(grupo, mes_ano, faixa_etaria) %>% summarise(casos = sum(casos), pop = sum(pop), .groups = "drop") %>%
    left_join(df_pop_MG, by = "faixa_etaria") %>%
    group_by(grupo, mes_ano) %>%
    summarise(taxa_padronizada = sum(casos / pop * pop_padrao) / sum(pop_padrao) * 1e5, .groups = "drop") %>%
    arrange(grupo, mes_ano) %>% group_by(grupo) %>%
    mutate(media_movel_12m = as.numeric(stats::filter(taxa_padronizada, pesos_2x12, sides = 2))) %>%
    ungroup() %>% mutate(sistema = sis)
})
write_csv2(mensal, here("Resultados", saida("series_mensais", "csv")))
p3 <- mensal %>% mutate(grupo = factor(grupo, levels = grupos)) %>%
  ggplot(aes(mes_ano, color = grupo)) + marcas +
  geom_line(aes(y = taxa_padronizada), linewidth = 0.3, alpha = 0.35) +
  geom_point(aes(y = taxa_padronizada), size = 0.6, alpha = 0.4) +
  geom_line(aes(y = media_movel_12m), linewidth = 1.1, na.rm = TRUE) +
  facet_wrap(~ sistema, ncol = 1, scales = "free_y") +
  scale_color_manual(values = cores_grupo) +
  labs(title = "Taxa padronizada mensal por grupo de municípios",
       subtitle = paste("Por 100 mil habitantes por mês; padronização direta, população padrão MG 2022.",
                        "Pontos: valores mensais; linha grossa: média móvel centrada de 12 meses.", sep = "\n"),
       caption = legenda, x = NULL, y = NULL, color = NULL) + tema
ggsave(here("Gráficos", saida("series_mensais", "png")), p3, width = 24, height = 18, units = "cm", dpi = 300, bg = "white")

# ---- Resumo no console ----------------------------------------------------------------------------------------------
fmt <- function(x) formatC(x, format = "f", digits = 2, decimal.mark = ",")
cat("\n== Taxas por grupo (definição principal)\n")
print(tab_taxas %>% filter(definicao == names(definicoes)[1]) %>%
        mutate(across(c(taxa_padronizada, taxa_bruta), ~ round(.x, 1)), razao_OE = round(razao_OE, 2)) %>%
        select(sistema, periodo, grupo, casos, taxa_padronizada, razao_OE), n = Inf)
cat("\n== GAM: nível médio (RR vs sem mineração) e teste de diferença de tendência\n")
print(gam_resumo %>% mutate(nivel = paste0(fmt(RR_nivel_medio), " (", fmt(IC95_inf), "-", fmt(IC95_sup), ")"),
                            p_nivel = signif(p_nivel, 2), p_dif_tendencia = signif(p_dif_tendencia, 2),
                            edf_dif_tendencia = round(edf_dif_tendencia, 1)) %>%
        select(definicao, sistema, ajuste, referencia, grupo, nivel, p_nivel, edf_dif_tendencia, p_dif_tendencia), n = Inf, width = Inf)
cat("\n== STI com interação\n")
print(sti_grupo %>% mutate(v = paste0(fmt(RR), " (", fmt(IC95_inf), "-", fmt(IC95_sup), ")"), p = signif(p, 2)) %>%
        select(definicao, sistema, efeito, grupo, v, p), n = Inf, width = Inf)
