# Parâmetros e funções compartilhados por todos os scripts do componente temporal.
# Cada script começa com source(here("Script", "00_parametros.R")).

suppressPackageStartupMessages({
  library(tidyverse)
  library(here)
  library(lubridate)
})

# Horizonte do estudo
ano_inicio <- 2013
ano_fim    <- 2024
meses_estudo <- seq.Date(as.Date(paste0(ano_inicio, "-01-01")),
                         as.Date(paste0(ano_fim, "-12-01")), by = "month")

# Rompimento da barragem: 25/01/2019. Janeiro/2019 é tratado como primeiro mês pós.
data_corte <- as.Date("2019-01-01")

# Pandemia de COVID-19. `pandemia_inicio` (mar/2020) define a interrupção permanente (só nível) das STI principais
# (21) e os períodos da Tabela 1 (18). O indicador temporário mar/20-dez/21 (`preparar_sti` do 05, com `pandemia_fim`)
# é o das análises complementares; outras definições são testadas em 05b_sti_sensibilidade_pandemia.R
# (mar/20-dez/21 teve o menor AIC em todos os modelos).
pandemia_inicio <- as.Date("2020-03-01")
pandemia_fim    <- as.Date("2021-12-01")

# Municípios do estudo e ordem de vizinhança (fonte da verdade)
ordem_vizinhanca <- readRDS(here("Bases", "ordem_vizinhanca.rds")) %>%
  rename(name_muni = munResNome)

# Faixas etárias quinquenais
cortes <- c(seq(0, 80, by = 5), Inf)
nomes_faixas <- c("0-4", "5-9", "10-14", "15-19", "20-24", "25-29", "30-34", "35-39",
                  "40-44", "45-49", "50-54", "55-59", "60-64", "65-69", "70-74",
                  "75-79", "80+")

# Grupos etários para as análises estratificadas (07). Dentro de cada grupo as taxas continuam
# padronizadas pelas faixas quinquenais que o compõem.
grupos_etarios <- list(
  "Crianças (0-9)"                 = c("0-4", "5-9"),
  "Adolescentes e adultos (10-59)" = c("10-14", "15-19", "20-24", "25-29", "30-34", "35-39",
                                       "40-44", "45-49", "50-54", "55-59"),
  "Idosos (60+)"                   = c("60-64", "65-69", "70-74", "75-79", "80+")
)
# Sensibilidade: grupo mais vulnerável segundo a literatura de poluição do ar
grupos_sensibilidade <- list("Crianças (0-4)" = "0-4")

# População padrão para a taxa direta: MG 2022
df_pop_MG <- tibble(
  faixa_etaria = factor(nomes_faixas, levels = nomes_faixas),
  pop_padrao = c(1187024, 1257588, 1263307, 1363591, 1526557, 1536109, 1540840,
                 1585459, 1630697, 1392883, 1332936, 1263062, 1116844, 896366,
                 658397, 441366, 546963)
)

# Blocos do capítulo X da CID-10 (J00-J99). J80-J99 agrupados por serem pouco frequentes.
blocos_cid_j <- c(
  "J00-J06 IVAS"                                  = "J06",
  "J09-J18 Influenza e pneumonia"                 = "J18",
  "J20-J22 Outras infecções agudas inferiores"    = "J22",
  "J30-J39 Outras doenças das vias aéreas sup."   = "J39",
  "J40-J47 Doenças crônicas das vias aéreas inf." = "J47",
  "J60-J70 Doenças pulmonares por agentes externos" = "J70",
  "J80-J99 Outras"                                = "J99"
)
bloco_cid_j <- function(cid) {
  cid3 <- substr(cid, 1, 3)
  idx <- rep(NA_integer_, length(cid3))
  for (i in rev(seq_along(blocos_cid_j))) idx[cid3 <= blocos_cid_j[[i]]] <- i
  factor(names(blocos_cid_j)[idx], levels = names(blocos_cid_j))
}

# IDADE no SIM: 1º dígito = unidade (0 min, 1 h, 2 dias, 3 meses, 4 anos, 5 = 100 + anos)
idade_sim_anos <- function(idade) {
  unidade <- substr(idade, 1, 1)
  valor   <- suppressWarnings(as.integer(substr(idade, 2, 3)))
  case_when(unidade %in% c("0", "1", "2", "3") ~ 0L,
            unidade == "4" ~ valor,
            unidade == "5" ~ 100L + valor,
            TRUE ~ NA_integer_)
}

faixa_de_idade <- function(idade_anos) {
  factor(cut(idade_anos, breaks = cortes, labels = nomes_faixas, right = FALSE),
         levels = nomes_faixas)
}

# Rótulos da projeção UFRN (brpop) -> faixas do estudo.
# "From 65 to 69 year" (sem "s") é o rótulo original da base.
faixa_ufrn <- function(age_group) {
  age_group <- as.character(age_group)
  inicio <- as.integer(str_extract(age_group, "\\d+"))
  out <- if_else(inicio >= 80, "80+", paste0(inicio, "-", inicio + 4))
  out[age_group == "Total"] <- NA_character_
  factor(out, levels = nomes_faixas)
}
