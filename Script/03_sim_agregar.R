# Baixa o SIM-DO de MG (2013-2024) e agrega os óbitos respiratórios (CID J) de residentes em MG
# por município x mês x faixa etária. Guarda só a versão agregada.
# Saída: Bases/sim_resp_mg_mensal_faixa.rds

library(here)
source(here("Script", "00_parametros.R"))
library(microdatasus)

# Cada ano agregado fica em Bases/sim_cache/, para retomar se o FTP do DATASUS cair no meio
pasta_cache <- here("Bases", "sim_cache")
dir.create(pasta_cache, showWarnings = FALSE)

agregar_ano <- function(ano, tentativas = 4) {
  arquivo <- file.path(pasta_cache, paste0("sim_", ano, ".rds"))
  if (file.exists(arquivo)) return(readRDS(arquivo))

  for (i in seq_len(tentativas)) {
    message("SIM ", ano, " (tentativa ", i, ")")
    bruto <- fetch_datasus(year_start = ano, year_end = ano, uf = "MG",
                           information_system = "SIM-DO")
    if (!is.null(bruto)) break
    Sys.sleep(60)
  }
  if (is.null(bruto)) stop("Não foi possível baixar o SIM de ", ano)

  agregado <- bruto %>%
    filter(startsWith(CAUSABAS, "J"), startsWith(as.character(CODMUNRES), "31")) %>%
    transmute(
      code_muni_6 = substr(as.character(CODMUNRES), 1, 6),
      mes_ano = floor_date(dmy(DTOBITO), "month"),
      faixa_etaria = faixa_de_idade(idade_sim_anos(IDADE))
    ) %>%
    count(code_muni_6, mes_ano, faixa_etaria, name = "casos")
  saveRDS(agregado, arquivo)
  agregado
}

sim <- map(ano_inicio:ano_fim, agregar_ano) %>% bind_rows()

# Óbitos sem data ou idade válida (ficam fora das taxas)
message("Óbitos sem mês: ", sum(sim$casos[is.na(sim$mes_ano)]),
        " | sem faixa etária: ", sum(sim$casos[is.na(sim$faixa_etaria)]))

sim <- sim %>%
  filter(!is.na(mes_ano), !is.na(faixa_etaria),
         year(mes_ano) >= ano_inicio, year(mes_ano) <= ano_fim) %>%
  group_by(code_muni_6, mes_ano, faixa_etaria) %>%
  summarise(casos = sum(casos), .groups = "drop")

saveRDS(sim, here("Bases", "sim_resp_mg_mensal_faixa.rds"))
