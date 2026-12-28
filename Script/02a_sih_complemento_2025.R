# Complemento do SIH: internações até dez/2024 apresentadas nas competências de jan-jun/2025.
#
# O SIH-RD é organizado por competência (mês de apresentação da AIH), não pela data de internação.
# A base principal (sih_mg_2013_2024.rds) vai até a competência dez/2024, então faltavam internações do
# fim de 2024 cobradas em 2025: ~45% de dez/2024 e ~15% de nov/2024, pelo padrão observado em dez/2012.
# Seis competências recuperam praticamente tudo (em 2012, a defasagem de set já era ~1%).
#
# Saída: Bases/sih_mg_complemento_2025.rds (mesmas colunas de sih_mg_2013_2024.rds, só DT_INTER <= 2024)

library(here)
source(here("Script", "00_parametros.R"))
library(microdatasus)

pasta_cache <- here("Bases", "sih_cache_2025")
dir.create(pasta_cache, showWarnings = FALSE)

baixar_competencia <- function(mes, tentativas = 4) {
  arquivo <- file.path(pasta_cache, sprintf("sih_2025_%02d.rds", mes))
  if (file.exists(arquivo)) return(readRDS(arquivo))

  for (i in seq_len(tentativas)) {
    message("SIH-RD competência ", sprintf("%02d/2025", mes), " (tentativa ", i, ")")
    bruto <- fetch_datasus(year_start = 2025, year_end = 2025, month_start = mes, month_end = mes,
                           uf = "MG", information_system = "SIH-RD")
    if (!is.null(bruto)) break
    Sys.sleep(60)
  }
  if (is.null(bruto)) stop("Não foi possível baixar a competência ", mes, "/2025")

  # Só internações até 2024, antes do processamento (mais rápido)
  resultado <- bruto %>%
    filter(substr(as.character(DT_INTER), 1, 4) <= as.character(ano_fim)) %>%
    process_sih() %>%
    select(MUNIC_RES, NASC, COD_IDADE, DIAG_PRINC, MORTE, CID_NOTIF, SEXO, IDADE, DT_INTER) %>%
    mutate(across(everything(), as.character))
  saveRDS(resultado, arquivo)
  resultado
}

complemento <- map(1:6, baixar_competencia) %>% bind_rows()

message("Internações recuperadas: ", nrow(complemento), " | respiratórias (J) de residentes em MG: ",
        sum(startsWith(complemento$DIAG_PRINC, "J") & startsWith(complemento$MUNIC_RES, "31")))
print(complemento %>% filter(startsWith(DIAG_PRINC, "J"), startsWith(MUNIC_RES, "31")) %>%
        count(mes = substr(DT_INTER, 1, 7)) %>% arrange(desc(mes)) %>% head(8))

saveRDS(complemento, here("Bases", "sih_mg_complemento_2025.rds"))
