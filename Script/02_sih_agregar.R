# Agrega as internações respiratórias (CID J) de residentes em MG por município x mês x faixa etária.
# Entrada: Bases/sih_mg_2013_2024.rds (SIH-RD de MG, competências 2013-2024, gerado por análise_sih.R)
#          Bases/sih_mg_complemento_2025.rds (internações até 2024 cobradas em jan-jun/2025, gerado por 02a)
# Saídas:  Bases/sih_resp_mg_mensal_faixa.rds (J00-J99, desfecho principal)
#          Bases/sih_resp_semJ30J39_mg_mensal_faixa.rds (sensibilidade, sem J30-J39)

library(here)
source(here("Script", "00_parametros.R"))

sih <- readRDS(here("Bases", "sih_mg_2013_2024.rds"))

# Internações do fim de 2024 cobradas nas competências jan-jun/2025 (02a_sih_complemento_2025.R)
complemento <- here("Bases", "sih_mg_complemento_2025.rds")
if (file.exists(complemento)) {
  sih <- bind_rows(sih, readRDS(complemento))
} else {
  warning("Sem o complemento de 2025: nov-dez/2024 ficam incompletos. Rode 02a_sih_complemento_2025.R.")
}

sih <- sih %>%
  filter(startsWith(DIAG_PRINC, "J"), startsWith(MUNIC_RES, "31")) %>%
  mutate(
    idade = suppressWarnings(as.numeric(IDADE)),
    idade_anos = case_when(
      COD_IDADE %in% c("Dias", "Meses") ~ 0,
      COD_IDADE == "Anos" ~ idade,
      COD_IDADE == "Centena de anos (100 + idade)" ~ 100 + idade,
      TRUE ~ NA_real_
    ),
    mes_ano = floor_date(ymd(DT_INTER), "month"),
    faixa_etaria = faixa_de_idade(idade_anos)
  )

message("Internações sem mês: ", sum(is.na(sih$mes_ano)),
        " | sem faixa etária: ", sum(is.na(sih$faixa_etaria)))

sih <- sih %>%
  filter(!is.na(mes_ano), !is.na(faixa_etaria),
         year(mes_ano) >= ano_inicio, year(mes_ano) <= ano_fim)

saveRDS(sih %>% count(code_muni_6 = MUNIC_RES, mes_ano, faixa_etaria, name = "casos"),
        here("Bases", "sih_resp_mg_mensal_faixa.rds"))

# Sensibilidade: sem o bloco J30-J39 (outras doenças das vias aéreas superiores; em grande parte
# internações cirúrgicas eletivas, ex. amigdalectomia/adenoidectomia J35, septoplastia J34)
saveRDS(sih %>% filter(!between(substr(DIAG_PRINC, 1, 3), "J30", "J39")) %>%
          count(code_muni_6 = MUNIC_RES, mes_ano, faixa_etaria, name = "casos"),
        here("Bases", "sih_resp_semJ30J39_mg_mensal_faixa.rds"))

# Para o descritivo: por sexo, e por bloco da CID-10 (ano x faixa)
saveRDS(sih %>% count(code_muni_6 = MUNIC_RES, mes_ano, faixa_etaria, sexo = SEXO, name = "casos"),
        here("Bases", "sih_resp_mg_mensal_faixa_sexo.rds"))
saveRDS(sih %>% mutate(bloco = bloco_cid_j(DIAG_PRINC)) %>%
          count(code_muni_6 = MUNIC_RES, ano = year(mes_ano), faixa_etaria, bloco, name = "casos"),
        here("Bases", "sih_resp_mg_anual_bloco.rds"))
