# População por município x ano x faixa etária: projeções da UFRN (pacote brpop, source = "ufrn").
# Todos os municípios de MG, para servir tanto de denominador quanto de base das taxas de referência do estado.
# Saída: Bases/pop_ufrn_mg_faixa.rds

library(here)
source(here("Script", "00_parametros.R"))
library(brpop)

pop <- mun_pop_age(source = "ufrn", sex = "all") %>%
  filter(startsWith(as.character(code_muni), "31"),
         year >= ano_inicio, year <= ano_fim) %>%
  mutate(code_muni_6 = substr(as.character(code_muni), 1, 6),
         faixa_etaria = faixa_ufrn(age_group)) %>%
  filter(!is.na(faixa_etaria)) %>%            # remove a linha "Total"
  group_by(code_muni_6, ano = year, faixa_etaria) %>%
  summarise(pop = sum(pop), .groups = "drop")  # 80-84, 85-89 e 90+ viram 80+

# Conferências: 853 municípios, 17 faixas, 12 anos, sem população faltante
stopifnot(n_distinct(pop$code_muni_6) == 853,
          nrow(pop) == 853 * length(nomes_faixas) * (ano_fim - ano_inicio + 1),
          !anyNA(pop$pop))

saveRDS(pop, here("Bases", "pop_ufrn_mg_faixa.rds"))

# Mesma projeção UFRN, aberta por sexo (para as taxas por sexo do descritivo)
pop_sexo <- mun_sex_pop(source = "ufrn") %>%
  filter(startsWith(as.character(code_muni), "31"),
         year >= ano_inicio, year <= ano_fim) %>%
  mutate(code_muni_6 = substr(as.character(code_muni), 1, 6),
         faixa_etaria = faixa_ufrn(age_group),
         sexo = recode(sex, Male = "Masculino", Female = "Feminino")) %>%
  filter(!is.na(faixa_etaria)) %>%
  group_by(code_muni_6, ano = year, faixa_etaria, sexo) %>%
  summarise(pop = sum(pop), .groups = "drop")

# A soma dos sexos tem que reproduzir a população total por faixa
confere <- pop_sexo %>% group_by(code_muni_6, ano, faixa_etaria) %>% summarise(p = sum(pop), .groups = "drop") %>%
  inner_join(pop, by = c("code_muni_6", "ano", "faixa_etaria"))
stopifnot(nrow(confere) == nrow(pop), max(abs(confere$p / confere$pop - 1)) < 0.001)

saveRDS(pop_sexo, here("Bases", "pop_ufrn_mg_faixa_sexo.rds"))
