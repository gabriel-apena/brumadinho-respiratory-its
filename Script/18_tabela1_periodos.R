# Tabela 1 da análise principal: casos, taxas padronizadas e razão O/E por ordem de vizinhança, atividade de mineração
# e período (antes do rompimento, após o rompimento e antes da pandemia, pandemia e após).
#
# Períodos: 2013-2018 (72 meses); jan/2019-fev/2020 (14 meses); mar/2020-dez/2024 (58 meses).
# Taxa padronizada: método direto, população padrão MG 2022, média anual por 100 mil. Denominador em pessoas-ano:
# cada mês soma a população do seu ano dividida por 12 (períodos que não fecham anos inteiros).
# Razão O/E: período todo, soma dos observados / soma dos esperados (04).
#
# Entradas: Bases/{sih,sim}_resp_mg_mensal_faixa.rds (02/03), Bases/pop_ufrn_mg_faixa.rds (01),
#           Bases/serie_{internacoes,obitos}.rds (04), Bases/mineracao_pop_distancia_10m.rds (12d)
# Saída:    Resultados/tabela1_periodos.csv

library(here)
source(here("Script", "00_parametros.R"))

pop <- readRDS(here("Bases", "pop_ufrn_mg_faixa.rds"))
grupos_mineracao <- readRDS(here("Bases", "mineracao_pop_distancia_10m.rds")) %>% select(NM_MUN, grupo_mineracao)
municipios <- readRDS(here("Bases", "serie_internacoes.rds")) %>% distinct(code_muni_6, name_muni, ordem_vizinhança) %>%
  left_join(grupos_mineracao, by = c("name_muni" = "NM_MUN"))
stopifnot(nrow(municipios) == 33, !anyNA(municipios$grupo_mineracao))

periodo_de <- function(mes) case_when(mes < data_corte ~ "pre", mes < pandemia_inicio ~ "pos_pre_pandemia", TRUE ~ "pandemia")

tabela <- function(arquivo_casos, arquivo_serie, sistema) {
  painel <- readRDS(here("Bases", arquivo_casos)) %>%
    filter(code_muni_6 %in% municipios$code_muni_6) %>%
    complete(code_muni_6 = municipios$code_muni_6, mes_ano = meses_estudo,
             faixa_etaria = factor(nomes_faixas, levels = nomes_faixas), fill = list(casos = 0)) %>%
    mutate(ano = year(mes_ano), periodo = periodo_de(mes_ano)) %>%
    left_join(pop, by = c("code_muni_6", "ano", "faixa_etaria")) %>%
    left_join(municipios, by = "code_muni_6") %>%
    left_join(df_pop_MG, by = "faixa_etaria")
  stopifnot(nrow(painel) == 33 * 144 * 17, !anyNA(painel$pop))
  oe <- readRDS(here("Bases", arquivo_serie)) %>% left_join(grupos_mineracao, by = c("name_muni" = "NM_MUN"))

  recortes <- list(ordem = "ordem_vizinhança", mineracao = "grupo_mineracao", total = NULL)
  imap_dfr(recortes, function(coluna, tipo) {
    p <- painel %>% mutate(grupo = if (is.null(coluna)) "Total" else .data[[coluna]])
    # "total" repete o painel inteiro (2013-2024) como mais um período
    taxas <- bind_rows(p, mutate(p, periodo = "total")) %>%
      group_by(grupo, periodo, faixa_etaria, pop_padrao) %>%
      summarise(casos = sum(casos), pessoas_ano = sum(pop / 12), .groups = "drop") %>%
      group_by(grupo, periodo) %>%
      summarise(taxa = sum(casos / pessoas_ano * pop_padrao) / sum(pop_padrao) * 1e5, casos = sum(casos), .groups = "drop") %>%
      pivot_wider(names_from = periodo, values_from = c(taxa, casos))
    totais <- p %>% group_by(grupo) %>% summarise(casos = sum(casos), .groups = "drop")
    razao <- oe %>% mutate(grupo = if (is.null(coluna)) "Total" else .data[[coluna]]) %>%
      group_by(grupo) %>% summarise(razao_OE = sum(observados) / sum(esperados), municipios = n_distinct(name_muni), .groups = "drop")
    totais %>% left_join(taxas, by = "grupo") %>% left_join(razao, by = "grupo") %>%
      mutate(sistema = sistema, recorte = tipo, .before = 1)
  })
}

resultado <- bind_rows(tabela("sih_resp_mg_mensal_faixa.rds", "serie_internacoes.rds", "Internações"),
                       tabela("sim_resp_mg_mensal_faixa.rds", "serie_obitos.rds", "Óbitos")) %>%
  select(sistema, recorte, grupo, municipios, casos, taxa_pre, taxa_pos_pre_pandemia, taxa_pandemia, razao_OE,
         casos_pre, casos_pos_pre_pandemia, casos_pandemia, casos_total, taxa_total)
stopifnot(with(resultado, all(casos == casos_total & casos == casos_pre + casos_pos_pre_pandemia + casos_pandemia)))
write_csv2(resultado, here("Resultados", "tabela1_periodos.csv"))
print(resultado %>% mutate(across(starts_with("taxa"), ~ round(.x, 1)), razao_OE = round(razao_OE, 2)), n = Inf, width = Inf)
