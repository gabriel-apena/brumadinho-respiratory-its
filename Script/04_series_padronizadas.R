# Monta as séries mensais dos 33 municípios do estudo, com:
#   observados        casos no mês
#   esperados         padronização indireta: taxas de MG por faixa etária (2013-2024) x população do município
#   taxa_bruta        observados / pop x 100 mil
#   taxa_padronizada  padronização direta, população padrão MG 2022, por 100 mil
#   casos_padronizados taxa_padronizada x pop / 100 mil (usado nos modelos de taxa)
# População: projeções UFRN (brpop). Taxas mensais usam a população do ano correspondente.
# Saídas: Bases/serie_internacoes.rds, Bases/serie_obitos.rds (todas as idades)
#         Bases/serie_internacoes_faixas.rds, Bases/serie_obitos_faixas.rds (por grupo etário)

library(here)
source(here("Script", "00_parametros.R"))

pop <- readRDS(here("Bases", "pop_ufrn_mg_faixa.rds"))

codigos <- read.csv2(here("Bases", "estimativas_ibge.csv"), encoding = "latin1",
                     check.names = FALSE) %>%
  transmute(code_muni_6 = substr(as.character(CODMUNRES), 1, 6),
            name_muni = str_trim(munResNome))

municipios <- ordem_vizinhanca %>% left_join(codigos, by = "name_muni")
stopifnot(nrow(municipios) == 33, !anyNA(municipios$code_muni_6))

# faixas: faixas quinquenais que entram na série (todas, ou as de um grupo etário)
montar_serie <- function(arquivo_casos, faixas = nomes_faixas) {
  casos <- readRDS(here("Bases", arquivo_casos))

  # Taxa de referência de MG por faixa: casos no período / pessoas-ano no período
  ref_MG <- casos %>%
    group_by(faixa_etaria) %>%
    summarise(casos = sum(casos), .groups = "drop") %>%
    left_join(pop %>% group_by(faixa_etaria) %>% summarise(pessoas_ano = sum(pop)),
              by = "faixa_etaria") %>%
    transmute(faixa_etaria, taxa_ref_anual = casos / pessoas_ano)

  painel <- casos %>%
    filter(code_muni_6 %in% municipios$code_muni_6) %>%
    complete(code_muni_6 = municipios$code_muni_6, mes_ano = meses_estudo,
             faixa_etaria = factor(nomes_faixas, levels = nomes_faixas),
             fill = list(casos = 0)) %>%
    mutate(ano = year(mes_ano)) %>%
    left_join(pop, by = c("code_muni_6", "ano", "faixa_etaria")) %>%
    left_join(ref_MG, by = "faixa_etaria") %>%
    left_join(df_pop_MG, by = "faixa_etaria")

  stopifnot(nrow(painel) == 33 * length(meses_estudo) * length(nomes_faixas),
            !anyNA(painel$pop), all(painel$pop > 0))

  painel %>%
    filter(faixa_etaria %in% faixas) %>%
    group_by(code_muni_6, mes_ano, ano) %>%
    summarise(
      observados       = sum(casos),
      esperados        = sum(taxa_ref_anual * pop / 12),
      taxa_padronizada = sum(casos / pop * pop_padrao) / sum(pop_padrao) * 1e5,
      pop              = sum(pop),  # por último: a partir daqui 'pop' é o total do município
      .groups = "drop"
    ) %>%
    mutate(taxa_bruta = observados / pop * 1e5,
           casos_padronizados = taxa_padronizada * pop / 1e5,
           razao = observados / esperados,
           mes = month(mes_ano)) %>%
    left_join(municipios, by = "code_muni_6") %>%
    relocate(code_muni_6, name_muni, ordem_vizinhança) %>%
    arrange(name_muni, mes_ano)
}

# Séries por grupo etário (principais + sensibilidade), empilhadas com a coluna grupo_etario
montar_series_grupos <- function(arquivo_casos) {
  grupos <- c(grupos_etarios, grupos_sensibilidade)
  imap(grupos, ~ montar_serie(arquivo_casos, faixas = .x) %>% mutate(grupo_etario = .y, .after = ordem_vizinhança)) %>%
    bind_rows()
}

arquivos_casos <- c(internacoes = "sih_resp_mg_mensal_faixa.rds",
                    obitos = "sim_resp_mg_mensal_faixa.rds",
                    internacoes_semJ30J39 = "sih_resp_semJ30J39_mg_mensal_faixa.rds")  # sensibilidade

for (sistema in names(arquivos_casos)) {
  arquivo <- arquivos_casos[[sistema]]
  if (!file.exists(here("Bases", arquivo))) next
  saveRDS(montar_serie(arquivo), here("Bases", paste0("serie_", sistema, ".rds")))
  saveRDS(montar_series_grupos(arquivo), here("Bases", paste0("serie_", sistema, "_faixas.rds")))
}
