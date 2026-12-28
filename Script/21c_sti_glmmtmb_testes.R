# STI principal (M6): diferenças entre grupos (modelos conjuntos com interação) e sensibilidades do protocolo.
# Entradas: as do 21 (dados e funções vêm dele)
# Saídas:   Resultados/sti_glmmtmb_interacao_{testes,efeitos}.csv, Resultados/sti_glmmtmb_sensibilidade.csv

library(here)
source(here("Script", "21_sti_glmmtmb.R"))

# nb2; se não converge (theta -> infinito), poisson
ajustar_principal <- function(formula, dados) {
  m <- ajustar(formula, dados, nbinom2())
  familia <- "nb2"
  if (!convergiu(m)) {
    m <- ajustar(formula, dados, poisson())
    familia <- "poisson"
  }
  list(m = m, familia = familia)
}

# 1. Os grupos diferem? --------------------------------------------------------
# Um modelo com todos os municípios: cada termo temporal interage com o grupo.
# Sazonalidade e componentes aleatórios são comuns aos grupos.

sem_interacao <- update(formulas$M6, . ~ . + grupo)
com_interacao <- update(formulas$M6, . ~ . + grupo * (tempo + rompimento + tempo_pos + pandemia))
termos <- c("tempo", "rompimento", "tempo_pos", "pandemia")

comparacoes <- list(
  "Ordem de vizinhança" = function(d) factor(d$ordem_vizinhança, c("Ordem 0", "Ordem 1", "Ordem 2")),
  "Mineração"           = function(d) factor(d$grupo_mineracao, c("Sem mineração", "Com mineração"))
)

testes <- list(); efeitos <- list()
for (desfecho in names(series)) {
  for (comparacao in names(comparacoes)) {
    message(desfecho, " | ", comparacao)
    dados <- series[[desfecho]]
    dados$grupo <- comparacoes[[comparacao]](dados)

    a <- ajustar_principal(com_interacao, dados)
    b <- fixef(a$m)$cond
    V <- vcov(a$m)$cond
    niveis <- levels(dados$grupo)
    id <- tibble(desfecho = desfecho, comparacao = comparacao, familia = a$familia, convergiu = convergiu(a$m))

    # o nome do coeficiente de interação pode vir como "grupoX:termo" ou "termo:grupoX"
    nome_interacao <- function(nivel, termo) {
      intersect(c(paste0("grupo", nivel, ":", termo), paste0(termo, ":grupo", nivel)), names(b))
    }

    for (termo in termos) {
      inter <- unlist(lapply(niveis[-1], nome_interacao, termo = termo))
      stopifnot(length(inter) == length(niveis) - 1)
      wald <- drop(t(b[inter]) %*% solve(V[inter, inter]) %*% b[inter])
      testes[[length(testes) + 1]] <- bind_cols(id, tibble(termo = termo, qui_quadrado = wald, gl = length(inter),
        p = pchisq(wald, length(inter), lower.tail = FALSE)))
      for (nivel in niveis) {
        L <- c(termo, if (nivel != niveis[1]) nome_interacao(nivel, termo))
        est <- sum(b[L]); ep <- sqrt(sum(V[L, L]))
        efeitos[[length(efeitos) + 1]] <- bind_cols(id, tibble(grupo = nivel, termo = termo, RR = exp(est),
          IC95_inf = exp(est - 1.96 * ep), IC95_sup = exp(est + 1.96 * ep)))
      }
    }

    # teste global: todas as interações juntas (razão de verossimilhança)
    m0 <- ajustar(sem_interacao, dados, if (a$familia == "nb2") nbinom2() else poisson())
    lr <- anova(m0, a$m)
    testes[[length(testes) + 1]] <- bind_cols(id, tibble(termo = "todas (razão de verossimilhança)",
      qui_quadrado = lr$Chisq[2], gl = lr$`Chi Df`[2], p = lr$`Pr(>Chisq)`[2]))
  }
}
write_csv2(bind_rows(testes), here("Resultados", "sti_glmmtmb_interacao_testes.csv"))
write_csv2(bind_rows(efeitos), here("Resultados", "sti_glmmtmb_interacao_efeitos.csv"))

# 2. Sensibilidades do protocolo (área total) ----------------------------------

cenarios <- list(
  "Principal (M6)" = list(formula = formulas$M6, dados = function(d) d),
  "Pandemia com mudança de tendência" = list(
    formula = update(formulas$M6, . ~ . + tempo_pandemia),
    dados = function(d) mutate(d, tempo_pandemia = pmax(0, tempo - interval(min(mes_ano), pandemia_inicio) %/% months(1)))),
  "Intervenção em fev/2019" = list(
    formula = formulas$M6,
    dados = function(d) {
      corte <- as.Date("2019-02-01")
      mutate(d, rompimento = as.integer(mes_ano >= corte),
             tempo_pos = pmax(0, tempo - interval(min(mes_ano), corte) %/% months(1)))
    }),
  "Sazonalidade por mês categórico" = list(
    formula = update(formulas$M6, . ~ . - sen1 - cos1 - sen2 - cos2 + factor(mes)),
    dados = function(d) d)
)

sensibilidade <- list()
for (desfecho in names(series)) {
  for (cenario in names(cenarios)) {
    message(desfecho, " | ", cenario)
    dados <- cenarios[[cenario]]$dados(series[[desfecho]])
    a <- ajustar_principal(cenarios[[cenario]]$formula, dados)
    sensibilidade[[paste(desfecho, cenario)]] <- coeficientes(a$m) %>%
      filter(termo %in% c(termos, "tempo_pandemia")) %>%
      mutate(desfecho = desfecho, cenario = cenario, familia = a$familia, convergiu = convergiu(a$m),
             AIC = AIC(a$m), .before = 1)
  }
}
write_csv2(bind_rows(sensibilidade), here("Resultados", "sti_glmmtmb_sensibilidade.csv"))

options(width = 200)
print(bind_rows(testes), n = Inf)
print(bind_rows(efeitos), n = Inf)
print(bind_rows(sensibilidade), n = Inf)
