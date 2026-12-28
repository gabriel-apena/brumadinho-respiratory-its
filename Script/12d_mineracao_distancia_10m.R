# Porcentagem da população a menos de 500 m, 1 km, 1,5 km e 2 km de área minerada, na resolução de 10 m,
# e definição dos grupos de municípios com e sem mineração.
#
# Mineração: MapBiomas 10 m, coleção 4, 2018 (classe 30), na janela do 12a (33 municípios + ~20 km), de modo que
# minas de municípios vizinhos também contam (ex.: Raposos não tem mina no território, mas tem mina a < 500 m).
# Distância: as áreas mineradas são convertidas em polígonos (contorno a 10 m) e recebem buffers de 0,5/1/1,5/2 km.
# População: Censo 2022 por setor censitário, distribuída dentro do setor pelas células de área urbanizada
# (MapBiomas classe 24, mesmo ano) -- método dasimétrico; setores sem área urbanizada usam toda a área do setor.
# % da população a < X km = soma, entre os setores, de pop x (fração das células de referência do setor dentro do buffer).
# Para comparação, também a versão por ponto representativo do setor (método do 12b, distância às células de 10 m).
#
# Grupo "com mineração" (decisão do autor, out/2026): área minerada no território >= 1 km² OU mais de 1% da população
# a menos de 500 m de área minerada. Com "> 0%", 26 dos 32 municípios entravam (basta um setor encostado numa
# pedreira; ex.: Belo Horizonte com 0,2%) e o grupo sem mineração ficava com 6 municípios rurais (71 mil hab.).
# Brumadinho entra no grupo com mineração pela mesma regra; sua análise própria e as sensibilidades da definição
# (0,5% e 2% a 500 m; 1% a 1 km) são montadas no 13 a partir das colunas pct_pop_*.
#
# Entradas: Mapas/rasters/mapbiomas_10m_col4/mapbiomas_10m_col4_2018.tif, Mapas/shapes/setores_2022/MG_setores_CD2022.gpkg,
#           Mapas/shapes/mapa_base_reprojetado/mapa_base_reprojetado.shp
# Saídas:   Bases/mineracao_pop_distancia_10m.rds, Resultados/mineracao_pop_distancia_10m.csv

library(here)
source(here("Script", "00_parametros.R"))
library(sf)
library(terra)
terraOptions(progress = 0)

ano <- 2018
crs_utm <- 31983
distancias_m <- c(500, 1000, 1500, 2000)
limiar_area_km2 <- 1
limiar_pct_pop <- 1   # % da população a < 500 m

r <- rast(here("Mapas", "rasters", "mapbiomas_10m_col4", sprintf("mapbiomas_10m_col4_%d.tif", ano)))

# ---- Municípios e setores ------------------------------------------------------------------------------------
municipios <- st_read(here("Mapas", "shapes", "mapa_base_reprojetado", "mapa_base_reprojetado.shp"), quiet = TRUE) %>%
  filter(NM_MUN %in% ordem_vizinhanca$name_muni) %>% select(NM_MUN)
stopifnot(nrow(municipios) == 33)
setores <- st_read(here("Mapas", "shapes", "setores_2022", "MG_setores_CD2022.gpkg"), quiet = TRUE) %>%
  filter(NM_MUN %in% ordem_vizinhanca$name_muni) %>%
  transmute(CD_SETOR, NM_MUN, pop = as.numeric(v0001)) %>%
  mutate(id = row_number())
stopifnot(n_distinct(setores$NM_MUN) == 33, !anyNA(setores$pop))

# Recorte: área dos 33 municípios + 2,5 km (basta para minas a até 2 km de qualquer setor)
area_recorte <- st_union(st_transform(municipios, crs_utm)) %>% st_buffer(2500) %>% st_transform(crs(r))
r <- crop(r, vect(area_recorte), snap = "out")
cat("Raster recortado:", nrow(r), "x", ncol(r), "células\n")

# ---- Área minerada no território de cada município -------------------------------------------------------------
area_celula <- cellSize(r, unit = "km")
area_territorio <- terra::extract(ifel(r == 30, area_celula, 0), vect(st_transform(municipios, crs(r))),
                                  fun = sum, na.rm = TRUE)
municipios$area_minerada_km2 <- area_territorio[, 2]

# ---- Buffers de distância em torno das áreas mineradas (contorno a 10 m) ------------------------------------
# O contorno em "escadinha" dos pixels tem milhões de vértices: o polígono é separado em partes e simplificado com
# tolerância de 5 m (meio pixel); cada parte recebe o buffer separadamente, sem união (sobreposições não importam
# na rasterização nem no teste de ponto).
minas <- as.polygons(ifel(r == 30, 1, NA), dissolve = TRUE) %>% st_as_sf() %>% st_transform(crs_utm) %>%
  st_cast("POLYGON") %>% st_simplify(dTolerance = 5) %>% filter(!st_is_empty(geometry))
cat("Polígonos de mineração:", nrow(minas), "partes; área total:", round(sum(st_area(minas)) / 1e6, 1), "km²\n")
buffers <- lapply(distancias_m, function(d) st_buffer(st_geometry(minas), d, nQuadSegs = 8) %>% st_transform(crs(r)))
names(buffers) <- paste0("d", distancias_m)
cat("Buffers prontos\n")

# ---- Camadas no grid de 10 m: setor, área urbanizada e dentro de cada buffer ---------------------------------
zona <- rasterize(vect(st_transform(setores, crs(r))), r, field = "id")
urbano <- r == 24
dentro <- rast(lapply(buffers, function(b) !is.na(rasterize(vect(b), r))))
names(dentro) <- names(buffers)
camadas <- c(urbano, dentro, urbano * dentro, rep(1, 1) + 0 * urbano)
names(camadas) <- c("n_urb", paste0("n_", names(buffers)), paste0("n_urb_", names(buffers)), "n_tot")
cat("Somando por setor (zonal)...\n")
z <- zonal(camadas, zona, fun = "sum", na.rm = TRUE)
names(z)[1] <- "id"

# ---- Fração da população de cada setor dentro de cada distância ----------------------------------------------
frac <- setores %>% st_drop_geometry() %>% left_join(z, by = "id")
setores_sem_celula <- sum(is.na(frac$n_tot))
for (d in names(buffers)) {
  frac[[paste0("frac_", d)]] <- ifelse(frac$n_urb > 0, frac[[paste0("n_urb_", d)]] / frac$n_urb,
                                       frac[[paste0("n_", d)]] / frac$n_tot)
}

# Versão por ponto representativo do setor (para comparação com o 12b)
pontos <- st_point_on_surface(st_geometry(st_transform(setores, crs_utm))) %>% st_transform(crs(r))
no_buffer <- sapply(buffers, function(b) lengths(st_intersects(pontos, b)) > 0)

pct <- frac %>%
  bind_cols(as_tibble(no_buffer, .name_repair = ~ paste0("ponto_", .x))) %>%
  group_by(NM_MUN) %>%
  summarise(
    setores = n(),
    setores_sem_celula = sum(is.na(n_tot)),
    pct_urbano_setores = 100 * mean(coalesce(n_urb, 0) > 0),
    across(starts_with("frac_"), ~ 100 * sum(pop * coalesce(.x, 0)) / sum(pop), .names = "pct_pop_{sub('frac_d', '', .col)}m"),
    across(starts_with("ponto_"), ~ 100 * sum(pop * .x) / sum(pop), .names = "pct_ponto_{sub('ponto_d', '', .col)}m"),
    pop = sum(pop),
    .groups = "drop")

resultado <- st_drop_geometry(municipios) %>%
  left_join(pct, by = "NM_MUN") %>%
  left_join(ordem_vizinhanca, by = c("NM_MUN" = "name_muni")) %>%
  mutate(grupo_mineracao = case_when(
           area_minerada_km2 >= limiar_area_km2 | pct_pop_500m > limiar_pct_pop ~ "Com mineração",
           TRUE ~ "Sem mineração"),
         criterio = case_when(
           area_minerada_km2 >= limiar_area_km2 & pct_pop_500m > limiar_pct_pop ~ "área e população a < 500 m",
           area_minerada_km2 >= limiar_area_km2 ~ "só área >= 1 km²",
           pct_pop_500m > limiar_pct_pop ~ "só população a < 500 m",
           TRUE ~ "nenhum"),
         ano_mineracao = ano) %>%
  relocate(NM_MUN, ordem_vizinhança, grupo_mineracao, criterio) %>%
  arrange(grupo_mineracao, desc(pct_pop_500m))
stopifnot(nrow(resultado) == 33, !anyNA(resultado$pct_pop_500m))

saveRDS(resultado, here("Bases", "mineracao_pop_distancia_10m.rds"))
write_csv2(resultado, here("Resultados", "mineracao_pop_distancia_10m.csv"))

cat("\nSetores sem nenhuma célula do grid (muito pequenos):", setores_sem_celula, "\n")
print(as_tibble(resultado) %>% mutate(across(where(is.double), ~ round(.x, 2))) %>%
        select(NM_MUN, grupo_mineracao, criterio, area_minerada_km2, starts_with("pct_pop_"), pct_ponto_500m, pct_ponto_2000m),
      n = Inf, width = Inf)
cat("\nMunicípios por grupo:\n"); print(table(resultado$grupo_mineracao))
