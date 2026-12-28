# Respiratory hospitalizations and deaths after the 2019 Brumadinho dam collapse: analysis code and data

Code, aggregated data and results for the article *"Immediate and Sustained Changes in Respiratory Hospitalizations and Deaths after the 2019 Mining Dam Collapse in Brumadinho, Brazil: An Ecological Interrupted Time-Series Study"* (Menezes GAP, Simões TC; submitted to *Environmental Health Perspectives*).

Ecological study of respiratory hospitalizations (SIH/SUS) and deaths (SIM) in 33 municipalities of Minas Gerais, Brazil, 2013–2024, with generalized additive models (GAM) and interrupted time-series (ITS) negative binomial mixed models (glmmTMB).

- Article DOI: [TO BE COMPLETED AFTER PUBLICATION]
- Archived version of this repository (Zenodo): https://doi.org/10.5281/zenodo.25727708

## Folder structure

| Folder | Content |
|---|---|
| `Script/` | R scripts, numbered in execution order |
| `Bases/` | Aggregated intermediate datasets (`.rds`) used by the scripts |
| `Resultados/` | Result tables (`.csv`, `;` separator, `,` decimal) behind every number, table and figure of the article and the Supporting Information |
| `Figuras/` | Final figures of the article (PNG) |

The scripts locate files with the `here` package (the `.here` file marks the project root). Run them from the repository root; do not use `setwd()`.

## Data sources

All source data are public and de-identified.

- Hospitalizations: Hospital Information System of the Brazilian Unified Health System (SIH/SUS), via DATASUS (https://datasus.saude.gov.br), downloaded with the `microdatasus` R package.
- Deaths: Mortality Information System (SIM-DO), via DATASUS, `microdatasus`.
- Population: municipal projections by sex and age (PPGDem-UFRN), `brpop` R package (`source = "ufrn"`).
- Mining areas: MapBiomas, 10-m land cover (Collection 4, 2018) (https://brasil.mapbiomas.org). Rasters are not included because of their size.
- Municipal boundaries and census tracts (2022): IBGE (https://www.ibge.gov.br).

## What is included

Raw DATASUS microdata and MapBiomas rasters are **not** included (size; they are public and downloadable). The repository ships the aggregated datasets produced from them, so that everything from step 04 onward runs without downloading anything:

| File in `Bases/` | Content |
|---|---|
| `ordem_vizinhanca.rds` | Neighborhood order (0, 1, 2) of each municipality in relation to Brumadinho |
| `pop_ufrn_mg_faixa.rds` | Population by municipality, year and 5-year age group (UFRN projections) |
| `sih_resp_mg_mensal_faixa.rds` | Respiratory hospitalizations by municipality, month and age group (state of Minas Gerais) |
| `sim_resp_mg_mensal_faixa.rds` | Respiratory deaths by municipality, month and age group (state of Minas Gerais) |
| `serie_internacoes.rds`, `serie_obitos.rds` | Monthly series for the 33 study municipalities, with standardized rates and expected counts |
| `mineracao_pop_distancia_10m.rds` | Mining indicators per municipality (mined area, population within 500 m) |
| `estimativas_ibge.csv` | IBGE population estimates used in step 04 |
| `contorno_mg.rds` | State outline (map in Figure 1) |
| `sih_mg_complemento_2025.rds` | Hospitalizations processed in January–June 2025 (late billing of 2024 admissions) |
| `sti_glmmtmb_modelos.rds` | Fitted glmmTMB models M1–M6 (so figures can be redrawn without refitting) |

## Order of execution

Run from the repository root with `Rscript Script/<file>`.

```
01_populacao_ufrn.R         # population projections -> Bases/pop_ufrn_mg_faixa.rds        (needs brpop)
02a_sih_complemento_2025.R  # SIH Jan–Jun/2025 from DATASUS                                (needs internet)
02_sih_agregar.R            # SIH -> monthly counts by age group                           (needs the raw SIH extract, see below)
03_sim_agregar.R            # SIM -> monthly counts by age group                           (needs internet)
04_series_padronizadas.R    # standardized rates and expected counts -> serie_*.rds
06_modelos_gam.R            # GAM
12d_mineracao_distancia_10m.R   # mining indicators (needs MapBiomas rasters and IBGE tracts)
13_grupos_mineracao.R       # GAM by mining group
17_gam_area_total.R         # GAM for the whole area (Figure 2)
18_tabela1_periodos.R       # Table 1
21_sti_glmmtmb.R            # main ITS models (glmmTMB, M1–M6) -> Resultados/sti_glmmtmb_*
21b_sti_glmmtmb_figuras.R   # ITS figures
21c_sti_glmmtmb_testes.R    # interaction tests between groups and sensitivity of M6
16_figuras_artigo.R         # final figures (Figure 1 needs rasters and shapefiles)
```

Steps 01–03 and 12d regenerate files that are already provided. Step 02 reads `Bases/sih_mg_2013_2024.rds`, a SIH extract for Minas Gerais (139 MB, not included); it can be recreated with `microdatasus::fetch_datasus()` for SIH-RD, Minas Gerais, 2013–2024.

Step 18 was checked to reproduce `Resultados/tabela1_periodos.csv` exactly from the files provided.

## Model summary

ITS main model (M6; `21_sti_glmmtmb.R`): negative binomial (`nbinom2`; Poisson for deaths in some mining-group models), offset log(expected counts), linear trend, level change and slope change at January 2019, level change (no trend) at March 2020, two annual harmonics, municipal random intercept and AR(1) within municipality. Brumadinho alone uses M5 (no municipal intercept). The full specification is in the Supporting Information of the article.

## Software

R 4.6.1; glmmTMB 1.1.15.2, DHARMa 0.5.1, mgcv 1.9.4, microdatasus 2.5.0, brpop 0.6.3, tidyverse 2.0.0, here, lubridate. Other packages are loaded at the top of each script. Tested on Windows 11.

## Licenses

Code: MIT (`LICENSE`). Data, results and figures: CC BY 4.0. The underlying DATASUS, IBGE, UFRN and MapBiomas data keep the terms of their original providers.

## Citation

See `CITATION.cff`.

## Contact

Gabriel Acácio Pena de Menezes — [CORRESPONDING AUTHOR E-MAIL TO BE COMPLETED]
