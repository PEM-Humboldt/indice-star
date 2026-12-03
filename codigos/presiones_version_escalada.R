# ==============================================================================
# TÍTULO: Evaluación Espacial del Índice STAR, Amenaza Dominante y 
#         Escalamiento Normalizado (0 a 1) por Teselas y Especies
# DESCRIPCIÓN: Este script ejecuta un flujo integrado de evaluación de amenazas:
#              - FASE A (Espacial / Teselas): Calcula el puntaje STAR total y 
#                desglosado por 4 presiones antrópicas normalizadas, identifica la 
#                amenaza dominante antes de reescalar, aplica doble escalamiento 
#                (0 a 1 independiente y relativo global) y exporta Shapefile + PNG.
#              - FASE B (Tabular / Especies): Extrae la presión promedio dentro 
#                del Área de Hábitat (AOH) de cada especie, la escala de 0 a 1 
#                y exporta tablas absolutas y porcentuales en CSV.
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. CARGA E INSTALACIÓN DE LIBRERÍAS
# ------------------------------------------------------------------------------
library(terra)    # Procesamiento de datos espaciales ráster y vectoriales
library(sf)       # Lectura, transformación y escritura de capas vectoriales (.shp)
library(dplyr)    # Manipulación, agrupación y resumen de tablas de datos
library(readr)    # Lectura rápida y eficiente de archivos planos (CSV)
library(ggplot2)  # Creación de cartografía temática de alta resolución

# Verificar si 'exactextractr' está instalado; si no, instalarlo y cargarlo
# (Permite extracciones zonales rápidas ponderadas por fracción de celda)
if (!require(exactextractr)) {
  install.packages("exactextractr")
  library(exactextractr)
}

# ==============================================================================
# 1. CONFIGURACIÓN DE RUTAS DE ENTRADA Y SALIDA
# ==============================================================================

# Rutas de insumos base
dir_aoh      <- "ruta/a/carpeta/AOH_Generados"
csv_file     <- "ruta/a/archivo/especies_metadata.csv"
teselas_file <- "ruta/a/archivo/grilla_teselas.shp"
dir_pressure <- "ruta/a/carpeta/Capas_Presiones"

# Carpetas de salida independientes para resultados espaciales y tabulares
output_dir    <- "ruta/a/carpeta/salida/Resultados_STAR_Teselas"
output_dir_sp <- "ruta/a/carpeta/salida/Resultados_Especies_Presiones"

# Crear directorios de salida si aún no existen
if (!dir.exists(output_dir))    dir.create(output_dir, recursive = TRUE)
if (!dir.exists(output_dir_sp)) dir.create(output_dir_sp, recursive = TRUE)

# ==============================================================================
# 2. CARGA DE METADATA Y ASIGNACIÓN DE PESOS UICN
# ==============================================================================

# Leer tabla maestra de especies delimitada por punto y coma
meta <- read_delim(csv_file, delim = ";", show_col_types = FALSE)

# Definir tabla de conversión de categorías UICN a pesos numéricos STAR
iucn_weights <- c(
  "LC" = 0,    # Preocupación Menor (no aporta al índice STAR)
  "NT" = 100,  # Casi Amenazada
  "VU" = 200,  # Vulnerable
  "EN" = 300,  # En Peligro
  "CR" = 400   # En Peligro Crítico
)

# Asignar peso numérico y estandarizar nombres científicos para cruces exactos
meta$weight        <- iucn_weights[meta$iucn_status]
meta$Species_clean <- trimws(tolower(meta$Species))

# ==============================================================================
# 3. LISTADO DE RÁSTERS AOH Y DEFINICIÓN DE PLANTILLA ESPACIAL
# ==============================================================================

# Obtener rutas completas de los mapas binarios de Área de Hábitat (_AOH.tif)
aoh_files <- list.files(dir_aoh, pattern = "_AOH\\.tif$", full.names = TRUE)

if (length(aoh_files) == 0) {
  stop("No se encontraron rásters AOH en la carpeta especificada.")
}

# Usar el primer ráster como plantilla de referencia para Sistemas de Coordenadas (CRS)
ref_raster <- rast(aoh_files[1])

# ==============================================================================
# 4. CARGA Y REPROYECCIÓN DE TESELAS
# ==============================================================================

# Cargar shapefile de polígonos (teselas) y alinear su CRS con el ráster base
teselas    <- st_read(teselas_file, quiet = TRUE)
teselas    <- st_transform(teselas, crs(ref_raster))
teselas$ID <- 1:nrow(teselas)

# Convertir a SpatVector (terra) para comprobaciones rápidas de solape geográfico
teselas_vect <- vect(teselas)

# ==============================================================================
# 5. CARGA, REPROYECCIÓN Y NORMALIZACIÓN (0 A 1) DE CAPAS DE PRESIÓN
# ==============================================================================

pressure_files <- list.files(dir_pressure, pattern = "\\.tif$", full.names = TRUE)

if (length(pressure_files) == 0) {
  stop("No se encontraron capas de presión en la carpeta especificada.")
}

# Cargar cada capa de presión y reproyectarla al CRS de referencia si difiere
pressure_rasters <- list()
for (f in pressure_files) {
  nombre <- make.names(tools::file_path_sans_ext(basename(f)))
  r <- rast(f)
  if (!same.crs(r, ref_raster)) {
    r <- project(r, ref_raster)
  }
  pressure_rasters[[nombre]] <- r
}

#' Escala los valores de un ráster al rango [0, 1] mediante normalización Min-Max
#'
#' @param r Objeto SpatRaster con valores continuos de presión.
#' @return Objeto SpatRaster escalado entre 0 (mínimo) y 1 (máximo).
normalize_raster <- function(r) {
  vals <- values(r, na.rm = TRUE)
  vals <- vals[is.finite(vals)]
  
  # Evitar división por cero si el ráster está vacío o tiene valor constante
  if (length(vals) == 0) return(r * 0)
  rmin <- min(vals)
  rmax <- max(vals)
  if (rmax == rmin) return(r * 0)
  
  return((r - rmin) / (rmax - rmin))
}

# Aplicar normalización 0-1 a todas las capas de amenazas
pressure_norm <- lapply(pressure_rasters, normalize_raster)

# ==============================================================================
# FASE A: CÁLCULO DEL ÍNDICE STAR, AMENAZA DOMINANTE Y ESCALAMIENTO POR TESELA
# ==============================================================================

# ------------------------------------------------------------------------------
# 6. INICIALIZACIÓN DE CAMPOS ACUMULADORES EN TESELAS
# ------------------------------------------------------------------------------
teselas$STAR_TOTAL <- 0  # Puntaje STAR total acumulado por tesela
teselas$STAR_FRAG  <- 0  # STAR ponderado por fragmentación
teselas$STAR_LU    <- 0  # STAR ponderado por cambio de uso del suelo
teselas$STAR_POP   <- 0  # STAR ponderado por densidad poblacional
teselas$STAR_VIAS  <- 0  # STAR ponderado por infraestructura vial

# ------------------------------------------------------------------------------
# 7. BUCLE DE PROCESAMIENTO ESPACIAL POR ESPECIE
# ------------------------------------------------------------------------------

cat("\n============================================================\n")
cat("FASE A: PROCESANDO ESPECIES Y CALCULANDO STAR POR TESELA\n")
cat("============================================================\n")

for (i in seq_along(aoh_files)) {
  
  aoh_path       <- aoh_files[i]
  nombre_archivo <- basename(aoh_path)
  
  # Extraer binomio científico (ej. "Panthera_onca") mediante expresión regular
  coincidencia <- regmatches(nombre_archivo, regexpr("[A-Z][a-z]+_[a-z]+", nombre_archivo))
  if (length(coincidencia) == 0) next
  
  spname_espacio <- gsub("_", " ", coincidencia)
  spname_snake   <- coincidencia
  
  # Buscar coincidencia de la especie en la tabla maestra de metadata
  row_meta <- meta %>% 
    filter(
      Species_clean == trimws(tolower(spname_espacio)) |
        tolower(trimws(Species_2)) == tolower(spname_snake) |
        grepl(tolower(spname_snake), tolower(species_file), fixed = TRUE)
    )
  
  if (nrow(row_meta) == 0) {
    cat(sprintf("[%d/%d] Especie: '%s' (de %s) -> Sin metadata en CSV\n", 
                i, length(aoh_files), spname_espacio, nombre_archivo))
    next
  }
  
  peso <- row_meta$weight[1]
  cat(sprintf("[%d/%d] Especie encontrada: %s (%s, Peso: %d)\n", 
              i, length(aoh_files), row_meta$Species[1], row_meta$iucn_status[1], peso))
  
  # Cargar ráster AOH y enmascarar ausencias (conservar únicamente píxeles == 1)
  r <- rast(aoh_path)
  r[r != 1] <- NA
  
  # Contar celdas totales de hábitat global disponible para la especie
  global_cells <- global(!is.na(r), "sum", na.rm = TRUE)[1, 1]
  if (is.na(global_cells) || global_cells == 0) {
    cat("  -> Sin presencia global (celdas vacías)\n")
    next
  }
  
  # Filtro rápido de solape espacial antes de ejecutar extracción zonal
  if (!is.related(r, teselas_vect, "intersects")) {
    cat("  -> Sin solape geográfico con el área de teselas\n")
    next
  }
  
  # Extraer suma de fracciones de celdas de hábitat dentro de cada polígono
  cov_list <- tryCatch({
    exact_extract(r, teselas, fun = "sum", progress = FALSE)
  }, error = function(e) NULL)
  
  if (is.null(cov_list)) next
  cov_list[is.na(cov_list)] <- 0
  
  if (sum(cov_list) == 0) {
    cat("  -> Sin presencia dentro de las teselas de estudio\n")
    next
  }
  
  # Calcular proporción de hábitat por tesela (START) y puntaje STAR ponderado
  start_vec <- cov_list / global_cells
  star_vec  <- start_vec * peso
  
  # Acumular al puntaje STAR global de cada tesela
  teselas$STAR_TOTAL <- teselas$STAR_TOTAL + star_vec
  
  # Ponderar el STAR de la especie según la intensidad de cada amenaza antrópica
  for (p in names(pressure_norm)) {
    rp <- pressure_norm[[p]]
    
    # Re-alinear resolución/extensión dinámicamente si difieren entre AOH y presión
    if (!same.crs(rp, r) || !compareGeom(rp, r, stopOnError = FALSE)) {
      rp <- resample(rp, r, method = "bilinear")
    }
    
    # Calcular intensidad media de presión ponderada solo en celdas ocupadas por la especie
    p_mean <- tryCatch({
      exact_extract(rp, teselas, fun = "mean", weights = r, progress = FALSE)
    }, error = function(e) NULL)
    
    if (is.null(p_mean)) next
    p_mean[is.na(p_mean)] <- 0
    
    # Acumular contribución específica en la columna correspondiente
    star_p_vec <- star_vec * p_mean
    
    if      (p == "frag2022") teselas$STAR_FRAG <- teselas$STAR_FRAG + star_p_vec
    else if (p == "LU12022")  teselas$STAR_LU   <- teselas$STAR_LU   + star_p_vec
    else if (p == "Pop2022")  teselas$STAR_POP  <- teselas$STAR_POP  + star_p_vec
    else if (p == "Vias2022") teselas$STAR_VIAS <- teselas$STAR_VIAS + star_p_vec
  }
}

# ------------------------------------------------------------------------------
# 8. DETERMINACIÓN DE AMENAZA DOMINANTE Y DOBLE ESCALAMIENTO (0 A 1)
# ------------------------------------------------------------------------------

cat("\nCalculando amenaza dominante y escalando resultados de 0 a 1...\n")

# Paso 8A: Identificar amenaza dominante sobre valores reales (antes de normalizar columnas)
teselas <- teselas %>%
  rowwise() %>%
  mutate(
    Suma_Amenazas = sum(c(STAR_FRAG, STAR_LU, STAR_POP, STAR_VIAS), na.rm = TRUE),
    Amenaza_Dominante = if_else(
      Suma_Amenazas == 0,
      "Sin Amenaza / Presencia",
      c("Fragmentacion", "Uso_Suelo", "Poblacion", "Vias")[
        which.max(c(STAR_FRAG, STAR_LU, STAR_POP, STAR_VIAS))
      ]
    )
  ) %>%
  ungroup()

#' Escala un vector numérico al rango [0, 1] mediante transformación Min-Max
#'
#' @param x Vector numérico.
#' @return Vector escalado entre 0 y 1 (devuelve ceros si el vector es constante).
escalar_01 <- function(x) {
  rmin <- min(x, na.rm = TRUE)
  rmax <- max(x, na.rm = TRUE)
  if (!is.finite(rmin) || !is.finite(rmax) || rmax == rmin) {
    return(rep(0, length(x)))
  }
  return((x - rmin) / (rmax - rmin))
}

# Paso 8B: Obtener máximo global conjunto de las 4 amenazas para escalamiento relativo
max_global_amenazas <- max(
  c(teselas$STAR_FRAG, teselas$STAR_LU, teselas$STAR_POP, teselas$STAR_VIAS),
  na.rm = TRUE
)
if (!is.finite(max_global_amenazas) || max_global_amenazas == 0) max_global_amenazas <- 1

# Paso 8C: Agregar métricas normalizadas (nombres <= 10 caracteres para compatibilidad .shp)
teselas <- teselas %>%
  mutate(
    # 1. Escalamiento independiente (0 a 1 dentro de cada variable por separado)
    STAR_TOT_N = escalar_01(STAR_TOTAL),
    FRG_NORM   = escalar_01(STAR_FRAG),
    LU_NORM    = escalar_01(STAR_LU),
    POP_NORM   = escalar_01(STAR_POP),
    VIAS_NORM  = escalar_01(STAR_VIAS),
    
    # 2. Escalamiento relativo global (0 a 1 conservando la magnitud real entre amenazas)
    FRG_REL    = STAR_FRAG / max_global_amenazas,
    LU_REL     = STAR_LU   / max_global_amenazas,
    POP_REL    = STAR_POP  / max_global_amenazas,
    VIAS_REL   = STAR_VIAS / max_global_amenazas
  )

# ------------------------------------------------------------------------------
# 9. MAPA TEMÁTICO Y EXPORTACIÓN DEL SHAPEFILE DE TESELAS
# ------------------------------------------------------------------------------

colores_amenazas <- c(
  "Fragmentacion"           = "#d73027",
  "Uso_Suelo"               = "#fc8d59",
  "Poblacion"               = "#4575b4",
  "Vias"                    = "#1a9850",
  "Sin Amenaza / Presencia" = "#cccccc"
)

mapa <- ggplot(teselas) +
  geom_sf(aes(fill = Amenaza_Dominante), color = "white", linewidth = 0.05) +
  scale_fill_manual(values = colores_amenazas) +
  theme_minimal() +
  labs(
    title = "Amenaza Dominante por Tesela (STAR)",
    fill  = "Categoría"
  )

# Exportar capa espacial enriquecida y mapa en alta resolución (300 DPI)
st_write(
  teselas,
  file.path(output_dir, "STAR_Teselas_Amenaza_Dominante.shp"),
  delete_layer = TRUE
)

ggsave(
  file.path(output_dir, "Mapa_Amenaza_Dominante.png"),
  mapa,
  width = 10, height = 8, dpi = 300
)

cat("\n¡Fase A finalizada! Resultados espaciales en:", output_dir, "\n")

# Diagnóstico estadístico en consola
print(mapa)
summary(teselas$POP_NORM)
summary(teselas$FRG_NORM)
summary(teselas$LU_NORM)
summary(teselas$VIAS_NORM)

table(teselas$Amenaza_Dominante)
round(100 * prop.table(table(teselas$Amenaza_Dominante)), 2)

# ==============================================================================
# FASE B: PERFIL DE PRESIONES PROMEDIO Y RELATIVAS POR ESPECIE
# ==============================================================================

cat("\n============================================================\n")
cat("FASE B: CALCULANDO PERFIL DE PRESIONES POR ESPECIE\n")
cat("============================================================\n")

# ------------------------------------------------------------------------------
# 10. EXTRACCIÓN DE PRESIONES EN EL AOH DE CADA ESPECIE Y ESCALAMIENTO (0 A 1)
# ------------------------------------------------------------------------------

lista_resultados <- list()

for (i in seq_along(aoh_files)) {
  
  aoh_path       <- aoh_files[i]
  nombre_archivo <- basename(aoh_path)
  
  # Extraer binomio científico
  coincidencia <- regmatches(nombre_archivo, regexpr("[A-Z][a-z]+_[a-z]+", nombre_archivo))
  if (length(coincidencia) == 0) next
  
  spname_espacio <- gsub("_", " ", coincidencia)
  spname_snake   <- coincidencia
  
  # Consultar categoría UICN en metadata (etiqueta por defecto si no figura)
  row_meta <- meta %>% 
    filter(
      tolower(trimws(Species)) == tolower(spname_espacio) |
        tolower(trimws(Species_2)) == tolower(spname_snake)
    )
  
  cat_iucn <- if (nrow(row_meta) > 0) as.character(row_meta$iucn_status[1]) else "NE/Sin Meta"
  
  # Cargar ráster AOH y aislar celdas de presencia (valor == 1)
  r <- rast(aoh_path)
  r[r != 1] <- NA
  
  if (global(!is.na(r), "sum", na.rm = TRUE)[1, 1] == 0) next
  
  # Inicializar registro tabular de la especie
  res_row <- data.frame(
    ESPECIE   = spname_espacio,
    CATEGORIA = cat_iucn,
    stringsAsFactors = FALSE
  )
  
  # Extraer valor medio normalizado (0-1) de cada presión sobre el hábitat de la especie
  for (p in names(pressure_norm)) {
    rp <- pressure_norm[[p]]
    
    if (!compareGeom(rp, r, stopOnError = FALSE)) {
      rp <- resample(rp, r, method = "bilinear")
    }
    
    # Extraer píxeles de presión coincidentes con celdas ocupadas por la especie
    vals_p <- values(rp)[!is.na(values(r))]
    vals_p <- vals_p[!is.na(vals_p) & is.finite(vals_p)]
    
    val_mean <- if (length(vals_p) > 0) round(mean(vals_p), 4) else 0
    
    # Mapear códigos técnicos a nombres legibles de columna
    col_name <- case_when(
      p == "frag2022" ~ "FRAGMENTACION",
      p == "LU12022"  ~ "USO_DEL_SUELO",
      p == "Pop2022"  ~ "POBLACION",
      p == "Vias2022" ~ "VIAS",
      TRUE ~ p
    )
    
    res_row[[col_name]] <- val_mean
  }
  
  lista_resultados[[length(lista_resultados) + 1]] <- res_row
}

# Consolidar registros en una tabla única y eliminar posibles duplicados por especie
tabla_especies <- bind_rows(lista_resultados) %>% 
  distinct(ESPECIE, .keep_all = TRUE)

# Escalar de 0 a 1 los promedios de presión comparando entre todas las especies
tabla_especies <- tabla_especies %>%
  mutate(
    FRAG_NORM = round(escalar_01(FRAGMENTACION), 4),
    LU_NORM   = round(escalar_01(USO_DEL_SUELO), 4),
    POP_NORM  = round(escalar_01(POBLACION), 4),
    VIAS_NORM = round(escalar_01(VIAS), 4)
  )

print(head(tabla_especies, 10))

# Exportar tabla completa (valores medios originales y escalados 0-1)
write.csv(
  tabla_especies, 
  file.path(output_dir_sp, "Tabla_Especies_Presiones_Completa.csv"), 
  row.names = FALSE
)

cat("\n¡Tabla completa generada con éxito en!:", file.path(output_dir_sp, "Tabla_Especies_Presiones_Completa.csv"), "\n")

# ------------------------------------------------------------------------------
# 11. CÁLCULO DE CONTRIBUCIÓN PORCENTUAL RELATIVA POR ESPECIE
# ------------------------------------------------------------------------------

# Convertir los valores medios en porcentajes relativos que suman 100% por especie
tabla_porcentajes <- tabla_especies %>%
  rowwise() %>%
  mutate(
    Suma_Total = sum(c(FRAGMENTACION, USO_DEL_SUELO, POBLACION, VIAS), na.rm = TRUE),
    
    # Evitar división por cero si una especie registra 0 en las cuatro amenazas
    Pct_Fragmentacion = ifelse(Suma_Total > 0, round((FRAGMENTACION / Suma_Total) * 100, 1), 0),
    Pct_Uso_Suelo     = ifelse(Suma_Total > 0, round((USO_DEL_SUELO / Suma_Total) * 100, 1), 0),
    Pct_Poblacion     = ifelse(Suma_Total > 0, round((POBLACION     / Suma_Total) * 100, 1), 0),
    Pct_Vias          = ifelse(Suma_Total > 0, round((VIAS          / Suma_Total) * 100, 1), 0)
  ) %>%
  ungroup() %>%
  select(ESPECIE, CATEGORIA, Pct_Fragmentacion, Pct_Uso_Suelo, Pct_Poblacion, Pct_Vias)

print(head(tabla_porcentajes))

# Exportar tabla porcentual en la carpeta de resultados de especies
write.csv(
  tabla_porcentajes, 
  file.path(output_dir_sp, "Tabla_Especies_Presiones_Porcentaje.csv"), 
  row.names = FALSE
)
