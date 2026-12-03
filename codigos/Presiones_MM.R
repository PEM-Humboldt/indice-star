# ==============================================================================
# TÍTULO: Evaluación Espacial del Índice STAR y Perfil de Amenazas por Especie
# DESCRIPCIÓN: Este script ejecuta dos flujos complementarios en el Núcleo 
#              Magdalena Medio:
#              - FASE A (Espacial / Teselas): Calcula la contribución al índice 
#                STAR (Species Threat Abatement and Restoration) por polígono, 
#                desglosada por 4 presiones antrópicas normalizadas, determina la 
#                amenaza dominante por tesela y exporta un Shapefile y un mapa.
#              - FASE B (Tabular / Especies): Calcula la presión promedio y su 
#                distribución porcentual dentro del Área de Hábitat (AOH) de 
#                cada especie evaluada.
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. CARGA E INSTALACIÓN DE LIBRERÍAS
# ------------------------------------------------------------------------------
library(terra)    # Manipulación y análisis de datos espaciales ráster y vectoriales
library(sf)       # Lectura, transformación y escritura de capas vectoriales (Shapefiles)
library(dplyr)    # Transformación, filtrado y resumen de tablas de datos
library(readr)    # Lectura rápida y segura de archivos planos (CSV)
library(ggplot2)  # Generación de cartografía temática de alta calidad

# Instalar y cargar 'exactextractr' si no está disponible en el entorno
# (Este paquete realiza extracciones zonales ponderadas por fracción de píxel)
if (!require(exactextractr)) {
  install.packages("exactextractr")
  library(exactextractr)
}

# ------------------------------------------------------------------------------
# 1. CONFIGURACIÓN DE RUTAS Y DIRECTORIOS DE SALIDA
# ------------------------------------------------------------------------------

# Rutas de entrada
dir_aoh      <- "C:/Users/walter.garcia/Documents/STAR/AOH_Generados_MM"
csv_file     <- "C:/Users/walter.garcia/Documents/STAR/especies_mm2.csv"
teselas_file <- "C:/Users/walter.garcia/Downloads/Teselas_Paisajes Focales Núcleos-20260409T192519Z-3-001/Teselas_Paisajes Focales Núcleos/Teselas_Nucleo_Magdalena_Medio/NMM_PF_Buffer_10km.shp"
dir_pressure <- "C:/Users/walter.garcia/Documents/STAR/Presiones"

# Rutas de salida independientes para resultados espaciales y tabulares
output_dir_teselas  <- "C:/Users/walter.garcia/Documents/STAR/Resultados_STAR_Teselas_MM"
output_dir_especies <- "C:/Users/walter.garcia/Documents/STAR/Resultados_MM_presiones"

# Crear directorios de salida si no existen
if (!dir.exists(output_dir_teselas))  dir.create(output_dir_teselas, recursive = TRUE)
if (!dir.exists(output_dir_especies)) dir.create(output_dir_especies, recursive = TRUE)

# ------------------------------------------------------------------------------
# 2. CARGA DE METADATOS Y ASIGNACIÓN DE PESOS UICN (METODOLOGÍA STAR)
# ------------------------------------------------------------------------------

# Leer tabla maestra de especies delimitada por punto y coma
meta <- read_delim(csv_file, delim = ";", show_col_types = FALSE)

# Definir ponderación estándar de la métrica STAR según categoría de riesgo UICN
iucn_weights <- c(
  "LC" = 0,    # Preocupación Menor (no aporta al puntaje STAR)
  "NT" = 100,  # Casi Amenazada
  "VU" = 200,  # Vulnerable
  "EN" = 300,  # En Peligro
  "CR" = 400   # En Peligro Crítico
)

# Asignar peso numérico y estandarizar el nombre científico para cruces exactos
meta$weight        <- iucn_weights[meta$iucn_status]
meta$Species_clean <- trimws(tolower(meta$Species))

# ------------------------------------------------------------------------------
# 3. LISTADO DE RÁSTERS AOH Y DEFINICIÓN DE PLANTILLA ESPACIAL
# ------------------------------------------------------------------------------

# Obtener rutas completas de los mapas binarios de Área de Hábitat (_AOH.tif)
aoh_files <- list.files(dir_aoh, pattern = "_AOH\\.tif$", full.names = TRUE)

if (length(aoh_files) == 0) {
  stop("No se encontraron rásters AOH en la carpeta especificada.")
}

# Usar el primer AOH como referencia de Sistema de Coordenadas (CRS)
ref_raster <- rast(aoh_files[1])

# ------------------------------------------------------------------------------
# 4. CARGA Y REPROYECCIÓN DE UNIDADES DE ANÁLISIS (TESELAS)
# ------------------------------------------------------------------------------

# Cargar capa poligonal de teselas y alinear su CRS con los rásters AOH
teselas <- st_read(teselas_file, quiet = TRUE)
teselas <- st_transform(teselas, crs(ref_raster))
teselas$ID <- 1:nrow(teselas)

# Convertir a objeto SpatVector (terra) para comprobaciones rápidas de solape espacial
teselas_vect <- vect(teselas)

# ------------------------------------------------------------------------------
# 5. CARGA, REPROYECCIÓN Y NORMALIZACIÓN (0-1) DE CAPAS DE PRESIÓN
# ------------------------------------------------------------------------------

pressure_files <- list.files(dir_pressure, pattern = "\\.tif$", full.names = TRUE)

if (length(pressure_files) == 0) {
  stop("No se encontraron capas de presión en la carpeta especificada.")
}

# Cargar cada capa de presión y asegurar que comparta el CRS de referencia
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
#' @return Objeto SpatRaster escalado entre 0 (presión mínima) y 1 (presión máxima).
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

# Aplicar normalización a todas las capas de amenazas
pressure_norm <- lapply(pressure_rasters, normalize_raster)

# ==============================================================================
# FASE A: CÁLCULO DEL ÍNDICE STAR POR TESELA Y AMENAZA DOMINANTE
# ==============================================================================

# ------------------------------------------------------------------------------
# 6. INICIALIZACIÓN DE ACUMULADORES EN LA CAPA DE TESELAS
# ------------------------------------------------------------------------------
teselas$STAR_TOTAL <- 0  # Puntaje STAR total acumulado por tesela
teselas$STAR_FRAG  <- 0  # Contribución asociada a fragmentación
teselas$STAR_LU    <- 0  # Contribución asociada a cambio de uso del suelo
teselas$STAR_POP   <- 0  # Contribución asociada a densidad poblacional
teselas$STAR_VIAS  <- 0  # Contribución asociada a infraestructura vial

# ------------------------------------------------------------------------------
# 7. BUCLE DE PROCESAMIENTO ESPACIAL POR ESPECIE
# ------------------------------------------------------------------------------

cat("\n============================================================\n")
cat("FASE A: PROCESANDO ESPECIES Y CALCULANDO STAR POR TESELA\n")
cat("============================================================\n")

for (i in seq_along(aoh_files)) {
  
  aoh_path <- aoh_files[i]
  nombre_archivo <- basename(aoh_path)
  
  # Extraer binomio científico (ej. "Panthera_onca") mediante expresión regular
  coincidencia <- regmatches(nombre_archivo, regexpr("[A-Z][a-z]+_[a-z]+", nombre_archivo))
  if (length(coincidencia) == 0) next
  
  spname_espacio <- gsub("_", " ", coincidencia)
  spname_snake   <- coincidencia
  
  # Buscar el registro de la especie en el CSV de metadatos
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
  
  # Cargar ráster AOH y enmascarar ausencias (solo conservar píxeles con valor == 1)
  r <- rast(aoh_path)
  r[r != 1] <- NA
  
  # Contar el total de celdas de hábitat disponible en toda la extensión del modelo
  global_cells <- global(!is.na(r), "sum", na.rm = TRUE)[1, 1]
  if (is.na(global_cells) || global_cells == 0) {
    cat("  -> Sin presencia global (celdas vacías)\n")
    next
  }
  
  # Filtro rápido de intersección espacial antes de ejecutar extracción zonal
  if (!is.related(r, teselas_vect, "intersects")) {
    cat("  -> Sin solape geográfico con el área de teselas\n")
    next
  }
  
  # Calcular el número de celdas (incluyendo fracciones en bordes) dentro de cada tesela
  cov_list <- tryCatch({
    exact_extract(r, teselas, fun = "sum", progress = FALSE)
  }, error = function(e) NULL)
  
  if (is.null(cov_list)) next
  cov_list[is.na(cov_list)] <- 0
  
  if (sum(cov_list) == 0) {
    cat("  -> Sin presencia dentro de las teselas de estudio\n")
    next
  }
  
  # Calcular puntaje STAR de la especie por tesela:
  # STAR_i = (Hábitat en tesela / Hábitat total) * Peso_UICN
  start_vec <- cov_list / global_cells
  star_vec  <- start_vec * peso
  
  # Acumular al puntaje STAR global de cada tesela
  teselas$STAR_TOTAL <- teselas$STAR_TOTAL + star_vec
  
  # Ponderar el STAR de la especie según la intensidad media de cada presión antrópica
  for (p in names(pressure_norm)) {
    rp <- pressure_norm[[p]]
    
    # Re-alinear resolución/extensión dinámicamente si difieren entre el AOH y la presión
    if (!same.crs(rp, r) || !compareGeom(rp, r, stopOnError = FALSE)) {
      rp <- resample(rp, r, method = "bilinear")
    }
    
    # Extraer presión promedio ponderada exclusivamente por las celdas ocupadas por la especie
    p_mean <- tryCatch({
      exact_extract(rp, teselas, fun = "mean", weights = r, progress = FALSE)
    }, error = function(e) NULL)
    
    if (is.null(p_mean)) next
    p_mean[is.na(p_mean)] <- 0
    
    # Calcular contribución específica de esta presión y acumularla en su columna
    star_p_vec <- star_vec * p_mean
    
    if      (p == "frag2022") teselas$STAR_FRAG <- teselas$STAR_FRAG + star_p_vec
    else if (p == "LU12022")  teselas$STAR_LU   <- teselas$STAR_LU   + star_p_vec
    else if (p == "Pop2022")  teselas$STAR_POP  <- teselas$STAR_POP  + star_p_vec
    else if (p == "Vias2022") teselas$STAR_VIAS <- teselas$STAR_VIAS + star_p_vec
  }
}

# ------------------------------------------------------------------------------
# 8. IDENTIFICACIÓN DE AMENAZA DOMINANTE POR TESELA
# ------------------------------------------------------------------------------

cat("\nCalculando amenaza dominante por tesela...\n")

teselas <- teselas %>%
  rowwise() %>%
  mutate(
    Suma_Amenazas = sum(c(STAR_FRAG, STAR_LU, STAR_POP, STAR_VIAS), na.rm = TRUE),
    # Identificar cuál de las 4 presiones aporta el valor más alto en cada polígono
    Amenaza_Dominante = if_else(
      Suma_Amenazas == 0,
      "Sin Amenaza / Presencia",
      c("Fragmentacion", "Uso_Suelo", "Poblacion", "Vias")[
        which.max(c(STAR_FRAG, STAR_LU, STAR_POP, STAR_VIAS))
      ]
    )
  ) %>%
  ungroup()

# ------------------------------------------------------------------------------
# 9. EXPORTACIÓN DE SHAPEFILE Y MAPA TEMÁTICO DE AMENAZA DOMINANTE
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

# Guardar capa espacial con todos los atributos STAR calculados
st_write(
  teselas,
  file.path(output_dir_teselas, "STAR_Teselas_Amenaza_Dominante.shp"),
  delete_layer = TRUE
)

# Guardar mapa en alta resolución (300 DPI)
ggsave(
  file.path(output_dir_teselas, "Mapa_Amenaza_Dominante.png"),
  mapa,
  width = 10, height = 8, dpi = 300
)

cat("\n¡Fase A finalizada! Resultados espaciales en:", output_dir_teselas, "\n")

# Diagnóstico estadístico en consola
print(mapa)
summary(teselas$STAR_POP)
max(teselas$STAR_POP, na.rm = TRUE)
sum(teselas$STAR_POP > 0, na.rm = TRUE)

summary(teselas$STAR_FRAG)
summary(teselas$STAR_LU)
summary(teselas$STAR_VIAS)

table(teselas$Amenaza_Dominante)
round(100 * prop.table(table(teselas$Amenaza_Dominante)), 2)

# ==============================================================================
# FASE B: TABLA DE PRESIONES PROMEDIO Y RELATIVAS POR ESPECIE
# ==============================================================================

cat("\n============================================================\n")
cat("FASE B: CALCULANDO PERFIL DE PRESIONES POR ESPECIE\n")
cat("============================================================\n")

# ------------------------------------------------------------------------------
# 10. EXTRACCIÓN DE PRESIONES DENTRO DEL AOH DE CADA ESPECIE
# ------------------------------------------------------------------------------

lista_resultados <- list()

for (i in seq_along(aoh_files)) {
  
  aoh_path <- aoh_files[i]
  nombre_archivo <- basename(aoh_path)
  
  # Extraer binomio científico
  coincidencia <- regmatches(nombre_archivo, regexpr("[A-Z][a-z]+_[a-z]+", nombre_archivo))
  if (length(coincidencia) == 0) next
  
  spname_espacio <- gsub("_", " ", coincidencia)
  spname_snake   <- coincidencia
  
  # Consultar categoría UICN en metadatos (asignar etiqueta por defecto si no está)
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
  
  # Calcular el valor medio normalizado (0-1) de cada presión sobre el hábitat de la especie
  for (p in names(pressure_norm)) {
    rp <- pressure_norm[[p]]
    
    if (!compareGeom(rp, r, stopOnError = FALSE)) {
      rp <- resample(rp, r, method = "bilinear")
    }
    
    # Extraer píxeles de presión que coinciden espacialmente con presencia de la especie
    vals_p <- values(rp)[!is.na(values(r))]
    vals_p <- vals_p[!is.na(vals_p) & is.finite(vals_p)]
    
    val_mean <- if (length(vals_p) > 0) round(mean(vals_p), 3) else 0
    
    # Mapear códigos técnicos de archivo a nombres descriptivos de columna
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

# Consolidar lista en un único data frame eliminando posibles duplicados por especie
tabla_especies <- bind_rows(lista_resultados) %>% 
  distinct(ESPECIE, .keep_all = TRUE)

print(head(tabla_especies, 10))

# Exportar tabla de presiones absolutas normalizadas (0 a 1)
write.csv(
  tabla_especies, 
  file.path(output_dir_especies, "Tabla_Especies_Presiones_Completa.csv"), 
  row.names = FALSE
)

# ------------------------------------------------------------------------------
# 11. CÁLCULO DE CONTRIBUCIÓN PORCENTUAL RELATIVA POR ESPECIE
# ------------------------------------------------------------------------------

# Transformar los valores absolutos en pesos relativos (%) que suman 100% por especie
tabla_porcentajes <- tabla_especies %>%
  rowwise() %>%
  mutate(
    Suma_Total = sum(c(FRAGMENTACION, USO_DEL_SUELO, POBLACION, VIAS), na.rm = TRUE),
    
    # Proteger contra división por cero si una especie tiene 0 en todas las presiones
    Pct_Fragmentacion = if_else(Suma_Total > 0, round((FRAGMENTACION / Suma_Total) * 100, 1), 0),
    Pct_Uso_Suelo     = if_else(Suma_Total > 0, round((USO_DEL_SUELO / Suma_Total) * 100, 1), 0),
    Pct_Poblacion     = if_else(Suma_Total > 0, round((POBLACION     / Suma_Total) * 100, 1), 0),
    Pct_Vias          = if_else(Suma_Total > 0, round((VIAS          / Suma_Total) * 100, 1), 0)
  ) %>%
  ungroup() %>%
  select(ESPECIE, CATEGORIA, Pct_Fragmentacion, Pct_Uso_Suelo, Pct_Poblacion, Pct_Vias)

print(head(tabla_porcentajes))

# Exportar tabla porcentual en la carpeta de resultados de especies
write.csv(
  tabla_porcentajes, 
  file.path(output_dir_especies, "Tabla_Especies_Presiones_Porcentaje.csv"), 
  row.names = FALSE
)

cat("\n¡Fase B finalizada! Tablas guardadas en:", output_dir_especies, "\n")
