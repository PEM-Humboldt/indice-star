# ==============================================================================
# TÍTULO: Evaluación Integral del Índice STAR (AOI Global, Teselas y Clusters)
# DESCRIPCIÓN: Este script ejecuta un flujo completo de evaluación de amenazas:
#              - FASE A: Calcula el índice STAR agregado para todo un polígono 
#                de Área de Interés (AOI), genera rankings por especie y 
#                evalúa el porcentaje de representatividad taxonómica.
#              - FASE B: Desglosa el cálculo STAR a nivel de unidades espaciales 
#                menores (teselas/grilla) y exporta un Shapefile enriquecido.
#              - FASE C: Aplica agrupamiento espacial (K-means) combinando 
#                coordenadas geográficas y puntaje STAR para identificar núcleos.
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. CARGA DE LIBRERÍAS
# ------------------------------------------------------------------------------
library(terra)    # Procesamiento espacial de datos ráster y vectoriales
library(sf)       # Lectura, transformación y escritura de capas vectoriales (.shp)
library(dplyr)    # Manipulación, filtrado y resumen de tablas de datos
library(readr)    # Lectura rápida y eficiente de archivos planos (CSV)
library(stringr)  # Limpieza y manipulación de cadenas de texto

# ==============================================================================
# FASE A: CÁLCULO DEL ÍNDICE STAR GLOBAL PARA EL ÁREA DE INTERÉS (AOI)
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. CONFIGURACIÓN DE RUTAS DE ENTRADA
# ------------------------------------------------------------------------------

# Carpeta que contiene los mapas ráster binarios de Área de Hábitat (_AOH.tif)
dir_aoh <- "ruta/a/carpeta/AOH_Generados"

# Tabla CSV con la taxonomía, nombre de archivo y categoría UICN de cada especie
csv_file <- "ruta/a/archivo/Especies_amenazadas.csv"

# Shapefile del polígono general del área de estudio (AOI)
aoi_file <- "ruta/a/archivo/area_estudio.shp"

# ------------------------------------------------------------------------------
# 2. CARGA DE METADATA Y ASIGNACIÓN DE PESOS UICN
# ------------------------------------------------------------------------------

cat("\n", paste(rep("=", 60), collapse = ""), "\n", sep = "")
cat("📋 CARGANDO METADATA Y PESOS IUCN\n")
cat(paste(rep("=", 60), collapse = ""), "\n")

# Leer archivo CSV separado por punto y coma
meta <- read_delim(csv_file, delim = ";", show_col_types = FALSE)

# Definir escala estándar de pesos STAR según categoría de riesgo UICN
iucn_weights <- c("LC" = 0, "NT" = 100, "VU" = 200, "EN" = 300, "CR" = 400)
meta$weight  <- iucn_weights[meta$iucn_status]

# Convertir categoría UICN en factor ordenado desde mayor a menor grado de amenaza
meta$iucn_status <- factor(
  meta$iucn_status,
  levels  = c("CR", "EN", "VU", "NT", "LC"),
  ordered = TRUE
)

# Inspección en consola de la distribución de especies por categoría
cat("\nCategorías IUCN en metadata:\n")
print(table(meta$iucn_status))

cat("\nEspecies con categorías > LC:\n")
especies_no_lc <- meta %>% filter(iucn_status != "LC")
print(especies_no_lc[, c("Species", "iucn_status", "weight")])

# ------------------------------------------------------------------------------
# 3. EXPLORACIÓN DE ARCHIVOS RÁSTER AOH
# ------------------------------------------------------------------------------

cat("\n", paste(rep("=", 60), collapse = ""), "\n", sep = "")
cat("🔍 BUSCANDO ARCHIVOS AOH\n")
cat(paste(rep("=", 60), collapse = ""), "\n")

aoh_files <- list.files(dir_aoh, pattern = "_AOH\\.tif$", full.names = TRUE)
cat("Total archivos AOH encontrados:", length(aoh_files), "\n")

if (length(aoh_files) == 0) {
  stop("❌ No se encontraron archivos AOH en: ", dir_aoh)
}

cat("\nPrimeros 10 AOHs:\n")
for (i in 1:min(10, length(aoh_files))) {
  cat(sprintf("  %d. %s\n", i, basename(aoh_files[i])))
}

# ------------------------------------------------------------------------------
# 4. PREPARACIÓN ESPACIAL DEL ÁREA DE INTERÉS (AOI)
# ------------------------------------------------------------------------------

cat("\n", paste(rep("=", 60), collapse = ""), "\n", sep = "")
cat("🗺️  PREPARANDO ÁREA DE INTERÉS\n")
cat(paste(rep("=", 60), collapse = ""), "\n")

if (!file.exists(aoi_file)) {
  stop("❌ No se encuentra el archivo AOI: ", aoi_file)
}

# Cargar polígono AOI y alinearlo al Sistema de Coordenadas (CRS) de los rásters
aoi        <- st_read(aoi_file, quiet = TRUE)
ref_raster <- rast(aoh_files[1])
aoi_proj   <- st_transform(aoi, crs(ref_raster))
aoi_vect   <- vect(aoi_proj)

cat("✅ AOI cargado y reproyectado (", nrow(aoi), "polígonos)
