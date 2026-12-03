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

cat("✅ AOI cargado y reproyectado (", nrow(aoi), "polígonos) | CRS:", crs(ref_raster, describe = TRUE)$name, "\n")

# Generar máscara ráster de referencia del AOI
mask_aoi <- rasterize(aoi_vect, ref_raster, field = 1)

# ------------------------------------------------------------------------------
# 5. BUCLE DE CÁLCULO STAR POR ESPECIE DENTRO DEL AOI
# ------------------------------------------------------------------------------

cat("\n", paste(rep("=", 60), collapse = ""), "\n", sep = "")
cat("📊 CALCULANDO STAR\n")
cat(paste(rep("=", 60), collapse = ""), "\n")

# Filtrar únicamente los archivos AOH registrados en la metadata que existen en disco
aoh_files <- file.path(dir_aoh, basename(meta$species_file))
aoh_files <- aoh_files[file.exists(aoh_files)]

results <- data.frame()

for (i in seq_along(aoh_files)) {
  
  aoh_file       <- aoh_files[i]
  nombre_archivo <- basename(aoh_file)
  
  # Extraer binomio científico ("Genero especie") desde el nombre del archivo
  spname <- gsub(".*?([A-Z][a-z]+_[a-z]+).*", "\\1", nombre_archivo)
  spname <- gsub("_", " ", spname)
  
  # Buscar coincidencia exacta en metadata; si falla, buscar por las dos primeras palabras
  row_meta <- meta %>% filter(tolower(trimws(Species)) == tolower(trimws(spname)))
  
  if (nrow(row_meta) == 0) {
    palabras <- str_split(spname, " ")[[1]]
    if (length(palabras) >= 2) {
      nombre_corto <- paste(palabras[1], palabras[2])
      row_meta <- meta %>% filter(grepl(nombre_corto, Species, ignore.case = TRUE))
    }
  }
  
  if (nrow(row_meta) == 0) {
    warning("⚠ No hay metadata para: ", spname, " - Archivo: ", nombre_archivo)
    next
  }
  
  cat(sprintf("\n[%d/%d] %s | IUCN: %s | Peso: %d\n", 
              i, length(aoh_files), spname, row_meta$iucn_status[1], row_meta$weight[1]))
  
  # Cargar ráster AOH y contar celdas totales de hábitat global (valor == 1)
  r  <- rast(aoh_file)
  ca <- freq(r)
  global_cells <- ifelse(any(ca$value == 1, na.rm = TRUE), ca$count[ca$value == 1], 0)
  
  if (global_cells == 0) {
    cat("  ⚠ Sin celdas de presencia global\n")
    next
  }
  
  # Recortar y enmascarar el AOH con el polígono del AOI
  r_crop   <- crop(r, aoi_vect)
  r_masked <- mask(r_crop, aoi_vect)
  
  # Nota: Usa freq(r_masked) si el AOI es irregular; freq(r_crop) mide el rectángulo envolvente
  ca_crop       <- freq(r_masked)
  overlap_cells <- ifelse(any(ca_crop$value == 1, na.rm = TRUE), ca_crop$count[ca_crop$value == 1], 0)
  
  # Calcular proporción de rango dentro del AOI (START) y puntaje STAR
  START        <- overlap_cells / global_cells
  STAR_species <- START * row_meta$weight[1]
  
  # Estimar superficie en hectáreas (asumiendo resolución de ~1 km² = 100 ha por píxel)
  area_ha_total <- global_cells * 100
  area_ha_aoi   <- overlap_cells * 100
  
  cat(sprintf("  Global: %s celdas (%s ha) | AOI: %s celdas (%s ha)\n", 
              format(global_cells, big.mark = ","), format(round(area_ha_total), big.mark = ","),
              format(overlap_cells, big.mark = ","), format(round(area_ha_aoi), big.mark = ",")))
  cat(sprintf("  START: %.4f | STAR: %.2f\n", START, STAR_species))
  
  # Registrar métricas de la especie en la tabla de resultados
  results <- rbind(results, data.frame(
    especie        = spname,
    nombre_archivo = nombre_archivo,
    species_id     = row_meta$Species_id[1],
    species_meta   = row_meta$Species[1],
    iucn_status    = row_meta$iucn_status[1],
    weight         = row_meta$weight[1],
    global_celdas  = global_cells,
    global_area_ha = area_ha_total,
    aoi_celdas     = overlap_cells,
    aoi_area_ha    = area_ha_aoi,
    START          = START,
    STAR           = STAR_species,
    stringsAsFactors = FALSE
  ))
}

# ------------------------------------------------------------------------------
# 6. RESUMEN ESTADÍSTICO, COBERTURA TAXONÓMICA Y EXPORTACIÓN (AOI)
# ------------------------------------------------------------------------------

if (nrow(results) > 0) {
  
  STAR_total <- sum(results$STAR, na.rm = TRUE)
  
  cat("\n============================================================\n")
  cat(sprintf("ESTADÍSTICAS GENERALES | Especies: %d | STAR TOTAL: %.2f\n", nrow(results), STAR_total))
  cat("============================================================\n")
  
  # Desglose agregado por categoría UICN
  resumen_categoria <- results %>%
    group_by(iucn_status) %>%
    summarise(
      N_especies = n(),
      Area_ha    = sum(aoi_area_ha),
      STAR       = sum(STAR),
      .groups    = "drop"
    ) %>%
    arrange(iucn_status)
  
  print(resumen_categoria)
  
  # Ranking de las 10 especies con mayor contribución al índice STAR
  cat("\nTOP 10 ESPECIES - MAYOR CONTRIBUCIÓN A STAR:\n")
  top10 <- results %>% arrange(desc(STAR)) %>% head(10) %>% mutate(rank = row_number())
  for (i in seq_len(nrow(top10))) {
    cat(sprintf("%2d. %-35s %3s | %3d pts | %8s ha | START: %.4f | STAR: %7.2f\n",
                top10$rank[i], substr(top10$especie[i], 1, 35), top10$iucn_status[i],
                top10$weight[i], format(round(top10$aoi_area_ha[i]), big.mark = ","),
                top10$START[i], top10$STAR[i]))
  }
  
  # Calcular cobertura de especies (representatividad del AOI respecto a la metadata)
  total_species <- meta %>% distinct(Species) %>% nrow()
  species_aoi   <- results %>% filter(aoi_celdas > 0) %>% distinct(species_meta) %>% nrow()
  coverage_pct  <- (species_aoi / total_species) * 100
  
  cat(sprintf("\nCOBERTURA DE ESPECIES: %d de %d especies (%.2f %%)\n", 
              species_aoi, total_species, coverage_pct))
  
  # Exportar tablas resumen a CSV en la carpeta de AOHs
  write.csv(results, file.path(dir_aoh, "Resultados_STAR_Completos.csv"), row.names = FALSE)
  write.csv(resumen_categoria, file.path(dir_aoh, "Resumen_STAR.csv"), row.names = FALSE)
  
  # Visualización rápida del último ráster evaluado superpuesto con el AOI
  plot(r, col = gray.colors(100, alpha = 0.2), legend = FALSE)
  plot(aoi_vect, add = TRUE, border = "blue", lwd = 4, col = rgb(0, 0, 1, 0.2))
  
} else {
  cat("\n❌ No se obtuvieron resultados. Verifica la coincidencia de nombres con la metadata.\n")
}

# ==============================================================================
# FASE B: DESGLOSE ESPACIAL DEL ÍNDICE STAR POR TESELAS (GRILLA)
# ==============================================================================

# ------------------------------------------------------------------------------
# 7. CONFIGURACIÓN Y CARGA DE TESELAS
# ------------------------------------------------------------------------------

teselas_file <- "ruta/a/archivo/grilla_teselas.shp"
out_shp_star <- "ruta/a/carpeta/salida/STAR_teselas.shp"
out_csv_star <- "ruta/a/carpeta/salida/STAR_teselas_detalle.csv"

meta$species_file <- basename(meta$species_file)
teselas           <- st_read(teselas_file, quiet = TRUE)
r_files           <- list.files(dir_aoh, pattern = "_AOH\\.tif$", full.names = TRUE)

ref          <- rast(r_files[1])
teselas      <- st_transform(teselas, crs(ref))
teselas_vect <- vect(teselas)

# ------------------------------------------------------------------------------
# 8. BUCLE DE EVALUACIÓN POR TESELA
# ------------------------------------------------------------------------------

resultados_lista <- vector("list", length = nrow(teselas))

# Nota: Cambia 'seq_len(10)' por 'seq_len(nrow(teselas_vect))' para procesar toda la grilla
for (i in seq_len(10)) {
  
  poly    <- teselas_vect[i]
  poly_id <- i
  
  cat("\n🧩 Tesela", i, "/", nrow(teselas_vect), "\n")
  resultados_poly <- list()
  
  for (j in seq_along(r_files)) {
    
    r_file      <- r_files[j]
    spname_file <- basename(r_file)
    
    row_meta <- meta %>% filter(species_file == spname_file)
    if (nrow(row_meta) == 0) next
    
    peso <- row_meta$weight[1]
    if (is.na(peso) || peso == 0) next
    
    r <- rast(r_file)
    
    # Alinear geometría si el ráster difiere de la plantilla de referencia
    if (!compareGeom(r, ref, stopOnError = FALSE)) {
      r <- project(r, ref, method = "near")
      r <- resample(r, ref, method = "near")
    }
    
    r_bin <- r == 1
    
    # Contar celdas globales de presencia
    ca           <- freq(r_bin)
    global_cells <- ifelse(any(ca$value == 1, na.rm = TRUE), ca$count[ca$value == 1], 0)
    if (global_cells == 0) next
    
    # Recortar y enmascarar sobre la tesela actual
    r_crop        <- crop(r_bin, poly)
    r_mask        <- mask(r_crop, poly)
    ca_crop       <- freq(r_mask)
    overlap_cells <- ifelse(any(ca_crop$value == 1, na.rm = TRUE), ca_crop$count[ca_crop$value == 1], 0)
    
    START        <- overlap_cells / global_cells
    STAR_species <- START * peso
    
    resultados_poly[[j]] <- data.frame(
      GRID_ID       = poly_id,
      species       = row_meta$Species[1],
      file          = spname_file,
      iucn_status   = row_meta$iucn_status[1],
      weight        = peso,
      global_cells  = global_cells,
      overlap_cells = overlap_cells,
      START         = START,
      STAR_species  = STAR_species
    )
  }
  
  resultados_lista[[i]] <- bind_rows(resultados_poly)
}

# Consolidar resultados, unir a la capa vectorial y exportar
resultados_final <- bind_rows(resultados_lista)

STAR_por_tesela <- resultados_final %>%
  group_by(GRID_ID) %>%
  summarise(STAR_total = sum(STAR_species, na.rm = TRUE), .groups = "drop")

teselas$GRID_ID <- 1:nrow(teselas)
teselas_STAR    <- teselas %>% left_join(STAR_por_tesela, by = "GRID_ID")

st_write(teselas_STAR, out_shp_star, delete_dsn = TRUE, quiet = TRUE)
write.csv(resultados_final, out_csv_star, row.names = FALSE)

cat("\n✅ STAR por teselas completado\n")

# ==============================================================================
# FASE C: AGRUPAMIENTO ESPACIAL (K-MEANS) DE TESELAS POR STAR
# ==============================================================================

# Cargar shapefile con valores STAR calculados
shp_cluster_path <- "ruta/a/archivo/STAR_teselas_con_resultados.shp"
shp <- st_read(shp_cluster_path, quiet = TRUE)

# Extraer coordenadas (X, Y) de los centroides de cada tesela
coords <- st_coordinates(st_centroid(shp))

# Ejecutar algoritmo K-means (10 grupos) combinando ubicación espacial y puntaje STAR
set.seed(123) # Semilla para asegurar reproducibilidad en los clusters
km <- kmeans(cbind(coords, shp$STAR_total), centers = 10)

# Asignar etiqueta de cluster al shapefile y visualizar mapa resultante
shp$cluster <- as.factor(km$cluster)
plot(shp["cluster"], main = "Clusters Espaciales de STAR (K-means)")

# Calcular el puntaje STAR promedio dentro de cada cluster identificado
aggregate(shp$STAR_total, by = list(Cluster = shp$cluster), FUN = mean, na.rm = TRUE)

# ==============================================================================
# FASE D: COBERTURA DE ESPECIES EN EL ÁREA DE INTERÉS (AOI)
# ==============================================================================

# ------------------------------------------------------------------------------
# 9. CÁLCULO DE REPRESENTATIVIDAD TAXONÓMICA EN EL AOI
# ------------------------------------------------------------------------------

# Contar el número total de especies únicas registradas en la tabla maestra de metadata
total_species <- meta %>%
  distinct(Species) %>%
  nrow()

# Contar cuántas de esas especies tienen al menos una celda de presencia dentro del AOI
species_aoi <- results %>%
  filter(aoi_celdas > 0) %>%
  distinct(species_meta) %>%
  nrow()

# Calcular la proporción y el porcentaje de cobertura respecto al total esperado
coverage     <- species_aoi / total_species
coverage_pct <- coverage * 100

# Desplegar reporte resumen en consola
cat("\n COBERTURA DE ESPECIES EN EL AOI:\n")
cat(paste(rep("-", 40), collapse = ""), "\n")
cat(sprintf("Especies totales en metadata: %d\n", total_species))
cat(sprintf("Especies presentes en AOI:    %d\n", species_aoi))
cat(sprintf("Cobertura del AOI:            %.2f %%\n", coverage_pct))
