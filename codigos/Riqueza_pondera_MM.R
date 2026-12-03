# ==============================================================================
# TÍTULO: Cálculo del Índice Híbrido STAR + Riqueza Ponderada (Cruce Flexible)
# DESCRIPCIÓN: Este script superpone mapas binarios de Área de Hábitat (AOH) 
#              con unidades espaciales de análisis (teselas) para calcular:
#              1. El índice STAR (Species Threat Abatement and Restoration).
#              2. La riqueza simple y la riqueza ponderada por categoría UICN.
#              3. Un índice híbrido normalizado (70% STAR + 30% Riqueza Ponderada).
#              Incluye un sistema de búsqueda en cascada (archivo -> especie -> 
#              género) para vincular cada ráster con su metadata en el CSV.
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. CARGA DE LIBRERÍAS
# ------------------------------------------------------------------------------
library(terra)    # Procesamiento espacial de datos ráster y vectoriales
library(sf)       # Lectura, transformación y exportación de shapefiles
library(dplyr)    # Manipulación, filtrado y resumen de tablas de datos
library(readr)    # Lectura rápida y eficiente de archivos planos (CSV)
library(stringr)  # Manipulación y búsqueda avanzada de cadenas de texto

# ==============================================================================
# 1. CONFIGURACIÓN DE RUTAS DE ENTRADA Y SALIDA
# ==============================================================================

# Carpeta de entrada con los mapas ráster binarios de Área de Hábitat (.tif)
dir_aoh <- "ruta/a/carpeta/AOH_Generados"

# Tabla CSV maestra con la taxonomía y categorías de amenaza UICN
csv_file <- "ruta/a/archivo/especies_metadata.csv"

# Shapefile con la grilla o polígonos de análisis (teselas)
aoi_file <- "ruta/a/archivo/grilla_teselas.shp"

# Rutas de salida para el shapefile enriquecido y la tabla detallada en CSV
out_shp_file <- "ruta/a/carpeta/salida/STAR_RICH_teselas.shp"
out_csv_file <- "ruta/a/carpeta/salida/STAR_RICH_detalle.csv"

# ==============================================================================
# 2. CARGA DE METADATA Y ASIGNACIÓN DE PESOS UICN
# ==============================================================================

# Leer tabla maestra delimitada por punto y coma
meta <- read_delim(
  csv_file,
  delim = ";",
  show_col_types = FALSE
)

# Extraer únicamente el nombre base del archivo (sin rutas de carpetas)
meta$species_file <- basename(meta$species_file)

# Definir ponderación estándar STAR según categoría de riesgo UICN
iucn_weights <- c(
  "LC" = 0,    # Preocupación Menor (se excluye del puntaje)
  "NT" = 100,  # Casi Amenazada
  "VU" = 200,  # Vulnerable
  "EN" = 300,  # En Peligro
  "CR" = 400   # En Peligro Crítico
)

# Asignar el peso numérico correspondiente a cada especie
meta$weight <- iucn_weights[meta$iucn_status]

# ==============================================================================
# 3. CARGA DE TESELAS Y LISTADO DE RÁSTERS AOH
# ==============================================================================

# Cargar capa poligonal de teselas en memoria
teselas <- st_read(aoi_file, quiet = TRUE)

# Listar todos los archivos GeoTIFF (.tif) dentro del directorio de entrada
r_files <- list.files(
  dir_aoh,
  pattern = "\\.tif$",
  full.names = TRUE
)

# Detener ejecución si no se encuentran archivos ráster
if (length(r_files) == 0) {
  stop("❌ No se encontraron rásters .tif en: ", dir_aoh)
}

# Usar el primer ráster como plantilla de referencia para CRS y resolución
ref <- rast(r_files[1])

# Reproyectar las teselas al sistema de coordenadas del ráster de referencia
teselas <- st_transform(teselas, crs(ref))

# Convertir a SpatVector (terra) para agilizar operaciones de recorte espacial
teselas_vect <- vect(teselas)

# ==============================================================================
# 4. PRECÁLCULO DEL ÁREA GLOBAL DE HÁBITAT POR ESPECIE
# ==============================================================================

cat("📦 Calculando áreas globales de hábitat...\n")

global_stats <- list()

for (f in r_files) {
  r <- rast(f)
  
  # Alinear proyección y cuadrícula de píxeles con 'ref' si difieren
  if (!compareGeom(r, ref, stopOnError = FALSE)) {
    r <- project(r, ref, method = "near")
    r <- resample(r, ref, method = "near")
  }
  
  # Binarizar: conservar celdas de presencia (1) y enmascarar ausencias como NA
  r_bin <- ifel(r == 1, 1, NA)
  
  # Sumar todos los píxeles de presencia para obtener el área total de la especie
  global_cells <- global(r_bin, "sum", na.rm = TRUE)[1, 1]
  global_stats[[basename(f)]] <- global_cells
}

# ==============================================================================
# 5. BUCLE PRINCIPAL: EVALUACIÓN DE ESPECIES POR TESELA
# ==============================================================================

# Pre-asignar lista vacía con longitud igual al número total de teselas
resultados_lista <- vector("list", length = nrow(teselas_vect))

# Bucle externo: recorrer cada polígono (tesela) secuencialmente
for (i in seq_len(nrow(teselas_vect))) {
  
  poly    <- teselas_vect[i]
  poly_id <- i
  
  cat("\n🧩 Tesela", i, "/", nrow(teselas_vect), "\n")
  
  resultados_poly <- list()
  
  # Bucle interno: evaluar cada ráster de especie sobre la tesela actual
  for (j in seq_along(r_files)) {
    
    r_file      <- r_files[j]
    spname_file <- basename(r_file)
    
    # --------------------------------------------------------------------------
    # BÚSQUEDA DE METADATA EN CASCADA (Archivo -> Especie -> Género)
    # --------------------------------------------------------------------------
    
    # Nivel 1: Coincidencia exacta por nombre de archivo
    row_meta <- meta %>% 
      filter(!is.na(species_file) & species_file == spname_file)
    
    # Nivel 2: Búsqueda flexible por nombre científico (columna Species_2)
    if (nrow(row_meta) == 0) {
      row_meta <- meta %>% 
        filter(sapply(Species_2, function(sp) grepl(sp, spname_file, ignore.case = TRUE)))
    }
    
    # Nivel 3: Búsqueda de respaldo por nombre de género
    # Nota: str_split(Species_2, "_")[[1]][1] toma el género de la fila 1; 
    # si quieres evaluar el género de cada fila usa: word(Species_2, 1, sep = "_")
    if (nrow(row_meta) == 0) {
      row_meta <- meta %>% 
        filter(sapply(str_split(Species_2, "_")[[1]][1], function(gen) grepl(gen, spname_file, ignore.case = TRUE)))
    }
    
    # Omitir si no hubo coincidencia en ningún nivel o si la especie es LC (peso 0)
    if (nrow(row_meta) == 0) next
    
    row_meta_sel <- row_meta[1, ]
    peso         <- row_meta_sel$weight
    if (is.na(peso) || peso == 0) next
    
    # Recuperar área global precalculada; omitir si el mapa está vacío
    global_cells <- global_stats[[spname_file]]
    if (is.na(global_cells) || global_cells == 0) next
    
    # Cargar ráster AOH y alinear geometría si es necesario
    r <- rast(r_file)
    if (!compareGeom(r, ref, stopOnError = FALSE)) {
      r <- project(r, ref, method = "near")
      r <- resample(r, ref, method = "near")
    }
    
    # Binarizar presencia (1 = hábitat idóneo, NA = ausencia)
    r_bin <- ifel(r == 1, 1, NA)
    
    # Recortar al rectángulo delimitador (crop) y al contorno exacto (mask)
    r_crop <- crop(r_bin, poly)
    if (ncell(r_crop) == 0) next
    r_mask <- mask(r_crop, poly)
    
    # Contar píxeles de hábitat dentro de la tesela actual
    overlap_cells <- global(r_mask, "sum", na.rm = TRUE)[1, 1]
    overlap_cells <- ifelse(is.na(overlap_cells), 0, overlap_cells)
    if (overlap_cells == 0) next
    
    # Calcular presencia binaria, proporción de hábitat (START) y puntaje STAR
    presence     <- ifelse(overlap_cells > 0, 1, 0)
    START        <- overlap_cells / global_cells
    STAR_species <- START * peso
    
    # Almacenar métricas de la interacción especie-tesela
    resultados_poly[[j]] <- data.frame(
      GRID_ID          = poly_id,
      species          = row_meta_sel$Species,
      file             = spname_file,
      iucn_status      = row_meta_sel$iucn_status,
      weight           = peso,
      global_cells     = global_cells,
      overlap_cells    = overlap_cells,
      presence         = presence,
      START            = START,
      STAR_species     = STAR_species,
      stringsAsFactors = FALSE
    )
  }
  
  # Consolidar todas las especies presentes en la tesela 'i'
  resultados_lista[[i]] <- bind_rows(resultados_poly)
}

# ==============================================================================
# 6. CONSOLIDACIÓN Y CÁLCULO DE MÉTRICAS AGREGADAS POR TESELA
# ==============================================================================

# Unir resultados de todas las teselas en una tabla maestra detallada
resultados_final <- bind_rows(resultados_lista)

if (nrow(resultados_final) == 0) {
  stop("❌ No se encontraron intersecciones entre las teselas y los AOHs.")
}

# 6.1 Índice STAR total acumulado por tesela
STAR_por_tesela <- resultados_final %>%
  group_by(GRID_ID) %>%
  summarise(STAR_total = sum(STAR_species, na.rm = TRUE), .groups = "drop")

# 6.2 Riqueza simple (conteo total de especies amenazadas/NT presentes)
riqueza_simple <- resultados_final %>%
  group_by(GRID_ID) %>%
  summarise(richness = sum(presence, na.rm = TRUE), .groups = "drop")

# 6.3 Riqueza ponderada (suma de pesos UICN de las especies presentes)
riqueza_ponderada <- resultados_final %>%
  group_by(GRID_ID) %>%
  summarise(richness_weighted = sum(weight * presence, na.rm = TRUE), .groups = "drop")

# 6.4 Fusionar las tres métricas en una sola tabla por GRID_ID
fusion <- STAR_por_tesela %>%
  left_join(riqueza_simple, by = "GRID_ID") %>%
  left_join(riqueza_ponderada, by = "GRID_ID")

# 6.5 Normalizar cada métrica al rango [0, 1] dividiendo por su valor máximo
fusion$STAR_norm              <- fusion$STAR_total / max(fusion$STAR_total, na.rm = TRUE)
fusion$richness_norm          <- fusion$richness / max(fusion$richness, na.rm = TRUE)
fusion$richness_weighted_norm <- fusion$richness_weighted / max(fusion$richness_weighted, na.rm = TRUE)

# 6.6 Calcular Índice Híbrido (ponderación: 70% STAR + 30% Riqueza Ponderada)
fusion$STAR_RICH <- (fusion$STAR_norm * 0.7) + (fusion$richness_weighted_norm * 0.3)

# ==============================================================================
# 7. UNIÓN ESPACIAL Y EXPORTACIÓN DE RESULTADOS
# ==============================================================================

# Asignar identificador secuencial y unir atributos calculados al shapefile
teselas$GRID_ID <- 1:nrow(teselas)
teselas_STAR    <- teselas %>% left_join(fusion, by = "GRID_ID")

# Exportar Shapefile enriquecido y tabla CSV detallada
st_write(teselas_STAR, out_shp_file, delete_dsn = TRUE, quiet = TRUE)
write.csv(resultados_final, out_csv_file, row.names = FALSE)

cat("\n============================================================\n")
cat("✅ STAR + riqueza completado y guardado con éxito\n")
cat("============================================================\n")
