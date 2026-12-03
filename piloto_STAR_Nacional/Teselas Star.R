# ==============================================================================
# TÍTULO: Evaluación Espacial del Índice STAR e Índice Híbrido (Piloto Colombia)
# DESCRIPCIÓN: Este script contiene dos flujos optimizados para procesar mallas 
#              hexagonales a escala nacional:
#              - FLUJO A (STAR Puro): Filtra las teselas que intersecan tierra 
#                firme, aplica filtros rápidos de extensión (BBOX) para evitar 
#                recortes innecesarios, calcula el puntaje STAR acumulado por 
#                hexágono y exporta los resultados en Shapefile y CSV.
#              - FLUJO B (STAR + Riqueza + Cartografía): Precalcula áreas 
#                globales en memoria, calcula simultáneamente STAR, riqueza 
#                simple, riqueza ponderada e índice híbrido (70% STAR / 30% 
#                Riqueza), exporta GeoPackage/Shapefile y genera el mapa final.
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. CARGA DE LIBRERÍAS
# ------------------------------------------------------------------------------
library(terra)    # Procesamiento espacial de datos ráster y vectoriales
library(sf)       # Lectura, filtrado espacial y escritura de capas vectoriales
library(dplyr)    # Manipulación, agrupación y resumen de tablas de datos
library(readr)    # Lectura rápida y eficiente de archivos planos (CSV)
library(ggplot2)  # Creación de cartografía temática de alta calidad

# ==============================================================================
# FLUJO A: CÁLCULO OPTIMIZADO DEL ÍNDICE STAR POR TESELA (SOLO TIERRA FIRME)
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. CONFIGURACIÓN DE RUTAS DE ENTRADA Y SALIDA (FLUJO A)
# ------------------------------------------------------------------------------
dir_aoh           <- "ruta/a/carpeta/AOH_Colombia"
csv_file          <- "ruta/a/archivo/Especies_amenazadas.csv"
aoi_file          <- "ruta/a/archivo/teselas_hexagonos_colombia_50km.shp"
contorno_col_file <- "ruta/a/archivo/colombia_contorno_terrestre.shp"

out_shp_star_a    <- "ruta/a/carpeta/salida/star_teselas_colombia.shp"
out_csv_star_a    <- "ruta/a/carpeta/salida/STAR_teselas_detalle.csv"

# ------------------------------------------------------------------------------
# 2. CARGA DE METADATA Y ASIGNACIÓN DE PESOS UICN
# ------------------------------------------------------------------------------
meta <- read_delim(csv_file, delim = ";", show_col_types = FALSE)
meta$species_file <- basename(meta$species_file)

# Definir escala de ponderación STAR por categoría de amenaza UICN
iucn_weights <- c("LC" = 0, "NT" = 100, "VU" = 200, "EN" = 300, "CR" = 400)
meta$weight  <- iucn_weights[meta$iucn_status]

# ------------------------------------------------------------------------------
# 3. PREPARACIÓN DE TESELAS, FILTRO TERRESTRE Y ALINEACIÓN DE CRS
# ------------------------------------------------------------------------------

# Listar archivos AOH y extraer el CRS de plantilla desde el primer ráster
r_files <- list.files(dir_aoh, pattern = "_AOH\\.tif$", full.names = TRUE)
if (length(r_files) == 0) stop("❌ No se encontraron rásters _AOH.tif en la carpeta especificada.")
ref_crs <- crs(rast(r_files[1]))

# Cargar malla hexagonal y filtrar únicamente las celdas que tocan tierra firme
teselas <- st_read(aoi_file, quiet = TRUE)
colombia_contorno <- st_read(contorno_col_file, quiet = TRUE) %>%
  st_transform(crs = st_crs(teselas))

teselas <- st_filter(teselas, colombia_contorno)

# Asignar identificadores secuenciales limpios tras el filtrado y reproyectar al CRS ráster
teselas$GRID_ID <- 1:nrow(teselas)
teselas_proj    <- st_transform(teselas, crs = ref_crs)
teselas_vect    <- vect(teselas_proj)

# ------------------------------------------------------------------------------
# 4. BUCLE PRINCIPAL DE EVALUACIÓN POR TESELA (CON FILTRO BBOX)
# ------------------------------------------------------------------------------

num_teselas_a_procesar <- nrow(teselas_vect)
resultados_lista       <- vector("list", num_teselas_a_procesar)

cat("🚀 Iniciando cálculo STAR para", num_teselas_a_procesar, "teselas...\n")

for (i in seq_len(num_teselas_a_procesar)) {
  
  poly     <- teselas_vect[i]
  poly_id  <- teselas_proj$GRID_ID[i]
  ext_poly <- ext(poly)
  
  cat("🧩 Procesando Tesela", i, "/", num_teselas_a_procesar, "\n")
  resultados_poly <- list()
  
  for (j in seq_along(r_files)) {
    
    r_file      <- r_files[j]
    spname_file <- basename(r_file)
    
    # Buscar metadata y omitir especies sin registro o de Preocupación Menor (LC = 0)
    row_meta <- meta %>% filter(species_file == spname_file)
    if (nrow(row_meta) == 0) next
    
    peso <- row_meta$weight[1]
    if (is.na(peso) || peso == 0) next
    
    r     <- rast(r_file)
    ext_r <- ext(r)
    
    # Filtro rápido BBOX: si los rectángulos envolventes no se tocan, saltar sin recortar
    if (is.null(intersect(ext_poly, ext_r))) next
    
    # Binarizar presencia (1) y ejecutar recorte seguro sobre la tesela
    r_bin  <- r == 1
    r_crop <- tryCatch({ crop(r_bin, poly) }, error = function(e) NULL)
    if (is.null(r_crop)) next
    
    r_mask <- mask(r_crop, poly)
    
    # Contar celdas de hábitat dentro de la tesela actual
    ca_crop       <- freq(r_mask)
    overlap_cells <- ifelse(any(ca_crop$value == 1, na.rm = TRUE), ca_crop$count[ca_crop$value == 1], 0)
    if (overlap_cells == 0) next
    
    # Contar total de celdas de hábitat global de la especie
    ca_global    <- freq(r_bin)
    global_cells <- ifelse(any(ca_global$value == 1, na.rm = TRUE), ca_global$count[ca_global$value == 1], 0)
    if (global_cells == 0) next
    
    # Calcular proporción de hábitat (START) y puntaje STAR ponderado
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

# ------------------------------------------------------------------------------
# 5. CONSOLIDACIÓN, UNIÓN ESPACIAL Y EXPORTACIÓN (FLUJO A)
# ------------------------------------------------------------------------------
resultados_final <- bind_rows(resultados_lista)

if (nrow(resultados_final) == 0) {
  warning("⚠️ No se encontraron solapamientos de especies en las teselas analizadas.")
  STAR_por_tesela <- data.frame(GRID_ID = teselas$GRID_ID, STAR_total = 0)
} else {
  STAR_por_tesela <- resultados_final %>%
    group_by(GRID_ID) %>%
    summarise(STAR_total = sum(STAR_species, na.rm = TRUE), .groups = "drop")
}

# Unir puntajes a la malla vectorial rellenando con 0 las teselas sin especies
teselas_STAR <- teselas %>%
  left_join(STAR_por_tesela, by = "GRID_ID") %>%
  mutate(STAR_total = ifelse(is.na(STAR_total), 0, STAR_total))

st_write(teselas_STAR, out_shp_star_a, delete_dsn = TRUE)
write.csv(resultados_final, out_csv_star_a, row.names = FALSE)

cat("\n✅ Flujo A: STAR por teselas completado exitosamente.\n")


# ==============================================================================
# FLUJO B: CÁLCULO INTEGRAL (STAR + RIQUEZA + ÍNDICE HÍBRIDO) Y CARTOGRAFÍA
# ==============================================================================

# ------------------------------------------------------------------------------
# 6. CONFIGURACIÓN DE RUTAS DE ENTRADA Y SALIDA (FLUJO B)
# ------------------------------------------------------------------------------
dir_aoh_b      <- "ruta/a/carpeta/AOH_Colombia"
csv_file_b     <- "ruta/a/archivo/Especies_amenazadas.csv"
aoi_file_b     <- "ruta/a/archivo/teselas_hexagonos_colombia_50km.shp"

out_gpkg_b     <- "ruta/a/carpeta/salida/STAR_RICH_teselas.gpkg"
out_shp_b      <- "ruta/a/carpeta/salida/STAR_RICH_teselas.shp"
out_csv_b      <- "ruta/a/carpeta/salida/STAR_RICH_detalle.csv"
out_mapa_png_b <- "ruta/a/carpeta/salida/Mapa_riqueza_ponderada.png"

# ------------------------------------------------------------------------------
# 7. CARGA DE METADATA, TESELAS Y RÁSTER DE REFERENCIA
# ------------------------------------------------------------------------------
meta <- read_delim(csv_file_b, delim = ";", show_col_types = FALSE)
meta$species_file <- basename(meta$species_file)

iucn_weights <- c("LC" = 0, "NT" = 100, "VU" = 200, "EN" = 300, "CR" = 400)
meta$weight  <- iucn_weights[meta$iucn_status]

teselas         <- st_read(aoi_file_b, quiet = TRUE)
teselas$GRID_ID <- 1:nrow(teselas)

r_files <- list.files(dir_aoh_b, pattern = "_AOH\\.tif$", full.names = TRUE)
if (length(r_files) == 0) stop("❌ No se encontraron rásters AOH en la carpeta especificada.")

ref          <- rast(r_files[1])
teselas_proj <- st_transform(teselas, crs(ref))
teselas_vect <- vect(teselas_proj)

# ------------------------------------------------------------------------------
# 8. PRECÁLCULO DE ÁREAS GLOBALES EN MEMORIA (ACELERA EL BUCLE PRINCIPAL)
# ------------------------------------------------------------------------------
cat("📦 Precalculando áreas globales de hábitat por especie...\n")
global_stats <- list()

for (f in r_files) {
  r     <- rast(f)
  r_bin <- ifel(r == 1, 1, NA)
  
  g_cells <- global(r_bin, "sum", na.rm = TRUE)[1, 1]
  global_stats[[basename(f)]] <- ifelse(is.na(g_cells), 0, g_cells)
}

# ------------------------------------------------------------------------------
# 9. BUCLE PRINCIPAL DE EVALUACIÓN POR TESELA (TODAS LAS TESELAS)
# ------------------------------------------------------------------------------
num_teselas      <- nrow(teselas_vect)
resultados_lista <- vector("list", length = num_teselas)

cat("🚀 Iniciando cálculo STAR + Riqueza para", num_teselas, "teselas...\n")

for (i in seq_len(num_teselas)) {
  
  poly     <- teselas_vect[i]
  poly_id  <- teselas_proj$GRID_ID[i]
  ext_poly <- ext(poly)
  
  # Imprimir avance en consola cada 100 teselas para no saturar la salida
  if (i %% 100 == 0 || i == 1) {
    cat("🧩 Progreso: Tesela", i, "/", num_teselas, "\n")
  }
  
  resultados_poly <- list()
  
  for (j in seq_along(r_files)) {
    r_file      <- r_files[j]
    spname_file <- basename(r_file)
    
    row_meta <- meta %>% filter(species_file == spname_file)
    if (nrow(row_meta) == 0) next
    
    peso <- row_meta$weight[1]
    if (is.na(peso) || peso == 0) next
    
    global_cells <- global_stats[[spname_file]]
    if (is.null(global_cells) || global_cells == 0) next
    
    r     <- rast(r_file)
    ext_r <- ext(r)
    
    # Filtro rápido BBOX: descartar especies fuera de la extensión del hexágono
    if (is.null(intersect(ext_poly, ext_r))) next
    
    r_bin  <- ifel(r == 1, 1, NA)
    r_crop <- tryCatch({ crop(r_bin, poly) }, error = function(e) NULL)
    if (is.null(r_crop)) next
    
    r_mask <- mask(r_crop, poly)
    
    overlap_cells <- global(r_mask, "sum", na.rm = TRUE)[1, 1]
    overlap_cells <- ifelse(is.na(overlap_cells), 0, overlap_cells)
    if (overlap_cells == 0) next
    
    presence     <- 1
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
      presence      = presence,
      START         = START,
      STAR_species  = STAR_species
    )
  }
  
  resultados_lista[[i]] <- bind_rows(resultados_poly)
}

# ------------------------------------------------------------------------------
# 10. CÁLCULO DE MÉTRICAS AGREGADAS, NORMALIZACIÓN E ÍNDICE HÍBRIDO
# ------------------------------------------------------------------------------
resultados_final <- bind_rows(resultados_lista)

if (nrow(resultados_final) == 0) {
  warning("⚠️ No se registraron solapamientos.")
  fusion <- data.frame(
    GRID_ID = teselas$GRID_ID,
    STAR_total = 0, richness = 0, richness_weighted = 0,
    STAR_norm = 0, richness_norm = 0, richness_weighted_norm = 0,
    STAR_RICH = 0
  )
} else {
  # 10.1 Métricas base por tesela
  STAR_por_tesela <- resultados_final %>%
    group_by(GRID_ID) %>%
    summarise(STAR_total = sum(STAR_species, na.rm = TRUE), .groups = "drop")
  
  riqueza_simple <- resultados_final %>%
    group_by(GRID_ID) %>%
    summarise(richness = sum(presence, na.rm = TRUE), .groups = "drop")
  
  riqueza_ponderada <- resultados_final %>%
    group_by(GRID_ID) %>%
    summarise(richness_weighted = sum(weight * presence, na.rm = TRUE), .groups = "drop")
  
  # 10.2 Unir métricas y reemplazar NAs por ceros
  fusion <- data.frame(GRID_ID = teselas$GRID_ID) %>%
    left_join(STAR_por_tesela, by = "GRID_ID") %>%
    left_join(riqueza_simple, by = "GRID_ID") %>%
    left_join(riqueza_ponderada, by = "GRID_ID") %>%
    mutate(
      STAR_total        = ifelse(is.na(STAR_total), 0, STAR_total),
      richness          = ifelse(is.na(richness), 0, richness),
      richness_weighted = ifelse(is.na(richness_weighted), 0, richness_weighted)
    )
  
  # 10.3 Normalización Min-Max [0, 1] respecto al máximo nacional
  max_star <- max(fusion$STAR_total, na.rm = TRUE)
  max_rich <- max(fusion$richness, na.rm = TRUE)
  max_rw   <- max(fusion$richness_weighted, na.rm = TRUE)
  
  fusion$STAR_norm              <- if (max_star > 0) fusion$STAR_total / max_star else 0
  fusion$richness_norm          <- if (max_rich > 0) fusion$richness / max_rich else 0
  fusion$richness_weighted_norm <- if (max_rw > 0) fusion$richness_weighted / max_rw else 0
  
  # 10.4 Índice Híbrido Compuesto (70% STAR + 30% Riqueza Ponderada)
  fusion$STAR_RICH <- (fusion$STAR_norm * 0.7) + (fusion$richness_weighted_norm * 0.3)
}

# ------------------------------------------------------------------------------
# 11. UNIÓN ESPACIAL Y EXPORTACIÓN MULTIFORMATO
# ------------------------------------------------------------------------------
teselas_STAR <- teselas %>% left_join(fusion, by = "GRID_ID")

# Exportar como GeoPackage (.gpkg) para conservar los nombres de columnas completos
st_write(teselas_STAR, out_gpkg_b, delete_dsn = TRUE, quiet = TRUE)

# Exportar también como Shapefile (.shp) y tabla detallada (.csv)
st_write(teselas_STAR, out_shp_b, delete_dsn = TRUE, quiet = TRUE)
write.csv(resultados_final, out_csv_b, row.names = FALSE)

cat("\n✅ Flujo B: Cálculo STAR + Riqueza completado exitosamente.\n")

# ------------------------------------------------------------------------------
# 12. CARTOGRAFÍA TEMÁTICA DE RIQUEZA PONDERADA (300 DPI)
# ------------------------------------------------------------------------------

# Discretizar los valores continuos de riqueza ponderada en 6 rangos de interpretación
teselas_STAR <- teselas_STAR %>%
  mutate(
    clase = cut(
      richness_weighted,
      breaks = c(-1, 0, 1600, 2200, 2600, 3600, max(richness_weighted, 4600, na.rm = TRUE)),
      include.lowest = TRUE,
      labels = c(
        "Sin especies (0)",
        "1 - 1600",
        "1600 - 2200",
        "2200 - 2600",
        "2600 - 3600",
        "> 3600"
      )
    )
  )

mapa <- ggplot(teselas_STAR) +
  geom_sf(aes(fill = clase), color = "black", linewidth = 0.05) +
  scale_fill_manual(
    values = c(
      "Sin especies (0)" = "#f7f7f7",
      "1 - 1600"         = "#d80027",
      "1600 - 2200"      = "#f4a582",
      "2200 - 2600"      = "#cccccc",
      "2600 - 3600"      = "#888888",
      "> 3600"           = "#333333"
    ),
    drop = FALSE,
    name = NULL
  ) +
  labs(title = "Riqueza Ponderada por Tesela (Piloto Colombia)") +
  theme_minimal() +
  theme(
    plot.title        = element_text(hjust = 0, size = 12, face = "bold"),
    legend.position   = "left",
    legend.key.height = unit(0.8, "cm"),
    legend.key.width  = unit(0.8, "cm"),
    panel.grid.major  = element_line(colour = "grey85", linewidth = 0.3),
    panel.background  = element_rect(fill = "white", colour = NA),
    plot.background   = element_rect(fill = "white", colour = NA)
  )

print(mapa)

# Guardar mapa en alta resolución
ggsave(
  filename = out_mapa_png_b,
  plot     = mapa,
  width    = 10,
  height   = 8,
  dpi      = 300,
  bg       = "white"
)
