# ==============================================================================
# TÍTULO: Cálculo del Índice Híbrido STAR + Riqueza Ponderada y Cartografía
# DESCRIPCIÓN: Este script evalúa la biodiversidad amenazada por unidad espacial 
#              (teselas) en dos fases:
#              - FASE A (Cálculo espacial): Superpone los mapas de Área de 
#                Hábitat (AOH) con cada tesela para calcular el índice STAR, la 
#                riqueza simple, la riqueza ponderada por categoría UICN y un 
#                índice híbrido normalizado (70% STAR + 30% Riqueza Ponderada).
#              - FASE B (Cartografía): Carga el shapefile resultante, clasifica 
#                la riqueza ponderada en rangos discretos y exporta el mapa 
#                temático en alta resolución (.png).
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. CARGA DE LIBRERÍAS
# ------------------------------------------------------------------------------
library(terra)    # Procesamiento espacial de datos ráster y vectoriales
library(sf)       # Lectura, escritura y transformación de shapefiles
library(dplyr)    # Manipulación, agrupación y resumen de tablas de datos
library(readr)    # Lectura rápida de archivos planos (CSV)
library(ggplot2)  # Creación de cartografía temática
library(grid)     # Ajuste de unidades gráficas (tamaño de leyenda en mapas)

# ==============================================================================
# FASE A: CÁLCULO ESPACIAL DE STAR, RIQUEZA E ÍNDICE HÍBRIDO POR TESELA
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. CONFIGURACIÓN DE RUTAS DE ENTRADA Y SALIDA
# ------------------------------------------------------------------------------

# Carpeta con los mapas ráster binarios de Área de Hábitat (_AOH.tif)
dir_aoh <- "ruta/a/carpeta/AOH_Generados"

# Tabla CSV con la taxonomía, nombre de archivo y categoría UICN de cada especie
csv_file <- "ruta/a/archivo/Especies_amenazadas.csv"

# Shapefile con la grilla o polígonos de análisis (teselas)
aoi_file <- "ruta/a/archivo/grilla_teselas.shp"

# Rutas de salida para el shapefile enriquecido y la tabla detallada en CSV
out_shp_file <- "ruta/a/carpeta/salida/STAR_RICH_teselas.shp"
out_csv_file <- "ruta/a/carpeta/salida/STAR_RICH_detalle.csv"

# ------------------------------------------------------------------------------
# 2. CARGA DE METADATOS Y ASIGNACIÓN DE PESOS UICN
# ------------------------------------------------------------------------------

# Leer tabla maestra delimitada por punto y coma
meta <- read_delim(
  csv_file,
  delim = ";",
  show_col_types = FALSE
)

# Extraer únicamente el nombre base del archivo para cruzarlo con los rásters
meta$species_file <- basename(meta$species_file)

# Definir ponderación estándar STAR según categoría de riesgo UICN
iucn_weights <- c(
  "LC" = 0,    # Preocupación Menor (se excluye del análisis)
  "NT" = 100,  # Casi Amenazada
  "VU" = 200,  # Vulnerable
  "EN" = 300,  # En Peligro
  "CR" = 400   # En Peligro Crítico
)

# Asignar peso numérico a cada especie según su estado UICN
meta$weight <- iucn_weights[meta$iucn_status]

# ------------------------------------------------------------------------------
# 3. CARGA DE TESELAS Y LISTADO DE RÁSTERS AOH
# ------------------------------------------------------------------------------

# Cargar capa poligonal de teselas
teselas <- st_read(aoi_file, quiet = TRUE)

# Listar todos los archivos ráster de Área de Hábitat en el directorio
r_files <- list.files(
  dir_aoh,
  pattern = "_AOH\\.tif$",
  full.names = TRUE
)

# Detener ejecución si la carpeta está vacía o la ruta es incorrecta
if (length(r_files) == 0) {
  stop("❌ No se encontraron archivos _AOH.tif en la carpeta especificada.")
}

# Usar el primer ráster como plantilla de referencia para CRS y resolución
ref <- rast(r_files[1])

# Reproyectar las teselas al sistema de coordenadas del ráster de referencia
teselas <- st_transform(teselas, crs(ref))

# Convertir a SpatVector (terra) para agilizar las operaciones de recorte espacial
teselas_vect <- vect(teselas)

# ------------------------------------------------------------------------------
# 4. PRECÁLCULO DEL ÁREA GLOBAL DE HÁBITAT POR ESPECIE
# ------------------------------------------------------------------------------

cat("📦 Calculando áreas globales de hábitat por especie...\n")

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
  
  # Contar el total de celdas ocupadas por la especie en toda la extensión
  global_cells <- global(r_bin, "sum", na.rm = TRUE)[1, 1]
  global_stats[[basename(f)]] <- global_cells
}

# ------------------------------------------------------------------------------
# 5. BUCLE PRINCIPAL: EVALUACIÓN DE ESPECIES DENTRO DE CADA TESELA
# ------------------------------------------------------------------------------

# Pre-asignar lista vacía con longitud igual al número total de teselas
resultados_lista <- vector("list", length = nrow(teselas_vect))

# Bucle externo: iterar polígono por polígono
for (i in seq_len(nrow(teselas_vect))) {
  
  poly    <- teselas_vect[i]
  poly_id <- i
  
  cat("\n🧩 Tesela", i, "/", nrow(teselas_vect), "\n")
  
  resultados_poly <- list()
  
  # Bucle interno: evaluar cada especie sobre la tesela 'i'
  for (j in seq_along(r_files)) {
    
    r_file      <- r_files[j]
    spname_file <- basename(r_file)
    
    # Buscar metadatos de la especie; omitir si no está listada o si es LC (peso 0)
    row_meta <- meta %>% filter(species_file == spname_file)
    if (nrow(row_meta) == 0) next
    
    peso <- row_meta$weight[1]
    if (is.na(peso) || peso == 0) next
    
    # Cargar ráster AOH y alinear geometría si es necesario
    r <- rast(r_file)
    if (!compareGeom(r, ref, stopOnError = FALSE)) {
      r <- project(r, ref, method = "near")
      r <- resample(r, ref, method = "near")
    }
    
    # Binarizar presencia (1) y recuperar área global precalculada
    r_bin        <- ifel(r == 1, 1, NA)
    global_cells <- global_stats[[spname_file]]
    if (is.na(global_cells) || global_cells == 0) next
    
    # Recortar al rectángulo envolvente (crop) y al contorno exacto de la tesela (mask)
    r_crop <- crop(r_bin, poly)
    r_mask <- mask(r_crop, poly)
    
    # Contar celdas de hábitat de la especie dentro de la tesela actual
    overlap_cells <- global(r_mask, "sum", na.rm = TRUE)[1, 1]
    overlap_cells <- ifelse(is.na(overlap_cells), 0, overlap_cells)
    
    # Calcular presencia binaria, proporción de hábitat (START) y puntaje STAR
    presence     <- ifelse(overlap_cells > 0, 1, 0)
    START        <- overlap_cells / global_cells
    STAR_species <- START * peso
    
    # Registrar métricas de la interacción especie-tesela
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
  
  # Consolidar todas las especies evaluadas dentro de la tesela 'i'
  resultados_lista[[i]] <- bind_rows(resultados_poly)
}

# Unir resultados de todas las teselas en una tabla maestra detallada
resultados_final <- bind_rows(resultados_lista)

# ------------------------------------------------------------------------------
# 6. AGREGACIÓN DE MÉTRICAS POR TESELA E ÍNDICE HÍBRIDO
# ------------------------------------------------------------------------------

# 6.1 Índice STAR total acumulado por tesela
STAR_por_tesela <- resultados_final %>%
  group_by(GRID_ID) %>%
  summarise(STAR_total = sum(STAR_species, na.rm = TRUE), .groups = "drop")

# 6.2 Riqueza simple (número de especies amenazadas presentes)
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

# 6.5 Normalizar métricas al rango [0, 1] dividiendo por su valor máximo
fusion$STAR_norm              <- fusion$STAR_total / max(fusion$STAR_total, na.rm = TRUE)
fusion$richness_norm          <- fusion$richness / max(fusion$richness, na.rm = TRUE)
fusion$richness_weighted_norm <- fusion$richness_weighted / max(fusion$richness_weighted, na.rm = TRUE)

# 6.6 Calcular Índice Híbrido (ponderación: 70% STAR + 30% Riqueza Ponderada)
fusion$STAR_RICH <- (fusion$STAR_norm * 0.7) + (fusion$richness_weighted_norm * 0.3)

# ------------------------------------------------------------------------------
# 7. UNIÓN ESPACIAL Y EXPORTACIÓN DE RESULTADOS
# ------------------------------------------------------------------------------

# Asignar identificador secuencial y unir atributos calculados al shapefile
teselas$GRID_ID <- 1:nrow(teselas)
teselas_STAR    <- teselas %>% left_join(fusion, by = "GRID_ID")

# Exportar Shapefile enriquecido y tabla CSV detallada
st_write(teselas_STAR, out_shp_file, delete_dsn = TRUE, quiet = TRUE)
write.csv(resultados_final, out_csv_file, row.names = FALSE)

cat("\n✅ Cálculo de STAR + riqueza completado exitosamente.\n")

# ==============================================================================
# FASE B: CARTOGRAFÍA TEMÁTICA DE RIQUEZA PONDERADA POR TESELA
# ==============================================================================

# ------------------------------------------------------------------------------
# 8. LECTURA DE SHAPEFILE Y CLASIFICACIÓN POR RANGOS
# ------------------------------------------------------------------------------

# Cargar shapefile resultante
teselas_mapa <- st_read(out_shp_file, quiet = TRUE)

# Nota técnica: Al guardar como Shapefile (.shp), ESRI recorta los nombres de 
# campo a 10 caracteres, por lo que 'richness_weighted' pasa a llamarse 'rchnss_w'.
names(teselas_mapa)

# Discretizar los valores continuos de riqueza ponderada en 5 intervalos
teselas_mapa <- teselas_mapa %>%
  mutate(
    clase = cut(
      rchnss_w,
      breaks = c(0, 1600, 2200, 2600, 3600, 4600),
      include.lowest = TRUE,
      labels = c(
        "0 - 1600",
        "1600 - 2200",
        "2200 - 2600",
        "2600 - 3600",
        "3600 - 4600"
      )
    )
  )

# ------------------------------------------------------------------------------
# 9. CONSTRUCCIÓN Y EXPORTACIÓN DEL MAPA FINAL (300 DPI)
# ------------------------------------------------------------------------------

mapa <- ggplot(teselas_mapa) +
  geom_sf(
    aes(fill = clase),
    color = "black",
    linewidth = 0.05
  ) +
  scale_fill_manual(
    values = c(
      "0 - 1600"    = "#d80027",
      "1600 - 2200" = "#f4a582",
      "2200 - 2600" = "#f7f7f7",
      "2600 - 3600" = "#bdbdbd",
      "3600 - 4600" = "#4d4d4d"
    ),
    drop = FALSE,
    name = NULL
  ) +
  labs(title = "Riqueza ponderada por tesela") +
  theme_minimal() +
  theme(
    plot.title       = element_text(hjust = 0, size = 12, face = "plain"),
    legend.position  = "left",
    legend.key.height = unit(0.8, "cm"),
    legend.key.width  = unit(0.8, "cm"),
    panel.grid.major = element_line(colour = "grey85", linewidth = 0.3),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background  = element_rect(fill = "white", colour = NA)
  )

# Desplegar mapa en el visor de R
print(mapa)

# Guardar mapa en alta resolución
ggsave(
  filename = "ruta/a/carpeta/salida/Mapa_riqueza.png",
  plot     = mapa,
  width    = 10,
  height   = 7,
  dpi      = 300,
  bg       = "white"
)
