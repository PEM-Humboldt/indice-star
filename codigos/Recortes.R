# ==============================================================================
# TÍTULO: Flujo de Preprocesamiento Espacial, Recorte de Modelos (SDM) y 
#         Cartografía de Áreas de Estudio (Colombia)
# DESCRIPCIÓN: Este script agrupa distintos flujos de trabajo geoespaciales:
#              1. Inspección visual de un ráster individual.
#              2. Recorte y remuestreo masivo usando otro ráster como plantilla.
#              3. Recorte masivo usando límites administrativos (GADM: Boyacá/Casanare).
#              4. Descarga y cálculo de áreas de municipios y polígonos locales.
#              5. Generación de mapa cartográfico base y exportación de shapefiles.
#              6. Recorte masivo robusto con validación de CRS y solape (Magdalena Medio).
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. CARGA DE LIBRERÍAS
# ------------------------------------------------------------------------------
library(terra)    # Procesamiento espacial de datos ráster y vectoriales
library(geodata)  # Descarga directa de límites administrativos globales (GADM)

# ==============================================================================
# SECCIÓN 1: VISUALIZACIÓN RÁPIDA DE UN RÁSTER DE PRUEBA
# ==============================================================================

# Cargar un archivo ráster individual (.tif) y desplegarlo en pantalla
r <- rast("ruta/a/carpeta/recortados/nombre_archivo_modelo.tif")
plot(r)

# ==============================================================================
# SECCIÓN 2: RECORTE Y REMUESTREO MASIVO USANDO UN RÁSTER MÁSCARA
# ==============================================================================

# Cargar el ráster que servirá como plantilla de extensión, resolución y proyección
mask_raster <- rast("ruta/a/carpeta/referencia/raster_mascara.tif")

# Definir directorio de entrada con los modelos originales y carpeta de salida
input_folder  <- "ruta/a/carpeta/modelos_originales"
output_folder <- "ruta/a/carpeta/modelos_recortados"
dir.create(output_folder, showWarnings = FALSE, recursive = TRUE)

# Listar todos los archivos GeoTIFF (.tif) en la carpeta de entrada
files <- list.files(input_folder, pattern = "\\.tif$", full.names = TRUE)

for (f in files) {
  
  r <- rast(f)
  
  # Reproyectar el modelo si su Sistema de Coordenadas (CRS) difiere de la máscara
  if (!crs(r) == crs(mask_raster)) {
    r <- project(r, mask_raster)
  }
  
  # Alinear resolución espacial y extensión exacta a la cuadrícula de la máscara
  r <- resample(r, mask_raster)
  
  # Enmascarar píxeles fuera del área válida del ráster de referencia
  r_masked <- mask(r, mask_raster)
  
  # Exportar ráster procesado agregando el prefijo "clip_"
  out_name <- file.path(output_folder, paste0("clip_", basename(f)))
  writeRaster(r_masked, out_name, overwrite = TRUE)
}

# ==============================================================================
# SECCIÓN 3: RECORTE MASIVO POR DEPARTAMENTOS (BOYACÁ Y CASANARE)
# ==============================================================================

# Descargar límites departamentales de Colombia (nivel 1) en carpeta temporal
colombia <- geodata::gadm(country = "COL", level = 1, path = tempdir())

# Inspeccionar nombres oficiales en la tabla de atributos (verifica tildes/ortografía)
unique(colombia$NAME_1)

# Filtrar departamentos de interés y disolver sus límites internos en un solo polígono
deps       <- colombia[colombia$NAME_1 %in% c("Boyaca", "Casanare"), ]
deps_union <- aggregate(deps)

# Configurar carpetas de entrada y salida para este recorte regional
input_folder  <- "ruta/a/carpeta/modelos_originales"
output_folder <- "ruta/a/carpeta/recortados_boyaca_casanare"
dir.create(output_folder, showWarnings = FALSE, recursive = TRUE)

files <- list.files(input_folder, pattern = "\\.tif$", full.names = TRUE)

for (f in files) {
  
  r <- rast(f)
  
  # Transformar el polígono al CRS del ráster (es más rápido que reproyectar el ráster)
  if (!crs(r) == crs(deps_union)) {
    deps_proj <- project(deps_union, crs(r))
  } else {
    deps_proj <- deps_union
  }
  
  # Ajustar extensión rectangular (crop) y recortar al contorno exacto (mask)
  r_crop   <- crop(r, deps_proj)
  r_masked <- mask(r_crop, deps_proj)
  
  out_name <- file.path(output_folder, paste0("clip_", basename(f)))
  writeRaster(r_masked, out_name, overwrite = TRUE)
}

# ==============================================================================
# SECCIÓN 4: EXTRACCIÓN DE MUNICIPIOS (GADM NIVEL 2) Y CÁLCULO DE SUPERFICIE
# ==============================================================================

# Descargar límites municipales de Colombia (nivel 2)
municipios <- geodata::gadm(country = "COL", level = 2, path = tempdir())

# Consultar nombres disponibles de departamentos y municipios
unique(municipios$NAME_1)
unique(municipios$NAME_2)

# Extraer polígono del municipio de Cubará (Boyacá)
cubara <- municipios[
  municipios$NAME_1 == "Boyacá" & municipios$NAME_2 == "Cubará",
]

# Extraer polígono del municipio de Aguazul (Casanare)
paz <- municipios[
  municipios$NAME_1 == "Casanare" & municipios$NAME_2 == "Aguazul",
]

# Visualización individual y combinada de ambos municipios
plot(cubara, col = "lightblue")
plot(paz, col = "lightgreen")

dos_municipios <- rbind(cubara, paz)
plot(dos_municipios, col = c("lightblue", "lightgreen"))

# Calcular superficie geométrica del polígono en kilómetros cuadrados
expanse(paz, unit = "km")

# Cargar un shapefile local del área de estudio y calcular su superficie
shape <- vect("ruta/a/carpeta/area_estudio/area_estudio.shp")
shape
expanse(shape, unit = "km")

# ==============================================================================
# SECCIÓN 5: COMPOSICIÓN CARTOGRÁFICA Y EXPORTACIÓN DE SHAPEFILES
# ==============================================================================

# Cargar shapefile local del área de estudio
shape <- vect("ruta/a/carpeta/area_estudio/area_estudio.shp")

# Obtener capas departamentales y municipales desde GADM
departamentos <- geodata::gadm(country = "COL", level = 1, path = tempdir())
deps          <- departamentos[departamentos$NAME_1 %in% c("Boyacá", "Casanare"), ]

municipios <- geodata::gadm(country = "COL", level = 2, path = tempdir())
cubara     <- municipios[municipios$NAME_1 == "Boyacá" & municipios$NAME_2 == "Cubará", ]
Monterrey  <- municipios[municipios$NAME_1 == "Casanare" & municipios$NAME_2 == "Monterrey", ]

# Calcular la extensión espacial envolvente que abarca todas las capas
e <- ext(rbind(shape, deps, cubara, Monterrey))

# Configurar lienzo gráfico y dibujar capas superpuestas
par(bg = "white")

plot(deps, ext = e + 0.3, col = gray.colors(2, alpha = 0.15), border = "gray50", lwd = 1.5)
plot(shape, add = TRUE, col = rgb(0, 0.6, 0, 0.25), border = "darkgreen", lwd = 2.5)
plot(cubara, add = TRUE, col = rgb(0, 0, 1, 0.30), border = "blue", lwd = 3)
plot(Monterrey, add = TRUE, col = rgb(1, 0, 0, 0.30), border = "red", lwd = 3)

# Añadir etiquetas sobre los centroides de municipios y departamentos
text(centroids(cubara), labels = "Cubará", col = "blue", font = 2, cex = 0.9)
text(centroids(Monterrey), labels = "Monterrey", col = "red", font = 2, cex = 0.9)
text(centroids(deps), labels = deps$NAME_1, col = "gray30", font = 2, cex = 1)

# Añadir leyenda cartográfica
legend(
  "bottomleft",
  legend = c("Área de estudio", "Cubará", "Monterrey"),
  fill   = c(rgb(0, 0.6, 0, 0.25), rgb(0, 0, 1, 0.30), rgb(1, 0, 0, 0.30)),
  border = c("darkgreen", "blue", "red"),
  bty    = "n",
  cex    = 0.9
)

# Exportar los polígonos municipales recortados como archivos Shapefile (.shp)
writeVector(cubara, "ruta/a/carpeta/salida/cubara.shp", overwrite = TRUE)
writeVector(Monterrey, "ruta/a/carpeta/salida/monterrey.shp", overwrite = TRUE)

# ==============================================================================
# SECCIÓN 6: RECORTE ROBUSTO CON VALIDACIÓN DE CRS Y SOLAPE (MAGDALENA MEDIO)
# ==============================================================================

# 1. Filtrar y unir departamentos del Magdalena Medio (asegúrate de tener 'colombia' cargado)
deps <- colombia[colombia$NAME_1 %in% c("Norte de Santander", "Santander", "Cesar"), ]
deps_union <- aggregate(deps)

# 2. Definir rutas genéricas de entrada y salida
input_folder  <- "ruta/a/carpeta/modelos_originales"
output_folder <- "ruta/a/carpeta/recortados_magdalena_medio"
dir.create(output_folder, showWarnings = FALSE, recursive = TRUE)

# 3. Listar todos los archivos GeoTIFF disponibles
files <- list.files(
  input_folder,
  pattern     = "\\.tif$",
  full.names  = TRUE,
  ignore.case = TRUE
)
cat("GeoTIFF encontrados:", length(files), "\n")

# 4. Procesar cada ráster con manejo de errores y validación geométrica
for (f in files) {
  
  cat("\n========================================\n")
  cat("Procesando:", basename(f), "\n")
  
  tryCatch({
    
    r <- rast(f)
    
    # Validar que el ráster tenga un Sistema de Coordenadas definido
    if (is.na(crs(r)) || crs(r) == "") {
      cat("ERROR: El raster NO tiene CRS\n")
      cat("Se omite:", basename(f), "\n")
      next
    }
    
    cat("CRS del raster:\n")
    print(crs(r))
    
    # Proyectar el polígono regional al sistema de coordenadas del ráster actual
    deps_proj <- project(deps_union, crs(r))
    
    # Imprimir extensiones espaciales para diagnóstico en consola
    cat("Extensión raster:\n")
    print(ext(r))
    cat("Extensión departamentos:\n")
    print(ext(deps_proj))
    
    # Verificar matemáticamente si los rectángulos envolventes (bounding boxes) se superponen
    e1 <- ext(r)
    e2 <- ext(deps_proj)
    
    overlap <- 
      e1$xmax >= e2$xmin &&
      e1$xmin <= e2$xmax &&
      e1$ymax >= e2$ymin &&
      e1$ymin <= e2$ymax
    
    if (!overlap) {
      cat("\n*** SIN INTERSECCIÓN ***\n")
      cat("El raster no cubre Norte de Santander/Santander/Cesar.\n")
      cat("Se omite:", basename(f), "\n")
      next
    }
    
    # Ejecutar recorte rectangular y aplicación de máscara poligonal
    r_crop   <- crop(r, deps_proj)
    r_masked <- mask(r_crop, deps_proj)
    
    # Guardar resultado en la carpeta de salida
    out_name <- file.path(output_folder, paste0("clip_", basename(f)))
    writeRaster(r_masked, out_name, overwrite = TRUE)
    
    cat("OK:", out_name, "\n")
    
  }, error = function(e) {
    cat("\n*** ERROR EN ARCHIVO ***\n")
    cat(basename(f), "\n")
    cat("Mensaje:", e$message, "\n")
  })
}
