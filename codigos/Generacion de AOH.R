# ==============================================================================
# TÍTULO: Generación de Áreas de Hábitat (AOH) a partir de Modelos de 
#         Distribución de Especies (SDM) - Región Piedemonte Meta
# DESCRIPCIÓN: Este script lee archivos ráster (.tif) de idoneidad de hábitat 
#              (provenientes de Biomodelos), limpia los nombres científicos de 
#              las especies, binariza los mapas utilizando el percentil 70 como 
#              umbral de corte y exporta los AOH resultantes junto con un 
#              reporte estadístico en CSV.
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. CARGA DE LIBRERÍAS
# ------------------------------------------------------------------------------
library(terra)    # Manipulación eficiente de datos espaciales ráster
library(dplyr)    # Operador pipe (%>%) y manipulación de data frames
library(readr)    # Lectura rápida de archivos planos (CSV)
library(stringr)  # Limpieza y manipulación de cadenas de texto con regex

# ------------------------------------------------------------------------------
# PARTE 1: CONFIGURACIÓN DE RUTAS Y DIRECTORIOS
# ------------------------------------------------------------------------------

# Directorio de entrada: contiene los SDM recortados para el Piedemonte del Meta
dir_sdm <- "recortados_MM" 

# Directorio de salida: donde se almacenarán los ráster AOH binarizados
# Nota: El "/" inicial apunta a la raíz del disco (ej. C:/). Si deseas que sea 
# una subcarpeta dentro de tu proyecto actual, quita el primer "/" ("AOH_Generados_MM/")
dir_aoh <- "/AOH_Generados_MM/"  

# Verificar si la carpeta de salida existe; si no, crearla automáticamente
if (!dir.exists(dir_aoh)) {
  dir.create(dir_aoh, recursive = TRUE)
  cat("📁 Carpeta creada para AOHs:", dir_aoh, "\n")
}

# Archivo de metadatos de especies (disponible para futuras validaciones o cruces)
csv_file <- "Especies_MM.csv" 

# ------------------------------------------------------------------------------
# PARTE 2: EXPLORACIÓN Y LISTADO DE ARCHIVOS RÁSTER (SDM)
# ------------------------------------------------------------------------------

cat("\n", paste(rep("=", 60), collapse = ""), "\n", sep="")
cat("🔍 BUSCANDO ARCHIVOS SDM EN PIEDEMONTEMETA\n")
cat(paste(rep("=", 60), collapse = ""), "\n")

# Obtener la ruta completa de todos los archivos con extensión .tif
archivos_sdm <- list.files(
  path = dir_sdm, 
  pattern = "\\.tif$",   # Expresión regular: asegura que termine exactamente en .tif
  full.names = TRUE      # Devuelve la ruta completa necesaria para leer el ráster
)

cat("Total archivos .tif encontrados:", length(archivos_sdm), "\n")

# Vista previa de los primeros 10 archivos para verificar que la ruta sea correcta
cat("\nPrimeros 10 archivos:\n")
for (i in 1:min(10, length(archivos_sdm))) {
  cat(sprintf("  %d. %s\n", i, basename(archivos_sdm[i])))
}

# ------------------------------------------------------------------------------
# PARTE 3: SELECCIÓN DE ARCHIVOS A PROCESAR
# ------------------------------------------------------------------------------

# Se asigna el vector completo; este paso permite filtrar un subconjunto 
# fácilmente en el futuro si se requieren pruebas piloto (ej. archivos_sdm[1:5])
archivos_principales <- archivos_sdm

cat("\n", paste(rep("-", 40), collapse = ""), "\n")
cat("Archivos a procesar:", length(archivos_principales), "\n")

# ------------------------------------------------------------------------------
# PARTE 4: FUNCIÓN DE LIMPIEZA Y ESTANDARIZACIÓN TAXONÓMICA
# ------------------------------------------------------------------------------

#' Extrae y estandariza el nombre científico desde el nombre de archivo de Biomodelos
#'
#' @param nombre_archivo Cadena de texto con el nombre base del archivo (ej. "V1_Eira_barbara_MAXENT.tif")
#' @return Cadena de texto con el nombre científico limpio (ej. "Eira barbara")
extraer_nombre_especie <- function(nombre_archivo) {
  
  # 1. Limpieza general mediante expresiones regulares (elimina prefijos/sufijos técnicos)
  nombre_limpio <- nombre_archivo %>%
    str_replace_all("\\.tif$", "") %>%                          # Quita extensión
    str_replace_all("^V[0-9]_", "") %>%                         # Quita versión (ej. "V1_")
    str_replace_all("_todos_|_foto_", "_") %>%                  # Quita etiquetas de origen de datos
    str_replace_all("_MAXENT$|_BRT$|_RF$|_MaxEnt$", "") %>%     # Quita algoritmo de modelado
    str_replace_all("_", " ")                                   # Reemplaza guiones bajos por espacios
  
  # 2. Diccionario de validación taxonómica (prioriza coincidencias exactas de especies clave)
  correcciones <- c(
    "Aramides cajaneus" = "Aramides cajaneus",
    "Arremon taciturnus" = "Arremon taciturnus",
    "Arremonops conirostris" = "Arremonops conirostris",
    "Basileuterus culicivorus" = "Basileuterus culicivorus",
    "Bos taurus" = "Bos taurus",
    "Bubulcus ibis" = "Bubulcus ibis",
    "Cabassous unicinctus" = "Cabassous unicinctus",
    "Canis lupus familiaris" = "Canis lupus familiaris",
    "Canis familiaris" = "Canis familiaris",
    "Cantorchilus leucotis" = "Cantorchilus leucotis",
    "Catharus ustulatus" = "Catharus ustulatus",
    "Cerdocyon thous" = "Cerdocyon thous",
    "Coendou prehensilis" = "Coendou prehensilis",
    "Crotophaga ani" = "Crotophaga ani",
    "Crotophaga major" = "Crotophaga major",
    "Crypturellus cinereus" = "Crypturellus cinereus",
    "Crypturellus soui" = "Crypturellus soui",
    "Cuniculus paca" = "Cuniculus paca",
    "Cyanocorax violaceus" = "Cyanocorax violaceus",
    "Dasyprocta fuliginosa" = "Dasyprocta fuliginosa",
    "Dasypus novemcinctus" = "Dasypus novemcinctus",
    "Dendrocincla fuliginosa" = "Dendrocincla fuliginosa",
    "Didelphis canus" = "Didelphis canus",
    "Didelphis marsupialis" = "Didelphis marsupialis",
    "Eira barbara" = "Eira barbara",
    "Equus caballus" = "Equus caballus",
    "Felis catus" = "Felis catus",
    "Gallus gallus" = "Gallus gallus",
    "Geotrygon montana" = "Geotrygon montana",
    "Gymnomystax mexicanus" = "Gymnomystax mexicanus",
    "Iguana iguana" = "Iguana iguana",
    "Leopardus pardalis" = "Leopardus pardalis",
    "Leopardus wiedii" = "Leopardus wiedii",
    "Leptotila rufaxilla" = "Leptotila rufaxilla",
    "Leptotila verreauxi" = "Leptotila verreauxi",
    "Mesembrinibis cayennensis" = "Mesembrinibis cayennensis",
    "Momotus momota" = "Momotus momota",
    "Myrmecophaga tridactyla" = "Myrmecophaga tridactyla",
    "Myrmoborus myotherinus" = "Myrmoborus myotherinus",
    "Nasua nasua" = "Nasua nasua",
    "Nyctidromus albicollis" = "Nyctidromus albicollis",
    "Odocoileus cariacou" = "Odocoileus cariacou",
    "Odocoileus virginianus" = "Odocoileus virginianus",
    "Ortalis guttata" = "Ortalis guttata",
    "Penelope jacquacu" = "Penelope jacquacu",
    "Philander opossum" = "Philander opossum",
    "Phimosus infuscatus" = "Phimosus infuscatus",
    "Procyon cancrivorus" = "Procyon cancrivorus",
    "Psarocolius decumanus" = "Psarocolius decumanus",
    "Rupornis magnirostris" = "Rupornis magnirostris",
    "Saimiri sciureus" = "Saimiri sciureus",
    "Saltator maximus" = "Saltator maximus",
    "Sapajus apella" = "Sapajus apella",
    "Sciurus granatensis" = "Sciurus granatensis",
    "Syrigma sibilatrix" = "Syrigma sibilatrix",
    "Tamandua tetradactyla" = "Tamandua tetradactyla",
    "Turdus ignobilis" = "Turdus ignobilis",
    "Turdus leucomelas" = "Turdus leucomelas",
    "Turdus nudigenis" = "Turdus nudigenis",
    "Ardea alba" = "Ardea alba",
    "Burhinus bistriatus" = "Burhinus bistriatus",
    "Caracara cheriway" = "Caracara cheriway",
    "Galictis vittata" = "Galictis vittata",
    "Milvago chimachima" = "Milvago chimachima",
    "Odontophorus gujanensis" = "Odontophorus gujanensis",
    "Patagioenas cayennensis" = "Patagioenas cayennensis",
    "Phaethornis griseogularis" = "Phaethornis griseogularis",
    "Ramphocelus carbo" = "Ramphocelus carbo",
    "Vanellus chilensis" = "Vanellus chilensis"
  )
  
  # 3. Buscar si el nombre de archivo contiene alguna especie del diccionario
  for (patron in names(correcciones)) {
    patron_sin_espacios <- gsub(" ", "_", patron)
    if (grepl(patron_sin_espacios, nombre_archivo, ignore.case = TRUE)) {
      return(correcciones[patron])
    }
  }
  
  # Si no está en el diccionario, devuelve el resultado de la limpieza por regex
  return(nombre_limpio)
}

# ------------------------------------------------------------------------------
# PARTE 5: PROCESAMIENTO ITERATIVO Y GENERACIÓN DE AOHs
# ------------------------------------------------------------------------------

cat("\n", paste(rep("=", 60), collapse = ""), "\n", sep="")
cat("🌍 GENERANDO AOHs (Percentil 70%)\n")
cat(paste(rep("=", 60), collapse = ""), "\n")

# Inicializar tabla vacía para almacenar la bitácora de ejecución
registro_aoh <- data.frame()

for (i in 1:length(archivos_principales)) {
  
  ruta_sdm <- archivos_principales[i]
  nombre_archivo <- basename(ruta_sdm)
  nombre_especie <- extraer_nombre_especie(nombre_archivo)
  
  cat(sprintf("\n[%d/%d] Procesando: %s\n", i, length(archivos_principales), nombre_archivo))
  cat(sprintf("  Especie: %s\n", nombre_especie))
  
  # Cargar el ráster con manejo de errores (evita que el bucle se detenga si un archivo está corrupto)
  sdm <- try(rast(ruta_sdm))
  if (inherits(sdm, "try-error")) {
    cat("  ❌ Error al leer el archivo. Saltando al siguiente...\n")
    next
  }
  
  # Imprimir metadatos espaciales básicos en consola
  cat(sprintf("  Dimensiones: %d x %d celdas\n", ncol(sdm), nrow(sdm)))
  cat(sprintf("  Resolución: %.4f\n", mean(res(sdm))))
  
  # Calcular el umbral de corte (percentil 70 de los valores de idoneidad del ráster)
  vals <- values(sdm)
  thr <- quantile(vals, 0.7, na.rm = TRUE)
  cat(sprintf("  Threshold (70%%): %.4f\n", thr))
  
  # Binarizar el mapa: 1 = hábitat idóneo (presencia), 0 = no idóneo (ausencia)
  aoh <- sdm >= thr
  aoh <- as.numeric(aoh) # Convierte valores lógicos (TRUE/FALSE) a numéricos (1/0)
  
  # Contar el total de píxeles con presencia (valor == 1)
  freq_aoh <- freq(aoh)
  # Nota: freq() ordena los valores ascendentemente; la fila 1 suele ser 0 y la fila 2 es 1
  celdas_presencia <- ifelse(nrow(freq_aoh) > 1, freq_aoh[2, 2], 0)
  cat(sprintf("  Celdas con presencia: %s\n", format(celdas_presencia, big.mark = ",")))
  
  # Construir ruta de salida estandarizada (ej. "Eira_barbara_AOH.tif")
  nombre_aoh <- paste0(gsub(" ", "_", nombre_especie), "_AOH.tif")
  ruta_aoh <- file.path(dir_aoh, nombre_aoh)
  
  # Exportar el ráster binario a disco
  writeRaster(aoh, ruta_aoh, overwrite = TRUE)
  cat(sprintf("  ✅ AOH guardado: %s\n", nombre_aoh))
  
  # Añadir métricas de esta especie a la bitácora general
  registro_aoh <- rbind(registro_aoh, data.frame(
    archivo_original = nombre_archivo,
    especie = nombre_especie,
    archivo_aoh = nombre_aoh,
    ruta_aoh = ruta_aoh,
    celdas_presencia = celdas_presencia,
    threshold = thr,
    fecha_generacion = Sys.time(),
    stringsAsFactors = FALSE
  ))
}

# ------------------------------------------------------------------------------
# PARTE 6: EXPORTACIÓN DE BITÁCORA Y RESUMEN EN CONSOLA
# ------------------------------------------------------------------------------

cat("\n", paste(rep("=", 60), collapse = ""), "\n", sep="")
cat("📊 RESUMEN FINAL\n")
cat(paste(rep("=", 60), collapse = ""), "\n")

# Guardar el dataframe de metadatos y resultados en formato CSV
registro_file <- file.path(dir_aoh, "Registro_AOHs_Completo.csv")
write.csv(registro_aoh, registro_file, row.names = FALSE)

# Imprimir estadísticas globales de la corrida
cat("\n✅ PROCESO COMPLETADO\n")
cat(paste(rep("-", 40), collapse = ""), "\n")
cat("Total archivos procesados:", nrow(registro_aoh), "\n")
cat("AOHs generados en:", dir_aoh, "\n")
cat("Registro guardado en:", registro_file, "\n")

# Desplegar lista detallada de especies procesadas y su conteo de píxeles
cat("\n📁 AOHS GENERADOS:\n")
cat(paste(rep("-", 40), collapse = ""), "\n")
for (i in 1:nrow(registro_aoh)) {
  cat(sprintf("%3d. %s → %s celdas\n", 
              i, 
              registro_aoh$especie[i],
              format(registro_aoh$celdas_presencia[i], big.mark = ",")))
}

cat("\n", paste(rep("=", 60), collapse = ""), "\n", sep="")
