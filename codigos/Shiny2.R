# ==============================================================================
# TÍTULO: Aplicación Web Interactiva (Shiny) para el Cálculo del Índice STAR
# DESCRIPCIÓN: Interfaz gráfica que permite cargar un polígono de Área de 
#              Interés (AOI) —ya sea mediante ruta local, carga de archivos 
#              Shapefile (.shp, .shx, .dbf, .prj) o un polígono de prueba— y 
#              calcular en tiempo real la contribución al índice STAR por 
#              especie desplegando los resultados en una tabla dinámica.
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. CARGA DE LIBRERÍAS
# ------------------------------------------------------------------------------
library(shiny)    # Framework para construir aplicaciones web interactivas en R
library(terra)    # Procesamiento espacial de datos ráster y vectoriales
library(sf)       # Lectura de archivos Shapefile y manejo de geometrías
library(dplyr)    # Filtrado, ordenamiento y manipulación de tablas
library(readr)    # Lectura rápida de archivos CSV
library(DT)       # Renderizado de tablas interactivas (DataTables) en Shiny
library(stringr)  # Manipulación de cadenas de texto

# ==============================================================================
# 1. FUNCIÓN MOTOR DE CÁLCULO ESPACIAL (BACKEND)
# ==============================================================================

#' Calcula el índice STAR para todas las especies dentro de un Área de Interés
#'
#' @param aoi Objeto espacial ('sf' o 'SpatVector') con el polígono de estudio.
#' @param usar_poligono_prueba Lógico. Si es TRUE, genera un rectángulo envolvente 
#'        automático basado en el ráster de referencia para pruebas rápidas.
#' @return Un data.frame con las métricas STAR desglosadas por especie.
calcular_star <- function(aoi = NULL, usar_poligono_prueba = FALSE) {
  
  # Rutas genéricas de los insumos base (carpeta de AOHs y tabla de categorías UICN)
  dir_aoh  <- "ruta/a/carpeta/AOH_Generados"
  csv_file <- "ruta/a/archivo/Especies_amenazadas.csv"
  
  # Cargar metadata delimitada por punto y coma
  meta <- read_delim(csv_file, delim = ";", show_col_types = FALSE)
  
  # Si la tabla no incluye la columna 'species_file', construirla automáticamente
  if (!"species_file" %in% colnames(meta)) {
    meta$species_file <- paste0(gsub(" ", "_", meta$Species), "_AOH.tif")
  }
  meta$species_file <- basename(meta$species_file)
  
  # Asignar ponderación estándar STAR según categoría de riesgo UICN
  iucn_weights <- c("LC" = 0, "NT" = 100, "VU" = 200, "EN" = 300, "CR" = 400)
  meta$weight  <- iucn_weights[meta$iucn_status]
  
  # Listar archivos ráster disponibles y definir el primero como plantilla espacial
  aoh_files <- list.files(dir_aoh, pattern = "_AOH\\.tif$", full.names = TRUE)
  if (length(aoh_files) == 0) stop("No se encontraron archivos AOH en la ruta configurada.")
  
  ref_raster <- rast(aoh_files[1])
  
  # ----------------------------------------------------------------------------
  # PREPARACIÓN Y REPROYECCIÓN DEL ÁREA DE INTERÉS (AOI)
  # ----------------------------------------------------------------------------
  if (usar_poligono_prueba || is.null(aoi)) {
    # Construir un polígono rectangular usando la extensión del ráster base
    e <- ext(ref_raster)
    poly_matrix <- matrix(c(
      e[1], e[3],
      e[2], e[3],
      e[2], e[4],
      e[1], e[4],
      e[1], e[3]
    ), ncol = 2, byrow = TRUE)
    aoi_vect <- vect(poly_matrix, type = "polygon", crs = crs(ref_raster))
    
  } else {
    # Convertir el objeto espacial cargado al formato SpatVector de 'terra'
    if (inherits(aoi, "sf")) {
      aoi_vect <- vect(aoi)
    } else if (inherits(aoi, "SpatVector")) {
      aoi_vect <- aoi
    } else {
      stop("Formato AOI no soportado (se requiere 'sf' o 'SpatVector').")
    }
    
    # Alinear el Sistema de Coordenadas (CRS) del AOI con los rásters AOH
    aoi_vect <- project(aoi_vect, crs(ref_raster))
  }
  
  results_list <- list()
  
  # ----------------------------------------------------------------------------
  # BUCLE DE EVALUACIÓN POR ESPECIE
  # ----------------------------------------------------------------------------
  for (i in seq_along(aoh_files)) {
    aoh_file       <- aoh_files[i]
    nombre_archivo <- basename(aoh_file)
    
    # Cruzar archivo con la tabla de metadata; omitir si no tiene registro
    row_meta <- meta %>% filter(species_file == nombre_archivo)
    if (nrow(row_meta) == 0) next
    
    r <- rast(aoh_file)
    
    # Alinear resolución y proyección con la plantilla si difieren
    if (!compareGeom(r, ref_raster, stopOnError = FALSE)) {
      r <- project(r, ref_raster)
      r <- resample(r, ref_raster, method = "near")
    }
    
    # Binarizar presencia (1 = hábitat idóneo, 0 = ausencia)
    r_bin <- r > 0
    
    # Contar total de celdas de hábitat global de la especie
    ca           <- freq(r_bin)
    global_cells <- ifelse(any(ca$value == 1, na.rm = TRUE), ca$count[ca$value == 1], 0)
    if (global_cells == 0) next
    
    # Recortar y enmascarar el AOH usando el polígono del usuario (AOI)
    r_crop   <- crop(r_bin, aoi_vect)
    r_masked <- mask(r_crop, aoi_vect)
    
    # Contar celdas de hábitat que caen dentro del AOI
    ca_crop       <- freq(r_masked)
    overlap_cells <- ifelse(any(ca_crop$value == 1, na.rm = TRUE), ca_crop$count[ca_crop$value == 1], 0)
    
    # Calcular proporción de rango (START) y puntaje STAR ponderado
    START        <- overlap_cells / global_cells
    STAR_species <- START * row_meta$weight[1]
    
    results_list[[i]] <- data.frame(
      especie       = row_meta$Species[1],
      iucn_status   = row_meta$iucn_status[1],
      weight        = row_meta$weight[1],
      global_celdas = global_cells,
      aoi_celdas    = overlap_cells,
      START         = START,
      STAR          = STAR_species
    )
  }
  
  # Consolidar lista en un único data.frame
  results <- bind_rows(results_list)
  return(results)
}

# ==============================================================================
# 2. INTERFAZ DE USUARIO (UI)
# ==============================================================================
ui <- fluidPage(
  titlePanel("STAR Calculator"),
  
  sidebarLayout(
    # Panel lateral con controles de entrada y ejecución
    sidebarPanel(
      h4("1. Carga mediante ruta local"),
      textInput("ruta_shp", "Ruta del archivo .shp", placeholder = "ruta/a/archivo/poligono.shp"),
      actionButton("load_ruta", "Cargar ruta"),
      
      hr(),
      h4("2. Subir Shapefile desde el navegador"),
      # Nota: Un Shapefile requiere seleccionar simultáneamente .shp, .shx, .dbf y .prj
      fileInput("shp_multi", "Seleccionar archivos del shapefile (.shp, .shx, .dbf, .prj)", multiple = TRUE),
      actionButton("load_upload", "Cargar archivos"),
      
      hr(),
      h4("3. Ejecución"),
      actionButton("run_star", "Calcular STAR", class = "btn-primary"),
      actionButton("run_prueba", "Polígono prueba")
    ),
    
    # Panel principal donde se despliega la tabla dinámica de resultados
    mainPanel(
      DTOutput("tabla")
    )
  )
)

# ==============================================================================
# 3. LÓGICA DEL SERVIDOR Y REACTIVIDAD (SERVER)
# ==============================================================================
server <- function(input, output, session) {
  
  # Variables reactivas para almacenar el polígono cargado y la tabla resultante
  aoi_data   <- reactiveVal(NULL)
  resultados <- reactiveVal(NULL)
  
  # ----------------------------------------------------------------------------
  # EVENTO A: Cargar Shapefile desde una ruta local escrita por el usuario
  # ----------------------------------------------------------------------------
  observeEvent(input$load_ruta, {
    req(input$ruta_shp)
    tryCatch({
      aoi <- st_read(input$ruta_shp, quiet = TRUE)
      aoi_data(aoi)
      showNotification("AOI cargado correctamente desde ruta local.", type = "message")
    }, error = function(e) {
      showNotification(paste("Error al leer ruta:", e$message), type = "error")
    })
  })
  
  # ----------------------------------------------------------------------------
  # EVENTO B: Cargar Shapefile subido mediante el selector de archivos web
  # ----------------------------------------------------------------------------
  observeEvent(input$load_upload, {
    req(input$shp_multi)
    files <- input$shp_multi
    
    # Shiny renombra archivos temporales; se copian con su nombre original para que 
    # st_read() pueda vincular los componentes .shp, .shx, .dbf y .prj entre sí
    temp  <- tempdir()
    paths <- file.path(temp, files$name)
    file.copy(files$datapath, paths, overwrite = TRUE)
    
    shp <- paths[grepl("\\.shp$", paths, ignore.case = TRUE)]
    if (length(shp) == 0) {
      showNotification("No se encontró ningún archivo con extensión .shp", type = "error")
      return()
    }
    
    aoi <- st_read(shp[1], quiet = TRUE)
    aoi_data(aoi)
    showNotification("AOI cargado correctamente desde archivos subidos.", type = "message")
  })
  
  # ----------------------------------------------------------------------------
  # EVENTO C: Ejecutar cálculo usando polígono de prueba automático
  # ----------------------------------------------------------------------------
  observeEvent(input$run_prueba, {
    res <- calcular_star(usar_poligono_prueba = TRUE)
    resultados(res)
  })
  
  # ----------------------------------------------------------------------------
  # EVENTO D: Ejecutar cálculo STAR sobre el AOI cargado por el usuario
  # ----------------------------------------------------------------------------
  observeEvent(input$run_star, {
    req(aoi_data())
    tryCatch({
      res <- calcular_star(aoi = aoi_data())
      resultados(res)
      showNotification(paste("Cálculo finalizado. Especies evaluadas:", nrow(res)), type = "message")
    }, error = function(e) {
      showNotification(paste("Error en el cálculo:", e$message), type = "error")
    })
  })
  
  # ----------------------------------------------------------------------------
  # RENDERIZADO DE TABLA INTERACTIVA
  # ----------------------------------------------------------------------------
  output$tabla <- renderDT({
    req(resultados())
    df <- resultados()
    
    if (!"aoi_celdas" %in% colnames(df)) {
      return(datatable(data.frame(Mensaje = "Sin resultados disponibles")))
    }
    
    # Filtrar especies presentes en el AOI y ordenar de mayor a menor contribución STAR
    df %>%
      filter(aoi_celdas > 0) %>%
      arrange(desc(STAR)) %>%
      datatable(options = list(pageLength = 15, scrollX = TRUE))
  })
}

# ==============================================================================
# 4. LANZAMIENTO DE LA APLICACIÓN
# ==============================================================================
shinyApp(ui, server)
