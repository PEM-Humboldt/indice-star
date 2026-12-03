# ==============================================================================
# TÍTULO: Generación de Grilla Hexagonal de Análisis Espacial (50 km) - Colombia
# DESCRIPCIÓN: Este script carga el límite geográfico de Colombia (terrestre y 
#              marítimo), lo reproyecta a un sistema de coordenadas planas en 
#              metros (MAGNA-SIRGAS / Origen Nacional - EPSG:9377), construye una 
#              malla hexagonal regular de 50 km de ancho, filtra únicamente las 
#              celdas que se superponen con el territorio nacional y exporta el 
#              resultado como Shapefile (.shp).
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. CARGA DE LIBRERÍAS
# ------------------------------------------------------------------------------
library(sf)     # Lectura, reproyección, generación de mallas y escritura vectorial
library(dplyr)  # Manipulación tabular y asignación de identificadores secuenciales

# ------------------------------------------------------------------------------
# 1. CONFIGURACIÓN DE RUTAS DE ENTRADA Y SALIDA
# ------------------------------------------------------------------------------

# Shapefile con el polígono límite de Colombia (terrestre y marítimo)
ruta_colombia_shp <- "ruta/a/carpeta/limites/colombia_terrestre_maritimo.shp"

# Ruta de salida donde se guardará la grilla hexagonal generada
ruta_salida_shp   <- "ruta/a/carpeta/salida/teselas_hexagonos_colombia_50km.shp"

# ------------------------------------------------------------------------------
# 2. CARGA Y REPROYECCIÓN A COORDENADAS PLANAS (METROS)
# ------------------------------------------------------------------------------

# Leer capa vectorial de Colombia en memoria
colombia <- st_read(ruta_colombia_shp, quiet = TRUE)

# Reproyectar a EPSG:9377 (MAGNA-SIRGAS / Origen Nacional de Colombia)
# Nota: Es indispensable usar un CRS proyectado en metros para que 'cellsize' 
# represente distancias métricas reales y los hexágonos sean regulares.
colombia_flat <- st_transform(colombia, crs = 9377)

# ------------------------------------------------------------------------------
# 3. CONSTRUCCIÓN DE LA CUADRÍCULA HEXAGONAL REGULAR
# ------------------------------------------------------------------------------

# Generar malla sobre la extensión envolvente (bounding box) de Colombia:
# - cellsize = 50000: distancia en metros entre lados opuestos del hexágono (50 km)
# - square = FALSE: indica geometría hexagonal en lugar de celdas cuadradas
grid_hex <- st_make_grid(
  x        = colombia_flat,
  cellsize = 50000,
  square   = FALSE
)

# Convertir la lista de geometrías ('sfc') a un objeto espacial tabular ('sf')
# y crear un identificador único secuencial ('tile_id') para cada hexágono
grid_hex_sf <- st_sf(geometry = grid_hex) %>%
  mutate(tile_id = row_number())

# ------------------------------------------------------------------------------
# 4. FILTRADO ESPACIAL Y EXPORTACIÓN DE RESULTADOS
# ------------------------------------------------------------------------------

# Conservar únicamente los hexágonos que tienen intersección espacial con 
# el polígono de Colombia (descarta celdas vacías sobre océanos externos)
teselas_hex_colombia <- st_filter(grid_hex_sf, colombia_flat)

# Exportar la grilla hexagonal filtrada en formato Shapefile (.shp)
# (delete_layer = TRUE sobrescribe el archivo si ya existe en la ruta de salida)
st_write(
  obj          = teselas_hex_colombia,
  dsn          = ruta_salida_shp,
  delete_layer = TRUE
)

