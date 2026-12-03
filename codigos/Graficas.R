# ==============================================================================
# TÍTULO: Análisis de Estado de Conservación y Endemismo Taxonómico (Listado MM)
# DESCRIPCIÓN: Este script procesa el listado de especies, estandariza y 
#              completa la clasificación taxonómica (Clase a partir de Orden), 
#              recodifica las categorías de amenaza global (UICN) y nacional 
#              (Resolución 0126 de 2024 - MADS), y genera un conjunto de 8 
#              gráficos estadísticos en alta resolución (.png).
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. CARGA DE LIBRERÍAS
# ------------------------------------------------------------------------------
library(tidyverse)  # Conjunto de paquetes para ciencia de datos (dplyr, ggplot2, forcats, etc.)
library(readr)      # Lectura eficiente de archivos delimitados (CSV)
library(stringi)    # Normalización de caracteres especiales y tildes (Latin-ASCII)

# ------------------------------------------------------------------------------
# PARTE 1: IMPORTACIÓN Y LIMPIEZA TAXONÓMICA (LLENADO DE CLASE)
# ------------------------------------------------------------------------------

# Leer el archivo CSV respetando el separador (;) y la codificación Latin1 (tildes/ñ)
df <- read_delim(
  "Listado_MM.csv",
  delim = ";",
  locale = locale(encoding = "Latin1")
)

# Eliminar espacios en blanco accidentales al inicio o final de Orden y Clase
df <- df %>%
  mutate(
    Orden = str_trim(Orden),
    Clase = str_trim(Clase)
  )

# Imputar valores faltantes en 'Clase' deduciéndolos a partir del 'Orden' taxonómico
df <- df %>%
  mutate(
    Clase = case_when(
      # INSECTOS (Insecta)
      Orden %in% c("Lepidoptera", "Coleoptera", "Odonata", "Hymenoptera", 
                   "Diptera", "Hemiptera", "Trichoptera", "Ephemeroptera", 
                   "Plecoptera", "Orthoptera", "Blattodea", "Megaloptera") ~ "Insecta",
      
      # ARÁCNIDOS (Arachnida)
      Orden %in% c("Araneae", "Scorpiones", "Opiliones", "Acari") ~ "Arachnida",
      
      # PECES ÓSEOS (Actinopterygii)
      Orden %in% c("Siluriformes", "Characiformes", "Gymnotiformes", 
                   "Perciformes", "Cichliformes", "Cyprinodontiformes", 
                   "Synbranchiformes", "Atheriniformes", "Beloniformes") ~ "Actinopterygii",
      
      # PECES CARTILAGINOSOS (Chondrichthyes)
      Orden %in% c("Myliobatiformes", "Rhinopristiformes", "Squaliformes") ~ "Chondrichthyes",
      
      # MAMÍFEROS (Mammalia)
      Orden %in% c("Carnivora", "Cetartiodactyla", "Sirenia", "Rodentia", 
                   "Chiroptera", "Didelphimorphia", "Pilosa", "Cingulata", "Primates") ~ "Mammalia",
      
      # AVES (Aves)
      Orden %in% c("Passeriformes", "Anseriformes", "Pelecaniformes", "Charadriiformes", 
                   "Cathartiformes", "Accipitriformes", "Columbiformes", "Piciformes", 
                   "Psittaciformes", "Caprimulgiformes", "Strigiformes") ~ "Aves",
      
      # REPTILES (Reptilia)
      Orden %in% c("Squamata", "Testudines", "Crocodilia") ~ "Reptilia",
      
      # ANFIBIOS (Amphibia)
      Orden %in% c("Anura", "Caudata", "Gymnophiona") ~ "Amphibia",
      
      # MOLUSCOS (Gastropoda / Bivalvia)
      Orden %in% c("Architaenioglossa", "Hygrophila", "Unionida") ~ "Gastropoda",
      
      # Si no coincide con los órdenes listados, conservar el dato original si existe
      !is.na(Clase) & Clase != "" ~ Clase,
      TRUE ~ NA_character_
    )
  )

# Control de calidad: verificar conteo por Clase y detectar si quedaron NAs
table(df$Clase, useNA = "always")

# ------------------------------------------------------------------------------
# PARTE 2: RECODIFICACIÓN DE VARIABLES DE CONSERVACIÓN Y ENDEMISMO
# ------------------------------------------------------------------------------

# Partimos del dataframe ya limpio y con las Clases completadas
datos <- df %>%
  mutate(
    # Normalizar texto de endemismo quitando tildes y espacios extra para evitar errores de coincidencia
    Endemica_limpia = trimws(stri_trans_general(Endemica, "Latin-ASCII")),
    
    # 1. Variable binaria de endemismo
    endemica_cat = case_when(
      Endemica_limpia == "Endemica" ~ "Endémica",
      TRUE ~ "No endémica"
    ),
    
    # 2. Variable binaria de amenaza global (criterio UICN: CR, EN o VU)
    Amenazada_Global = if_else(
      Amenazada_Global_IUCN %in% c("CR_IUCN", "EN_IUCN", "VU_IUCN"),
      "Amenazada",
      "No amenazada"
    ),
    
    # 3. Variable binaria de amenaza nacional (Resolución 0126 MADS)
    # Nota: Verifica si en tu CSV original los valores vienen como "CR" o "CR_MADS"
    Amenazada_Nacional = if_else(
      Amenazada_Nacional_Res_0126 %in% c("CR", "EN", "VU", "CR_MADS", "EN_MADS", "VU_MADS"),
      "Amenazada",
      "No amenazada"
    ),
    
    # 4. Estandarización de siglas UICN (eliminando sufijo "_IUCN")
    uicn_cat = case_when(
      Amenazada_Global_IUCN == "CR_IUCN" ~ "CR",
      Amenazada_Global_IUCN == "EN_IUCN" ~ "EN",
      Amenazada_Global_IUCN == "VU_IUCN" ~ "VU",
      Amenazada_Global_IUCN == "NT_IUCN" ~ "NT",
      Amenazada_Global_IUCN == "LC_IUCN" ~ "LC",
      Amenazada_Global_IUCN == "DD_IUCN" ~ "DD",
      TRUE ~ "No evaluada"
    ),
    
    # 5. Subconjunto UICN para análisis focalizado (excluye DD, LC y No evaluadas)
    uicn_cat_filtrada = if_else(
      uicn_cat %in% c("DD", "No evaluada", "LC"),
      NA_character_,
      uicn_cat
    ),
    
    # 6. Estandarización de categorías nacionales (Resolución 0126 MADS)
    res_cat = case_when(
      Amenazada_Nacional_Res_0126 == "CR_MADS" ~ "CR",
      Amenazada_Nacional_Res_0126 == "EN_MADS" ~ "EN",
      Amenazada_Nacional_Res_0126 == "VU_MADS" ~ "VU",
      TRUE ~ "No listada"
    )
  )

# Tabla de auditoría: resume cuántas especies se excluyen por falta de datos o preocupación menor
resumen_exclusion <- datos %>%
  summarise(
    Total_especies     = n(),
    DD                 = sum(uicn_cat == "DD"),
    LC                 = sum(uicn_cat == "LC"),
    No_evaluada        = sum(uicn_cat == "No evaluada"),
    Incluidas_analisis = sum(!is.na(uicn_cat_filtrada))
  ) %>%
  mutate(
    Porc_DD        = DD / Total_especies * 100,
    Porc_LC        = LC / Total_especies * 100,
    Porc_No_eval   = No_evaluada / Total_especies * 100,
    Porc_incluidas = Incluidas_analisis / Total_especies * 100
  )

print(resumen_exclusion)

# ------------------------------------------------------------------------------
# PARTE 3: CONFIGURACIÓN ESTÉTICA Y PALETAS DE COLORES
# ------------------------------------------------------------------------------

# Tema gráfico unificado para todas las figuras de publicación
theme_custom <- theme_minimal() +
  theme(
    plot.background  = element_rect(fill = "white", color = NA),
    panel.grid.major = element_line(color = "grey90", linewidth = 0.2),
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 10),
    axis.text        = element_text(size = 9),
    legend.title     = element_text(size = 9),
    legend.text      = element_text(size = 8),
    legend.position  = "right",
    plot.margin      = margin(10, 10, 10, 10)
  )

# Paletas semánticas (rojo = mayor riesgo, verde/amarillo = menor riesgo)
colores_uicn <- c("CR" = "#D73027", "EN" = "#FC8D59", "VU" = "#FEE08B", "NT" = "#91CF60")
colores_res  <- c("CR" = "#A50026", "EN" = "#F46D43", "VU" = "#FEE090")

# ------------------------------------------------------------------------------
# PARTE 4: GENERACIÓN DE GRÁFICOS DE PROPORCIONES (p1 - p8)
# ------------------------------------------------------------------------------

# [p1] Proporción de categorías UICN (CR, EN, VU, NT) según condición de endemismo
p1 <- datos %>%
  filter(!is.na(uicn_cat_filtrada)) %>%
  count(endemica_cat, uicn_cat_filtrada) %>%
  group_by(endemica_cat) %>%
  mutate(
    total_grupo = sum(n),
    proporcion  = n / total_grupo * 100
  ) %>%
  ggplot(aes(x = endemica_cat, y = proporcion, fill = uicn_cat_filtrada)) +
  geom_col(position = "stack", width = 0.7) +
  geom_text(
    aes(label = paste0(round(proporcion, 1), "%\n(n=", n, ")")),
    position = position_stack(vjust = 0.5),
    size = 3, color = "black"
  ) +
  labs(x = "Endemismo", y = "Porcentaje (%)", fill = "Categoría UICN") +
  theme_custom +
  scale_fill_manual(values = colores_uicn) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)))

# [p2] Distribución porcentual por Clase taxonómica (solo especies Amenazadas Y Endémicas)
p2 <- datos %>%
  filter(
    Amenazada_Global == "Amenazada",
    endemica_cat == "Endémica",
    !is.na(uicn_cat_filtrada)
  ) %>%
  count(Clase) %>%
  mutate(
    total      = sum(n),
    proporcion = n / total * 100,
    Clase      = fct_reorder(Clase, n) # Ordena las barras de mayor a menor frecuencia
  ) %>%
  ggplot(aes(x = Clase, y = proporcion)) +
  geom_col(fill = "#3182BD", width = 0.7) +
  geom_text(
    aes(label = paste0(round(proporcion, 1), "%\n(n=", n, ")")),
    hjust = -0.1, size = 3
  ) +
  coord_flip() +
  labs(x = "Clase", y = "Porcentaje (%)") +
  theme_custom +
  scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.05)))

# [p3] Distribución porcentual por Clase taxonómica (todas las especies Amenazadas globalmente)
p3 <- datos %>%
  filter(Amenazada_Global == "Amenazada") %>%
  count(Clase) %>%
  mutate(
    total      = sum(n),
    proporcion = n / total * 100,
    Clase      = fct_reorder(Clase, n)
  ) %>%
  ggplot(aes(x = Clase, y = proporcion)) +
  geom_col(fill = "#756BB1", width = 0.7) +
  geom_text(
    aes(label = paste0(round(proporcion, 1), "%\n(n=", n, ")")),
    hjust = -0.1, size = 3
  ) +
  coord_flip() +
  labs(x = "Clase", y = "Porcentaje (%)") +
  theme_custom +
  scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.05)))

# [p4] Composición interna de categorías UICN dentro de cada Clase (barras apiladas al 100%)
p4 <- datos %>%
  filter(!is.na(uicn_cat_filtrada)) %>%
  count(Clase, uicn_cat_filtrada) %>%
  group_by(Clase) %>%
  mutate(
    total_clase = sum(n),
    proporcion  = n / total_clase * 100,
    Clase       = fct_reorder(Clase, total_clase) # Ordena según riqueza total evaluada
  ) %>%
  ggplot(aes(x = Clase, y = proporcion, fill = uicn_cat_filtrada)) +
  geom_col(position = "stack", width = 0.7) +
  # Solo muestra etiqueta si el segmento supera el 5% para evitar solapamiento visual
  geom_text(
    aes(label = if_else(proporcion > 5, paste0(round(proporcion, 1), "%"), "")),
    position = position_stack(vjust = 0.5),
    size = 2.5, color = "black"
  ) +
  coord_flip() +
  labs(x = "Clase", y = "Porcentaje (%)", fill = "Categoría UICN") +
  theme_custom +
  scale_fill_manual(values = colores_uicn) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)))

# [p5] Proporción general de categorías UICN relevantes (incluyendo Casi Amenazada - NT)
p5 <- datos %>%
  filter(!is.na(uicn_cat_filtrada)) %>%
  count(uicn_cat_filtrada) %>%
  mutate(
    total             = sum(n),
    proporcion        = n / total * 100,
    uicn_cat_filtrada = factor(uicn_cat_filtrada, levels = c("CR", "EN", "VU", "NT"))
  ) %>%
  ggplot(aes(x = uicn_cat_filtrada, y = proporcion)) +
  geom_col(fill = c("#D73027", "#FC8D59", "#FEE08B", "#91CF60"), width = 0.6) +
  geom_text(
    aes(label = paste0(round(proporcion, 1), "%\n(n=", n, ")")),
    vjust = -0.3, size = 3.5
  ) +
  labs(x = "Categoría UICN", y = "Porcentaje (%)") +
  theme_custom +
  scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.1)))

# [p6] Proporción exclusivamente entre especies Amenazadas globalmente (CR + EN + VU = 100%)
p6 <- datos %>%
  filter(uicn_cat %in% c("CR", "EN", "VU")) %>%
  count(uicn_cat) %>%
  mutate(
    total      = sum(n),
    proporcion = n / total * 100,
    uicn_cat   = factor(uicn_cat, levels = c("CR", "EN", "VU"))
  ) %>%
  ggplot(aes(x = uicn_cat, y = proporcion)) +
  geom_col(fill = c("#A50026", "#F46D43", "#FEE090"), width = 0.6) +
  geom_text(
    aes(label = paste0(round(proporcion, 1), "%\n(n=", n, ")")),
    vjust = -0.3, size = 3.5
  ) +
  labs(x = "Categoría de amenaza", y = "Porcentaje (%)") +
  theme_custom +
  scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.1)))

# [p7] Composición interna de categorías nacionales (Res. 0126 MADS) por Clase taxonómica
p7 <- datos %>%
  filter(res_cat != "No listada") %>%
  count(Clase, res_cat) %>%
  group_by(Clase) %>%
  mutate(
    total_clase = sum(n),
    proporcion  = n / total_clase * 100,
    Clase       = fct_reorder(Clase, total_clase)
  ) %>%
  ggplot(aes(x = Clase, y = proporcion, fill = res_cat)) +
  geom_col(position = "stack", width = 0.7) +
  geom_text(
    aes(label = if_else(proporcion > 5, paste0(round(proporcion, 1), "%"), "")),
    position = position_stack(vjust = 0.5),
    size = 2.5, color = "black"
  ) +
  coord_flip() +
  labs(x = "Clase", y = "Porcentaje (%)", fill = "Categoría") +
  theme_custom +
  scale_fill_manual(values = colores_res) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)))

# [p8] Proporción general de especies listadas en la Resolución Nacional (CR + EN + VU = 100%)
p8 <- datos %>%
  filter(res_cat != "No listada") %>%
  count(res_cat) %>%
  mutate(
    total      = sum(n),
    proporcion = n / total * 100,
    res_cat    = factor(res_cat, levels = c("CR", "EN", "VU"))
  ) %>%
  ggplot(aes(x = res_cat, y = proporcion)) +
  geom_col(fill = c("#A50026", "#F46D43", "#FEE090"), width = 0.6) +
  geom_text(
    aes(label = paste0(round(proporcion, 1), "%\n(n=", n, ")")),
    vjust = -0.3, size = 3.5
  ) +
  labs(x = "Categoría", y = "Porcentaje (%)") +
  theme_custom +
  scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.1)))

# ------------------------------------------------------------------------------
# PARTE 5: EXPORTACIÓN DE FIGURAS EN ALTA RESOLUCIÓN (300 DPI)
# ------------------------------------------------------------------------------

ggsave("grafica1MM.png", p1, width = 8,  height = 6, dpi = 300, bg = "white")
ggsave("grafica2MM.png", p2, width = 8,  height = 6, dpi = 300, bg = "white")
ggsave("grafica3MM.png", p3, width = 8,  height = 6, dpi = 300, bg = "white")
ggsave("grafica4MM.png", p4, width = 10, height = 8, dpi = 300, bg = "white")
ggsave("grafica5MM.png", p5, width = 8,  height = 6, dpi = 300, bg = "white")
ggsave("grafica6MM.png", p6, width = 8,  height = 6, dpi = 300, bg = "white")
ggsave("grafica7MM.png", p7, width = 10, height = 8, dpi = 300, bg = "white")
ggsave("grafica8MM.png", p8, width = 8,  height = 6, dpi = 300, bg = "white")
