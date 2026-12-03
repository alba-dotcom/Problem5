# Problem5
---
title: "Problema 5 — Heatmaps de expresión génica"
author: "Alba Reguera, Darío, Marcos"
output: html_document
editor_options: 
  markdown: 
    wrap: 72
---

# 1. Objetivo

En este trabajo vamos a comparar la expresión génica en muestras
cerebrales de personas mayores con antecedentes de traumatismo
craneoencefálico (TBI) y de personas del grupo control. Primero vamos a
usar un mapa de calor para ver si hay genes o donantes con patrones de
expresión parecidos. Después compararemos los dos grupos dentro de una
misma región cerebral.

# 2. Buscamos y cargamos los datos

Los datos proceden del conjunto de RNA-seq del Problema 5. La tabla de
expresión contiene valores de FPKM. Los otros archivos incluyen
información sobre los genes, las muestras y los donantes.

```{r}
list.files("data/raw")

datos <- read.csv("data/raw/fpkm_table.csv", check.names = FALSE)
genes <- read.csv("data/raw/rows-genes.csv")
muestras <- read.csv("data/raw/columns-samples.csv")
pacientes <- read.csv("data/raw/DonorInformation.csv")

dim(datos)
head(datos[, 1:5])
names(genes)
names(muestras)
names(pacientes)
```

La primera columna de `datos` contiene los identificadores de los genes.
Las demás columnas contienen los valores de expresión de las muestras.

# 3. Creamos la matriz de expresión

```{r}
# Separamos los identificadores de los valores de expresión.
id_genes <- datos[[1]]
matriz <- as.matrix(datos[, -1, drop = FALSE])

if (!is.numeric(matriz)) {
  stop("Hay alguna columna de expresión que R no ha leído como numérica.")
}

# Buscamos cada gen en la tabla de anotaciones.
posicion_genes <- match(id_genes, genes$gene_id)
genes_sin_correspondencia <- sum(is.na(posicion_genes))

if (genes_sin_correspondencia > 0) {
  stop(paste("Genes sin correspondencia en rows-genes.csv:",
             genes_sin_correspondencia))
}

# Si falta algún símbolo, usamos el identificador de ese gen.
simbolos <- trimws(as.character(genes$gene_symbol[posicion_genes]))
sin_simbolo <- is.na(simbolos) | simbolos == ""
simbolos[sin_simbolo] <- as.character(id_genes[sin_simbolo])

# Distinguimos los símbolos repetidos y los usamos como nombres de fila.
rownames(matriz) <- make.unique(simbolos)

dim(matriz)
head(matriz[, 1:5, drop = FALSE])
```

Partimos de `r nrow(matriz)` genes y `r ncol(matriz)` muestras. Buscamos
los símbolos usando el identificador de cada gen, así podemos etiquetar
las filas aunque las dos tablas estén en distinto orden.

# 4. Relacionamos las muestras con sus metadatos

```{r}
# Escribe los nombres exactos que aparecen en names(muestras).
col_muestra <- "REEMPLAZAR_ID_MUESTRA"
col_donante <- "REEMPLAZAR_ID_DONANTE"
col_region <- "REEMPLAZAR_REGION_CEREBRAL"

# Si el grupo está en muestras, escribe aquí su columna.
# Si está en pacientes, deja col_grupo_muestras <- NULL
# y rellena las dos columnas de pacientes.
col_grupo_muestras <- "REEMPLAZAR_GRUPO"
col_id_pacientes <- NULL
col_grupo_pacientes <- NULL

columnas_muestras <- c(col_muestra, col_donante, col_region,
                       col_grupo_muestras)

if (!all(columnas_muestras %in% names(muestras))) {
  stop("Revisa los nombres de las columnas con names(muestras).")
}

# Ponemos los metadatos en el mismo orden que las columnas de la matriz.
id_muestras <- trimws(as.character(muestras[[col_muestra]]))
id_matriz <- trimws(colnames(matriz))

if (anyDuplicated(id_muestras) || anyDuplicated(id_matriz)) {
  stop("Hay identificadores de muestra repetidos.")
}

posicion_muestras <- match(id_matriz, id_muestras)

if (anyNA(posicion_muestras)) {
  stop("Hay muestras de la matriz que no aparecen en los metadatos.")
}

meta <- data.frame(
  donante = trimws(as.character(muestras[[col_donante]][posicion_muestras])),
  region = trimws(as.character(muestras[[col_region]][posicion_muestras]))
)

if (is.null(col_grupo_muestras)) {
  if (is.null(col_id_pacientes) || is.null(col_grupo_pacientes) ||
      !all(c(col_id_pacientes, col_grupo_pacientes) %in% names(pacientes))) {
    stop("Revisa las columnas de donante y grupo con names(pacientes).")
  }
  
  id_pacientes <- trimws(as.character(pacientes[[col_id_pacientes]]))
  
  if (anyDuplicated(id_pacientes)) {
    stop("Hay identificadores de donante repetidos en DonorInformation.csv.")
  }
  
  posicion_donantes <- match(meta$donante, id_pacientes)
  meta$grupo <- trimws(as.character(
    pacientes[[col_grupo_pacientes]][posicion_donantes]
  ))
} else {
  meta$grupo <- trimws(as.character(
    muestras[[col_grupo_muestras]][posicion_muestras]
  ))
}

table(meta$grupo, useNA = "ifany")
table(meta$region, useNA = "ifany")
```

Buscamos los metadatos de cada muestra por su identificador. Así podemos
asignar a cada columna de expresión el donante, la región cerebral y el
grupo que le corresponden.

# 5. Elegimos la región y obtenemos un perfil por donante

```{r}
# Usa las etiquetas exactas que salgan en table(meta$grupo).
etiqueta_control <- "Healthy"
etiqueta_tbi <- "TBI"

if (!all(c(etiqueta_control, etiqueta_tbi) %in% meta$grupo)) {
  stop("Revisa las etiquetas de TBI y control en table(meta$grupo).")
}

# Conservamos las muestras con donante, región y grupo identificados.
validas <- complete.cases(meta) &
  meta$donante != "" & meta$region != "" &
  meta$grupo %in% c(etiqueta_control, etiqueta_tbi)

meta <- meta[validas, , drop = FALSE]
expresion <- matriz[, validas, drop = FALSE]
meta$grupo <- factor(meta$grupo,
                     levels = c(etiqueta_control, etiqueta_tbi),
                     labels = c("Control", "TBI"))

# Comprobamos que un mismo donante figura siempre en el mismo grupo.
grupos_por_donante <- tapply(as.character(meta$grupo), meta$donante,
                             function(x) length(unique(x)))

if (any(grupos_por_donante > 1)) {
  stop("Hay donantes asignados a los dos grupos.")
}

# Contamos donantes distintos en cada región y en cada grupo.
donantes_region <- unique(meta[c("donante", "region", "grupo")])
recuento <- with(donantes_region, table(region, grupo))
recuento

# Priorizamos la región con más donantes en el grupo menos numeroso.
# Si hay empate, elegimos la que tenga más donantes en total.
minimo_grupo <- apply(recuento, 1, min)
aptas <- which(minimo_grupo >= 3)

if (length(aptas) == 0) {
  stop("Ninguna región tiene al menos tres donantes por grupo.")
}

orden_regiones <- order(-minimo_grupo[aptas], -rowSums(recuento)[aptas])
region_elegida <- rownames(recuento)[aptas[orden_regiones[1]]]
region_elegida

seleccion <- meta$region == region_elegida
meta_region <- meta[seleccion, , drop = FALSE]
expresion_region <- expresion[, seleccion, drop = FALSE]

# Si un donante tiene varias muestras de esa región, promediamos sus FPKM.
indices_donantes <- split(seq_len(nrow(meta_region)), meta_region$donante)

por_donante <- vapply(
  indices_donantes,
  function(i) rowMeans(expresion_region[, i, drop = FALSE]),
  FUN.VALUE = numeric(nrow(expresion_region))
)

rownames(por_donante) <- rownames(expresion_region)

grupo <- meta_region$grupo[
  match(colnames(por_donante), meta_region$donante)
]

table(grupo)
```

Trabajamos con la región **`r region_elegida`** para comparar donantes
de TBI y control dentro de la misma zona cerebral. Si un donante aporta
varias muestras de esa zona, las juntamos en un solo perfil para que ese
donante cuente una sola vez en la comparación.

# 6. Filtramos los genes y transformamos la expresión

```{r}
genes_antes <- nrow(por_donante)

# Conservamos genes con valores válidos y una media superior a 1 FPKM.
valores_validos <- apply(
  por_donante, 1, function(x) all(is.finite(x) & x >= 0)
)
expresion_media <- rowMeans(por_donante)
filas_filtradas <- which(valores_validos & expresion_media > 1)

matriz_filtrada <- por_donante[filas_filtradas, , drop = FALSE]
dim(matriz_filtrada)
```

Después del filtro quedan `r nrow(matriz_filtrada)` de los
`r genes_antes` genes iniciales. Usamos el umbral de 1 FPKM de media
para reducir el número de genes con expresión baja en los donantes de la
región seleccionada.

```{r}
# Comprimimos la escala de expresión.
matriz_log <- log2(matriz_filtrada + 1)

# Quitamos los genes que tienen el mismo valor en todos los donantes.
varianzas <- apply(matriz_log, 1, var)
matriz_log <- matriz_log[varianzas > 0, , drop = FALSE]

if (nrow(matriz_log) < 20) {
  stop("Quedan menos de 20 genes para el análisis. Revisa los datos y el filtro.")
}

dim(matriz_log)
head(matriz_log[, 1:5, drop = FALSE])
```

Aplicamos `log2(FPKM + 1)` para reducir el efecto de los valores muy
altos. Sumamos 1 para poder incluir los ceros, ya que `log2(0 + 1) = 0`.
Después quitamos los genes que tienen el mismo valor en todos los
donantes, porque no aportan variación para el mapa de calor.

# 7. Dibujamos el heatmap con agrupamiento

```{r}
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)

# Seleccionamos hasta 30 genes por su variabilidad entre todos los donantes.
varianzas <- apply(matriz_log, 1, var)
genes_top <- head(order(varianzas, decreasing = TRUE), 30)
matriz_heatmap <- matriz_log[genes_top, , drop = FALSE]

# Cada columna representa un donante. Añadimos su grupo como anotación.
anotacion <- data.frame(Grupo = grupo, row.names = colnames(matriz_heatmap))
colores_grupo <- list(Grupo = c(Control = "#0072B2", TBI = "#D55E00"))

# Centramos y escalamos cada gen para ver su patrón entre los donantes.
# Usamos una escala de colores simétrica alrededor de cero.
matriz_heatmap_z <- t(scale(t(matriz_heatmap)))
limite <- max(abs(matriz_heatmap_z))
colores <- colorRampPalette(c("#2166AC", "white", "#B2182B"))(100)

grafico <- pheatmap::pheatmap(
  matriz_heatmap_z,
  scale = "none",
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  clustering_distance_rows = "euclidean",
  clustering_distance_cols = "euclidean",
  clustering_method = "complete",
  annotation_col = anotacion,
  annotation_colors = colores_grupo,
  color = colores,
  breaks = seq(-limite, limite, length.out = 101),
  show_colnames = FALSE,
  fontsize_row = 8,
  main = paste("Expresión génica en", region_elegida),
  silent = TRUE
)

grid::grid.newpage()
grid::grid.draw(grafico$gtable)

png("results/figures/heatmap_final.png", width = 2200,
    height = 1800, res = 220)
grid::grid.newpage()
grid::grid.draw(grafico$gtable)
invisible(dev.off())
```

El mapa muestra `r nrow(matriz_heatmap)` genes y
`r ncol(matriz_heatmap)` donantes. Elegimos los genes por su
variabilidad para que la figura sea legible. La barra superior indica si
cada donante pertenece a TBI o al grupo control. El color de cada celda
muestra si la expresión está por encima o por debajo de la media **de
ese mismo gen**. Los árboles agrupan genes y donantes con perfiles de
expresión parecidos.

# 8. Comparamos TBI frente a control

```{r}
# Usamos todos los genes filtrados, incluidos los que no salen en la figura.
# Control es el nivel de referencia del modelo.
diseno <- model.matrix(~ grupo)
ajuste <- limma::lmFit(matriz_log, diseno)
ajuste <- limma::eBayes(ajuste)

tabla_limma <- limma::topTable(
  ajuste,
  coef = "grupoTBI",
  number = Inf,
  adjust.method = "BH",
  sort.by = "P"
)

resultados <- data.frame(
  gen = rownames(tabla_limma),
  diferencia_log2 = tabla_limma$logFC,
  p_valor = tabla_limma$P.Value,
  FDR = tabla_limma$adj.P.Val,
  row.names = NULL
)

significativos <- subset(resultados, FDR < 0.05)
genes_en_figura <- intersect(significativos$gen, rownames(matriz_heatmap))

knitr::kable(head(resultados, 10), digits = 4,
             caption = "Diez genes con menor valor p en TBI frente a control.")
nrow(significativos)
genes_en_figura

write.csv(resultados, "results/tables/comparacion_TBI_control.csv",
          row.names = FALSE)
write.csv(significativos, "results/tables/genes_FDR_005.csv",
          row.names = FALSE)
```

Probamos `r nrow(resultados)` genes y encontramos
`r nrow(significativos)` con un valor p ajustado inferior a 0,05. De
ellos, `r length(genes_en_figura)` aparecen en el mapa de calor. Una
diferencia positiva indica mayor expresión en TBI en la escala
`log2(FPKM + 1)`. Una diferencia negativa indica mayor expresión en el
grupo control. Ajustamos los valores p con Benjamini–Hochberg porque
hacemos una prueba para cada gen.

# 9. Interpretación y limitaciones

```{=html}
<!--
Después de pulsar Knit, sustituye este comentario por tus conclusiones.

1. Mira la barra de color del heatmap. Describe si los donantes TBI y
control aparecen mezclados o si hay ramas con predominio de un grupo.
2. Si salen genes con FDR < 0,05, menciona cuáles destacan y en qué grupo
tienen mayor expresión. Si salen cero, escribe que con estos datos
no se detectaron diferencias al umbral de FDR del 5 %.
3. Si algún gen significativo aparece en el heatmap, mira su posición
en el árbol de las filas y describe si forma un bloque con otros.
-->
```

La comparación se limita a la región cerebral seleccionada y a los genes
disponibles en el CSV. El modelo compara los dos grupos sin ajustar por
edad o sexo. Por eso interpretamos las diferencias como asociaciones con
el grupo de TBI en los donantes analizados.

# 10. Información de la sesión

```{r}
sessionInfo()
```
