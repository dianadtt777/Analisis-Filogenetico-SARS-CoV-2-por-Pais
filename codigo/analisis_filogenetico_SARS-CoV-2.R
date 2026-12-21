# DIANA LAURA DE LA TORRE TRUEBA | ANÁLISIS DE LA BIOLOGÍA COMPUTACIONAL

library(Biostrings)
library(ggplot2)
library(msa)
library(ape)
setwd("C:/Users/Diana Laura/Desktop/Analisis-Filogenetico-SARS-CoV-2-por-Pais/Analisis-Filogenetico-SARS-CoV-2-por-Pais")
# 1. Leer múltiples archivos FASTA 
lecturamultiple_fasta <- function(ruta_carpeta, pattern = "\\.fasta$") {
  
  archivos_fasta <- list.files(
    path = ruta_carpeta,
    pattern = pattern,
    full.names = TRUE
  )
  
  secuencias <- lapply(archivos_fasta, function(file) {
    
    seq <- readDNAStringSet(file)
    
    # Nombre limpio desde el archivo
    nombre_limpio <- tools::file_path_sans_ext(basename(file))
    
    # Asignar ese nombre a todas las secuencias del archivo
    names(seq) <- nombre_limpio
    
    return(seq)
  })
  secuencias <- setNames(
    secuencias,
    tools::file_path_sans_ext(basename(archivos_fasta))
  )
  
  return(secuencias)
}

# 2. Ejecutar función
secuencias <- lecturamultiple_fasta("paises_secuencias")

# 3. Longitud total por archivo
longitud_de_viruses <- data.frame(
  archivo = names(secuencias),
  longitud = sapply(secuencias, function(x) sum(width(x)))
)

print(longitud_de_viruses)

# 4. Conteo de bases (A, T, C, G)
bases_df <- do.call(rbind, lapply(names(secuencias), function(nombre) {
  frec <- colSums(alphabetFrequency(secuencias[[nombre]], baseOnly = TRUE))
  data.frame(archivo = nombre, t(frec))
}))

print(bases_df)

# 5. Unir datos
datos <- merge(longitud_de_viruses, bases_df, by = "archivo")
print(datos)
print(length(secuencias))
print(names(secuencias))
print(names(longitud_de_viruses))
print(names(bases_df))

# 6. Convertir a formato largo para gráfica
conteo_paises <- reshape(
  bases_df,
  varying = c("A", "T", "C", "G"),
  v.names = "Conteo",
  timevar = "Base",
  times = c("A", "T", "C", "G"),
  idvar = "archivo",
  direction = "long"
)

# 7. Gráfica de bases nitrogenadas
grafica_bases <- ggplot(conteo_paises, aes(x = archivo, y = Conteo, fill = Base)) +
  geom_bar(stat = "identity", position = "dodge") +
  labs(
    title = "Conteo de bases por país",
    x = "Archivo",
    y = "Conteo"
  ) +
  scale_fill_manual(values = c(
    "A" = "#008f39",
    "T" = "#F80000",
    "C" = "#3c4c8f",
    "G" = "#FFD200"
  ))

print(grafica_bases)
ggsave(
  "resultados/comparacion_bases.png",
  plot = grafica_bases,
  width = 12,
  height = 7
)
# 8. Unir secuencias (ya con nombres limpios)
todas_secuencias <- Reduce(c, secuencias)

# 9. Alineamiento
alignment <- msa(todas_secuencias, method = "ClustalW")

# 10. Conversión
alignment_dnabin <- msaConvert(alignment, type = "ape::DNAbin")

# 11. Árbol filogenético
tree <- nj(dist.dna(alignment_dnabin))

# 12. Gráfica del árbol
png("resultados/arbol_filogenetico.png",
    width = 1600,
    height = 1200,
    res = 150)

plot(tree,
     main = "Árbol filogenético de virus por país",
     cex = 0.8)

dev.off()