#!/usr/bin/env Rscript
# Red de STRING de los genes del fenotipo

library(optparse)
library(STRINGdb)
library(igraph)

# Opciones del script
option_list <- list(
  make_option(c("-i", "--genes"), type = "character", default = "../results/genes.tsv",
              help = "Archivo con los genes del HPO"),
  make_option(c("-o", "--outdir"), type = "character", default = "../results",
              help = "Carpeta de resultados"),
  make_option(c("-s", "--score"), type = "integer", default = 800,
              help = "Puntuacion minima de STRING")
)
opt <- parse_args(OptionParser(option_list = option_list))

# 1. Leer los genes
genes <- read.delim(opt$genes, header = TRUE)
genes$name <- trimws(genes$name)
cat("Genes del HPO:", nrow(genes), "\n")

# 2. Buscar los genes en STRING
string_db <- STRINGdb$new(version = "12.5", species = 9606,
                          score_threshold = opt$score,
                          input_directory = file.path(opt$outdir, "string_data"))
string_ids <- string_db$map(genes, "name", removeUnmappedRows = TRUE)
cat("\n")

no_mapeados <- setdiff(genes$name, string_ids$name)
cat("Genes encontrados en STRING:", nrow(string_ids), "\n")
cat("Genes no encontrados:", length(no_mapeados), "\n")
writeLines(no_mapeados, file.path(opt$outdir, "genes_no_mapeados.txt"))

# 3. Interacciones entre nuestros genes
red <- string_db$get_interactions(string_ids$STRING_id)
red <- unique(red[, c("from", "to", "combined_score")])

red$from <- string_ids$name[match(red$from, string_ids$STRING_id)]
red$to <- string_ids$name[match(red$to, string_ids$STRING_id)]

pares <- paste(pmin(red$from, red$to), pmax(red$from, red$to))
red <- red[!duplicated(pares), ]
cat("Interacciones en la red:", nrow(red), "\n")

write.table(red, file.path(opt$outdir, "red_string.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# 4. Dibujar la red
g <- graph_from_data_frame(red, directed = FALSE)
grado <- degree(g)

set.seed(123)
pdf(file.path(opt$outdir, "red_string.pdf"), width = 10, height = 10)
plot(g, layout = layout_with_fr(g),
     vertex.size = 4 + 2 * sqrt(grado),
     vertex.color = "skyblue",
     vertex.label.cex = 0.7,
     vertex.label.color = "black",
     edge.width = 0.8,
     main = "Red de STRING del embarazo ectopico (HP:0031456)")
invisible(dev.off())
cat("Figura guardada en red_string.pdf\n")

# 5. Genes puente (betweenness)
intermediacion <- betweenness(g, normalized = TRUE)

genes_puente <- data.frame(gen = V(g)$name, grado = grado,
                           intermediacion = round(intermediacion, 4))
genes_puente <- genes_puente[order(genes_puente$intermediacion, decreasing = TRUE), ]

cat("Genes puente (mayor intermediacion):\n")
print(head(genes_puente, 10), row.names = FALSE)

write.table(genes_puente, file.path(opt$outdir, "genes_puente.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# 6. Robustez: quitar el 20% de genes con mas conexiones
quitar_hubs <- function(red) {
  n <- round(0.2 * vcount(red))
  hubs <- order(degree(red), decreasing = TRUE)[1:n]
  red_sin <- delete_vertices(red, hubs)
  c(componentes_antes = components(red)$no,
    componentes_despues = components(red_sin)$no,
    mayor_componente_antes = max(components(red)$csize),
    mayor_componente_despues = max(components(red_sin)$csize))
}

set.seed(123)
g_aleatoria <- sample_gnm(vcount(g), ecount(g))

robustez <- data.frame(medida = names(quitar_hubs(g)),
                       red_string = quitar_hubs(g),
                       red_aleatoria = quitar_hubs(g_aleatoria))
cat("Robustez (quitando el 20% de genes con mas conexiones):\n")
print(robustez, row.names = FALSE)
write.table(robustez, file.path(opt$outdir, "robustez.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

