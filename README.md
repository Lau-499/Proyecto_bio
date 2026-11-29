# Análisis de redes de genes asociados al embarazo ectópico

Este proyecto de Biología de Sistemas analiza los genes humanos asociados al embarazo ectópico en la Human Phenotype Ontology (HPO, `HP:0031456`). El objetivo es estudiar cómo se organizan sus proteínas en una red de asociaciones de STRING, identificar comunidades y explorar qué procesos biológicos aparecen enriquecidos en el conjunto de genes y en cada comunidad.

## Requisitos

- Ubuntu, instalado directamente o mediante WSL.
- Git, Bash, `wget`, R y las herramientas de compilación de Ubuntu.
- Conexión a internet para instalar los paquetes de R y descargar los datos de HPO y STRING.

Si partes de una instalación de Ubuntu sin las herramientas básicas, ejecuta:

```bash
sudo apt update
sudo apt install git wget r-base r-base-dev build-essential
```

En Windows con WSL, ejecuta los comandos desde la terminal de Ubuntu y clona el repositorio en una carpeta de Ubuntu, por ejemplo dentro de `~`.

## Ejecución desde un clon limpio

```bash
git clone https://github.com/Lau-499/Proyecto_bio.git
cd Proyecto_bio

./code/setup.sh
./code/launch.sh
```

`setup.sh` instala los paquetes de R y Bioconductor en `code/R_LIBS/`. La primera instalación puede tardar porque algunas dependencias se compilan. Una vez completada, `launch.sh` descarga los datos, ejecuta el análisis y guarda las tablas y figuras en `results/`. Ambos scripts tienen permiso de ejecución en Git.

## Qué hace el código

1. **Obtención de genes y construcción de la red.** `launch.sh` descarga la lista de genes asociados a `HP:0031456`. `02_red_string.R` los mapea a STRING 12.5, obtiene las asociaciones entre sus proteínas con un umbral de puntuación de 800 y construye una red no dirigida. También registra los genes que no pudo mapear e incluye un análisis de genes puente y de robustez de la red.
2. **Topología y comunidades.** `03_propiedades_clustering.R` calcula propiedades de la red y medidas de centralidad por gen. Detecta comunidades con Louvain, compara su modularidad con la de redes aleatorias y contrasta la partición con otros algoritmos de clustering.
3. **Enriquecimiento funcional.** `enrichment.R` busca procesos biológicos de Gene Ontology (GO) sobrerrepresentados en la lista global de genes y en las comunidades de Louvain con al menos cinco genes. Para el análisis por comunidad, usa como fondo los genes de la red y aplica la corrección de Benjamini–Hochberg por comparaciones múltiples.

## Resultados principales

| Archivos en `results/` | Contenido |
| --- | --- |
| `genes.tsv`, `genes_no_mapeados.txt` | Lista de genes del fenotipo y genes que no se pudieron mapear a STRING. |
| `red_string.tsv`, `red_string.pdf` | Tabla de asociaciones de STRING y representación gráfica de la red. |
| `genes_puente.tsv`, `robustez.tsv` | Resultados del análisis de genes puente y robustez. |
| `propiedades_red.tsv`, `centralidad_genes.tsv` | Métricas globales de la red y medidas de centralidad por gen. |
| `clusters.tsv`, `red_clusters.pdf` | Asignación de los genes a comunidades de Louvain y visualización de la partición. |
| `modularidad_aleatoria.pdf`, `comparacion_clustering.tsv` | Comparación con redes aleatorias y con otros métodos de clustering. |
| `enrichment/GO_global.csv` | Resultados del enriquecimiento global de procesos biológicos. |
| `enrichment/GO_clusters_summary.csv`, `enrichment/enrichment_cluster_*.csv` | Resumen y resultados por comunidad cuando hay comunidades de al menos cinco genes. |

Los gráficos de enriquecimiento se generan cuando el análisis correspondiente devuelve términos que superan los filtros del script. Para comprobar que se ejecutaron las etapas principales, busca `red_string.tsv`, `propiedades_red.tsv`, `clusters.tsv` y `enrichment/GO_global.csv` en `results/`. Si falta alguno, revisa la salida de `setup.sh` y `launch.sh` para localizar el error.

## Fuentes de datos

- [Human Phenotype Ontology (HPO)](https://hpo.jax.org/)
- [STRING](https://string-db.org/)
- [Gene Ontology (GO)](https://geneontology.org/)