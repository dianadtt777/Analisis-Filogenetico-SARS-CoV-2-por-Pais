# Análisis Filogenético de SARS-CoV-2 por País

## Descripción
Proyecto de análisis bioinformático que compara secuencias de SARS-CoV-2 reportadas en diferentes países mediante el lenguaje R.

## Objetivo
Analizar las diferencias en longitud y composición de bases nitrogenadas entre las secuencias, así como explorar sus relaciones evolutivas mediante un árbol filogenético.

## Tecnologías y herramientas
- R
- Biostrings
- ggplot2
- msa
- ape

## Estructura del proyecto
- `codigo/`: contiene el código del análisis.
- `paises_secuencias/`: contiene los archivos FASTA de los países seleccionados.
- `resultados/`: almacena las gráficas generadas durante el análisis.

## Análisis realizado
1. Lectura de secuencias en formato FASTA.
2. Cálculo de la longitud de las secuencias.
3. Conteo de bases nitrogenadas (A, T, C y G).
4. Comparación de la composición de bases mediante una gráfica.
5. Alineamiento de secuencias con ClustalW.
6. Construcción de un árbol filogenético mediante el método Neighbor-Joining.

## Ejecución
Abrir el archivo `codigo/analisis_filogenetico_SARS-CoV-2.R` en RStudio e instalar las dependencias necesarias antes de ejecutar el análisis.

## Autora
Diana Laura De La Torre Trueba