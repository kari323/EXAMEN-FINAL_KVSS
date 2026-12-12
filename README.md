# Examen-Final_KVSS
Este trabajo analiza datos simulados de laboratorio usando RStudio. Se aplican pruebas y modelos estadísticos para estudiar mediciones, 
muestras y datos clínicos. El proceso se documenta con código, 
tablas y gráficos reproducibles. Los resultados son académicos y no representan pacientes reales.

## Objetivo
Resolver los diez casos del examen con cinco bases de datos simuladas: comparación de métodos de glucosa, lotes y tinción, biopsias y sobrevida, perfiles bioquímicos, imputación y revisión reproducible.

## Datos
Los archivos `glucosa.csv`, `lotes.csv`, `tincion.csv`, `biopsias.csv` y `perfiles.csv` son los datos sintéticos entregados para la evaluación. No se agregaron datos de pacientes reales. Los identificadores se conservan para trazabilidad, pero no se usan como predictores.

## Requisitos
R 4.x recomendado y paquetes `MASS`, `survival` y `mice`. Abra `Examen.Rproj` en RStudio. Si faltan paquetes, ejecute `source("preparar.R")` y vuelva a verificar.

## Ejecución
Desde la raíz del proyecto, ejecute en la consola:

```r
source("analisis.R", encoding = "UTF-8")
```

El script lee los CSV desde `datos/`, imprime el procedimiento y los resultados de los incisos, genera las figuras de las preguntas 1.a, 2.d, 6.a y 8.c, y guarda `sessionInfo()`. En una sesión interactiva, también muestra cada figura en la pestaña **Plots** de RStudio.

## Productos
- `resultados/resultados_consola.txt`: evidencia textual de la ejecución.
- `resultados/sesion.txt`: versiones y paquetes de la sesión de R usada.
- `resultados/figura_1a_metodos_glucosa.png`
- `resultados/figura_2d_tincion.png`
- `resultados/figura_6a_kaplan_meier.png`
- `resultados/figura_8c_pca_kmeans.png`
- `resultados/resumen_bases.csv`

Al volver a ejecutar el script, las figuras y salidas se regeneran desde los datos simulados.
