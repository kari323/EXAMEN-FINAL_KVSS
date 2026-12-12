# Revisión simulada de una solicitud de integración

**Título:** Resolver LRPD 3 en `analisis.R`  
**Rama de origen:** `solucion-lrpd3`  
**Rama de destino:** `main`

## Cambios para revisar
Se completó el análisis de las cinco bases simuladas, se añadieron procedimientos para cada inciso, se generaron cuatro figuras solicitadas y se documentó la sesión de R. Los modelos excluyen el identificador y aplican las codificaciones indicadas en el examen.

## Comentario del colega
“Propongo recodificar como 1 todos los valores 0 de `evento`.”

## Decisión
**Solicitar cambios / rechazar esa recodificación.** En `Surv(meses, evento)`, 1 representa fallecimiento observado y 0 representa censura a la derecha. Cambiar los ceros a unos convertiría todos los últimos contactos sin fallecimiento en muertes observadas. Esto aumentaría artificialmente el número de eventos (de 88 a 240), eliminaría las censuras y sesgaría la curva Kaplan-Meier, la prueba log-rank y el modelo de Cox.

## Comprobación en R

```r
table(b$evento) # 0 = censura; 1 = fallecimiento
stopifnot(all(b$evento %in% c(0, 1)))
evento_propuesto <- ifelse(b$evento == 0, 1, b$evento)
table(evento_propuesto) # mostraría solo 1: no es una codificación válida
stopifnot(sum(b$evento == 1) == 88, sum(b$evento == 0) == 152)
```

La comprobación confirma que los ceros deben conservarse como censuras; no son datos faltantes ni fallecimientos.
