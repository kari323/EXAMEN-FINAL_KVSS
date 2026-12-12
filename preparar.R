# Comprobación previa del aula. Ejecutar una vez desde el proyecto Examen.Rproj.
# Esta revisión no instala paquetes ni modifica archivos.
paquetes <- c("MASS", "survival", "mice")
faltan <- paquetes[!vapply(paquetes, requireNamespace, logical(1), quietly = TRUE)]
if (length(faltan)) {
  print(faltan)
  stop('Antes del examen, ejecute install.packages(faltan) con conexión a Internet y vuelva a comprobar.')
}
print(sapply(paquetes, function(x) as.character(packageVersion(x))))
archivos <- c("glucosa","lotes","tincion","biopsias","perfiles")
rutas <- file.path("datos", paste0(archivos,".csv"))
if (!all(file.exists(rutas))) stop("Abra Examen.Rproj en la carpeta descomprimida.")
bases <- lapply(rutas, read.csv, stringsAsFactors = FALSE, na.strings = "NA")
stopifnot(all(vapply(bases, nrow, integer(1)) == c(40,36,48,240,150)),
          all(vapply(bases, function(x) anyDuplicated(x$id)==0, logical(1))))
print(data.frame(archivo = archivos, filas = vapply(bases, nrow, integer(1))))
cat("Revisión de paquetes y datos satisfactoria.\n")
if (!nzchar(Sys.which("git"))) message("Git no se detectó. Consulte la alternativa local de la pregunta 10.")
