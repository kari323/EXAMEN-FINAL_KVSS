# EXAMEN FINAL
# Script reproducible para analizar los datos simulados incluidos en datos/.
# Proyecto simulado: glucosa, lotes, tincion, biopsias y perfiles
# Ejecutar desde Examen.Rproj con: source("analisis.R", encoding="UTF-8")
options(digits = 6, stringsAsFactors = FALSE)
paquetes <- c("MASS", "survival", "mice")
faltan <- paquetes[!vapply(paquetes, requireNamespace, logical(1), quietly = TRUE)]
if (length(faltan)) stop("Faltan paquetes: ", paste(faltan, collapse = ", "), ". Ejecute source('preparar.R').")
suppressPackageStartupMessages(library(survival))

leer <- function(nombre) read.csv(file.path("datos", paste0(nombre, ".csv")), na.strings="NA", stringsAsFactors=FALSE, fileEncoding="UTF-8")
g <- leer("glucosa"); lotes <- leer("lotes"); tinc <- leer("tincion"); b <- leer("biopsias"); p <- leer("perfiles")
if (!dir.exists("resultados")) dir.create("resultados")
# Captura de evidencia textual, visible tambien en consola.
sink(file.path("resultados", "resultados_consola.txt"), split=TRUE)
cat("EXAMEN DE LABORATORIO CLINICO - ANALISIS REPRODUCIBLE\n")
cat("Filas: glucosa=",nrow(g),", lotes=",nrow(lotes),", tincion=",nrow(tinc),", biopsias=",nrow(b),", perfiles=",nrow(p),"\n",sep="")

# 1. Comparacion de metodos de glucosa ------------------------------------
cat("\nPREGUNTA 1. METODOS DE GLUCOSA\n")
# 1a. Mismas muestras medidas por ambos metodos.
r1 <- cor.test(g$referencia, g$analizador, method="pearson", alternative="two.sided")
cat("1a Pearson (analizador vs referencia): r=",unname(r1$estimate),", IC95%=",r1$conf.int[1]," a ",r1$conf.int[2],", p=",r1$p.value,"\n",sep="")
png("resultados/figura_1a_metodos_glucosa.png", width=1400,height=950,res=150)
plot(g$referencia,g$analizador,pch=19,col="#1976A8",xlab="Metodo de referencia (mg/dL)",ylab="Analizador nuevo (mg/dL)",main="Comparacion de metodos de glucosa")
abline(lm(analizador~referencia,data=g),col="#C0392B",lwd=2)
abline(a=0,b=1,lty=2,lwd=2,col="#333333")
legend("topleft",c("Regresion ajustada","Identidad y=x"),col=c("#C0392B","#333333"),lty=c(1,2),bty="n")
dev.off()
if (interactive()) {
  plot(g$referencia,g$analizador,pch=19,col="#1976A8",xlab="Metodo de referencia (mg/dL)",ylab="Analizador nuevo (mg/dL)",main="Comparacion de metodos de glucosa")
  abline(lm(analizador~referencia,data=g),col="#C0392B",lwd=2)
  abline(a=0,b=1,lty=2,lwd=2,col="#333333")
  legend("topleft",c("Regresion ajustada","Identidad y=x"),col=c("#C0392B","#333333"),lty=c(1,2),bty="n")
}
# 1b. Regresion simple y prediccion para referencia=120.
m1 <- lm(analizador~referencia,data=g); s1 <- summary(m1); pred120 <- predict(m1,newdata=data.frame(referencia=120))
cat("1b Ecuacion: analizador=",coef(m1)[1]," + ",coef(m1)[2],"* referencia; R2=",s1$r.squared,"; prediccion para 120=",pred120," mg/dL\n",sep="")
# 1c. Prueba t pareada: son las mismas 40 muestras.
dif <- g$analizador-g$referencia; tt <- t.test(g$analizador,g$referencia,paired=TRUE,alternative="two.sided",conf.level=.95)
cat("1c Diferencia media=",mean(dif),"; IC95%=",tt$conf.int[1]," a ",tt$conf.int[2],"; t=",unname(tt$statistic),"; gl=",unname(tt$parameter),"; p=",tt$p.value,"\n",sep="")
# 1d. Sesgo y limites de concordancia de Bland-Altman.
loa <- mean(dif)+c(-1,1)*1.96*sd(dif)
cat("1d Sesgo analizador-referencia=",mean(dif)," mg/dL; limites Bland-Altman 95%=",loa[1]," a ",loa[2]," mg/dL. Una correlacion alta no basta para intercambiar metodos.\n",sep="")

# 2. Lotes y tincion -------------------------------------------------------
cat("\nPREGUNTA 2. LOTES Y TINCION\n")
# 2a. ANOVA de una via.
med_lote <- aggregate(glucosa~lote,lotes,mean); aov_lote <- aov(glucosa~lote,data=lotes); tab_lote <- summary(aov_lote)[[1]]
cat("2a Medias de glucosa por lote (mg/dL):\n"); print(med_lote); print(tab_lote)
# 2b. Comparaciones multiples con control del error familiar.
tuk <- TukeyHSD(aov_lote); cat("2b Tukey HSD:\n"); print(tuk)
# 2c. ANOVA factorial, horas como factor e interaccion.
tinc$protocolo <- factor(tinc$protocolo,levels=c("A","B")); tinc$horas_f <- factor(tinc$horas,levels=c(6,12,24))
aov_tinc <- aov(intensidad~protocolo*horas_f,data=tinc); tab_tinc <- summary(aov_tinc)[[1]]
cat("2c ANOVA de dos vias con interaccion:\n"); print(tab_tinc)
# 2d. Medias de seis combinaciones y diferencias B-A.
med_tinc <- aggregate(intensidad~protocolo+horas_f,tinc,mean); print(med_tinc)
dif6 <- with(med_tinc, intensidad[protocolo=="B" & horas_f==6]-intensidad[protocolo=="A" & horas_f==6])
dif24 <- with(med_tinc, intensidad[protocolo=="B" & horas_f==24]-intensidad[protocolo=="A" & horas_f==24])
cat("2d B-A a 6 h=",dif6,"; B-A a 24 h=",dif24,"\n",sep="")
png("resultados/figura_2d_tincion.png",width=1400,height=950,res=150)
mat <- xtabs(intensidad~horas_f+protocolo,data=med_tinc)
matplot(c(6,12,24),mat,type="b",pch=c(16,17),lty=1,lwd=2,col=c("#1976A8","#C0392B"),xaxt="n",xlab="Horas de fijacion",ylab="Intensidad de tincion (unidades arbitrarias)",main="Medias por protocolo y tiempo")
axis(1,at=c(6,12,24),labels=c(6,12,24)); legend("topright",colnames(mat),col=c("#1976A8","#C0392B"),pch=c(16,17),lty=1,bty="n",title="Protocolo"); dev.off()
if (interactive()) {
  matplot(c(6,12,24),mat,type="b",pch=c(16,17),lty=1,lwd=2,col=c("#1976A8","#C0392B"),xaxt="n",xlab="Horas de fijacion",ylab="Intensidad de tincion (unidades arbitrarias)",main="Medias por protocolo y tiempo")
  axis(1,at=c(6,12,24),labels=c(6,12,24)); legend("topright",colnames(mat),col=c("#1976A8","#C0392B"),pch=c(16,17),lty=1,bty="n",title="Protocolo")
}

# 3. Compromiso ganglionar -----------------------------------------------
cat("\nPREGUNTA 3. INVASION Y GANGLIO\n")
# 3a. Tabla de contingencia; sin correccion de Yates.
tab3 <- table(invasion=b$invasion,ganglio=b$ganglio); pct3 <- prop.table(tab3,1)*100; chi3 <- chisq.test(tab3,correct=FALSE)
cat("3a Frecuencias:\n"); print(tab3); cat("Porcentaje positivo por fila:\n"); print(round(pct3[,"1"],1)); cat("Frecuencia esperada minima=",min(chi3$expected),"; chi2=",unname(chi3$statistic),"; gl=",unname(chi3$parameter),"; p=",chi3$p.value,"\n",sep="")
# 3b y 3c. OR e IC95% de Wald.
log0 <- glm(ganglio~invasion,data=b,family=binomial())
log1 <- glm(ganglio~invasion+edad+tam_mm,data=b,family=binomial())
wald_glm <- function(mod,term){co<-summary(mod)$coefficients;be<-co[term,1];se<-co[term,2];c(beta=be,OR=exp(be),IC_inf=exp(be-1.96*se),IC_sup=exp(be+1.96*se),p=co[term,4])}
cat("3b OR cruda invasion 1 vs 0 (Wald):\n"); print(wald_glm(log0,"invasion"))
cat("3c OR ajustada por edad y tamano (Wald):\n"); print(wald_glm(log1,"invasion"))
cat("3d Redaccion sugerida: En 240 biopsias simuladas, el compromiso ganglionar fue ",round(pct3["1","1"],1),"% con invasion y ",round(pct3["0","1"],1),"% sin invasion. Tras ajustar por edad y tamano tumoral, la invasion se asocio con mayores odds de compromiso ganglionar (ORa=",round(exp(coef(log1)["invasion"]),2),"); interpretar como asociacion, no causalidad.\n",sep="")

# 4. Grado histologico y marcadores ---------------------------------------
cat("\nPREGUNTA 4. GRADO E IHQ\n")
# 4a y 4b. Metodos ordinales, con empates tratados por aproximacion asintotica.
sp <- cor.test(b$grado,b$ihq,method="spearman",exact=FALSE)
ke <- cor.test(b$grado,b$ihq,method="kendall",exact=FALSE)
cat("4a Spearman rho=",unname(sp$estimate),"; p asintotico=",sp$p.value,"\n",sep="")
cat("4b Kendall tau-b=",unname(ke$estimate),"; p asintotico=",ke$p.value,"\n",sep="")
# 4c. Odds proporcionales: Ki-67 escalado por diez puntos porcentuales.
b$grado_ord <- ordered(b$grado,levels=c(1,2,3)); b$ki67_10 <- b$ki67/10
ord <- MASS::polr(grado_ord~ki67_10+edad,data=b,method="logistic",Hess=TRUE)
co <- coef(summary(ord)); bo <- co["ki67_10","Value"]; seo <- co["ki67_10","Std. Error"]; zo <- bo/seo; po <- 2*pnorm(-abs(zo))
or10 <- exp(bo); ci10 <- exp(bo+c(-1,1)*1.96*seo)
cat("4c OR por 10 puntos porcentuales de Ki-67=",or10,"; IC95% Wald=",ci10[1]," a ",ci10[2],"; p=",po,"\n",sep="")
cat("4d Cortes: grado 1 vs grados 2-3 y grados 1-2 vs grado 3; el modelo supone la misma OR por incremento de Ki-67 en ambos cortes.\n")

# 5. Recuento mitotico por superficie ------------------------------------
cat("\nPREGUNTA 5. MITOSIS Y EXPOSICION\n")
# 5a. Tasa cruda = total de eventos / total de area.
ag5 <- aggregate(cbind(mitosis,area_mm2)~invasion,b,sum); ag5$tasa_cruda <- ag5$mitosis/ag5$area_mm2
cat("5a Totales y tasas crudas por grupo:\n"); print(ag5)
# 5b y 5c. Poisson con offset log(area).
b$invasion_f <- factor(b$invasion,levels=c(0,1),labels=c("Ausente","Presente"))
pois <- glm(mitosis~invasion_f+ki67+offset(log(area_mm2)),data=b,family=poisson())
cat("5b-5c Modelo Poisson:\n"); print(coef(summary(pois))); print(wald_glm(pois,"invasion_fPresente"))
wp <- wald_glm(pois,"invasion_fPresente"); cat("IRR=",wp["OR"],"; cambio porcentual=",100*(wp["OR"]-1),"%; IC95%=",wp["IC_inf"]," a ",wp["IC_sup"],"; p=",wp["p"],"\n",sep="")
# 5d. Pearson chi-square / residuales df.
disp <- sum(residuals(pois,type="pearson")^2)/df.residual(pois)
cat("5d Dispersion Pearson=",disp,"; un valor cercano a 1 no sugiere sobredispersion importante. Si fuera alta, considerar binomial negativa (MASS::glm.nb) con offset.\n",sep="")

# 6. Sobrevida ------------------------------------------------------------
cat("\nPREGUNTA 6. SOBREVIDA GLOBAL\n")
# 6a. Kaplan-Meier con marcas de censura.
cat("6a Fallecimientos=",sum(b$evento==1),"; censuras=",sum(b$evento==0),"\n",sep="")
km <- survival::survfit(survival::Surv(meses,evento)~factor(invasion,levels=c(0,1)),data=b)
print(summary(km,times=24,extend=TRUE))
png("resultados/figura_6a_kaplan_meier.png",width=1400,height=950,res=150)
plot(km,col=c("#1976A8","#C0392B"),lty=1:2,lwd=2,mark.time=TRUE,xlab="Tiempo desde diagnostico (meses)",ylab="Probabilidad de sobrevida",main="Kaplan-Meier por invasion linfovascular",conf.int=FALSE,xlim=c(0,max(b$meses)))
legend("topright",c("Invasion ausente","Invasion presente"),col=c("#1976A8","#C0392B"),lty=1:2,lwd=2,bty="n"); dev.off()
if (interactive()) {
  plot(km,col=c("#1976A8","#C0392B"),lty=1:2,lwd=2,mark.time=TRUE,xlab="Tiempo desde diagnostico (meses)",ylab="Probabilidad de sobrevida",main="Kaplan-Meier por invasion linfovascular",conf.int=FALSE,xlim=c(0,max(b$meses)))
  legend("topright",c("Invasion ausente","Invasion presente"),col=c("#1976A8","#C0392B"),lty=1:2,lwd=2,bty="n")
}
# 6b. Log-rank para comparar curvas completas.
lr <- survival::survdiff(survival::Surv(meses,evento)~invasion,data=b,rho=0); plr <- pchisq(lr$chisq,df=length(lr$n)-1,lower.tail=FALSE)
cat("6b Log-rank chi2=",lr$chisq,"; gl=",length(lr$n)-1,"; p=",plr,"\n",sep="")
# 6c. Cox ajustado.
cox <- survival::coxph(survival::Surv(meses,evento)~invasion+edad+tam_mm,data=b); sc <- summary(cox); print(sc)
hr <- exp(coef(cox)["invasion"]); sehr <- sqrt(vcov(cox)["invasion","invasion"]); cihr <- exp(coef(cox)["invasion"]+c(-1,1)*1.96*sehr); pcox <- sc$coefficients["invasion","Pr(>|z|)"]
cat("6c HR invasion ajustada=",hr,"; IC95% Wald=",cihr[1]," a ",cihr[2],"; p=",pcox,"\n",sep="")
# 6d. Prueba global de proporcionalidad.
zph <- survival::cox.zph(cox); cat("6d Cox.zph:\n"); print(zph)

# 7. Regresion y respuestas multivariadas -------------------------------
cat("\nPREGUNTA 7. ALT Y AST POR SEDE\n")
p$sede <- factor(p$sede,levels=c("A","B"))
# 7a y 7b. B-A, IC95% y p.
reg7a <- lm(alt~sede,data=p); reg7b <- lm(alt~sede+edad,data=p)
cat("7a Modelo simple:\n"); print(coef(summary(reg7a))); cat("IC95% sede B-A:\n"); print(confint(reg7a,"sedeB"))
cat("7b Ajustado por edad:\n"); print(coef(summary(reg7b))); cat("IC95% sede B-A:\n"); print(confint(reg7b,"sedeB"))
# 7c. MANOVA secuencial: edad entra primero y sede despues.
man <- manova(cbind(alt,ast)~edad+sede,data=p); man_tab <- summary(man,test="Pillai")$stats
cat("7c MANOVA, prueba de Pillai por termino (orden edad y luego sede):\n"); print(man_tab)
cat("7d El modelo de 7b tiene una respuesta (ALT); 7c analiza conjuntamente ALT y AST. Pillai evalua el efecto conjunto de sede sin atribuirlo a una enzima individual.\n")

# 8. PCA y k-medias -------------------------------------------------------
cat("\nPREGUNTA 8. PCA Y K-MEDIAS\n")
vars8 <- c("alt","ast","ggt","tg","hdl"); X8 <- scale(p[,vars8])
pca <- prcomp(X8,center=FALSE,scale.=FALSE); propvar <- pca$sdev^2/sum(pca$sdev^2)
cat("8a-8b Variables estandarizadas (media 0, DE 1); aprendizaje no supervisado porque no hay etiqueta resultado a predecir. Varianza CP1=",100*propvar[1],"%; CP2=",100*propvar[2],"%; acumulada=",100*sum(propvar[1:2]),"%\n",sep="")
set.seed(2026); km8 <- kmeans(X8,centers=3,nstart=50,iter.max=100); p$cluster <- factor(km8$cluster)
cat("8c Tamano de los tres grupos:\n"); print(table(p$cluster))
png("resultados/figura_8c_pca_kmeans.png",width=1400,height=950,res=150)
plot(pca$x[,1],pca$x[,2],col=c("#1976A8","#C0392B","#218838")[as.integer(p$cluster)],pch=19,xlab="Componente principal 1",ylab="Componente principal 2",main="K-medias sobre los marcadores estandarizados")
legend("topright",paste("Grupo",levels(p$cluster)),col=c("#1976A8","#C0392B","#218838"),pch=19,bty="n"); dev.off()
if (interactive()) {
  plot(pca$x[,1],pca$x[,2],col=c("#1976A8","#C0392B","#218838")[as.integer(p$cluster)],pch=19,xlab="Componente principal 1",ylab="Componente principal 2",main="K-medias sobre los marcadores estandarizados")
  legend("topright",paste("Grupo",levels(p$cluster)),col=c("#1976A8","#C0392B","#218838"),pch=19,bty="n")
}
med8 <- aggregate(p[,vars8],list(grupo=p$cluster),mean); cat("8d Medias originales por grupo:\n"); print(med8)
cat("Describa el grupo con mayor media de TG junto con su media de HDL; los nombres de los grupos son etiquetas, no categorias clinicas validadas.\n")

# 9. Imputacion multiple de IMC ------------------------------------------
cat("\nPREGUNTA 9. DATOS FALTANTES E IMPUTACION\n")
# 9a. Casos completos.
nmiss <- sum(is.na(p$imc)); regcc <- lm(alt~imc+edad+sede,data=p,na.action=na.omit)
cat("9a IMC faltantes=",nmiss," de ",nrow(p)," (",100*nmiss/nrow(p),"%); n completo=",nobs(regcc),"; pendiente IMC=",coef(regcc)["imc"],"; IC95%:\n",sep=""); print(confint(regcc,"imc")); print(coef(summary(regcc))["imc",])
# 9b. Solo se imputa IMC; predictores observados ALT, edad y sede.
impdat <- p[,c("imc","alt","edad","sede")]; impdat$sede <- factor(impdat$sede,levels=c("A","B"))
meth <- c(imc="pmm",alt="",edad="",sede=""); pred <- mice::make.predictorMatrix(impdat); pred[,] <- 0; pred["imc",c("alt","edad","sede")] <- 1; diag(pred) <- 0
imp <- mice::mice(impdat,m=20,maxit=10,method=meth,predictorMatrix=pred,seed=2026,printFlag=FALSE)
# 9c. Analisis y combinacion segun Rubin.
fit_mi <- with(imp,lm(alt~imc+edad+sede)); pool_mi <- mice::pool(fit_mi); tab_mi <- summary(pool_mi,conf.int=TRUE)
cat("9b Imputacion PMM finalizada: m=20, maxit=10, seed=2026.\n9c Resultado combinado:\n"); print(tab_mi)
cat("9d MAR significa que, condicionados a ALT, edad y sede observadas, la ausencia de IMC no depende del valor faltante no observado. Rubin combina incertidumbre dentro y entre imputaciones; no se promedian como si fueran una unica base.\n")

# 10. Reproducibilidad y revision ----------------------------------------
cat("\nPREGUNTA 10. REPRODUCIBILIDAD\n")
# 10a. Evidencia de sessionInfo y verificacion de codificacion evento.
writeLines(capture.output(sessionInfo()),"resultados/sesion.txt")
evento_correcto <- b$evento; evento_propuesto <- ifelse(b$evento==0,1,b$evento)
cat("10a sessionInfo guardada en resultados/sesion.txt; figuras guardadas en resultados/.\n")
cat("10d Verificacion evento: conteo correcto eventos=",sum(evento_correcto==1),", censuras=",sum(evento_correcto==0),"; si se cambia 0 a 1, eventos=",sum(evento_propuesto==1),", censuras=",sum(evento_propuesto==0),". El cambio es incorrecto porque censura no equivale a fallecimiento.\n",sep="")
write.csv(data.frame(variable=c("registros_glucosa","muestras_metodos","registros_lotes","corridas_lote","registros_tincion","biopsias","perfiles","imc_faltantes"),n=c(nrow(g),nrow(g),nrow(lotes),12,nrow(tinc),nrow(b),nrow(p),nmiss)),"resultados/resumen_bases.csv",row.names=FALSE)
cat("\nRESULTADOS PRINCIPALES\n")
cat("Pearson glucosa metodos r=",unname(r1$estimate),", p=",r1$p.value,"\n",sep="")
cat("Chi-cuadrado invasion-ganglio=",unname(chi3$statistic),", p=",chi3$p.value,"\n",sep="")
cat("IRR mitosis invasion=",wp["OR"],", p=",wp["p"],"\n",sep="")
cat("Log-rank p=",plr,"; Cox HR=",hr,"; p=",pcox,"\n",sep="")
cat("\nFIN DEL ANALISIS. Revise resultados/ y contraste los valores en el informe.\n")
sink()
