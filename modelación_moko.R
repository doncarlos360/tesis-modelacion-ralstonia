library(biomod2)
library(raster)
library(dismo)
library(rJava)
library(xlsx)
library(caret)
library(egg)
library(ggpubr)
library(ggExtra)
library(ggplot2)
library(ggpubr)
library(reprex)
library(ade4)
library(sp)
library(terra)
#instalas maptools del package

# Definir directorio de trabajo -------------------------------------------
setwd ("C:/Users/D E L L/Desktop/10-TESIS/modelamiento moko")
# Cargar datos de los especie -----------------------------------------
data <- read.xlsx('c:/Users/D E L L/Desktop/10-TESIS/modelamiento moko/ralstonia.xlsx',1 )#con esto cargamos la especie, en este caso el bioma7 ZHT_P5
head(data)

# Seleccionamos la columna que tiene el especie/especie
myRespName <- 'ralstonia'

# Obtener los datos correspondientes a ausencia/presencia
myResp <- as.numeric(data[, myRespName])

# Obtener las coordenadas X e Y correspondientes a cada presencia/ausencia
myRespXY <- data[, c('x', 'y')]

# Cargar variables bioclimaticas ------------------------------------------
# Cargamos las variables bioclimaticas historicas
myExpl <- stack(list.files("C:/Users/D E L L/Desktop/10-TESIS/modelamiento moko/bios_actuales", full.names=T), RAT = FALSE)
#plot(myExpl)


# Seleccion de Variables --------------------------------------------------

# se verifica id's donde existen presencia de la especie ------------------

puntos_ralstonia<-data.frame(data[1:164,c("x", "y")])
ralstonia_cell_id <- cellFromXY(subset(myExpl,1), puntos_ralstonia)


ralstonia_df <- na.omit(as.data.frame(myExpl))
head(ralstonia_df)

pca_ralstonia <- dudi.pca(ralstonia_df,scannf = F, nf = 2) 

# # plot con los primeros dos ejes del PCA
#
# # plot con bio 1 y bio 2 del PCA ------------------------------------------
#esto plotea el analisis de componentes
#plot(pca_bioma$li[,1,2])

# ordenar los datos
#
sort(pca_ralstonia$li[,1])[1:10]
## remover los ids de los puntos
#
(to_remove <- which(pca_ralstonia$li[,1] < -10))
#
# ## recalcular el PCA
#
if(length(to_remove)){ ## remove outliers
  ralstonia_df <- ralstonia_df[ - to_remove,]
  pca_ralstonia <- dudi.pca(ralstonia_df,scannf = F, nf = 2)
}

# # Discriminar las presencias de los biomas  desde el espacio climatico
#Aca sale una imagen, por eso la comento mas abajo sale pdf, si desea imagen descomentar
#jpeg("output/Plots/Espacioclima_bioma7.jpg") 
#s.class(pca_bioma$li[,1:2],
#        fac= factor(rownames(bioma_df) %in% bioma_cell_id,
#                    levels = c("FALSE", "TRUE" ),
#                    labels = c("backgroud", "ZHT")), #estos nombres son con los que contiene el grafico
#        col=c("gray50","red"),
#        csta = 0,
#        cellipse = 2,
#        cpoint = .8,
#        pch = 16)
#dev.off()

#aca sale un pdf con el espacio climatico. Para cada punto en el espacio geografico hay un espacio climatico
#y para un punto en el espacio climatico hay varios puntos en el espacio geográfico
pdf("C:/Users/D E L L/Desktop/10-TESIS/modelamiento moko/output/plots/Espacioclima_ralstonia.pdf") #Esta es la ruta de guardado que se establece desde el principio poniendo la carpeta de trabajo
s.class(pca_ralstonia$li[,1:2],
        fac= factor(rownames(ralstonia_df) %in% ralstonia_cell_id,
                    levels = c("FALSE", "TRUE" ),
                    labels = c("backgroud", "ZHT")), 
        col=c("gray50","pink"),
        csta = 0,
        cellipse = 2,
        cpoint = .8,
        pch = 16)
dev.off()
# PCA myExpl de especie específico ---------------------------------

#library(maptools)
library(sp)

#aca se establece el sistema de referencias
ralstonia.spatial.points <- puntos_ralstonia
coordinates(ralstonia.spatial.points) <- ~x+y
wgs84 <- "+proj=longlat +ellps=WGS84"
projection(ralstonia.spatial.points) <- CRS("+proj=longlat +datum=WGS84")

myExpl.ralstonia_cor <- extract(myExpl,ralstonia.spatial.points)
str(myExpl.ralstonia_cor)
myExpl.ralstonia_cor <- na.omit(myExpl.ralstonia_cor)

# -------------------------------------------------------------------------

pca_ralstonia_myExpl <- dudi.pca(myExpl.ralstonia_cor,scannf = F, nf = 2)
sort(pca_ralstonia_myExpl$li[,1])[1:10]

## remover los ids de los puntos

(to_remove <- which(pca_ralstonia_myExpl$li[,1] < -10))

## recalcular el PCA

if(length(to_remove)){ ## remove outliers
  ralstonia_df <- myExpl.ralstonia_cor[ - to_remove,]
  pca_ralstonia_myExpl <- dudi.pca(myExpl.ralstonia_cor,scannf = F, nf = 2)
}

jpeg("C:/Users/D E L L/Desktop/10-TESIS/modelamiento moko/output/plots/pcaralstonia.jpeg", width = 800, height = 800, res=200)
s.corcircle(pca_ralstonia_myExpl$co, clab = 1)
dev.off()

# sub seleccion de myExpl
# -------------------------------------------------------------------------
#aca se corre la prueba jacknife que permite evaluar las variables mas relevantes.

maxent()

jackknife_ralstonia<- maxent(myExpl, as.data.frame(data[1:114,c("x", "y")]))

jpeg("output/plots/jackknife/jackknife.ralstonia.jpeg", width = 1600, height = 1600, res=125)
plot(jackknife_ralstonia, col="black", pch = 16)
dev.off()

pdf("output/plots/jackknife/jackknife.ralstonia.pdf")
plot(jackknife_ralstonia, col="red")
dev.off()


# Correlacion, colinearidad y variance inflation factor (VIF) -----------

prueba<-as.data.frame(myExpl.ralstonia_cor)
prueba <- na.omit(myExpl.ralstonia_cor)
# -------------------------------------------------------------------------
correlacion_ralstonia<-cor(x = prueba, method = "pearson")
write.xlsx(correlacion_ralstonia, "output/plots/correlacion/ralstoniaZHTCorrela.xlsx")

# # -------------------------------------------------------------------------
library(corrplot)
jpeg("output/plots/correlacion/ralstonia_corrplot.jpeg", width = 1600, height = 1600, res=125)
corrplot(corr = cor(x = prueba, method = "pearson"), method = "number")
dev.off()
# # -------------------------------------------------------------------------

library(usdm)
library(rio)

vifcor(myExpl.ralstonia_cor, th=0.7) #se recomiendan las variables que se deberan escribir en la fila 174
vif<-vifcor(myExpl.ralstonia_cor, th=0.7)
  capture.output(vif, file="output/plots/vif/ralstonia.doc")


myExpl_ralstonia <- stack(subset(myExpl, c("aspect",
                                      "bio_13","bio_2","bio_3",
                                      "hilldshade",
                                      "slope"))) #Aca se ponen los que recomienda el VIF1<5 en la 169

myExpl.ralstonia_cor <- extract(myExpl_ralstonia,ralstonia.spatial.points)
str(myExpl.ralstonia_cor)
myExpl.ralstonia_cor <- na.omit(myExpl.ralstonia_cor)
myExpl.ralstonia_cor <- as.data.frame(myExpl.ralstonia_cor)


vif(myExpl.ralstonia_cor)
vifstep(myExpl.ralstonia_cor)
vifcor(myExpl.ralstonia_cor, th=0.7)
vif<-vif(myExpl.ralstonia_cor)
write.xlsx( vif, "output/plots/vif/ralstonia.xlsx")


prueba_sub_cor<-as.data.frame(myExpl_ralstonia)
prueba_sub_cor <- na.omit(prueba_sub_cor)
post_correlacion_ralstonia<-cor(x = prueba_sub_cor, method = "pearson")
write.xlsx(post_correlacion_ralstonia, "output/plots/correlacion/post_corr_ralstonia.xlsx")

# si se hubieran creado las ausencias, sino a continuación se generan las pseudoausencias con el excel, pero como no es el caso se omite
# Format Data with true absences
myBiomodData <- BIOMOD_FormatingData(resp.var = myResp,
                                     expl.var = myExpl_ralstonia,
                                     resp.xy = myRespXY,
                                     resp.name = myRespName,
                                     filter.raster=TRUE)
myBiomodData
plot(myBiomodData)
jpeg("output/plots/ausencias/pseudoausencias_ralstonia.jpeg", width = 1600, height = 1200, res=130)
plot(myBiomodData)
dev.off()

pdf("output/plots/ausencias/pseudoausencias_bralstonia.pdf")
plot(myBiomodData)
dev.off()

# Transform true absences into potential pseudo-absences
myResp.PA <- ifelse(myResp == 1, 1, NA)

#----------------------------------------------------------------------------------------------------
#aca se crean las pseudoausencias con el R, si las creas antes comenta esta parte
#borrar .r
# Format Data with pseudo-absences : random method
#myBiomodData <- BIOMOD_FormatingData(resp.var = myResp.PA,
#                                       expl.var = myExpl_bioma,
#                                       resp.xy = myRespXY,
#                                       resp.name = myRespName,
#                                       PA.nb.rep = 1,
#                                       PA.nb.absences = 10000,
#                                       PA.strategy = 'random')
#plot(myBiomodData)

#jpeg("./output/Plots/Ausencias/pseudoausencias_bioma7.jpeg", width = 1600, height = 1200, res=130)
#plot(myBiomodData)
#dev.off()

#pdf("./output/Plots/Ausencias/pseudoausencias_bioma7.pdf")
#plot(myBiomodData)
#dev.off()
#---------------------------------------------------------------------------------------------
# Select multiple sets of pseudo-absences

#Aca creamos varios sets para ver con cual sirve mejor, de lo contrario no se corre si no vas con varios sets
# Transform true absences into potential pseudo-absences
#myResp.PA <- ifelse(myResp == 1, 1, NA)

# Format Data with pseudo-absences : random method
#myBiomodData.multi <- BIOMOD_FormatingData(resp.var = myResp.PA,
#                                           expl.var = myExpl,
#                                           resp.xy = myRespXY,
#                                           resp.name = myRespName,
#                                           PA.nb.rep = 4,
#                                           PA.nb.absences = c(10000, 5000, 1000, 500),
#                                           PA.strategy = 'random')
#myBiomodData.multi
#summary(myBiomodData.multi)
#plot(myBiomodData.multi)
#--------------------------------------------------------------------------------------------------
#Aca llamamos los modelos del paquete biomod2
#Ya la funcion ya no se llama molellingopcións, sino que se llama bm_ModelingOptions en la versión 4.2-5.2
# # bigboss parameters
opt.b <- bm_ModelingOptions(data.type = 'binary',
                            models = c("GLM", "GBM", "GAM", "CTA", "ANN", "SRE", "FDA", "MARS", "RF", "MAXENT",
                                       "MAXNET", "XGBOOST"), strategy='bigboss')

## en caso de que salga mal se puede probar con otro set de pseudoausencias

## Duration for turing all models sequential with default settings
## on 1 x 2.5 GHz processor: approx. 45 min tuning all models
## on 8 x 2.5 GHz processor: approx. 15 min tuning all models

# library(doParallel) #¿Para que funciona esta comentada?
# cl <- makeCluster(8)
# doParallel::registerDoParallel(cl)
# 
# time.seq <- system.time(
#   bm.tuning <- BIOMOD_Tuning(bm.format = myBiomodData, ME.env = myExpl_bioma, ME.n.bg = ncell(myExpl_bioma))
# )
# 
# #stopCluster(cl)
# 
# plot(bm.tuning$tune.CTA.rpart)
# plot(bm.tuning$tune.CTA.rpart2)
# plot(bm.tuning$tune.RF)
# plot(bm.tuning$tune.ANN)
# plot(bm.tuning$tune.MARS)
# plot(bm.tuning$tune.FDA)
# plot(bm.tuning$tune.GBM)
# plot(bm.tuning$tune.GAM)
# plot(bm.tuning$tune.GLM)
# plot(bm.tuning$tune.SRE)


# Get tuned modeling options
# myBiomodOptions <- bm.tuning$models.options

# Create the different validation datasets
myBiomodCV <- bm_CrossValidation(bm.format = myBiomodData, nb.rep=1)
head(myBiomodCV)

# Several validation strategies can be combined 
#¿Que significa establecer diferentes estretegias de corridas?
#Hace referencia a las corridas de los modelos RUN1 y 2, y posteriormente se corre una media de todos los modelos allrun.
DataSplitTable.b <- bm_CrossValidation(bm.format = myBiomodData,
                                       strategy = "kfold", # aca se pone Kfold
                                       nb.rep = 2,
                                       k = 3)
DataSplitTable.y <- bm_CrossValidation(bm.format = myBiomodData,
                                       strategy = "strat",
                                       k = 2,
                                       balance = "presences",
                                       strat = "x")

head(DataSplitTable.b)
head(DataSplitTable.y)
colnames(DataSplitTable.y)[1:2] <- c("RUN1", "RUN2")
myBiomodCV <- cbind(DataSplitTable.b, DataSplitTable.y)
head(myBiomodCV)

#poner 1 en cv.nb.rep y 0.70 en cv.perc ya que es el 70% para la parte de calibración y var. import 1
# Model single models
myBiomodModelOut <- BIOMOD_Modeling(bm.format = myBiomodData,
                                    bm.options = opt.b,
                                    modeling.id = 'AllModels',
                                    models = c("GLM", "GBM", "GAM", "CTA", "ANN", "SRE", "FDA", "MARS", "RF", "MAXENT",
                                               "MAXNET", "XGBOOST"), #luego se corren todos
                                    CV.strategy = 'random',
                                    CV.nb.rep = 1,
                                    CV.perc = 0.70,
                                    var.import = 1, #aca se establecen las corridas de cada modelo
                                    metric.eval = c('TSS','ROC'))
# seed.val = 123)
# nb.cpu = 8)

myBiomodModelOut


#si falla alguno no hay problema

# Get evaluation scores & variables importance
get_evaluations(myBiomodModelOut)
get_evaluations<-get_evaluations(myBiomodModelOut)
write.xlsx( get_evaluations, "output/plots/evaluaciones/ralstonia.xlsx")

get_variables_importance(myBiomodModelOut)
get_variables<-get_variables_importance(myBiomodModelOut)
write.xlsx( get_variables, "output/plots/evaluaciones/modelos/variables_ralstonia.xlsx")

# Guardar como JPEG
jpeg("output/plots/evaluaciones/modelos/EvalMeanModel_ralstonia.jpeg", 
     width = 2000, height = 1100, res = 125)
bm_PlotEvalMean(bm.out = myBiomodModelOut, 
                metric.eval = c('ROC', 'TSS'))  # Opcional: especificar métricas
dev.off()

# Guardar como PDF
pdf("output/plots/evaluaciones/modelos/EvalMeanModel_ralstonia.pdf", 
    width = 14, height = 11)
bm_PlotEvalMean(bm.out = myBiomodModelOut,
                metric.eval = c('ROC', 'TSS'))
dev.off()

# ========== EvalBoxplot - algo, algo ==========
jpeg("output/plots/evaluaciones/modelos/EvalboxModel_ralstonia.jpeg", 
     width = 2000, height = 1100, res = 125)
bm_PlotEvalBoxplot(bm.out = myBiomodModelOut, group.by = c('algo', 'algo'))
dev.off()

pdf("output/plots/evaluaciones/modelos/EvalboxModel_ralstonia.pdf", 
    width = 14, height = 11)
bm_PlotEvalBoxplot(bm.out = myBiomodModelOut, group.by = c('algo', 'algo'))
dev.off()

# ========== EvalBoxplot - algo, run ==========
jpeg("output/plots/evaluaciones/modelos/Evalbox2Model_ralstonia.jpeg", 
     width = 2000, height = 1100, res = 125)
bm_PlotEvalBoxplot(bm.out = myBiomodModelOut, group.by = c('algo', 'run'))
dev.off()

pdf("output/plots/evaluaciones/modelos/Evalbox2Model_ralstonia.pdf", 
    width = 14, height = 11)
bm_PlotEvalBoxplot(bm.out = myBiomodModelOut, group.by = c('algo', 'run'))
dev.off()

# ========== VarImpBoxplot - expl.var, algo, algo ==========
jpeg("output/plots/evaluaciones/modelos/VarImpBoxModel_ralstonia.jpeg", 
     width = 2300, height = 1200, res = 125)
bm_PlotVarImpBoxplot(bm.out = myBiomodModelOut, group.by = c('expl.var', 'algo', 'algo'))
dev.off()

pdf("output/plots/evaluaciones/modelos/VarImpBoxModel_ralstonia.pdf", 
    width = 14, height = 11)
bm_PlotVarImpBoxplot(bm.out = myBiomodModelOut, group.by = c('expl.var', 'algo', 'algo'))
dev.off()

# ========== VarImpBoxplot - expl.var, algo, run ==========
jpeg("output/plots/evaluaciones/modelos/VarImpbox2Model_ralstonia.jpeg", 
     width = 2300, height = 1200, res = 125)
bm_PlotVarImpBoxplot(bm.out = myBiomodModelOut, group.by = c('expl.var', 'algo', 'run'))
dev.off()

pdf("output/plots/evaluaciones/modelos/VarImpbox2Model_ralstonia.pdf", 
    width = 14, height = 11)
bm_PlotVarImpBoxplot(bm.out = myBiomodModelOut, group.by = c('expl.var', 'algo', 'run'))
dev.off()

# ========== VarImpBoxplot - algo, expl.var, run ==========
jpeg("output/plots/evaluaciones/modelos/VarImpBox3Model_ralstonia.jpeg", 
     width = 2300, height = 1200, res = 125)
bm_PlotVarImpBoxplot(bm.out = myBiomodModelOut, group.by = c('algo', 'expl.var', 'run'))
dev.off()

pdf("output/plots/evaluaciones/modelos/VarImpBox3Model_ralstonia.pdf", 
    width = 14, height = 11)
bm_PlotVarImpBoxplot(bm.out = myBiomodModelOut, group.by = c('algo', 'expl.var', 'run'))
dev.off()

# ========== Curvas de respuesta - median ==========
jpeg("output/plots/curvas_respuesta/modelos/median_ralstonia.jpeg", 
     width = 2300, height = 1200, res = 125)
bm_PlotResponseCurves(bm.out = myBiomodModelOut, 
                      models.chosen = get_built_models(myBiomodModelOut)[1:14],
                      fixed.var = 'median')
dev.off()

pdf("output/plots/curvas_respuesta/modelos/median_ralstonia.pdf", 
    width = 14, height = 11)
bm_PlotResponseCurves(bm.out = myBiomodModelOut, 
                      models.chosen = get_built_models(myBiomodModelOut)[1:14],
                      fixed.var = 'median')
dev.off()

# ========== Curvas de respuesta - mean ==========
jpeg("output/plots/curvas_respuesta/modelos/mean_ralstonia.jpeg", 
     width = 2300, height = 1200, res = 125)
bm_PlotResponseCurves(bm.out = myBiomodModelOut, 
                      models.chosen = get_built_models(myBiomodModelOut)[1:14],
                      fixed.var = 'mean')
dev.off()

pdf("output/plots/curvas_respuesta/modelos/mean_ralstonia.pdf", 
    width = 14, height = 11)
bm_PlotResponseCurves(bm.out = myBiomodModelOut, 
                      models.chosen = get_built_models(myBiomodModelOut)[1:14],
                      fixed.var = 'mean')
dev.off()

# ========== Curvas de respuesta - mean bivariado (modelo 3) ==========
jpeg("output/plots/curvas_respuesta/modelos/mean2_ralstonia.jpeg", 
     width = 1600, height = 1600, res = 125)
bm_PlotResponseCurves(bm.out = myBiomodModelOut, 
                      models.chosen = get_built_models(myBiomodModelOut)[3],
                      fixed.var = 'mean',
                      do.bivariate = TRUE)
dev.off()

pdf("output/plots/evaluaciones/modelos/mean2_ralstonia.pdf", 
    width = 14, height = 11)
bm_PlotResponseCurves(bm.out = myBiomodModelOut, 
                      models.chosen = get_built_models(myBiomodModelOut)[3],
                      fixed.var = 'mean',
                      do.bivariate = TRUE)
dev.off()

# Model ensemble models
myBiomodEM <- BIOMOD_EnsembleModeling(bm.mod = myBiomodModelOut,
                                      models.chosen = 'all',
                                      em.by = 'all',
                                      em.algo = c('EMmean', 'EMcv', 'EMci', 'EMmedian', 'EMca', 'EMwmean'), #estos son los metodos de ensamble
                                      metric.select = c('TSS'),
                                      metric.select.dataset	 = c("calibration"),
                                      metric.select.thresh = c(0.8),
                                      metric.eval = c('TSS', 'ROC'),
                                      var.import = 3,
                                      EMci.alpha = 0.05,
                                      EMwmean.decay = 'proportional')
myBiomodEM
# Get evaluation scores & variables importance
get_evaluations(myBiomodEM)
get_evaluations<-get_evaluations(myBiomodEM)
write.xlsx( get_evaluations, "output/plots/evaluaciones/ensambles/ralstonia.xlsx")

get_variables_importance(myBiomodEM)
get_variables<-get_variables_importance(myBiomodEM)
write.xlsx( get_variables, "output/plots/evaluaciones/ensambles/variables_ralstonia.xlsx")

# ========== EVALUACIONES DE ENSAMBLES ==========

# EvalMean - ensambles
jpeg("output/plots/evaluaciones/ensambles/EvalMeanensamble_ralstonia.jpeg", 
     width = 2000, height = 1100, res = 125)
bm_PlotEvalMean(bm.out = myBiomodEM, group.by = 'full.name')
dev.off()

pdf("output/plots/evaluaciones/ensambles/EvalMeanensamble_ralstonia.pdf", 
    width = 16, height = 11)
bm_PlotEvalMean(bm.out = myBiomodEM, group.by = 'full.name')
dev.off()

# EvalBoxplot - ensambles
jpeg("output/plots/evaluaciones/ensambles/Evalboxensamble_ralstonia.jpeg", 
     width = 2000, height = 1100, res = 125)
bm_PlotEvalBoxplot(bm.out = myBiomodEM, group.by = c('full.name', 'full.name'))
dev.off()

pdf("output/plots/evaluaciones/ensambles/Evalboxensamble_ralstonia.pdf", 
    width = 16, height = 12)
bm_PlotEvalBoxplot(bm.out = myBiomodEM, group.by = c('full.name', 'full.name'))
dev.off()

# VarImpBoxplot - expl.var, full.name, full.name
jpeg("output/plots/evaluaciones/ensambles/VarImpBoxensamble_ralstonia.jpeg", 
     width = 2000, height = 1100, res = 125)
bm_PlotVarImpBoxplot(bm.out = myBiomodEM, group.by = c('expl.var', 'full.name', 'full.name'))
dev.off()

pdf("output/plots/evaluaciones/ensambles/VarImpBoxensamble_ralstonia.pdf", 
    width = 18, height = 11)
bm_PlotVarImpBoxplot(bm.out = myBiomodEM, group.by = c('expl.var', 'full.name', 'full.name'))
dev.off()

# VarImpBoxplot - expl.var, algo, merged.by.run
jpeg("output/plots/evaluaciones/ensambles/VarImpBox2ensamble_ralstonia.jpeg", 
     width = 2000, height = 1100, res = 125)
bm_PlotVarImpBoxplot(bm.out = myBiomodEM, group.by = c('expl.var', 'algo', 'merged.by.run'))
dev.off()

pdf("output/plots/evaluaciones/ensambles/VarImpBox2ensamble_ralstonia.pdf", 
    width = 16, height = 11)
bm_PlotVarImpBoxplot(bm.out = myBiomodEM, group.by = c('expl.var', 'algo', 'merged.by.run'))
dev.off()

# VarImpBoxplot - algo, expl.var, merged.by.run
jpeg("output/plots/evaluaciones/ensambles/varImpBox3ensamble_ralstonia.jpeg", 
     width = 2000, height = 1100, res = 125)
bm_PlotVarImpBoxplot(bm.out = myBiomodEM, group.by = c('algo', 'expl.var', 'merged.by.run'))
dev.off()

pdf("output/plots/evaluaciones/ensambles/varImpBox3ensamble_ralstonia.pdf", 
    width = 16, height = 11)
bm_PlotVarImpBoxplot(bm.out = myBiomodEM, group.by = c('algo', 'expl.var', 'merged.by.run'))
dev.off()

# ========== CURVAS DE RESPUESTA - ENSAMBLES ==========

# Response curves - median (modelos 1, 5, 7)
jpeg("output/plots/curvas_respuesta/ensambles/medianensamble_ralstonia.jpeg", 
     width = 2000, height = 1100, res = 125)
bm_PlotResponseCurves(bm.out = myBiomodEM, 
                      models.chosen = get_built_models(myBiomodEM)[c(1, 5, 7)],
                      fixed.var = 'median')
dev.off()

pdf("output/plots/curvas_respuesta/ensambles/medianensamble_ralstonia.pdf", 
    width = 16, height = 11)
bm_PlotResponseCurves(bm.out = myBiomodEM, 
                      models.chosen = get_built_models(myBiomodEM)[c(1, 5, 7)],
                      fixed.var = 'median')
dev.off()

# Response curves - mean (modelos 1, 5, 7)
jpeg("output/plots/curvas_respuesta/ensambles/meanensamble_ralstonia.jpeg", 
     width = 2000, height = 1100, res = 125)
bm_PlotResponseCurves(bm.out = myBiomodEM, 
                      models.chosen = get_built_models(myBiomodEM)[c(1, 5, 7)],
                      fixed.var = 'mean')
dev.off()

pdf("output/plots/curvas_respuesta/ensambles/meanensamble_ralstonia.pdf", 
    width = 16, height = 11)
bm_PlotResponseCurves(bm.out = myBiomodEM, 
                      models.chosen = get_built_models(myBiomodEM)[c(1, 5, 7)],
                      fixed.var = 'mean')
dev.off()

# Response curves - mean bivariado (modelo 5)
jpeg("output/plots/curvas_respuesta/ensambles/mean2ensamble_ralstonia.jpeg", 
     width = 3000, height = 2200, res = 125)
bm_PlotResponseCurves(bm.out = myBiomodEM, 
                      models.chosen = get_built_models(myBiomodEM)[5],
                      fixed.var = 'mean',
                      do.bivariate = TRUE)
dev.off()

pdf("output/plots/curvas_respuesta/ensambles/mean2ensamble_ralstonia.pdf", 
    width = 25, height = 11)
bm_PlotResponseCurves(bm.out = myBiomodEM, 
                      models.chosen = get_built_models(myBiomodEM)[5],
                      fixed.var = 'mean',
                      do.bivariate = TRUE)
dev.off()

#----------------------------------------------------------------------------------------------------
#esto es una actualización que ya no es muy valida
# Evaluate models with Boyce index and MPA
#myBiomodPO <- BIOMOD_PresenceOnly(bm.mod = myBiomodModelOut,
#                                  bm.em = myBiomodEM, 
#                                  perc = 1)
#myBiomodPO

# Evaluate models with Boyce index and MPA (using background data)
#myBiomodPO <- BIOMOD_PresenceOnly(bm.mod = myBiomodModelOut,
#                                  bm.em = myBiomodEM, 
#                                  bg.env = values(myExpl_bioma))
#myBiomodPO
#--------------------------------------------------------------------------------------------------

# Project single models
myBiomodProj <- BIOMOD_Projection(bm.mod = myBiomodModelOut,
                                  proj.name = 'Current',
                                  new.env = myExpl_ralstonia,
                                  models.chosen = 'all',
                                  metric.binary = 'all',
                                  metric.filter = 'all',
                                  build.clamping.mask = TRUE)
myBiomodProj
#plot(myBiomodProj)

jpeg("output/plots/proyeccion/biomodprojsingle_ralstonia.jpeg", width = 2400, height = 2400, res=200)
plot(myBiomodProj)
dev.off()

pdf("output/plots/proyeccion/biomodprojsingle_ralstonia.pdf", width = 20, height = 23)
plot(myBiomodProj)
dev.off()

# Project ensemble models (from single projections)
myBiomodEMProj <- BIOMOD_EnsembleForecasting(bm.em = myBiomodEM, 
                                             bm.proj = myBiomodProj,
                                             models.chosen = 'all',
                                             metric.binary = 'all',
                                             metric.filter = 'all')
myBiomodEMProj <- BIOMOD_EnsembleForecasting(bm.em = myBiomodEM,
                                             proj.name = 'CurrentEM',
                                             new.env = myExpl_ralstonia,
                                             models.chosen = 'all',
                                             metric.binary = 'all',
                                             metric.filter = 'all')
myBiomodEMProj
#plot(myBiomodEMProj)

jpeg("output/plots/proyeccion/ensamprojectmodels_ralstonia.jpeg", width = 1900, height = 2000, res=125)
plot(myBiomodEMProj)
dev.off()
pdf("output/plots/proyeccion/ensamprojectmodels_ralstonia.pdf", width = 20, height = 23)
plot(myBiomodEMProj)
dev.off()

#Este es el futuro SSP2 2061-2080
# Load environmental variables 
#Configurar los biomas futuro ssp2 y se ponen las variables recomendadas por el VIF
myExplFuture <- stack(list.files("C:/Users/D E L L/Desktop/10-TESIS/modelamiento moko/bios_ssp245", full.names=T), RAT = FALSE)
myExplFuture <- stack(subset(myExplFuture, c("aspect",
                                             "bio_13","bio_2","bio_3",
                                             "hilldshade",
                                             "slope")))
# Load environmental variables extracted from BIOCLIM (bio_3, bio_4, bio_7, bio_11 & bio_12)
# data("bioclim_future")
# myExplFuture = rast(myExplFuture)

# Project onto future conditions
myBiomodProjectionFuturessp2 <- BIOMOD_Projection(bm.mod = myBiomodModelOut,
                                              proj.name = 'Future_ssp245_2061_2080',
                                              new.env = myExplFuture,
                                              models.chosen = 'all',
                                              metric.binary = 'TSS',
                                              build.clamping.mask = TRUE)

myBiomodEMProjFuturessp2 <- BIOMOD_EnsembleForecasting(bm.em = myBiomodEM, 
                                             bm.proj = myBiomodProjectionFuturessp2,
                                             models.chosen = 'all',
                                             metric.binary = 'all',
                                             metric.filter = 'all')

#plot(myBiomodProjectionFuturessp3)
#plot(myBiomodEMProjFuturessp3)

jpeg("output/plots/proyeccion/EMfuturessp2_ralstonia.jpeg", width = 2000, height = 2000, res=125)
plot(myBiomodProjectionFuturessp2)
dev.off()

pdf("output/plots/proyeccion/EMfuturessp2_ralstonia.pdf", width = 16, height = 16)
plot(myBiomodProjectionFuturessp2)
dev.off()

jpeg("output/plots/proyeccion/EMfutureprojecssp2_ralstonia.jpeg", width = 2000, height = 2000, res=125)
plot(myBiomodEMProjFuturessp2)
dev.off()

pdf("output/plots/proyeccion/EMfutureprojecssp2_ralstonia.pdf", width = 16, height = 16)
plot(myBiomodEMProjFuturessp2)
dev.off()


# Load current and future binary projections
CurrentProj <- get_predictions(myBiomodEMProj, metric.binary = "TSS")
FutureProj <- get_predictions(myBiomodEMProjFuturessp2, metric.binary = "TSS")

# Compute differences
myBiomodRangeSize <- BIOMOD_RangeSize(proj.current = CurrentProj, 
                                      proj.future = FutureProj)

myBiomodRangeSize$Compt.By.Models
range_size <- myBiomodRangeSize$Compt.By.Models
capture.output(range_size, file="output/plots/range_size/range_size_ssp245_2061_2080.txt") 

#plot(myBiomodRangeSize$Diff.By.Pixel)
jpeg("output/plots/range_size/rangesizessp2_ralstonia.jpeg", width = 2000, height = 2000, res=125)
plot(myBiomodRangeSize$Diff.By.Pixel)
dev.off()
pdf("output/plots/range_size/rangesizessp2_ralstonia.pdf", width = 14, height = 12)
plot(myBiomodRangeSize$Diff.By.Pixel)
dev.off()

# Represent main results, ESTA LINEA DE CODIGO CREA 3 GRAFICOS, es necesario exportarlos manualmente
gg = bm_PlotRangeSize(bm.range = myBiomodRangeSize, 
                      do.count = TRUE,
                      do.perc = TRUE,
                      do.maps = TRUE,
                      do.mean = TRUE,
                      do.plot = TRUE,
                      row.names = c("Species", "Dataset", "Run", "Algo"))

#Este es el futuro SSP2 2061-2080
# Load environmental variables extracted from BIOCLIM (bio_3, bio_4, bio_7, bio_11 & bio_12)
#Configurar los biomas futuro ssp3 y se copia para el ssp5
myExplFuture <- stack(list.files("C:/Users/D E L L/Desktop/10-TESIS/modelamiento moko/bios_ssp585", full.names=T), RAT = FALSE)
myExplFuture <- stack(subset(myExplFuture, c("aspect",
                                             "bio_13","bio_2","bio_3",
                                             "hilldshade",
                                             "slope")))
# Load environmental variables extracted from BIOCLIM (bio_3, bio_4, bio_7, bio_11 & bio_12)
# data("bioclim_future")
# myExplFuture = rast(myExplFuture)

# Project onto future conditions
myBiomodProjectionFuturessp5 <- BIOMOD_Projection(bm.mod = myBiomodModelOut,
                                              proj.name = 'Future_ssp585_2061_2080',
                                              new.env = myExplFuture,
                                              models.chosen = 'all',
                                              metric.binary = 'TSS',
                                              build.clamping.mask = TRUE)
myBiomodEMProjFuturessp5 <- BIOMOD_EnsembleForecasting(bm.em = myBiomodEM, 
                                                   bm.proj = myBiomodProjectionFuturessp5,
                                                   models.chosen = 'all',
                                                   metric.binary = 'all',
                                                   metric.filter = 'all')
#plot(myBiomodProjectionFuturessp5)
#plot(myBiomodEMProjFuturessp5)

jpeg("output/plots/proyeccion/EMfuturessp5_ralstonia.jpeg", width = 2000, height = 2000, res=125)
plot(myBiomodProjectionFuturessp5)
dev.off()

pdf("output/plots/proyeccion/EMfuturessp5_ralstonia.pdf", width = 16, height = 16)
plot(myBiomodProjectionFuturessp5)
dev.off()

jpeg("output/plots/proyeccion/EMfutureprojecssp5_ralstonia.jpeg", width = 2000, height = 2000, res=125)
plot(myBiomodEMProjFuturessp5)
dev.off()

pdf("output/plots/proyeccion/EMfutureprojecssp5_ralstonia.pdf", width = 16, height = 16)
plot(myBiomodEMProjFuturessp5)
dev.off()

# Load current and future binary projections
CurrentProj <- get_predictions(myBiomodEMProj, metric.binary = "TSS")
FutureProj <- get_predictions(myBiomodEMProjFuturessp5, metric.binary = "TSS")

# Compute differences
myBiomodRangeSize <- BIOMOD_RangeSize(proj.current = CurrentProj, 
                                      proj.future = FutureProj)

myBiomodRangeSize$Compt.By.Models
range_size <- myBiomodRangeSize$Compt.By.Models
capture.output(range_size, file="output/plots/range_size/range_size_ssp585_2061_2080.txt")

#plot(myBiomodRangeSize$Diff.By.Pixel)
jpeg("output/plots/range_size/rangesizessp5_ralstonia.jpeg", width = 2000, height = 2000, res=125)
plot(myBiomodRangeSize$Diff.By.Pixel)
dev.off()
pdf("output/plots/range_size/rangesizessp5_ralstonia.pdf", width = 14, height = 12)
plot(myBiomodRangeSize$Diff.By.Pixel)
dev.off()
# Represent main results 
gg = bm_PlotRangeSize(bm.range = myBiomodRangeSize, 
                      do.count = TRUE,
                      do.perc = TRUE,
                      do.maps = TRUE,
                      do.mean = TRUE,
                      do.plot = TRUE,
                      row.names = c("Species", "Dataset", "Run", "Algo"))


 