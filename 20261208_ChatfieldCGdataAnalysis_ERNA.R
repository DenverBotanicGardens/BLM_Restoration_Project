## April Goebl
## Script started 2026-12-08 (modified from 20231215_ChatfieldCGdataAnalysis_ERNAarchive)
## BLM Restoration project at Denver Botanic Gardens
## Analyze ERNA (Ericameria nauseosa) data from Chatfield Farms Common Garden Experiment 


rm(list=ls())
dev.off()


## LOAD PACKAGES AND FUNCTIONS -------------------------------------------------
library(dplyr)
library(stringr)
library(tidyr)
library(lme4)
library(car)
library(effects)

calcSE <- function(x){sd(x, na.rm=TRUE)/sqrt(length(x))}
## -----------------------------------------------------------------------------



## SET WORKING DIRECTORY -------------------------------------------------------
setwd("C:/Users/april.goebl/Denver Botanic Gardens/Conservation - Restoration/BLM-Grassland")
## -----------------------------------------------------------------------------




## ADD AND COMBINE FILES FOR GWAS/ GEA -----------------------------------------
ERNAphenot <- read.csv(file="AGoebl/ProjectWriteupsAndSlides/ERNA_ms/20241018_ChatfieldPhenotypes_2022.2023_ERNA.csv", sep=",", header=TRUE, dec=".")
ERNAfam <- read.csv(file="AGoebl/ProjectWriteupsAndSlides/ERNA_ms/ERNA_biallelic_individ60miss_hetexcess_depthmin3max15_sitemiss0.8_mq40.fam", sep="\t", header=FALSE)

## Add new ID column to match fam file
ERNAphenot$IDnew <- paste0("AG_ERNA_", ERNAphenot$ID)

## Add desired phenotype for relevant indivs to fam file
colnames(ERNAfam) <- c("IDnew","V2","V3","V4","V5","V6")
ERNAfam <- left_join(ERNAfam, (ERNAphenot %>% select(IDnew,DaysToFlwr2023)), by="IDnew")
## Remove column with all -9
ERNAfam <- ERNAfam %>% select(1:5,7)
colnames(ERNAfam) <- NULL

## Save updated fam file
write.table(ERNAfam, file="AGoebl/ProjectWriteupsAndSlides/ERNA_ms/ERNA_biallelic_individ60miss_hetexcess_depthmin3max15_sitemiss0.8_mq40_DAYSTOFLWR.fam", 
            sep="\t", row.names=FALSE, quote=FALSE)
## -----------------------------------------------------------------------------


## LOOK AT FILES FROM GWAS/ GEA ------------------------------------------------
ERNAassoc <- read.csv(file="AGoebl/ProjectWriteupsAndSlides/ERNA_ms/ERNA_biallelic_individ60miss_hetexcess_depthmin3max15_sitemiss0.8_mq40_DaysToFlwr.ulmm.assoc.txt", sep="\t", header=TRUE)
hist(ERNAassoc$p_wald)
hist(-log10(ERNAassoc$p_wald))
max(-log10(ERNAassoc$p_wald))
length(unique(ERNAassoc$chr))

## Look at lowest p-vals
ERNAassoc.ord <- ERNAassoc[order(ERNAassoc$p_wald),] 
ERNAassoc.loP <- ERNAassoc[ERNAassoc$p_wald<=0.001,]
ERNAassoc.loP <- ERNAassoc[-log10(ERNAassoc$p_wald)>=4,]

## Plot p-values along genomic coordiates
chr.list <- unique(ERNAassoc.loP$chr)

par(mfrow=c(5,2))
for (cc in chr.list) {
  chr.subst <- subset(ERNAassoc, chr == cc)
  
  plot(chr.subst$ps, -log10(chr.subst$p_wald), pch=19,cex=0.8,main=cc,
       xlab="Position along scafffold", ylab="-log10(p-val)",ylim=c(0,7))
}
## -----------------------------------------------------------------------------







## LOAD PHENOTYPE DATA --------------------------------------------------------------------------------------
ERNA <- read.csv(file="Chatfield/20261208_ChatfieldDataClean22_26_ERNA.csv", sep=",", header=TRUE, dec=".")
ERNA.sdZn <- read.csv(file="AGoebl/Seeds/20261209_ERNA_SdZnEtc.csv", sep=",", header=TRUE, dec=".")
ERNA.biovar <- read.csv(file="AGoebl/Seeds/20261209_ERNA_BioVarEtc.csv", sep=",", header=TRUE, dec=".")
#ERNA.biovarCG <- readRDS("AGoebl/Seeds/20240207_Chatfield_Biovars2022")


str(ERNA)

## ** Why is there an NA in source? **
ERNA[is.na(ERNA$Source),]
ERNA <- ERNA[1:1024,]

ERNA$Source <- as.factor(ERNA$Source)
ERNA$Block <- as.factor(ERNA$Block)
ERNA$ID <- as.factor(ERNA$ID)
## ----------------------------------------------------------------------------------------------






## ERNA - CREATE FLOWERING/ PHENOLOGY VARIABLE(S) ---------------------------------------------

## For 2023 and 2024, estimate days to 1st flwr & if flowered at all based on '1' in any pheno survey

## Calculate days to first flower
ERNA.startDate23 <- as.Date("2023-01-01")
ERNA.startDate24 <- as.Date("2024-01-01")

ERNA.phenoCols23 <- grep("^Phenology_2023", names(ERNA), value=TRUE)           #Get column names for phenology in 2023
ERNA.phenoCols24 <- grep("^Phenology_2024", names(ERNA), value=TRUE)           #Get column names for phenology in 2024

ERNA.phenoDate23 <- str_replace(ERNA.phenoCols23, "Phenology_", "")            #Obtain just date from phenology columns
ERNA.phenoDate23 <- as.Date(ERNA.phenoDate23, "%Y%m%d")
ERNA.phenoDate24 <- str_replace(ERNA.phenoCols24, "Phenology_", "")            
ERNA.phenoDate24 <- as.Date(ERNA.phenoDate24, "%Y%m%d")

DaysToFlwr23 <- ERNA.phenoDate23 - ERNA.startDate23                             #Calculate days from Jan 1 to each phenology survey 
DaysToFlwr24 <- ERNA.phenoDate24 - ERNA.startDate24                             #Calculate days from Jan 1 to each phenology survey 


## Loop over each phenology column & enter the num days since Jan 1 when a 1 (bud or later repro stage) first appears
ERNA$DaysToFlwr23 <- NA
for (pp in 1:length(ERNA.phenoCols23)) {
     ERNA$DaysToFlwr23[ERNA[,ERNA.phenoCols23[pp]]==1 & is.na(ERNA$DaysToFlwr23)] <- as.integer(DaysToFlwr23)[pp]
}
print(ERNA %>% group_by(Source) %>% dplyr::summarise(phenoAvg23=mean(DaysToFlwr23,na.rm=TRUE)), n=20)

ERNA$DaysToFlwr24 <- NA
for (pp in 1:length(ERNA.phenoCols24)) {
  ERNA$DaysToFlwr24[ERNA[,ERNA.phenoCols24[pp]]==1 & is.na(ERNA$DaysToFlwr24)] <- as.integer(DaysToFlwr24)[pp]
}
print(ERNA %>% group_by(Source) %>% dplyr::summarise(phenoAvg24=mean(DaysToFlwr24,na.rm=TRUE)), n=20)

## **********************************************************************************************
## ** Only use 1s after 0 was recorded, not if only NAs precede 1s? **
## ** In analysis, could skip rows in 2023 if NAs for phenology present? ** 
## **In analysis, could skip rows in 2024 if NAs for phenology present? **




## Make a flowered Yes or No column for 23-26
ERNA$FlwrYesNo23 <- NA 
ERNA$FlwrYesNo23[!is.na(ERNA$DaysToFlwr23)] <- 1                               #If there's a value in Days to Flwr, then enter Yes
ERNA$FlwrYesNo23[is.na(ERNA$DaysToFlwr23) & ERNA$Survival_20231013==1] <- 0    #If plt alive and didn't flwr, enter No
nrow(ERNA[ERNA$FlwrYesNo23==0,])                                               #Num that survived but didn't flower 
ERNA %>% group_by(Source) %>% dplyr::summarise(FlwrYesNo23_avg=mean(FlwrYesNo23,na.rm=TRUE))

ERNA$FlwrYesNo24 <- NA 
ERNA$FlwrYesNo24[!is.na(ERNA$DaysToFlwr24)] <- 1                               #If there's a value in Days to Flwr, then enter Yes
ERNA$FlwrYesNo24[is.na(ERNA$DaysToFlwr24) & ERNA$Survival_20241010==1] <- 0    #If plt alive and didn't flwr, enter No
nrow(ERNA[ERNA$FlwrYesNo24==0,])                                               #Num that survived but didn't flower 
ERNA %>% group_by(Source) %>% dplyr::summarise(FlwrYesNo24_avg=mean(FlwrYesNo24,na.rm=TRUE))

ERNA$FlwrYesNo25 <- NA 
ERNA$FlwrYesNo25[ERNA$Phenology_20251009==1] <- 1                              #If flwring was 1 in sole survey, enter 1
ERNA$FlwrYesNo25[ERNA$Phenology_20251009==0 & ERNA$Survival_20251009==1] <- 0  #If plt alive and didn't flwr, enter No
nrow(ERNA[ERNA$FlwrYesNo25==0,])                                               #Num that survived but didn't flower 
ERNA %>% group_by(Source) %>% dplyr::summarise(FlwrYesNo25_avg=mean(FlwrYesNo25,na.rm=TRUE))

ERNA$FlwrYesNo26 <- NA 
ERNA$FlwrYesNo26[ERNA$Phenology_20260924==1] <- 1                               #If flwring was 1 in sole survey, enter 1
ERNA$FlwrYesNo26[ERNA$Phenology_20260924==0 & ERNA$Survival_20260924==1] <- 0   #If plt alive and didn't flwr, enter No
nrow(ERNA[ERNA$FlwrYesNo26==0,])                                                #Num that survived but didn't flower 
nrow(ERNA[is.na(ERNA$FlwrYesNo26),])
ERNA %>% group_by(Source) %>% dplyr::summarise(FlwrYesNo26_avg=mean(FlwrYesNo26,na.rm=TRUE))


## ** ALSO LOOK AT PROPORTION FLOWERING ON EACH DATE FROM 2023 & 2024 **
## LOOK AT CHATGPT CODE AS GUIDE AND PLOT CUMULATIVE FLOWERING OVER TIME FOR EACH YEAR? **
## ---------------------------------------------------------------




## ----------------------------------------------------------------------------------------------
## ERNA - ESTIMATE END OF SEASON SURVIVAL 
ERNA$AliveYesNo22 <- NA
ERNA$AliveYesNo22[ERNA$Survival_20221108==1] <- 1
ERNA$AliveYesNo22[ERNA$Survival_20221108==0] <- 0
ERNA %>% group_by(Source) %>% dplyr::summarise(AliveYesNo22_Avg=mean(AliveYesNo22,na.rm=TRUE))

## ** This looks at proportion relative to starting numbers in 2022, not at start of season? **
ERNA$AliveYesNo23 <- NA
ERNA$AliveYesNo23[ERNA$Survival_20231013==1] <- 1
ERNA$AliveYesNo23[ERNA$Survival_20231013==0] <- 0
ERNA %>% group_by(Source) %>% dplyr::summarise(AliveYesNo23_Avg=mean(AliveYesNo23,na.rm=TRUE))

ERNA$AliveYesNo24 <- NA
ERNA$AliveYesNo24[ERNA$Survival_20241010==1] <- 1
ERNA$AliveYesNo24[ERNA$Survival_20241010==0] <- 0
ERNA %>% group_by(Source) %>% dplyr::summarise(AliveYesNo24_Avg=mean(AliveYesNo24,na.rm=TRUE))

ERNA$AliveYesNo25 <- NA
ERNA$AliveYesNo25[ERNA$Survival_20251009==1] <- 1
ERNA$AliveYesNo25[ERNA$Survival_20251009==0] <- 0
ERNA %>% group_by(Source) %>% dplyr::summarise(AliveYesNo25_Avg=mean(AliveYesNo25,na.rm=TRUE))

ERNA$AliveYesNo26 <- NA
ERNA$AliveYesNo26[ERNA$Survival_20260924==1] <- 1
ERNA$AliveYesNo26[ERNA$Survival_20260924==0] <- 0
ERNA %>% group_by(Source) %>% dplyr::summarise(AliveYesNo26_Avg=mean(AliveYesNo26,na.rm=TRUE))


## ** ESTIMATE SURVIVAL FOR 2023-2026 **
## ** (look at phenology estimates of days to first flower, do similar things for surv: days to death?)
## ** And/or look at ChatGPT code suggestion for cumulative survival over time ** 
## ---------------------------------------------------------------




## ERNA - ADD GROWTH RATE VARIABLES ------------------------------
## 2022
ERNA$GrwthRate22_Specific <- log(ERNA$Length_cm_20220915/ERNA$Length_cm_20220719)
ERNA$GrwthRate22_Absolute <- ERNA$Length_cm_20220915-ERNA$Length_cm_20220719
ERNA$GrwthRate22_Relative <- (ERNA$Length_cm_20220915-ERNA$Length_cm_20220719)/ERNA$Length_cm_20220719

## Look at early vs late growth if at least 3 height measurements are usable 
ERNA$GrwthRate22.E_Specific <- log(ERNA$Length_cm_20220719/ERNA$Length_cm_20220608)
ERNA$GrwthRate22.E_Absolute <- ERNA$Length_cm_20220719-ERNA$Length_cm_20220608
ERNA$GrwthRate22.E_Relative <- (ERNA$Length_cm_20220719-ERNA$Length_cm_20220608)/ERNA$Length_cm_20220608

plot(ERNA$GrwthRate22_Relative, ERNA$GrwthRate22.E_Relative)
plot(ERNA$GrwthRate22_Absolute, ERNA$GrwthRate22.E_Absolute)
plot(ERNA$GrwthRate22_Specific, ERNA$GrwthRate22.E_Specific)


## LOOK AT ACROSS YEAR GROWTH (height in 2022, 2024, 2026)? **
## ---------------------------------------------------------------




## LOOK AT AGB FOR 2023 & 2024 -----------------------------------
ERNA$AboveGroundBiomass_g
ERNA$AboveGroundBiomass2024_g
ERNA$AboveGroundBiomass_g[!is.na(ERNA$AboveGroundBiomass_g)] 
ERNA$AboveGroundBiomass2024_g[!is.na(ERNA$AboveGroundBiomass2024_g)] 
length(ERNA$AboveGroundBiomass_g[!is.na(ERNA$AboveGroundBiomass_g)])
length(ERNA$AboveGroundBiomass2024_g[!is.na(ERNA$AboveGroundBiomass2024_g)])
hist(ERNA$AboveGroundBiomass_g)
str(ERNA$AboveGroundBiomass_g)
hist(ERNA$AboveGroundBiomass2024_g)
str(ERNA$AboveGroundBiomass2024_g)

## FIELD SIZE IN 2022, 2024, 2026
str(ERNA$Length_cm_20220915)
hist(ERNA$Length_cm_20220915)
str(ERNA$Length_20241010)
hist(ERNA$Length_20241010)
str(ERNA$Length_20260924)
hist(ERNA$Length_20260924)
## ---------------------------------------------------------------



## LOOK AT REPRO BM DATA FOR 2023 & 2024
ERNA$ReproBiomass_g
ERNA$ReproBiomass_g[!is.na(ERNA$ReproBiomass_g)] 
length(ERNA$ReproBiomass_g[!is.na(ERNA$ReproBiomass_g)]) #Number of plts with bm data
hist(ERNA$ReproBiomass_g)
str(ERNA$ReproBiomass_g)

ERNA$ReproBiomass2024_g[!is.na(ERNA$ReproBiomass2024_g)] 
length(ERNA$ReproBiomass2024_g[!is.na(ERNA$ReproBiomass2024_g)]) #Number of plts with bm data
hist(ERNA$ReproBiomass2024_g)
str(ERNA$ReproBiomass2024_g)
## ---------------------------------------------------------------



## LOOK AT SLA IN 2023 -------------------------------------------
str(ERNA$SLA2023_mm2permg)
str(ERNA$LeafArea_cm2)
hist(ERNA$SLA2023_mm2permg)
hist(ERNA$LeafArea_cm2)
## -----------------------------------------------------------------------------------------
## -----------------------------------------------------------------------------------------







## ERNA - VISUALIZE RAW DATA ---------------------------------------------------------------

## Order populations for plotting 
## Order by average size or longitude or seed zone
#ERNA.longByMed <- with(ERNA, reorder(Source, Longitude, median, na.rm=TRUE))
#ERNA.dfByMed <- with(ERNA, reorder(Source, DaysToFlwr, median, na.rm=TRUE))
str(ERNA$SdZnOrderNum)
ERNA.sdznByMed <- with(ERNA, reorder(Source, as.integer(SdZnOrderNum), median, na.rm=TRUE))


ERNA.meds <- ERNA %>% group_by(Source) %>% 
             dplyr::summarise(Height22_MD=median(Length_cm_20220915,na.rm=TRUE), Height24_MD=median(Length_20241010,na.rm=TRUE),
                   Height26_MD=median(Length_20260924,na.rm=TRUE), GrowthAb_MD=median(GrwthRate22_Absolute,na.rm=TRUE),
                   GrowthRe_MD=median(GrwthRate22_Relative,na.rm=TRUE), GrowthSp_MD=median(GrwthRate22_Specific,na.rm=TRUE),
                   GrowthAbE_MD=median(GrwthRate22.E_Absolute,na.rm=TRUE), GrowthReE_MD=median(GrwthRate22.E_Relative,na.rm=TRUE), 
                   GrowthSpE_MD=median(GrwthRate22.E_Specific,na.rm=TRUE), DaysToFlwr23_MD=median(DaysToFlwr23,na.rm=TRUE),
                   DaysToFlwr24_MD=median(DaysToFlwr24,na.rm=TRUE), AGB23_MD=median(AboveGroundBiomass_g,na.rm=TRUE),
                   AGB24_MD=median(AboveGroundBiomass2024_g,na.rm=TRUE), ReproBM23_MD=median(ReproBiomass_g,na.rm=TRUE),
                   ReproBM24_MD=median(ReproBiomass2024_g,na.rm=TRUE))
ERNA.meds <- left_join(ERNA.meds, ERNA.SdZn, by="Source")





## Boxplots of raw data 
str(ERNA.meds$SdZnOrderNum)
#ERNA.meds$SdZnOrderNum <- as.integer(ERNA.meds$SdZnOrderNum)
ERNA.meds <- ERNA.meds[order(ERNA.meds$SdZnOrderNum),] #Order by seed zone


par(mfrow=c(1,3))

## Size 2022
boxplot(Length_cm_20220915 ~ ERNA.sdznByMed, data=ERNA,
        xlab=NA, ylab="Height (cm)", cex.lab=1.4, ylim=c(5,155),
        cex.axis=1.1, names=ERNA.meds$PopAbbrev, las=2,
        main="FINAL SIZE 2022", cex.main=1.4, col=ERNA.meds$HexCode)

## Size 2024
boxplot(Length_20241010 ~ ERNA.sdznByMed, data=ERNA,
        xlab=NA, ylab="Height (cm)", cex.lab=1.4, ylim=c(5,155),
        cex.axis=1.1, names=ERNA.meds$PopAbbrev, las=2,
        main="FINAL SIZE 2024", cex.main=1.4, col=ERNA.meds$HexCode)

## Size 2026
boxplot(Length_20260924 ~ ERNA.sdznByMed, data=ERNA,
        xlab=NA, ylab="Height (cm)", cex.lab=1.4, ylim=c(5,155),
        cex.axis=1.1, names=ERNA.meds$PopAbbrev, las=2,
        main="FINAL SIZE 2026", cex.main=1.4, col=ERNA.meds$HexCode)

## ** Combine sizes into 1 plot with grouped bars? **


## AGB 
boxplot(AboveGroundBiomass_g ~ ERNA.sdznByMed, data=ERNA, las=2,
        xlab=NA, ylab="Above-ground biomass (g) in 2023", cex.lab=1.25, cex.axis=0.99, names=ERNA.meds$PopAbbrev,
        cex.main=1.1, col=ERNA.meds$HexCode, main="PLANT BIOMASS 2023", ylim=c(0,350))

boxplot(AboveGroundBiomass2024_g ~ ERNA.sdznByMed, data=ERNA, las=2,
        xlab=NA, ylab="Above-ground biomass (g) in 2024", cex.lab=1.25, cex.axis=0.99, names=ERNA.meds$PopAbbrev,
        cex.main=1.1, col=ERNA.meds$HexCode, main="PLANT BIOMASS 2024", ylim=c(0,550))



## Growth rate(s) 2022 
## ** Visualize growth in a better way ** 
boxplot(GrwthRate22.E_Relative ~ ERNA.sdznByMed, data=ERNA, las=2,
        xlab=NA, ylab="Plant relative growth", cex.lab=1.25, cex.axis=0.99, names=ERNA.meds$PopAbbrev,
        cex.main=1.5, col=ERNA.meds$HexCode, main="EARLY SEASON GROWTH RATE 2022", ylim=c(-0.25,5.6))

boxplot(GrwthRate22.E_Absolute ~ ERNA.sdznByMed, data=ERNA, las=2,
        xlab=NA, ylab="Plant absolute growth", cex.lab=1.25, cex.axis=0.99, names=ERNA.meds$PopAbbrev,
        cex.main=1.1, col=ERNA.meds$HexCode, main="EARLY SEASON GROWTH RATE 2022", ylim=c(-10,35))

boxplot(GrwthRate22.E_Specific ~ ERNA.sdznByMed, data=ERNA, las=2,
        xlab=NA, ylab="Plant specific growth", cex.lab=1, cex.axis=0.9, names=ERNA.meds$PopAbbrev,
        cex.main=1.5, col=ERNA.meds$HexCode, main="EARLY SEASON GROWTH RATE 2022")

boxplot(GrwthRate22_Relative ~ ERNA.sdznByMed, data=ERNA, las=2,
        xlab=NA, ylab="Plant relative growth", cex.lab=1.25, cex.axis=0.99, names=ERNA.meds$PopAbbrev,
        cex.main=1.5, col=ERNA.meds$HexCode, main="LATE SEASON GROWTH RATE 2022", ylim=c(-0.35,3))

boxplot(GrwthRate22_Absolute ~ ERNA.sdznByMed, data=ERNA, las=2,
        xlab=NA, ylab="Plant absolute growth", cex.lab=1.25, cex.axis=0.99, names=ERNA.meds$PopAbbrev,
        cex.main=1.1, col=ERNA.meds$HexCode, main="LATE SEASON GROWTH RATE 2022")

boxplot(GrwthRate22_Specific ~ ERNA.sdznByMed, data=ERNA, las=2,
        xlab=NA, ylab="Plant specific growth", cex.lab=1, cex.axis=0.9, names=ERNA.meds$PopAbbrev,
        cex.main=1.5, col=ERNA.meds$HexCode, main="LATE SEASON GROWTH RATE 2022")

#plot.new()



## Flowering time
#boxplot(DaysToFlwr23 ~ ERNA.sdznByMed, data=ERNA, las=2,
#        xlab=NA, ylab="Days to first flower in 2023", cex.lab=1.25, cex.axis=0.99, names=ERNA.meds$PopAbbrev,
#        cex.main=1.1, col=ERNA.meds$HexCode, main="PHENOLOGY 2023")

#boxplot(DaysToFlwr24 ~ ERNA.sdznByMed, data=ERNA, las=2,
#        xlab=NA, ylab="Days to first flower in 2024", cex.lab=1.25, cex.axis=0.99, names=ERNA.meds$PopAbbrev,
#        cex.main=1.1, col=ERNA.meds$HexCode, main="PHENOLOGY 2024")



## Repro BM 
## ** Think about for repro, if didn't flower, should repro bm be zero or NA? ** 
#boxplot(ReproBiomass_g ~ ERNA.sdznByMed, data=ERNA, las=2,
#        xlab=NA, ylab="Reproductive biomass (g) in 2023", cex.lab=1.25, cex.axis=0.99, names=ERNA.meds$PopAbbrev,
#        cex.main=1.1, col=ERNA.meds$HexCode, main="REPRODUCTIVE OUTPUT 2023")

#boxplot(ReproBiomass2024_g ~ ERNA.sdznByMed, data=ERNA, las=2,
#        xlab=NA, ylab="Reproductive biomass (g) in 2024", cex.lab=1.25, cex.axis=0.99, names=ERNA.meds$PopAbbrev,
#        cex.main=1.1, col=ERNA.meds$HexCode, main="REPRODUCTIVE OUTPUT 2024")


## SLA 2023
boxplot(SLA2023_mm2permg ~ ERNA.sdznByMed, data=ERNA, las=2,
        xlab=NA, ylab="Specific leaf area (mm2/mg)", cex.lab=1.4, cex.axis=1.1, names=ERNA.meds$PopAbbrev,
        cex.main=1.4, col=ERNA.meds$HexCode, main="SPECIFIC LEAF AREA 2023", ylim=c(2,12))

boxplot(LeafArea_cm2 ~ ERNA.sdznByMed, data=ERNA, las=2,
        xlab=NA, ylab="Leaf area (cm2)", cex.lab=1.4, cex.axis=1.1, names=ERNA.meds$PopAbbrev,
        cex.main=1.4, col=ERNA.meds$HexCode, main="LEAF AREA 2023")


## Blank plot for legend
plot.new()
par(mfrow=c(1,1))
legend("center", unique(ERNA.meds$SdZnAbbrev[order(ERNA.meds$SdZnOrder, decreasing=FALSE)]), col="black",
       pt.bg=unique(ERNA.meds$HexCode[order(ERNA.meds$SdZnOrder, decreasing=FALSE)]), cex=1.7, pch=21)
## -------------------------
## -------------------------





## Plot means as points and SE as error bars
#ERNA.mn <- ERNA %>% group_by(Source) %>% dplyr::summarise(AliveYesNo22_MN=mean(AliveYesNo22,na.rm=TRUE), AliveYesNo22_SE=calcSE(AliveYesNo22),
#                                                          AliveYesNo23_MN=mean(AliveYesNo23,na.rm=TRUE), AliveYesNo23_SE=calcSE(AliveYesNo23), 
#                                                          AliveYesNo24_MN=mean(AliveYesNo24,na.rm=TRUE), AliveYesNo24_SE=calcSE(AliveYesNo24),
#                                                          AliveYesNo25_MN=mean(AliveYesNo25,na.rm=TRUE), AliveYesNo25_SE=calcSE(AliveYesNo25),
#                                                          AliveYesNo26_MN=mean(AliveYesNo26,na.rm=TRUE), AliveYesNo26_SE=calcSE(AliveYesNo26),
#                                                          DaysToFlwr23_MN=mean(DaysToFlwr23,na.rm=TRUE), DaysToFlwr23_SE=calcSE(DaysToFlwr23), 
#                                                          DaysToFlwr24_MN=mean(DaysToFlwr24,na.rm=TRUE), DaysToFlwr24_SE=calcSE(DaysToFlwr24), 
#                                                          FlwrYesNo23_MN=mean(FlwrYesNo23,na.rm=TRUE), FlwrYesNo23_SE=calcSE(FlwrYesNo23),
#                                                          FlwrYesNo24_MN=mean(FlwrYesNo24,na.rm=TRUE), FlwrYesNo24_SE=calcSE(FlwrYesNo24),
#                                                          FlwrYesNo25_MN=mean(FlwrYesNo25,na.rm=TRUE), FlwrYesNo25_SE=calcSE(FlwrYesNo25),
#                                                          FlwrYesNo26_MN=mean(FlwrYesNo26,na.rm=TRUE), FlwrYesNo26_SE=calcSE(FlwrYesNo26),
#                                                          ReproBM23_MN=mean(ReproBiomass_g,na.rm=TRUE), ReproBM24_MN=mean(ReproBiomass2024_g,na.rm=TRUE),
#                                                          ReproBM23_SE=calcSE(ReproBiomass_g), ReproBM24_SE=calcSE(ReproBiomass2024_g)) 

ERNA.mn <- ERNA %>% group_by(Source) %>% dplyr::summarise(ReproBM23_MN=mean(ReproBiomass_g,na.rm=TRUE), ReproBM24_MN=mean(ReproBiomass2024_g,na.rm=TRUE),
                                                          ReproBM23_SE=calcSE(ReproBiomass_g), ReproBM24_SE=calcSE(ReproBiomass2024_g)) 

## ** Estimate Survival & flowering rate by dividing number alive by original number in early 2022 (surv) or number alive in given yr (flwr rate) ***
ERNA.ctSurv <- ERNA %>% group_by(Source) %>% dplyr::summarise(AliveYesNo22_Ct=n())
#ERNA.ct26Surv <- ERNA %>% group_by(Source) %>% dplyr::summarise(AliveYesNo26_Ct=n()) #Same in all years
ERNA.smSurv <- ERNA %>% group_by(Source) %>% dplyr::summarise(AliveYesNo22_Sm=sum(AliveYesNo22,na.rm=TRUE))
ERNA.smSurv/ERNA.ctSurv
ERNA.sm26Surv <- ERNA %>% group_by(Source) %>% dplyr::summarise(AliveYesNo26_Sm=sum(AliveYesNo26,na.rm=TRUE))
ERNA.sm26Surv/ERNA.ctSurv
## ******************************************** ##

ERNA.mn <- left_join(ERNA.mn, ERNA.biovar, by="Source")
ERNA.mn <- ERNA.mn[order(ERNA.mn$SdZnOrder),]


## Survival by year
par(mfrow=c(3,2))
## ** add margin option to decrease white space **

#plot(c(1:20), ERNA.mn$AliveYesNo22_MN, col="black", pch=21, cex=1.5, ylab="Survival rate",xlab="Population",
#     ylim=c(0.2,1), bg=ERNA.mn$HexCode, xaxt="n",cex.lab=1.2, main="2022")
#arrows(c(1:20), ERNA.mn$AliveYesNo22_MN+ERNA.mn$AliveYesNo22_SE, c(1:20), ERNA.mn$AliveYesNo22_MN-ERNA.mn$AliveYesNo22_SE,
#       angle=90, length=0, col="grey")

#plot(c(1:20), ERNA.mn$AliveYesNo23_MN, col="black", pch=21, cex=1.5, ylab="Survival rate",xlab="Population",
#     ylim=c(0.2,1.), bg=ERNA.mn$HexCode, xaxt="n",cex.lab=1.2, main="2023")
#arrows(c(1:20), ERNA.mn$AliveYesNo23_MN+ERNA.mn$AliveYesNo23_SE, c(1:20), ERNA.mn$AliveYesNo23_MN-ERNA.mn$AliveYesNo23_SE,
#       angle=90, length=0, col="grey")

#plot(c(1:20), ERNA.mn$AliveYesNo24_MN, col="black", pch=21, cex=1.5, ylab="Survival rate",xlab="Population",
#     ylim=c(0.2,1), bg=ERNA.mn$HexCode, xaxt="n",cex.lab=1.2, main="2024")
#arrows(c(1:20), ERNA.mn$AliveYesNo24_MN+ERNA.mn$AliveYesNo24_SE, c(1:20), ERNA.mn$AliveYesNo24_MN-ERNA.mn$AliveYesNo24_SE,
#       angle=90, length=0, col="grey")

#plot(c(1:20), ERNA.mn$AliveYesNo25_MN, col="black", pch=21, cex=1.5, ylab="Survival rate",xlab="Population",
#     ylim=c(0.2,1), bg=ERNA.mn$HexCode, xaxt="n",cex.lab=1.2, main="2025")
#arrows(c(1:20), ERNA.mn$AliveYesNo25_MN+ERNA.mn$AliveYesNo25_SE, c(1:20), ERNA.mn$AliveYesNo25_MN-ERNA.mn$AliveYesNo25_SE,
#       angle=90, length=0, col="grey")

#plot(c(1:20), ERNA.mn$AliveYesNo26_MN, col="black", pch=21, cex=1.5, ylab="Survival rate",xlab="Population",
#     ylim=c(0.2,1), bg=ERNA.mn$HexCode, xaxt="n",cex.lab=1.2, main="2026")
#arrows(c(1:20), ERNA.mn$AliveYesNo26_MN+ERNA.mn$AliveYesNo26_SE, c(1:20), ERNA.mn$AliveYesNo26_MN-ERNA.mn$AliveYesNo26_SE,
#       angle=90, length=0, col="grey")




## Probability of flowering by year
#par(mfrow=c(2,2))
#plot(c(1:20), ERNA.mn$FlwrYesNo23_MN, col="black", pch=21, cex=1.5, ylab="Flowering rate",xlab="Population",
#     ylim=c(0.5,1.01), bg=ERNA.mn$HexCode, xaxt="n",cex.lab=1.2, main="2023")
#arrows(c(1:20), ERNA.mn$FlwrYesNo23_MN+ERNA.mn$FlwrYesNo23_SE, c(1:20), ERNA.mn$FlwrYesNo23_MN-ERNA.mn$FlwrYesNo23_SE,
#       angle=90, length=0, col="grey")

#plot(c(1:20), ERNA.mn$FlwrYesNo24_MN, col="black", pch=21, cex=1.5, ylab="Flowering rate",xlab="Population",
#     ylim=c(0.3,1.01), bg=ERNA.mn$HexCode, xaxt="n",cex.lab=1.2, main="2024")
#arrows(c(1:20), ERNA.mn$FlwrYesNo24_MN+ERNA.mn$FlwrYesNo24_SE, c(1:20), ERNA.mn$FlwrYesNo24_MN-ERNA.mn$FlwrYesNo24_SE,
#       angle=90, length=0, col="grey")

#plot(c(1:20), ERNA.mn$FlwrYesNo25_MN, col="black", pch=21, cex=1.5, ylab="Flowering rate",xlab="Population",
#     ylim=c(0.2,1.01), bg=ERNA.mn$HexCode, xaxt="n",cex.lab=1.2, main="2025")
#arrows(c(1:20), ERNA.mn$FlwrYesNo25_MN+ERNA.mn$FlwrYesNo25_SE, c(1:20), ERNA.mn$FlwrYesNo25_MN-ERNA.mn$FlwrYesNo25_SE,
#       angle=90, length=0, col="grey")

#plot(c(1:20), ERNA.mn$FlwrYesNo26_MN, col="black", pch=21, cex=1.5, ylab="Flowering rate",xlab="Population",
#     ylim=c(0.2,1.01), bg=ERNA.mn$HexCode, xaxt="n",cex.lab=1.2, main="2026")
#arrows(c(1:20), ERNA.mn$FlwrYesNo26_MN+ERNA.mn$FlwrYesNo26_SE, c(1:20), ERNA.mn$FlwrYesNo26_MN-ERNA.mn$FlwrYesNo26_SE,
#       angle=90, length=0, col="grey")



## Days to flowering by year
par(mfrow=c(1,2))
## Add pop labels, maybe remove 'Population'? 
plot(c(1:20), ERNA.mn$DaysToFlwr23_MN, col="black", pch=21, cex=1.5, ylab="Days to first flower",xlab="Population",
     ylim=c(185,252), bg=ERNA.mn$HexCode, xaxt="n",cex.lab=1.2, main="2023")
arrows(c(1:20), ERNA.mn$DaysToFlwr23_MN+ERNA.mn$DaysToFlwr23_SE, c(1:20), ERNA.mn$DaysToFlwr23_MN-ERNA.mn$DaysToFlwr23_SE,
       angle=90, length=0, col="grey")

plot(c(1:20), ERNA.mn$DaysToFlwr24_MN, col="black", pch=21, cex=1.5, ylab="Days to first flower",xlab="Population",
     ylim=c(170,252), bg=ERNA.mn$HexCode, xaxt="n",cex.lab=1.2, main="2024")
arrows(c(1:20), ERNA.mn$DaysToFlwr24_MN+ERNA.mn$DaysToFlwr24_SE, c(1:20), ERNA.mn$DaysToFlwr24_MN-ERNA.mn$DaysToFlwr24_SE,
       angle=90, length=0, col="grey")

plot.new()
legend("center", unique(ERNA.meds$SdZnAbbrev[order(ERNA.meds$SdZnOrder, decreasing=FALSE)]), col="black",
       pt.bg=unique(ERNA.meds$HexCode[order(ERNA.meds$SdZnOrder, decreasing=FALSE)]), cex=1.25, pch=21)




## Reproduction
par(mfrow=c(1,2))
par(mar=c(4, 4, 2, 2), xpd=TRUE) ##c(bottom, left, top, right)
par(pty = "s")
x_pos <- 1:20
plot(c(1:20), ERNA.mn$ReproBM23_MN, col="black", pch=21, cex=1.8, ylab="Reproductive biomass (g)",xlab=NA,
     ylim=c(0,62), bg=ERNA.mn$HexCode, xaxt="n",cex.lab=1.2, main="2023", cex.main=1.5)
arrows(c(1:20), ERNA.mn$ReproBM23_MN+ERNA.mn$ReproBM23_SE, c(1:20), ERNA.mn$ReproBM23_MN-ERNA.mn$ReproBM23_SE,
       angle=90, length=0, col="grey")
axis(side=1, at=x_pos, labels=ERNA.mn$PopAbbrev, las=2, cex.axis=0.8)

plot(c(1:20), ERNA.mn$ReproBM24_MN, col="black", pch=21, cex=1.8, ylab="Reproductive biomass (g)",xlab=NA,
     ylim=c(0,62), bg=ERNA.mn$HexCode, xaxt="n",cex.lab=1.2, main="2024", cex.main=1.5)
arrows(c(1:20), ERNA.mn$ReproBM24_MN+ERNA.mn$ReproBM24_SE, c(1:20), ERNA.mn$ReproBM24_MN-ERNA.mn$ReproBM24_SE,
       angle=90, length=0, col="grey")
axis(side=1, at=x_pos, labels=ERNA.mn$PopAbbrev, las=2, cex.axis=0.8)

legend("topright", unique(ERNA.meds$SdZnAbbrev[order(ERNA.meds$SdZnOrder, decreasing=FALSE)]), col="black",
       pt.bg=unique(ERNA.meds$HexCode[order(ERNA.meds$SdZnOrder, decreasing=FALSE)]), cex=0.85, pch=21)
## ---------------------------------------------------






## Bar plots of data (color by seed zone) --------------

## Survival by year
par(mfrow=c(5,1))
par(mar=c(4, 4, 2, 2), xpd=TRUE) ##c(bottom, left, top, right)

#ERNA.mn <- ERNA.mn[order(ERNA.mn$AliveYesNo22_MN),]
barXvals<-barplot(ERNA.mn$AliveYesNo22_MN, xlab=NA, ylab="Proportion alive", cex.lab=1.3, las=2, ylim=c(0,1),
                  main="2022", cex.main=1.25, col=ERNA.mn$HexCode, cex.names=0.9) #names=ERNA.mn$PopAbbrev, 
#arrows(barXvals, ERNA.mn$AliveYesNo22_MN+ERNA.mn$AliveYesNo22_SE, barXvals, ERNA.mn$AliveYesNo22_MN-ERNA.mn$AliveYesNo22_SE,
#       angle=90, length=0, col="black")

## ** add line at 50%? **

barXvals<-barplot(ERNA.mn$AliveYesNo23_MN, xlab=NA, ylab="Proportion alive", cex.lab=1.3, las=2, ylim=c(0,1),
                  main="2023", cex.main=1.25, col=ERNA.mn$HexCode, cex.names=0.9) #names=ERNA.mn$PopAbbrev
#arrows(barXvals, ERNA.mn$AliveYesNo23_MN+ERNA.mn$AliveYesNo23_SE, barXvals, ERNA.mn$AliveYesNo23_MN-ERNA.mn$AliveYesNo23_SE,
#       angle=90, length=0, col="black")

barXvals<-barplot(ERNA.mn$AliveYesNo24_MN, xlab=NA, ylab="Proportion alive", cex.lab=1.3, las=2, ylim=c(0,1),
                  main="2024", cex.main=1.25, col=ERNA.mn$HexCode, cex.names=0.9) #names=ERNA.mn$PopAbbrev
#arrows(barXvals, ERNA.mn$AliveYesNo24_MN+ERNA.mn$AliveYesNo24_SE, barXvals, ERNA.mn$AliveYesNo24_MN-ERNA.mn$AliveYesNo24_SE,
#       angle=90, length=0, col="black")

barXvals<-barplot(ERNA.mn$AliveYesNo25_MN, xlab=NA, ylab="Proportion alive", cex.lab=1.3, las=2, ylim=c(0,1),
                  main="2025", cex.main=1.25, col=ERNA.mn$HexCode, cex.names=0.9) #names=ERNA.mn$PopAbbrev, 
#arrows(barXvals, ERNA.mn$AliveYesNo25_MN+ERNA.mn$AliveYesNo25_SE, barXvals, ERNA.mn$AliveYesNo25_MN-ERNA.mn$AliveYesNo25_SE,
#       angle=90, length=0, col="black")

barXvals<-barplot(ERNA.mn$AliveYesNo26_MN, xlab=NA, ylab="Proportion alive", cex.lab=1.3, las=2, ylim=c(0,1),
                  names=ERNA.mn$PopAbbrev, main="2026", cex.main=1.25, col=ERNA.mn$HexCode, cex.names=0.9) #
#arrows(barXvals, ERNA.mn$AliveYesNo26_MN+ERNA.mn$AliveYesNo26_SE, barXvals, ERNA.mn$AliveYesNo26_MN-ERNA.mn$AliveYesNo26_SE,
#       angle=90, length=0, col="black")

plot.new()
legend("center", unique(ERNA.mn$SdZnAbbrev[order(ERNA.mn$SdZnOrder)]), 
       col=unique(ERNA.mn$HexCode[order(ERNA.mn$SdZnOrder)]), cex=1.5, pch=19)

## ** Surv might be better visualized with points for each year in the same plot and connected with a line showing decline over time (x-axis)
## ** a line for each population. Or look at cumulative survival plotting ideas after data manipulation ** 
#ERNA.mnSurv <- ERNA.mn %>% dplyr::select(c("Source", starts_with("AliveYesNo") & ends_with("_MN")))
#ERNA.mnSurv <- left_join(ERNA.mnSurv, ERNA.biovar, by="Source")
#plot(x=1:5, y=ERNA.mnSurv[1,2:6], type="n", ylim=c(0.1,1))
#for (ss in 1:nrow(ERNA.mnSurv)) {
#  lines(1:5, ERNA.mnSurv[ss,2:6], col=ERNA.mnSurv$HexCode[ss], lwd=2)
#}



dev.off()


## Probability of flowering by year
par(mfrow=c(4,1))
par(mar=c(4, 4, 3, 2), xpd=TRUE) ##c(bottom, left, top, right)
barplot(ERNA.mn$FlwrYesNo23_MN, xlab=NA, ylab="Flowering rate", cex.lab=1.3, las=2, ylim=c(0,1),
        names=ERNA.mn$PopAbbrev, main="2023", cex.main=1.25, col=ERNA.mn$HexCode, cex.names=0.9)
#arrows(barXvals, ERNA.mn$FlwrYesNo23_MN+ERNA.mn$FlwrYesNo23_SE, barXvals, ERNA.mn$FlwrYesNo23_MN-ERNA.mn$FlwrYesNo23_SE,
#       angle=90, length=0, col="black")

barplot(ERNA.mn$FlwrYesNo24_MN, xlab=NA, ylab="Flowering rate", cex.lab=1.3, las=2, ylim=c(0,1),
        names=ERNA.mn$PopAbbrev, main="2024", cex.main=1.25, col=ERNA.mn$HexCode, cex.names=0.9)
#arrows(barXvals, ERNA.mn$FlwrYesNo24_MN+ERNA.mn$FlwrYesNo24_SE, barXvals, ERNA.mn$FlwrYesNo24_MN-ERNA.mn$FlwrYesNo24_SE,
#       angle=90, length=0, col="black")

barplot(ERNA.mn$FlwrYesNo25_MN, xlab=NA, ylab="Flowering rate", cex.lab=1.3, las=2, ylim=c(0,1),
        names=ERNA.mn$PopAbbrev, main="2025", cex.main=1.25, col=ERNA.mn$HexCode, cex.names=0.9)
#arrows(barXvals, ERNA.mn$FlwrYesNo25_MN+ERNA.mn$FlwrYesNo25_SE, barXvals, ERNA.mn$FlwrYesNo25_MN-ERNA.mn$FlwrYesNo25_SE,
#       angle=90, length=0, col="black")

barplot(ERNA.mn$FlwrYesNo26_MN, xlab=NA, ylab="Flowering rate", cex.lab=1.3, las=2, ylim=c(0,1),
        names=ERNA.mn$PopAbbrev, main="2026", cex.main=1.25, col=ERNA.mn$HexCode, cex.names=0.9)
#arrows(barXvals, ERNA.mn$FlwrYesNo26_MN+ERNA.mn$FlwrYesNo26_SE, barXvals, ERNA.mn$FlwrYesNo26_MN-ERNA.mn$FlwrYesNo26_SE,
#       angle=90, length=0, col="black")




## Days to flowering by year
#par(mfrow=c(1,2))
#barplot(ERNA.mn$DaysToFlwr23_MN, xlab=NA, ylab="Days to first flower", cex.lab=1.2, las=2, ylim=c(0,259),
#        names=ERNA.mn$PopAbbrev, main="Ericameria nauseosa - 2023", cex.main=1.25, col=ERNA.mn$HexCode, cex.names=0.9)
#arrows(barXvals, ERNA.mn$DaysToFlwr23_MN+ERNA.mn$DaysToFlwr23_SE, barXvals, ERNA.mn$DaysToFlwr23_MN-ERNA.mn$DaysToFlwr23_SE,
#       angle=90, length=0, col="black")

#barplot(ERNA.mn$DaysToFlwr24_MN, xlab=NA, ylab="Days to first flower", cex.lab=1.2, las=2, ylim=c(0,259),
#        names=ERNA.mn$PopAbbrev, main="Ericameria nauseosa - 2024", cex.main=1.25, col=ERNA.mn$HexCode, cex.names=0.9)
#arrows(barXvals, ERNA.mn$DaysToFlwr24_MN+ERNA.mn$DaysToFlwr24_SE, barXvals, ERNA.mn$DaysToFlwr24_MN-ERNA.mn$DaysToFlwr24_SE,
#       angle=90, length=0, col="black")
## ---------------------------------------------------





## ERNA - LOOK AT CORRELATION BETWEEN TRAITS ----------------------------------------------
## specifically size and other traits such as repro and maybe survival and flowering probability **
plot(ERNA.meds$Height24_MD, ERNA.meds$ReproBM24_MD)


#par(mfrow=c(1,1))
#plot(ERNA.ht.mn$Height_MN, ERNA.gr.mn$Growth_MN, pch=19, col="black", cex=1.3,
#     xlab="Mean plant height", ylab="Mean relative growth rate", cex.lab=1.2)

plot(ERNA.mn$AliveYesNo23_MN, ERNA.mn$FlwrYesNo23_MN, col="black", pch=21, cex=1.5,
     bg=ERNA.mn$HexCode)

## Plot early vs late growth -----------
plot(ERNA.meds$GrowthRe_MD, ERNA.meds$GrowthReE_MD)
plot(ERNA.meds$GrowthAb_MD, ERNA.meds$GrowthAbE_MD)
plot(ERNA.meds$GrowthSp_MD, ERNA.meds$GrowthSpE_MD)
## ----------------------------------------------------------------------------------------




## ERNA - ESTIMATE VARIATION WITHIN POPULATIONS ------------------------------------------------------
## Calculate the coefficient of variation 
#ERNA.cv <- ERNA.cl %>% group_by(Source) %>% summarise(Height_CV=cv(Length_cm_20220915, na.rm=TRUE),
#                                                      Growth_CV=cv(GrwthRate_Relative, na.rm=TRUE),
#                                                      DaysToFlwr_CV=cv(DaysToFlwr, na.rm=TRUE))
#GrowthE_CV=cv(GrwthRateE_Relative, na.rm=TRUE))
#ERNA.cv$Sum_CV <- rowSums(ERNA.cv[2:5]) #Order by sum of cv
#ERNA.cv <- ERNA.cv[order(ERNA.cv$Sum_CV),]
#ERNA.cv <- left_join(ERNA.cv, ERNA.SdZn, by="Source")
## ----------------------------


## Make a vertical stripchart showing the CVs for all traits for each population
#par(mfrow=c(1,2))

#ERNA.cvH <- as.data.frame(cbind(ERNA.cv$Source, ERNA.cv$Height_CV))
#ERNA.cvH$Trait <- "Height_CV"
#ERNA.cvG <- as.data.frame(cbind(ERNA.cv$Source, ERNA.cv$Growth_CV))
#ERNA.cvG$Trait <- "Growth_CV"
#ERNA.cvGE <- as.data.frame(cbind(ERNA.cv$Source, ERNA.cv$GrowthE_CV))
#ERNA.cvGE$Trait <- "GrowthE_CV"
#ERNA.cvP <- as.data.frame(cbind(ERNA.cv$Source, ERNA.cv$DaysToFlwr_CV))
#ERNA.cvP$Trait <- "DaysToFlwr_CV"
#ERNA.cvAll <- rbind(ERNA.cvH, ERNA.cvG, ERNA.cvP) #ERNA.cvGE, 
#colnames(ERNA.cvAll) <- c("Source","CV","Trait")

#stripchart(as.numeric(CV) ~ Source, data=ERNA.cvAll, vertical=TRUE, pch=19, group.names=ERNA.cv$PopAbbrev, 
#           las=2, ylab="Coefficient of variation", cex.lab=1.4, cex=1.25)
#ERNA.Gcol <- ERNA.cvAll$Trait == "Growth_CV"
#stripchart(as.numeric(CV) ~ Source, data=ERNA.cvAll[ERNA.Gcol,], col="dodgerblue", vertical=TRUE, pch=19,cex=1.25, add=TRUE)
#ERNA.GEcol <- ERNA.cvAll$Trait == "GrowthE_CV"
#stripchart(as.numeric(CV) ~ Source, data=ERNA.cvAll[ERNA.GEcol,], col="blueviolet", vertical=TRUE, pch=19,cex=1.25, add=TRUE)
#ERNA.Pcol <- ERNA.cvAll$Trait == "DaysToFlwr_CV"
#stripchart(as.numeric(CV) ~ Source, data=ERNA.cvAll[ERNA.Pcol,], col="bisque3", vertical=TRUE, pch=19,cex=1.25, add=TRUE)

## Make stacked barplot to visualize cv for each trait and population
#ERNA.cvT <- as.matrix(rbind(as.vector(ERNA.cv$Height_CV), as.vector(ERNA.cv$Growth_CV),
#                            as.vector(ERNA.cv$DaysToFlwr_CV)))#, as.vector(ERNA.cv$GrowthE_CV)
#colnames(ERNA.cvT) <- ERNA.cv$Source

#barplot(ERNA.cvT, names=ERNA.cv$PopAbbrev, las=2, col=c("black","dodgerblue","bisque3"),
#        ylab="Coefficient of variation", cex.lab=1.3)
#plot.new()
#legend("center", c("Flowering phenology","Growth rate","Plant height"), 
#       col=c("bisque3","dodgerblue","black"), cex=1.7, pch=15, bty="n")
## ------------------------------------------------------------------------------




## ***********************************************


## ERNA - EVALUATE RELATIONSHIPS B/W TRAITS AND SOURCE CLIMATE ------------------------------------------
## Look at PCA of 19 bioclim variables to reduce number of predictors 
ERNA.pcaBiovar <- prcomp(ERNA.biovar[,2:20], scale=TRUE)
par(pty="s")
par(mfrow=c(1,1))
plot(x=ERNA.pcaBiovar$x[,1], y=ERNA.pcaBiovar$x[,2], pch=19, cex=1.4, col=ERNA.biovar$HexCode)
plot(x=ERNA.pcaBiovar$x[,2], y=ERNA.pcaBiovar$x[,3], pch=19, cex=1.4, col=ERNA.biovar$HexCode)
plot(x=ERNA.pcaBiovar$x[,3], y=ERNA.pcaBiovar$x[,4], pch=19, cex=1.4, col=ERNA.biovar$HexCode)

## Look at scree plot
ERNA.pcaBiovar$sdev[1]**2/sum(ERNA.pcaBiovar$sdev**2)
ERNA.pcaBV.varExpl <- ERNA.pcaBiovar$sdev^2/sum(ERNA.pcaBiovar$sdev^2)
barplot(ERNA.pcaBiovar$sdev[1:19]**2/sum(ERNA.pcaBiovar$sdev**2))
sum(ERNA.pcaBV.varExpl[1:2]) #top 2 PC axes explain over 63% of variation

## Add arrows on PCA plot and look at loadings 
biplot(ERNA.pcaBiovar)
ERNA.pcaBiovar$rotation #loadings
ERNA.pcaBiovar$rotation[,1:2] #loadings
ERNA.pc1 <- ERNA.pcaBiovar$rotation[,1][order(abs(ERNA.pcaBiovar$rotation[,1]))]
ERNA.pc2 <- ERNA.pcaBiovar$rotation[,2][order(abs(ERNA.pcaBiovar$rotation[,2]))]


## ** Look at Common Garden site, when are wettest/ driest/ coldest months... ** 

## Models
## Use 'top' biovars as determined by PCA
## The following bioclim vars selected due to high loadings in orthogonal directions along PC1 and PC2 
##BIO17 (or 14 precip driest month), BIO11 (or 1 annual mean temp), 
##BIO19 (or 16 precip wettest quarter or 13 precip wettest month), BIO7 (or 8 mean temp wettest quarter or 4 temp seasonality)

bv.names <- c("Temperature Annual Range (BIO7)",
              "Mean Temp. Coldest Quarter (BIO11)","Precipitation Driest Quarter (BIO17)",
              "Precipitation Coldest Quarter (BIO19)")

## Size
ERNA.ht22.bv.mod <- lmer(Length_cm_20220915 ~ scale(bio7) + scale(bio11) + scale(bio17) + scale(bio19) 
                       + (1|Block), data=ERNA)
summary(ERNA.ht22.bv.mod)
#Anova(ERNA.ht22.bv.mod)
plot(allEffects(ERNA.ht22.bv.mod))
plot(predictorEffects(ERNA.ht22.bv.mod))


#Select model form for growth **

## Flowering phenology
## Is negative binomial an appropriate model form for phenology?
hist(ERNA$DaysToFlwr23)
ERNA.df23.bv.mod <- glmer.nb(DaysToFlwr23 ~ scale(bio7) + scale(bio11) + scale(bio17) + scale(bio19)
                           + (1|Block), data=ERNA)

ERNA.df24.bv.mod <- glmer.nb(DaysToFlwr24 ~ scale(bio7) + scale(bio11) + scale(bio17) + scale(bio19)
                             + (1|Block), data=ERNA)
#Anova(ERNA.df23.bv.mod)
summary(ERNA.df23.bv.mod)
summary(ERNA.df24.bv.mod)
plot(allEffects(ERNA.df23.bv.mod))
plot(predictorEffects(ERNA.df23.bv.mod))
plot(predictorEffects(ERNA.df24.bv.mod))


## Add survival model **
## ** Binomial models with all years together and year as a fixed effect? **
## ** Also try CoxHaz model for time to death estimates/ cumulative surv over time? **
## ---------------------------------------



## Visualize raw data relationships with bioclimate vars
plot(ERNA$Length_cm_20220915 ~ ERNA$bio17) #Is there a curved relationship?
abline(v=ERNA.biovar$bio17[20], col="red")
plot(ERNA$Length_cm_20220915 ~ ERNA$bio19)
abline(v=ERNA.biovar$bio19[20], col="red")
plot(ERNA$Length_cm_20220915 ~ ERNA$bio11)
abline(v=ERNA.biovar$bio11[20], col="red")
#plot(ERNA$DaysToFlwr23 ~ ERNA$bio11)
#abline(v=ERNA.biovar$bio11[20], col="red")



## Calculate trait means
#ERNA.mn <- ERNA %>% group_by(Source) %>% 
#  dplyr::summarise(Height_MN=mean(Length_cm_20220915,na.rm=TRUE), Height_SE=calcSE(Length_cm_20220915),
#                   GrowthRe_MN=mean(GrwthRate_Relative,na.rm=TRUE), GrowthRe_SE=calcSE(GrwthRate_Relative),
#                   GrowthReE_MN=mean(GrwthRateE_Relative,na.rm=TRUE),GrowthReE_SE=calcSE(GrwthRateE_Relative))
#ERNA.mn <- left_join(ERNA.mn, ERNA.biovar, by="Source")



## Plot trait means and sE and add model lines to predictors with model support
## Size
#Anova(ERNA.ht.bv.mod)
#eff.ht.bio11 <- as.data.frame(predictorEffects(ERNA.ht.bv.mod)[2]) #Extract values for plotting model lines
#eff.ht.bio17 <- as.data.frame(predictorEffects(ERNA.ht.bv.mod)[3])
#eff.ht.bio19 <- as.data.frame(predictorEffects(ERNA.ht.bv.mod)[4])

#plot(as.vector(t(ERNA.mn[,19])), ERNA.mn$Height_MN, bg=ERNA.mn$HexCode, pch=21, col="black", cex=1.5, main=NA, 
#     cex.main=1.5, xlab=bv.names[2], ylab="Height (cm)", cex.lab=1.5, cex.axis=1.1, ylim=c(25,60))
#arrows(as.vector(t(ERNA.mn[,19])), ERNA.mn$Height_MN-ERNA.mn$Height_SE, as.vector(t(ERNA.mn[,19])), 
#       ERNA.mn$Height_MN+ERNA.mn$Height_SE, angle=90, col="grey", code=3, length=0, lwd=1.6) #Error bars
#lines(eff.ht.bio11$bio11[,1], eff.ht.bio11$bio11[,2],lwd=1,col="black") #Model fit
#abline(v=ERNA.biovar$bio11[20], col="red")

#plot(as.vector(t(ERNA.mn[,25])), ERNA.mn$Height_MN, bg=ERNA.mn$HexCode, pch=21, col="black", cex=1.5, main=NA, 
#     cex.main=1.5, xlab=bv.names[3], ylab="Height (cm)", cex.lab=1.5, cex.axis=1.1, ylim=c(25,60))
#arrows(as.vector(t(ERNA.mn[,25])), ERNA.mn$Height_MN-ERNA.mn$Height_SE, as.vector(t(ERNA.mn[,25])), 
#       ERNA.mn$Height_MN+ERNA.mn$Height_SE, angle=90, col="grey", code=3, length=0, lwd=1.6) #Error bars
#lines(eff.ht.bio17$bio17[,1], eff.ht.bio17$bio17[,2],lwd=1,col="black") #Model fit
#abline(v=ERNA.biovar$bio17[20], col="red")

#plot(as.vector(t(ERNA.mn[,27])), ERNA.mn$Height_MN, bg=ERNA.mn$HexCode, pch=21, col="black", cex=1.5, main=NA, 
#     cex.main=1.5, xlab=bv.names[4], ylab="Height (cm)", cex.lab=1.5, cex.axis=1.1, ylim=c(25,60))
#arrows(as.vector(t(ERNA.mn[,27])), ERNA.mn$Height_MN-ERNA.mn$Height_SE, as.vector(t(ERNA.mn[,27])), 
#       ERNA.mn$Height_MN+ERNA.mn$Height_SE, angle=90, col="grey", code=3, length=0, lwd=1.6) #Error bars
#lines(eff.ht.bio19$bio19[,1], eff.ht.bio19$bio19[,2],lwd=1,col="black") #Model fit
#abline(v=ERNA.biovar$bio19[20], col="red")




## Phenology
#Anova(ERNA.df324.bv.mod)
eff.df23.bio11 <- as.data.frame(predictorEffects(ERNA.df23.bv.mod)[2]) #Extract values for plotting model lines
eff.df24.bio11 <- as.data.frame(predictorEffects(ERNA.df24.bv.mod)[2]) #Extract values for plotting model lines
eff.df24.bio19 <- as.data.frame(predictorEffects(ERNA.df24.bv.mod)[4]) #Extract values for plotting model lines


#png("20250116_ERNAphenoVSclim.png", width=550, height=550, res=300, pointsize=6)
plot(as.vector(t(ERNA.mn$bio11)), ERNA.mn$DaysToFlwr23_MN, bg=ERNA.mn$HexCode, pch=21, col="black", cex=1.6, main=2023, 
     cex.main=1.5, xlab=bv.names[2], ylab="Days to first flower", cex.lab=1, cex.axis=1, cex.lab=1.3, ylim=c(185,245))#,
#xlab="Mean Temp. Coldest Quarter (Deg. C)")
arrows(as.vector(t(ERNA.mn$bio11)), ERNA.mn$DaysToFlwr23_MN-ERNA.mn$DaysToFlwr23_SE, as.vector(t(ERNA.mn$bio11)), 
       ERNA.mn$DaysToFlwr23_MN+ERNA.mn$DaysToFlwr23_SE, angle=90, col="grey", code=3, length=0, lwd=0.9) #Error bars
lines(eff.df23.bio11$bio11[,1], eff.df23.bio11$bio11[,2],lwd=0.9,col="black") #Model fit
abline(v=ERNA.biovar$bio11[20], col="red")
#dev.off()

plot(as.vector(t(ERNA.mn$bio11)), ERNA.mn$DaysToFlwr24_MN, bg=ERNA.mn$HexCode, pch=21, col="black", cex=1.6, main=2024, 
     cex.main=1.5, xlab=bv.names[2], ylab="Days to first flower", cex.lab=1, cex.axis=1, cex.lab=1.3, ylim=c(175,245))#,
#xlab="Mean Temp. Coldest Quarter (Deg. C)")
arrows(as.vector(t(ERNA.mn$bio11)), ERNA.mn$DaysToFlwr24_MN-ERNA.mn$DaysToFlwr24_SE, as.vector(t(ERNA.mn$bio11)), 
       ERNA.mn$DaysToFlwr24_MN+ERNA.mn$DaysToFlwr24_SE, angle=90, col="grey", code=3, length=0, lwd=0.9) #Error bars
lines(eff.df24.bio11$bio11[,1], eff.df24.bio11$bio11[,2],lwd=0.9,col="black") #Model fit
abline(v=ERNA.biovar$bio11[20], col="red")


plot(as.vector(t(ERNA.mn$bio19)), ERNA.mn$DaysToFlwr24_MN, bg=ERNA.mn$HexCode, pch=21, col="black", cex=1.2, main=2024, 
     cex.main=1.5, xlab=bv.names[4], ylab="Days to first flower", cex.lab=1, cex.axis=1, ylim=c(187,240))#,
arrows(as.vector(t(ERNA.mn$bio19)), ERNA.mn$DaysToFlwr24_MN-ERNA.mn$DaysToFlwr24_SE, as.vector(t(ERNA.mn$bio19)), 
       ERNA.mn$DaysToFlwr24_MN+ERNA.mn$DaysToFlwr24_SE, angle=90, col="grey", code=3, length=0, lwd=0.9) #Error bars
lines(eff.df24.bio19$bio19[,1], eff.df24.bio19$bio19[,2],lwd=0.9,col="black") #Model fit


## Blank plot
plot.new()
par(mfrow=c(1,1))
legend("center", unique(ERNA23.mn$SdZnAbbrev[order(ERNA23.mn$SdZnOrder, decreasing=FALSE)]), col="black",
       pt.bg=unique(ERNA23.mn$HexCode[order(ERNA23.mn$SdZnOrder, decreasing=FALSE)]), cex=1.65, pch=21)
## -----------------------------------------------------------------------------------------------------









## ** Exclude cols with original surv and len in 2022 ** 

## MAKE FILE WITH JUST COLUMNS/ PHENOTYPES OF INTEREST FOR ANALYSIS WITH GENOTYPE DATA --------------
ERNA.clSel <- ERNA.cl %>% dplyr::select(c("Source","ID","SentForSequencing_20230803","Length_cm_20220608",
                                          "Length_cm_20220719","Length_cm_20220915","DaysToFlwr","SLA_mm2permg",
                                          "bio1","bio2","bio3","bio4","bio5","bio6","bio7","bio8","bio9","bio10",
                                          "bio11","bio12","bio13","bio14","bio15","bio16","bio17","bio18","bio19",
                                          "Longitude","Latitude","HexCode","seed_zone","SdZnAbbrev","PopAbbrev")) 

write.csv(ERNA.clSel, "Chatfield/20241018_ChatfieldPhenotypes_ERNA.csv", row.names=FALSE)
## --------------------------------------------------------------------------------------------------

## ***********************************************






## ERNA - TEST FOR WATER TREATMENT EFFECT in 2022 ---------------------------------------------------
hist(log(ERNA.cl$Length_cm_20220915))
hist(ERNA.cl$Length_cm_20220915)
ERNA.tx.mod <- lmer(Length_cm_20220915 ~ Source + Treatment + (1|Block), data=ERNA.cl)
ERNA.pop.mod <- lmer(Length_cm_20220915 ~ Source + (1|Block), data=ERNA.cl)
models <- list(ERNA.tx.mod, ERNA.pop.mod)
mod.names <- c('IncldTx', 'JustPop')
aictab(cand.set = models, modnames = mod.names )
# No strong support for treatment (delta AICc very small)

hist(log(ERNA.cl$GrwthRate_Specific))
hist(ERNA.cl$GrwthRate_Specific)
hist(ERNA.cl$GrwthRate_Absolute)
hist(ERNA.cl$GrwthRate_Relative)
hist(log(ERNA.cl$GrwthRate_Relative))
ERNA.tx.mod <- lmer(GrwthRate_Specific ~ Source + Treatment + (1|Block), data=ERNA.cl)
ERNA.pop.mod <- lmer(GrwthRate_Specific ~ Source + (1|Block), data=ERNA.cl)
ERNA.tx.mod <- lmer(GrwthRate_Absolute ~ Source + Treatment + (1|Block), data=ERNA.cl)
ERNA.pop.mod <- lmer(GrwthRate_Absolute ~ Source + (1|Block), data=ERNA.cl)
ERNA.tx.mod <- lmer(log(GrwthRate_Relative) ~ Source + Treatment + (1|Block), data=ERNA.cl)
ERNA.pop.mod <- lmer(log(GrwthRate_Relative) ~ Source + (1|Block), data=ERNA.cl)
models <- list(ERNA.tx.mod, ERNA.pop.mod)
mod.names <- c('IncldTx', 'JustPop')
aictab(cand.set = models, modnames = mod.names )
# No support for treatment
## -----------------------------------------------------------------------------------------
## -----------------------------------------------------------------------------------------