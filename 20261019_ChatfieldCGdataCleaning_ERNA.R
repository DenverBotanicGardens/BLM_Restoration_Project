## April Goebl
## Script started 2026-10-19 (modified from 20231215_ChatfieldCGdataAnalysis_ERNAarchive)
## BLM Restoration project at Denver Botanic Gardens
## Check, filter, and clean ERNA (Ericameria nauseosa) data from Chatfield Farms Common Garden Experiment 


rm(list=ls())
#dev.off()


## LOAD PACKAGES AND FUNCTIONS -------------------------------------------------
library(dplyr)
library(stringr)
library(tidyr)
## -----------------------------------------------------------------------------



## SET WORKING DIRECTORY -------------------------------------------------------
setwd("C:/Users/april.goebl/Denver Botanic Gardens/Conservation - Restoration/BLM-Grassland")
## -----------------------------------------------------------------------------




## ADD AND COMBINE FILES FOR GWAS/ GEA -----------------------------------------
ERNApheno <- read.csv(file="AGoebl/ProjectWriteupsAndSlides/ERNA_ms/20241018_ChatfieldPhenotypes_2022.2023_ERNA.csv", sep=",", header=TRUE, dec=".")
ERNAfam <- read.csv(file="AGoebl/ProjectWriteupsAndSlides/ERNA_ms/ERNA_biallelic_individ60miss_hetexcess_depthmin3max15_sitemiss0.8_mq40.fam", sep="\t", header=FALSE)

## Add new ID column to match fam file
ERNApheno$IDnew <- paste0("AG_ERNA_", ERNApheno$ID)

## Add desired phenotype for relevant indivs to fam file
colnames(ERNAfam) <- c("IDnew","V2","V3","V4","V5","V6")
ERNAfam <- left_join(ERNAfam, (ERNApheno %>% select(IDnew,DaysToFlwr2023)), by="IDnew")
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
ERNA22 <- read.csv(file="Chatfield/2022_data/20261201_ChatfieldData2022_ERNA.csv",sep=",",header=TRUE,dec=".")
ERNA23 <- read.csv(file="Chatfield/2023_data/20261119_ChatfieldData2023_ERNA.csv",sep=",",header=TRUE,dec=".")#,stringsAsFactors=FALSE)
ERNA24 <- read.csv(file="Chatfield/2024_data/CommonGarden/ERNA/20261202_ChatfieldCGsurveyData2024_ERNA_amgUpdates.csv",sep=",",header=TRUE,dec=".")
ERNA25 <- read.csv(file="Chatfield/2025_data/20261203_ChatfieldData2025_ERNA_amgUpdates.csv",sep=",",header=TRUE,dec=".")
ERNA26 <- read.csv(file="Chatfield/2026_data/20261001_ERNA_plant_1_amgUpdates.csv",sep=",",header=TRUE,dec=".")
ERNA.sla <- read.csv(file="Chatfield/2023_data/20241017_ChatfieldSLAdata2023_ERNA.csv",sep=",",header=TRUE,dec=".")
ERNA24.bm <- read.csv(file="Chatfield/2024_data/20261203_ChatfieldBMdata2024_ERNA.csv",sep=",",header=TRUE,dec=".")

ERNA.SdZn <- read.csv(file="AGoebl/Seeds/20231215_ERNA_LatLongSdZn_hexcodes.csv",sep=",",header=TRUE,dec=".")
ERNA.biovar <- readRDS("AGoebl/Seeds/20240131_ERNA_BiovarsAvg1980_2021")
## ----------------------------------------------------------------------------------------------




## ERNA - DATA CLEAN UP --------------------------------------------------------
str(ERNA22)
str(ERNA23)
str(ERNA24)
str(ERNA25)
str(ERNA26)
str(ERNA.sla)
str(ERNA24.bm)

ERNA22$Source <- as.factor(ERNA22$Source)
ERNA22$Block <- as.factor(ERNA22$Block)
ERNA22$ID <- as.factor(ERNA22$ID)
ERNA23$Source <- as.factor(ERNA23$Source)
ERNA23$Block <- as.factor(ERNA23$Block)
ERNA23$ID <- as.factor(ERNA23$ID)
ERNA23$Survival_20231013 <- as.integer(as.character(ERNA23$Survival_20231013))
ERNA23$Flowering_20231013 <- as.integer(as.character(ERNA23$Flowering_20231013))
ERNA24$ID <- as.factor(ERNA24$plantID)
ERNA25$ID <- as.factor(ERNA25$plantID)
ERNA26$ID <- as.factor(ERNA26$plantID)
ERNA.sla$ID <- as.factor(ERNA.sla$ID)
ERNA24.bm$Source <- as.factor(ERNA24.bm$Source)
ERNA24.bm$Block <- as.factor(ERNA24.bm$Block)
ERNA24.bm$ID <- as.factor(ERNA24.bm$ID)



## 2022 -----------------------------
## Note: Seedlings planted 4/20-4/28, first field surv survey 5/18, first replacements 5/18-5/19 (replaced if dead & missing & source available)
## (not replaced if appeared dead-no green tissue- but not missing, since these might not yet be fully dead.)
## Second surv/sz 6/8-6/10, second replacements 6/13 (replaced if dead on both 5/18 and 6/8, not replaced if only dead 6/8).

## Uncertainty around replacements and not tracking which individuals were replaced on which dates,
## led to confusion around which data could be used reliably for individuals that died early and were either replaced or not.
## Given this, ignore plants that died (likely from transplant shock) after initial planting and were either replaced or not. 

## Look at how many individuals fall into early death, which of these had tissue collected for DNA, etc. 
#length(ERNA22$Replaced_YorN[ERNA22$Replaced_YorN!=""])
#nrow(ERNA22[ERNA22$Replaced_YorN!="" & ERNA22$TissueCollected=="Y",])
#ERNA22[ERNA22$Replaced_YorN!="" & ERNA22$TissueCollected=="Y",]
#ERNA22[ERNA22$Replaced_YorN=="N" & ERNA22$TissueCollected=="Y",]
#length(ERNA22$TissueCollected[ERNA22$TissueCollected=="Y"])

## Make column for later filtering 
ERNA22$ExcludeBcReplaceYorN[ERNA22$Replaced_YorN!=""] <- "Y"
#testRm <- ERNA22[ERNA22$Replaced_YorN!="",] 
#testKeep <- ERNA22[ERNA22$Replaced_YorN=="",] 

## Check that surv is only 1, 0, and maybe NA
ERNA22[(ERNA22$Survival_20220608 < 0 | ERNA22$Survival_20220608 > 1) & !is.na(ERNA22$Survival_20220608),]
ERNA22[(ERNA22$Survival_20220719 < 0 | ERNA22$Survival_20220719 > 1) & !is.na(ERNA22$Survival_20220719),]
ERNA22[(ERNA22$Survival_20220909 < 0 | ERNA22$Survival_20220909 > 1) & !is.na(ERNA22$Survival_20220909),]
ERNA22[(ERNA22$Survival_20220915 < 0 | ERNA22$Survival_20220915 > 1) & !is.na(ERNA22$Survival_20220915),]
ERNA22[(ERNA22$Survival_20221108 < 0 | ERNA22$Survival_20221108 > 1) & !is.na(ERNA22$Survival_20221108),]

## Check that surv is only integers
ERNA22[ERNA22$Survival_20220608 - floor(ERNA22$Survival_20220608) != 0,]
ERNA22[ERNA22$Survival_20220719 - floor(ERNA22$Survival_20220719) != 0,] 
ERNA22[ERNA22$Survival_20220909 - floor(ERNA22$Survival_20220909) != 0,] 
ERNA22[ERNA22$Survival_20220915 - floor(ERNA22$Survival_20220915) != 0,] 
ERNA22[ERNA22$Survival_20221108 - floor(ERNA22$Survival_20221108) != 0,]

## Most indivs didn't flower in the first year, ignore phenology for 2022

## Check that length is only numeric
is.numeric(ERNA22$Length_cm_20220608)
is.numeric(ERNA22$Length_cm_20220719)
is.numeric(ERNA22$Length_cm_20220915)

## Check that if surv=0 for a given date, there are no length values for that date 
ERNA22$Length_cm_20220608[ERNA22$Survival_20220608 == 0]
ERNA22$Length_cm_20220719[ERNA22$Survival_20220719 == 0]
ERNA22$Length_cm_20220915[ERNA22$Survival_20220915 == 0]
## ----------------------------------




## 2023 -----------------------------
## Look at and address data from individuals following harvesting 
## If 'H', 'harvested', 'harvest', 'h.', 'coll AGB' in notes (e.g. 'H' in Notes_20231013) subsequent data should be NA
#setdiff(ERNA23$Notes_20230811,ERNA23$Notes_20230811.1) #Check difference in these two cols
#unique(ERNA23$Notes_20230607[ERNA23$Notes_20230607!=""])
#unique(ERNA23$Notes_20230705[ERNA23$Notes_20230705!=""])
#unique(ERNA23$Notes_20230728[ERNA23$Notes_20230728!=""])
#unique(ERNA23$Notes_20230811[ERNA23$Notes_20230811!=""])     #'coll AGB'
#unique(ERNA23$Notes_20230811.1[ERNA23$Notes_20230811.1!=""]) #'coll AGB'
#unique(ERNA23$Notes_20230901 [ERNA23$Notes_20230901!=""])    #'harvest','harvest/seed','dying, H','harvested','h. no inf dying','seed, h.','h. dry','seeding h.','seed H.' 
#unique(ERNA23$Notes_20230914[ERNA23$Notes_20230914!=""])     #'H'
#unique(ERNA23$Notes_20231013[ERNA23$Notes_20231013!=""])     #'H','Not harvested','no data collected; H','H? Looks like sm cut stems' 

## How to deal with data from harvested indivs, after harvesting? 
## Make subsequent (after harvesting for a given indiv) data NA only after harvest date
## Also add a column with Harvested Yes/No (any date in 2023) to use in filtering of data from later years

#ERNA23[grepl("coll", ERNA23$Notes_20230811.1),] 
#ERNA23[grepl("coll", ERNA23$Notes_20230811),] #Use Notes column 20230811.1 as it contains more than 20230811
ERNA23 <- ERNA23 %>% mutate(across(c(Survival_20230901, Survival_20230914, Survival_20231013), ~ dplyr::if_else(Notes_20230811.1=="coll AGB", NA_integer_, .x)))
ERNA23 <- ERNA23 %>% mutate(across(c(Flowering_20230901, Flowering_20230914, Flowering_20231013), ~ if_else(Notes_20230811.1=="coll AGB", NA_integer_, .x)))

#ERNA23[grepl("harvest", ERNA23$Notes_20230901),]          
#ERNA23[grepl("h\\.", ERNA23$Notes_20230901),]          
#ERNA23[grepl("H", ERNA23$Notes_20230901),]      
ERNA23 <- ERNA23 %>% mutate(across(c(Survival_20230914, Survival_20231013, Flowering_20230914, Flowering_20231013), 
                                   ~ if_else(str_starts(ERNA23$Notes_20230901,"harvest"), NA_integer_, .x)))
ERNA23 <- ERNA23 %>% mutate(across(c(Survival_20230914, Survival_20231013, Flowering_20230914, Flowering_20231013), 
                                   ~ if_else(str_detect(ERNA23$Notes_20230901,"h\\."), NA_integer_, .x)))
ERNA23 <- ERNA23 %>% mutate(across(c(Survival_20230914, Survival_20231013, Flowering_20230914, Flowering_20231013), 
                                   ~ if_else(str_detect(ERNA23$Notes_20230901,"H"), NA_integer_, .x)))

#ERNA23[grepl("H", ERNA23$Notes_20230914),]  
ERNA23 <- ERNA23 %>% mutate(across(c(Survival_20231013, Flowering_20231013), ~ if_else(Notes_20230914=="H", NA_integer_, .x)))

#ERNA23[grepl("H", ERNA23$Notes_20231013),] 
ERNA23 <- ERNA23 %>% mutate(across(c(Survival_20231013, Flowering_20231013), ~ if_else(Notes_20231013=="H", NA_integer_, .x)))


## Add a column with Harvested Yes/No (any date in 2023) to use in filtering of data from later years
ERNA23 <- ERNA23 %>% mutate(Harvested_2023=if_else(!is.na(AboveGroundBiomass_g), "Y", "N"))
#testKeep <- ERNA23[ERNA23$Harvested_2023=="N",] 


## Check that surv is only 1, 0 and maybe NA
ERNA23[(ERNA23$Survival_20230607 < 0 | ERNA23$Survival_20230607 > 1) & !is.na(ERNA23$Survival_20230607),]
ERNA23[(ERNA23$Survival_20230620 < 0 | ERNA23$Survival_20230620 > 1) & !is.na(ERNA23$Survival_20230620),]
ERNA23[(ERNA23$Survival_20230627 < 0 | ERNA23$Survival_20230627 > 1) & !is.na(ERNA23$Survival_20230627),]
ERNA23[(ERNA23$Survival_20230705 < 0 | ERNA23$Survival_20230705 > 1) & !is.na(ERNA23$Survival_20230705),]
ERNA23[(ERNA23$Survival_20230728 < 0 | ERNA23$Survival_20230728 > 1) & !is.na(ERNA23$Survival_20230728),]
ERNA23[(ERNA23$Survival_20230811 < 0 | ERNA23$Survival_20230811 > 1) & !is.na(ERNA23$Survival_20230811),]
ERNA23[(ERNA23$Survival_20230901 < 0 | ERNA23$Survival_20230901 > 1) & !is.na(ERNA23$Survival_20230901),]
ERNA23[(ERNA23$Survival_20230914 < 0 | ERNA23$Survival_20230914 > 1) & !is.na(ERNA23$Survival_20230914),]
ERNA23[(ERNA23$Survival_20231013 < 0 | ERNA23$Survival_20231013 > 1) & !is.na(ERNA23$Survival_20231013),]

#Check that surv is only integers (or NA)
ERNA23[ERNA23$Survival_20230607 - floor(ERNA23$Survival_20230607) != 0,]
ERNA23[ERNA23$Survival_20230620 - floor(ERNA23$Survival_20230620) != 0,]
ERNA23[ERNA23$Survival_20230627 - floor(ERNA23$Survival_20230627) != 0,]
ERNA23[ERNA23$Survival_20230705 - floor(ERNA23$Survival_20230705) != 0,]
ERNA23[ERNA23$Survival_20230728 - floor(ERNA23$Survival_20230728) != 0,]
ERNA23[ERNA23$Survival_20230811 - floor(ERNA23$Survival_20230811) != 0,]
ERNA23[ERNA23$Survival_20230901 - floor(ERNA23$Survival_20230901) != 0,]
ERNA23[ERNA23$Survival_20230914 - floor(ERNA23$Survival_20230914) != 0,]
ERNA23[ERNA23$Survival_20231013 - floor(ERNA23$Survival_20231013) != 0,]
tail(ERNA23[ERNA23$Survival_20231013 - floor(ERNA23$Survival_20231013) != 0,], n=24)

## Check that biomass is only numeric (no field size measurements taken in 2023)
is.numeric(ERNA23$AboveGroundBiomass_g)
is.numeric(ERNA23$ReproBiomass_g)

## Check that if surv=0 for a given date, there are no phenology values for that date, if false- change to NA
ERNA23$Flowering_20230607[ERNA23$Survival_20230607 == 0]
ERNA23$Flowering_20230620[ERNA23$Survival_20230620 == 0]
ERNA23$Flowering_20230627[ERNA23$Survival_20230627 == 0]
ERNA23$Flowering_20230705[ERNA23$Survival_20230705 == 0] <- NA
ERNA23$Flowering_20230728[ERNA23$Survival_20230728 == 0]
ERNA23$Flowering_20230811[ERNA23$Survival_20230811 == 0]
ERNA23$Flowering_20230901[ERNA23$Survival_20230901 == 0]
ERNA23$Flowering_20230914[ERNA23$Survival_20230914 == 0]
ERNA23$Flowering_20231013[ERNA23$Survival_20231013 == 0]

## Rename columns with 'Flowering' to 'Phenology' to match other years
names(ERNA23) <- sub("Flowering_", "Phenology_", names(ERNA23))

## For 2023-6-20 phenology, zeros were not entered if plt not flowering. Add those now:
## if NA in pheno 6/20 and 0 in pheno 6/27, change 6/20 to 0  
ERNA23 <- ERNA23 %>% mutate(Phenology_20230620=if_else(is.na(Phenology_20230620) & Phenology_20230627==0, 0, Phenology_20230620))
## ---------------------------------------------------------------




## 2024 -----------------------------
#setdiff(ERNA24$plantID,ERNA24$ID) #Check difference in these two cols
#anyDuplicated(ERNA24)
#sum(duplicated(ERNA24))

## Make an updated date column: remove time, save as date data format
ERNA24 <- ERNA24 %>% mutate(Date=as.Date(sub(" .*","", date), format="%m/%d/%Y"))

## Combine date columns separated by just a day or two, as these should represent one collection point in time
ERNA24 <- ERNA24 %>% mutate(Date = case_when(Date == as.Date("2024-06-27") ~ as.Date("2024-06-26"),
                                             Date == as.Date("2024-07-03") ~ as.Date("2024-07-01"),
                                             TRUE ~ Date), Date=format(Date, "%Y-%m-%d"))

## Change from long to wide format to make comparable to other years (modified from ChatGPT)
ERNA24wide <- select(ERNA24, -c("GlobalID","plantID","plantID_db","ParentGlobalID","CreationDate","Creator","EditDate","Editor")) %>% 
                tidyr::pivot_wider(id_cols=c(ID,Plant.Position.In.Row), names_from=Date, values_from=c(survival,phenology,notes,lengthInCm),
                            names_glue="{.value}_{format(as.Date(Date), '%Y%m%d')}")

#dim(ERNA24wide)
#n_distinct(ERNA24wide$ID)
#anyDuplicated(ERNA24wide$ID)

## Rename columns to match trait_date format from other years
names(ERNA24wide) <- sub("^survival_", "Survival_", names(ERNA24wide))
names(ERNA24wide) <- sub("^phenology_", "Phenology_", names(ERNA24wide))
names(ERNA24wide) <- sub("^lengthInCm_", "Length_", names(ERNA24wide))
names(ERNA24wide) <- sub("^notes_", "Notes_", names(ERNA24wide))

## Check that surv is only 1, 0 and maybe NA 
ERNA24wide[(ERNA24wide$Survival_20240626 < 0 | ERNA24wide$Survival_20240626 > 1) & !is.na(ERNA24wide$Survival_20240626),]
ERNA24wide[(ERNA24wide$Survival_20240701 < 0 | ERNA24wide$Survival_20240701 > 1) & !is.na(ERNA24wide$Survival_20240701),]
ERNA24wide[(ERNA24wide$Survival_20240711 < 0 | ERNA24wide$Survival_20240711 > 1) & !is.na(ERNA24wide$Survival_20240711),]
ERNA24wide[(ERNA24wide$Survival_20240718 < 0 | ERNA24wide$Survival_20240718 > 1) & !is.na(ERNA24wide$Survival_20240718),]
ERNA24wide[(ERNA24wide$Survival_20240725 < 0 | ERNA24wide$Survival_20240725 > 1) & !is.na(ERNA24wide$Survival_20240725),]
ERNA24wide[(ERNA24wide$Survival_20240730 < 0 | ERNA24wide$Survival_20240730 > 1) & !is.na(ERNA24wide$Survival_20240730),]
ERNA24wide[(ERNA24wide$Survival_20240808 < 0 | ERNA24wide$Survival_20240808 > 1) & !is.na(ERNA24wide$Survival_20240808),]
ERNA24wide[(ERNA24wide$Survival_20240813 < 0 | ERNA24wide$Survival_20240813 > 1) & !is.na(ERNA24wide$Survival_20240813),]
ERNA24wide[(ERNA24wide$Survival_20240820 < 0 | ERNA24wide$Survival_20240820 > 1) & !is.na(ERNA24wide$Survival_20240820),]
ERNA24wide[(ERNA24wide$Survival_20240827 < 0 | ERNA24wide$Survival_20240827 > 1) & !is.na(ERNA24wide$Survival_20240827),]
ERNA24wide[(ERNA24wide$Survival_20240903 < 0 | ERNA24wide$Survival_20240903 > 1) & !is.na(ERNA24wide$Survival_20240903),]
ERNA24wide[(ERNA24wide$Survival_20240910 < 0 | ERNA24wide$Survival_20240910 > 1) & !is.na(ERNA24wide$Survival_20240910),]
ERNA24wide[(ERNA24wide$Survival_20240925 < 0 | ERNA24wide$Survival_20240925 > 1) & !is.na(ERNA24wide$Survival_20240925),]
ERNA24wide[(ERNA24wide$Survival_20241004 < 0 | ERNA24wide$Survival_20241004 > 1) & !is.na(ERNA24wide$Survival_20241004),]
ERNA24wide[(ERNA24wide$Survival_20241010 < 0 | ERNA24wide$Survival_20241010 > 1) & !is.na(ERNA24wide$Survival_20241010),]

# Check that phenology is only 1, 0 and maybe NA 
ERNA24wide[(ERNA24wide$Phenology_20240626 < 0 | ERNA24wide$Phenology_20240626 > 1) & !is.na(ERNA24wide$Phenology_20240626),]
ERNA24wide[(ERNA24wide$Phenology_20240701 < 0 | ERNA24wide$Phenology_20240701 > 1) & !is.na(ERNA24wide$Phenology_20240701),]
ERNA24wide[(ERNA24wide$Phenology_20240711 < 0 | ERNA24wide$Phenology_20240711 > 1) & !is.na(ERNA24wide$Phenology_20240711),]
ERNA24wide[(ERNA24wide$Phenology_20240718 < 0 | ERNA24wide$Phenology_20240718 > 1) & !is.na(ERNA24wide$Phenology_20240718),]
ERNA24wide[(ERNA24wide$Phenology_20240725 < 0 | ERNA24wide$Phenology_20240725 > 1) & !is.na(ERNA24wide$Phenology_20240725),]
ERNA24wide[(ERNA24wide$Phenology_20240730 < 0 | ERNA24wide$Phenology_20240730 > 1) & !is.na(ERNA24wide$Phenology_20240730),]
ERNA24wide[(ERNA24wide$Phenology_20240808 < 0 | ERNA24wide$Phenology_20240808 > 1) & !is.na(ERNA24wide$Phenology_20240808),]
ERNA24wide[(ERNA24wide$Phenology_20240813 < 0 | ERNA24wide$Phenology_20240813 > 1) & !is.na(ERNA24wide$Phenology_20240813),]
ERNA24wide[(ERNA24wide$Phenology_20240820 < 0 | ERNA24wide$Phenology_20240820 > 1) & !is.na(ERNA24wide$Phenology_20240820),]
ERNA24wide[(ERNA24wide$Phenology_20240827 < 0 | ERNA24wide$Phenology_20240827 > 1) & !is.na(ERNA24wide$Phenology_20240827),]
ERNA24wide[(ERNA24wide$Phenology_20240903 < 0 | ERNA24wide$Phenology_20240903 > 1) & !is.na(ERNA24wide$Phenology_20240903),]
ERNA24wide[(ERNA24wide$Phenology_20240910 < 0 | ERNA24wide$Phenology_20240910 > 1) & !is.na(ERNA24wide$Phenology_20240910),]
ERNA24wide[(ERNA24wide$Phenology_20240925 < 0 | ERNA24wide$Phenology_20240925 > 1) & !is.na(ERNA24wide$Phenology_20240925),]
ERNA24wide[(ERNA24wide$Phenology_20241004 < 0 | ERNA24wide$Phenology_20241004 > 1) & !is.na(ERNA24wide$Phenology_20241004),]
ERNA24wide[(ERNA24wide$Phenology_20241010 < 0 | ERNA24wide$Phenology_20241010 > 1) & !is.na(ERNA24wide$Phenology_20241010),]

## Check that size is only numeric 
## Note: Size measured on a subset of plts on 10/10 only (end of 2024 season)
is.numeric(ERNA24wide$Length_20241010)

## Check that if surv=0 for a given date, there are no phenology or length values for that date
ERNA24wide$Phenology_20240626[ERNA24wide$Survival_20240626 == 0]
ERNA24wide$Phenology_20240701[ERNA24wide$Survival_20240701 == 0]
ERNA24wide$Phenology_20240711[ERNA24wide$Survival_20240711 == 0]
ERNA24wide$Phenology_20240718[ERNA24wide$Survival_20240718 == 0]
ERNA24wide$Phenology_20240725[ERNA24wide$Survival_20240725 == 0]
ERNA24wide$Phenology_20240730[ERNA24wide$Survival_20240730 == 0]
ERNA24wide$Phenology_20240808[ERNA24wide$Survival_20240808 == 0]
ERNA24wide$Phenology_20240813[ERNA24wide$Survival_20240813 == 0]
ERNA24wide$Phenology_20240820[ERNA24wide$Survival_20240820 == 0]
ERNA24wide$Phenology_20240827[ERNA24wide$Survival_20240827 == 0]
ERNA24wide$Phenology_20240903[ERNA24wide$Survival_20240903 == 0]
ERNA24wide$Phenology_20240910[ERNA24wide$Survival_20240910 == 0]
ERNA24wide$Phenology_20240925[ERNA24wide$Survival_20240925 == 0]
ERNA24wide$Phenology_20241004[ERNA24wide$Survival_20241004 == 0]
ERNA24wide$Phenology_20241010[ERNA24wide$Survival_20241010 == 0]
ERNA24wide$Length_20241010[ERNA24wide$Survival_20241010 == 0]
## ---------------------------------------------------------------





## 2025 -----------------------------
## Rename columns
ERNA25 <- ERNA25 %>% rename(Survival_20251009 = survival, Phenology_20251009 = phenology, Notes_20251009 = notes)

## No size data was collected in 2025

## Check that surv is only 1, 0 and maybe NA
ERNA25[(ERNA25$Survival_20251009 < 0 | ERNA25$Survival_20251009 > 1) & !is.na(ERNA25$Survival_20251009),]

#Check that phenology is only 1, 0 and maybe NA
ERNA25[(ERNA25$Phenology_20251009 < 0 | ERNA25$Phenology_20251009 > 1) & !is.na(ERNA25$Phenology_20251009),]

## Check that if surv=0 for a given date, there are no phenology values for that date
ERNA25$Phenology_20251009[ERNA25$Survival_20251009 == 0]

#If plt alive and 1 was not entered in flowering col, enter 0 (not NA) ** Don't do this for now
#ERNA25$Phenology_20251009[ERNA25$Survival_20251009==1 & is.na(ERNA25$Phenology_20251009)] 




## 2026 -----------------------------
colnames(ERNA26)
## Rename phenology and survival columns to include year
ERNA26 <- ERNA26 %>% rename(Survival_20260924 = survival, Phenology_20260924 = phenology, Length_20260924 = lengthInCm, Notes_20260924 = notes)

## Check that surv is only 1, 0 and maybe NA
ERNA26[(ERNA26$Survival_20260924 < 0 | ERNA26$Survival_20260924 > 1) & !is.na(ERNA26$Survival_20260924),]

#Check that phenology is only 1, 0 and maybe NA
ERNA26[(ERNA26$Phenology_20260924 < 0 | ERNA26$Phenology_20260924 > 1) & !is.na(ERNA26$Phenology_20260924),]

## Check that if surv=0 for a given date, there are no phenology values for that date
ERNA26$Phenology_20260924[ERNA26$Survival_20260924 == 0]

#If plt alive and 1 was not entered in flowering col, enter 0 (not NA) ** Don't do this for now
#ERNA26$Phenology_20260924[ERNA26$Survival_20260924==1 & is.na(ERNA26$Phenology_20260924)] 

## Size measured in 2026
## Check that size is only numeric 
is.numeric(ERNA26$Length_20260924)
## ----------------------------------------------------------------------




## Combine data from different years ------------------------------------
colnames(ERNA22)
colnames(ERNA23)
colnames(ERNA24wide)
colnames(ERNA25)
colnames(ERNA26)
colnames(ERNA24.bm)
colnames(ERNA.sla)
ERNA.sla <- ERNA.sla %>% rename(SLA2023_mm2permg = SLA_mm2permg, Notes23sla = Notes)  
ERNA24.bm <- ERNA24.bm %>% rename(Notes24bm = Notes)

#setdiff(ERNA23$SelectedToHarvest,ERNA23$SelectedToHarvest.1) #Check for differences
ERNA22.sel <- ERNA22 %>% dplyr::select(-c("DateMortalityObservedPreTransplant","TissueCollected")) 
ERNA23.sel <- ERNA23 %>% dplyr::select(-c("Treatment","Num.Assign_.InBlock","Row","PosInRow","Tag","SelectedToHarvest.1","Survival_2022")) 
ERNA24.sel <- ERNA24wide %>% dplyr::select(-c("Plant.Position.In.Row","Length_20240626","Length_20240701","Length_20240711",
                                              "Length_20240718","Length_20240725","Length_20240730","Length_20240808","Length_20240813",
                                              "Length_20240820","Length_20240827","Length_20240903","Length_20240910","Length_20240925",
                                              "Length_20241004")) 
ERNA25.sel <- ERNA25 %>% dplyr::select(-c("ObjectID","GlobalID","plantID_db","ParentGlobalID","CreationDate","Creator","EditDate","Editor","lengthInCm")) 
ERNA26.sel <- ERNA26 %>% dplyr::select(-c("ObjectID","GlobalID","plantID_db","ParentGlobalID","CreationDate","Creator","EditDate","Editor")) 
ERNAsla.sel <- ERNA.sla %>% dplyr::select(-c("Species","ConsumedLeafArea_cm2","PercentConsumed","ScaleLength_cm","OrigWeightOnOlderScale","X")) 
ERNA24bm.sel <- ERNA24.bm %>% dplyr::select(-c("Num.Assign_.InBlock","Row","PosInRow","Tag","SelectedToHarvest")) 

## Combine dataframes
ERNAdata.list <- list(ERNA22.sel, ERNA23.sel, ERNA24.sel, ERNA25.sel, ERNA26.sel, ERNA24bm.sel, ERNAsla.sel)
ERNAcomb <- ERNAdata.list %>% purrr::reduce(full_join, by="ID")
str(ERNAcomb)
colnames(ERNAcomb)
## ----------------------------------------------------------------------



## CLEAN UP -------------------------------------------------------------
## Confirm what plts were harvested in 2023 
## Look at notes in 24-26 for plts marked as Harvested_23 
#read.notes24 <- ERNAcomb[ERNAcomb$Harvested_2023=="Y",] %>% select(c(starts_with("Notes_2024"))) 
#read.notes25 <- ERNAcomb[ERNAcomb$Harvested_2023=="Y",] %>% select(c(starts_with("Notes_2025"))) 
#read.notes26 <- ERNAcomb[ERNAcomb$Harvested_2023=="Y",] %>% select(c(starts_with("Notes_2026"))) 

## Add NAs in data from 24-26 for survival, phenology, and size for 2023 harvested plants 
ERNAcomb.b <- ERNAcomb %>% dplyr::mutate(across(c(Survival_20240626,Survival_20240701,Survival_20240711,Survival_20240718,Survival_20240725,Survival_20240730,
                                             Survival_20240808,Survival_20240813,Survival_20240820,Survival_20240827,Survival_20240903,Survival_20240910,
                                             Survival_20240925,Survival_20241004,Survival_20241010,Phenology_20240626,Phenology_20240701,Phenology_20240711,
                                             Phenology_20240718,Phenology_20240725,Phenology_20240730,Phenology_20240808,Phenology_20240813,Phenology_20240820,
                                             Phenology_20240827,Phenology_20240903,Phenology_20240910,Phenology_20240925,Phenology_20241004,Phenology_20241010,
                                             Length_20241010,Survival_20251009,Phenology_20251009,Survival_20260924,Phenology_20260924,
                                             Length_20260924), ~ if_else(Harvested_2023=="Y", NA, .x)))

## Confirm that surv/ pheno treated appropriately in 2023 following harvest date 
## i.e. if harvested in 2023 and has zero anywhere in survival, look to see if correct or not 
#ERNA23.harv <- ERNA23.sel[ERNA23.sel$Harvested_2023=="Y",]



## Confirm what plts were harvested in 2024 
ERNAcomb.b$ID[!is.na(ERNAcomb.b$AboveGroundBiomass2024_g)]
## Add NAs in data from 25-26 for survival, phenology, and size for harvested plants 
ERNAcomb.c <- ERNAcomb.b %>% dplyr::mutate(across(c(Survival_20251009,Phenology_20251009,Survival_20260924,Phenology_20260924,
                                                    Length_20260924), ~ if_else(!is.na(AboveGroundBiomass2024_g), NA, .x)))

## Manually looked at 2024 for when harvesting happened and added NAs accordingly

## Confirm that surv/ pheno treated appropriately in 2024 following harvest date 
## i.e. If harvested in 2024 and has zero anywhere in survival, look to see if correct or not 
## and confirm that once NAs start, zero doesn't preceed unless plt was actually dead (a few plts that had already died were still harvested)
#ERNA24.comb <- left_join(ERNA24.sel, ERNA24.bm, by="ID")
#ERNA24.harv <- ERNA24.comb[!is.na(ERNA24.comb$AboveGroundBiomass2024_g),]



## Look into which plts were removed for SER transplants (6 plts dug up), change surv to 0 in 25-26
#unique(ERNA25$notes[ERNA25$notes!=""])
#ERNA25[grepl("SER", ERNA25$notes),]
#ERNA25$plantID[grepl("H", ERNA25$notes)]
## Look at what plts were alive at end of 24 and dead in 25 in blocks 7-10
ERNAcomb.c %>% filter(Survival_20241010==1, ERNAcomb.c$Survival_20251009==0) %>% pull(ID, Block)
## Suspected or possible (and 'corrected'/ changed to NA) IDs for SER harvested plants: 
## 682, 721 (block 7), 869 (block 8), 947 (block 9), 971 (block 9), 1013 (block 9), 1038, 1101



## Don't use individuals that have "Y" or "N" in 2022 Replaced_YorN column b/c of confusion around timing and what it means for subsequent data 
ERNAcomb.d <- ERNAcomb.c[ERNAcomb.c$Replaced_YorN=="",] 




## Check that once zero in surv, stays zero within each yr and the next years  (if becomes 1 later, could be data entry error; check these inconsistencies)
## Modified from ChatGPT
ERNA.survCols <- grep("^Survival_", names(ERNAcomb.d), value=TRUE) #get column names for survival cols
survLong <- ERNAcomb.d %>% select(c("ID", all_of(ERNA.survCols))) %>% 
                         pivot_longer(cols=all_of(ERNA.survCols), names_to="Date", names_pattern="^Survival_(.*)$", values_to="Survival") %>%
                         mutate(surveyDate=as.Date(NA), surveyDate=replace(surveyDate, nchar(Date)==8, as.Date(Date[nchar(Date)==8], 
                         format="%Y%m%d")))

## Identify survival inconsistencies in the data (eg. 0 to 1 survival transitions)
survInconsist <- survLong %>% filter(!is.na(Survival)) %>% group_by(ID) %>% arrange(surveyDate, .by_group=TRUE) %>%
                 mutate(prevDate=lag(Date), prevSurvey=lag(surveyDate), prevSurv=lag(Survival),
                        prevYr=as.integer(format(prevSurvey,"%Y")), currYr=as.integer(format(surveyDate,"%Y"))) %>%
                 filter(prevSurv==0, Survival==1) %>%
                 mutate(checkType=if_else(prevYr==currYr, "Within Yr","Across Yrs"))

table(survInconsist$checkType)
table(survInconsist$currYr)
table(survInconsist$prevYr)
survInconsist.22 <- survInconsist[survInconsist$currYr==2022 & survInconsist$checkType=="Within Yr",]
survInconsist.23 <- survInconsist[survInconsist$currYr==2023 & survInconsist$checkType=="Within Yr",]
survInconsist.24 <- survInconsist[survInconsist$currYr==2024 & survInconsist$checkType=="Within Yr",]
survInconsist.25 <- survInconsist[survInconsist$currYr==2025 & survInconsist$checkType=="Within Yr",]
survInconsist.26 <- survInconsist[survInconsist$currYr==2026 & survInconsist$checkType=="Within Yr",]
survInconsist.22to23 <- survInconsist[survInconsist$currYr==2023 & survInconsist$checkType=="Across Yrs",]
survInconsist.23to24 <- survInconsist[survInconsist$currYr==2024 & survInconsist$checkType=="Across Yrs",]
survInconsist.24to25 <- survInconsist[survInconsist$currYr==2025 & survInconsist$checkType=="Across Yrs",]
survInconsist.25to26 <- survInconsist[survInconsist$currYr==2026 & survInconsist$checkType=="Across Yrs",]

## Survival inconsistencies all fixed! 

## Check for consistency in flowering across each year (for 2023-2024)
## i.e. Check that phenology only increases or stays the same; once flowering=1, it shouldn't go back to 0 within that year
ERNA.phenoCols <- grep("^Phenology_", names(ERNAcomb.d), value=TRUE)                  #Get column names for phenology columns
ERNA.phenoCols <- grep("_2022|_2025|_2026", ERNA.phenoCols, invert=TRUE, value=TRUE)  #Keep only 23-24 flowering data 
phenoLong <- ERNAcomb.d %>% select(c("ID", all_of(ERNA.phenoCols))) %>% 
  pivot_longer(cols=all_of(ERNA.phenoCols), names_to="Date", names_pattern="^Phenology_(.*)$", values_to="Phenology") %>%
  mutate(surveyDate=as.Date(NA), surveyDate=replace(surveyDate, nchar(Date)==8, as.Date(Date[nchar(Date)==8], format="%Y%m%d")))

## Identify flowering inconsistencies in the data (eg. 1 to 0 phenology transitions)
phenoInconsist <- phenoLong %>% filter(!is.na(Phenology)) %>% group_by(ID) %>% arrange(surveyDate, .by_group=TRUE) %>%
  mutate(prevDate=lag(Date), prevSurvey=lag(surveyDate), prevPheno=lag(Phenology),
         prevYr=as.integer(format(prevSurvey,"%Y")),currYr=as.integer(format(surveyDate,"%Y"))) %>%
  filter(prevPheno==1, Phenology==0) %>%
  mutate(checkType=if_else(prevYr==currYr, "Within Yr","Across Yrs")) #Only interested in within year inconsistencies here

nrow(phenoInconsist[phenoInconsist$checkType=="Within Yr",])
head(phenoInconsist)
phenoInconsist.23 <- phenoInconsist[phenoInconsist$currYr==2023 & phenoInconsist$checkType=="Within Yr",]
phenoInconsist.24 <- phenoInconsist[phenoInconsist$currYr==2024 & phenoInconsist$checkType=="Within Yr",]

## Correct remaining few with code
#ERNAcomb.d$Phenology_20231013[ERNAcomb.d$ID=="514"] <- 1
#ERNAcomb.d$Phenology_20241010[ERNAcomb.d$ID=="341"] <- 1

## Phenology inconsistencies all fixed! 
## ----------------------------------------------------------------------







## ERNA - DATA MODS ----------------------------------------------------
## Add Source column where source name format matches Source in main data frame
ERNA.SdZn$Source <- str_replace(ERNA.SdZn$Code, "10-SOS", "")
ERNA.biovar$Source <- str_replace(ERNA.biovar$Pop, "10-SOS", "")

## Edit column names for biovariables
colnames(ERNA.biovar) <- c("Pop","bio1","bio2","bio3","bio4","bio5","bio6","bio7","bio8",
                           "bio9","bio10","bio11","bio12","bio13","bio14","bio15","bio16",
                           "bio17","bio18","bio19","Source")

## Add seed zone name abbreviation column
ERNA.SdZn$SdZnAbbrev[grepl("15 - 20 Deg. F. / 2 - 3", ERNA.SdZn$seed_zone)] = "humid, warm"  
ERNA.SdZn$SdZnAbbrev[grepl("0 - 5 Deg. F. / 3 - 6", ERNA.SdZn$seed_zone)] = "semi-humid, v.cold" 
ERNA.SdZn$SdZnAbbrev[grepl("5 - 10 Deg. F. / 3 - 6", ERNA.SdZn$seed_zone)] = "semi-humid, cold"
ERNA.SdZn$SdZnAbbrev[grepl("10 - 15 Deg. F. / 3 - 6", ERNA.SdZn$seed_zone)] = "semi-humid, cool"
ERNA.SdZn$SdZnAbbrev[grepl("15 - 20 Deg. F. / 3 - 6", ERNA.SdZn$seed_zone)] = "semi-humid, warm"
ERNA.SdZn$SdZnAbbrev[grepl("20 - 25 Deg. F. / 3 - 6", ERNA.SdZn$seed_zone)] = "semi-humid, v.warm"
ERNA.SdZn$SdZnAbbrev[grepl("10 - 15 Deg. F. / 6 - 12", ERNA.SdZn$seed_zone)] = "semi-arid, cool"
ERNA.SdZn$SdZnAbbrev[grepl("15 - 20 Deg. F. / 6 - 12", ERNA.SdZn$seed_zone)] = "semi-arid, warm"
ERNA.SdZn$SdZnAbbrev[grepl("20 - 25 Deg. F. / 6 - 12", ERNA.SdZn$seed_zone)] = "semi-arid, v.warm"
ERNA.SdZn$SdZnAbbrev[grepl("20 - 25 Deg. F. / 12 - 30", ERNA.SdZn$seed_zone)] = "arid, v.warm"

## Add column with seed zone or pop 'order'
ERNA.SdZn$SdZnOrder[grepl("15 - 20 Deg. F. / 2 - 3", ERNA.SdZn$seed_zone)] = "A"    #humid, warm  
ERNA.SdZn$SdZnOrder[grepl("0 - 5 Deg. F. / 3 - 6", ERNA.SdZn$seed_zone)] = "B"      #semi-humid, v.cold 
ERNA.SdZn$SdZnOrder[grepl("5 - 10 Deg. F. / 3 - 6", ERNA.SdZn$seed_zone)] = "C"     #semi-humid, cold
ERNA.SdZn$SdZnOrder[grepl("10 - 15 Deg. F. / 3 - 6", ERNA.SdZn$seed_zone)] = "D"    #semi-humid, cool
ERNA.SdZn$SdZnOrder[grepl("15 - 20 Deg. F. / 3 - 6", ERNA.SdZn$seed_zone)] = "E"    #semi-humid, warm
ERNA.SdZn$SdZnOrder[grepl("20 - 25 Deg. F. / 3 - 6", ERNA.SdZn$seed_zone)] = "F"    #semi-humid, v.warm
ERNA.SdZn$SdZnOrder[grepl("10 - 15 Deg. F. / 6 - 12", ERNA.SdZn$seed_zone)] = "G"   #semi-arid, cool
ERNA.SdZn$SdZnOrder[grepl("15 - 20 Deg. F. / 6 - 12", ERNA.SdZn$seed_zone)] = "H"   #semi-arid, warm
ERNA.SdZn$SdZnOrder[grepl("20 - 25 Deg. F. / 6 - 12", ERNA.SdZn$seed_zone)] = "I"   #semi-arid, v.warm
ERNA.SdZn$SdZnOrder[grepl("20 - 25 Deg. F. / 12 - 30", ERNA.SdZn$seed_zone)] = "J"  #arid, v.warm

ERNA.SdZn$SdZnOrderNum[grepl("15 - 20 Deg. F. / 2 - 3", ERNA.SdZn$seed_zone)] = "1"    #humid, warm  
ERNA.SdZn$SdZnOrderNum[grepl("0 - 5 Deg. F. / 3 - 6", ERNA.SdZn$seed_zone)] = "2"      #semi-humid, v.cold 
ERNA.SdZn$SdZnOrderNum[grepl("5 - 10 Deg. F. / 3 - 6", ERNA.SdZn$seed_zone)] = "3"     #semi-humid, cold
ERNA.SdZn$SdZnOrderNum[grepl("10 - 15 Deg. F. / 3 - 6", ERNA.SdZn$seed_zone)] = "4"    #semi-humid, cool
ERNA.SdZn$SdZnOrderNum[grepl("15 - 20 Deg. F. / 3 - 6", ERNA.SdZn$seed_zone)] = "5"    #semi-humid, warm
ERNA.SdZn$SdZnOrderNum[grepl("20 - 25 Deg. F. / 3 - 6", ERNA.SdZn$seed_zone)] = "6"    #semi-humid, v.warm
ERNA.SdZn$SdZnOrderNum[grepl("10 - 15 Deg. F. / 6 - 12", ERNA.SdZn$seed_zone)] = "7"   #semi-arid, cool
ERNA.SdZn$SdZnOrderNum[grepl("15 - 20 Deg. F. / 6 - 12", ERNA.SdZn$seed_zone)] = "8"   #semi-arid, warm
ERNA.SdZn$SdZnOrderNum[grepl("20 - 25 Deg. F. / 6 - 12", ERNA.SdZn$seed_zone)] = "9"   #semi-arid, v.warm
ERNA.SdZn$SdZnOrderNum[grepl("20 - 25 Deg. F. / 12 - 30", ERNA.SdZn$seed_zone)] = "10"  #arid, v.warm
## ----------------------------------------------------------------------------------------------



## ERNA - COMBINE DATA TYPES  --------------------------------------------------------------
ERNA.biovar <- left_join(ERNA.biovar, ERNA.SdZn, by="Source")
ERNAcomb.d <- left_join(ERNAcomb.d, ERNA.biovar, by="Source")


## SAVE COMBINED DATA 
write.csv(ERNAcomb.d, "Chatfield/20261208_ChatfieldDataClean22_26_ERNA.csv", row.names=FALSE)
write.csv(ERNA.SdZn, "AGoebl/Seeds/20261209_ERNA_SdZnEtc.csv", row.names=FALSE)
write.csv(ERNA.biovar, "AGoebl/Seeds/20261209_ERNA_BioVarEtc.csv", row.names=FALSE)



## **********************************************************************************************