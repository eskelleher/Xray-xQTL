setwd("~/Documents/students/Shahrzad_Hajiarbabi/RNA-seq/haplotype_maps")
library(tidyverse)
load(file = "HMM")
sRNA.genotypes <- subset(HMM,RIL == "22033" | RIL == "22162" | RIL == "22271" | RIL == "22316")
sRNA.genotypes$founder[sRNA.genotypes$BB1 > 0.9] <- "B1"
sRNA.genotypes$founder[sRNA.genotypes$BB2 > 0.9] <- "B2"
sRNA.genotypes$founder[sRNA.genotypes$BB3 > 0.9] <- "B3"
sRNA.genotypes$founder[sRNA.genotypes$BB4 > 0.9] <- "B4"
sRNA.genotypes$founder[sRNA.genotypes$BB5 > 0.9] <- "B5"
sRNA.genotypes$founder[sRNA.genotypes$BB6 > 0.9] <- "B6"
sRNA.genotypes$founder[sRNA.genotypes$BB7 > 0.9] <- "B7"
sRNA.genotypes$founder[sRNA.genotypes$BB8 > 0.9] <- "B8"
sRNA.genotypes$founder[is.na(sRNA.genotypes$founder)] <- "ambiguous"
sRNA.genotypes$founder <- as.factor(sRNA.genotypes$founder)
sRNA.genotypes$founder <- factor(sRNA.genotypes$founder, levels = c("B1","B2","B3","B4","B5","B6","B7","B8","ambiguous"))

sRNA.genotypes$pair[sRNA.genotypes$RIL == 22033] <- "A"
sRNA.genotypes$pair[sRNA.genotypes$RIL == 22162] <- "A"
sRNA.genotypes$pair[sRNA.genotypes$RIL == 22271] <- "B"
sRNA.genotypes$pair[sRNA.genotypes$RIL == 22316] <- "B"
sRNA.genotypes$chr <- factor(sRNA.genotypes$chr, levels = c("X","2L","2R","3L","3R"))
sRNA.genotypes$RIL[sRNA.genotypes$RIL == 22033] <- "22033 (B7)"
sRNA.genotypes$RIL[sRNA.genotypes$RIL == 22162] <- "22162 (B6)"
sRNA.genotypes$RIL[sRNA.genotypes$RIL == 22271] <- "22271 (B7)"
sRNA.genotypes$RIL[sRNA.genotypes$RIL == 22316] <- "22316 (B6)"

palette <- c("#18dbbe","#db751b","#86443c","#332f2c","#2d3d3b","#338a7d","#Db2f18","#866e3c","white")
ggplot(filter(sRNA.genotypes,chr!="X", chr !="2L",chr != "2R"), aes(x=pos,y=as.factor(RIL),fill=founder)) + geom_tile() + facet_grid(pair~chr, scales="free",space="free") + 
  xlab("") + ylab("") + scale_fill_manual(values=palette)+ theme_classic() + 
  theme(axis.title=element_text(size=11),axis.text.y=element_text(size=9),axis.text.x=element_blank(),
        axis.ticks.x=element_blank(),
        legend.text=element_text(size=9),legend.title=element_blank(),legend.position="bottom") 
ggsave("figure2E.pdf",height = 2,width=3)

genos.22033 <- filter(sRNA.genotypes, RIL=="tolerant", pair == "A")[-c(3:11,3)]
genos.22162 <- filter(sRNA.genotypes, RIL=="sensitive", pair == "A")[-c(3:11,13)]
genos.22271 <- filter(sRNA.genotypes, RIL=="tolerant", pair == "B")[-c(3:11,13)]
genos.22316 <- filter(sRNA.genotypes, RIL=="sensitive", pair == "B")[-c(3:11,13)]

names(genos.22033)[3] <- "22033"
names(genos.22162)[3] <- "22162"
names(genos.22271)[3] <- "22271"
names(genos.22316)[3] <- "22316"

genos <- full_join(genos.22033,genos.22162)
genos <- full_join(genos,genos.22271)
genos <- full_join(genos,genos.22316)

#5783 of 10476 windows identical in pair A 55%
filter(genos, `22033` != "ambiguous", `22162` == `22033`) %>% dim()
filter(genos, `22033` != "ambiguous", `22162` != "ambiguous") %>% dim()
5783/10476

#5827  of 10399 windows identical between tolerant strains in pair A and pair B 56%
filter(genos, `22033` != "ambiguous", `22271` == `22033`) %>% dim()
filter(genos, `22033` != "ambiguous", `22271` != "ambiguous") %>% dim()
5827/10399

#4994  of 10497 windows identical between tolerant  pair A and sensitive pair B 48%
filter(genos, `22033` != "ambiguous", `22316` == `22033`) %>% dim()
filter(genos, `22033` != "ambiguous", `22316` != "ambiguous") %>% dim()
4994/10497

#6440  of 10383 windows identical in pair B 62%
filter(genos, `22316` != "ambiguous", `22271` == `22316`) %>% dim()
filter(genos, `22271` != "ambiguous", `22316` != "ambiguous") %>% dim()
6440/10383

#5317  of 10373 windows identical between sensitive strains in pair A and pair B 51%
filter(genos, `22316` != "ambiguous", `22162` == `22316`) %>% dim()
filter(genos, `22162` != "ambiguous", `22316` != "ambiguous") %>% dim()
5317/10373

#4194  of 10222 windows identical between sensitive strains in pair A and pair B 41%
filter(genos, `22162` != "ambiguous", `22162` == `22271`) %>% dim()
filter(genos, `22162` != "ambiguous", `22271` != "ambiguous") %>% dim()
4194/10222




