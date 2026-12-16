setwd("~/Documents/manuscripts/XQTL/G3_submission/github/final/KD/Da-Gal4/data-files")
library(tidyverse)


##stats for VTD
VTD <- read_csv("VTD.csv",col_names = TRUE)
VTD$concentration <- as.factor(VTD$concentration)
VTD.lm <- lm(asin(sqrt(prop))~ direction + KD + concentration + KD:concentration,VTD)
anova(VTD.lm)

##stats for FASN
FASN <- read_csv("FASN.csv",col_names = TRUE)
FASN$concentration <- as.factor(FASN$concentration)
FASN.lm <- lm(asin(sqrt(prop))~ direction + KD + concentration + KD:concentration,FASN)
anova(FASN.lm)

##stats for Parp
parp <- read_csv("parp.csv",col_names = TRUE)
parp$concentration <- as.factor(parp$concentration)
parp.lm <- lm(asin(sqrt(prop))~ direction + KD + concentration + KD:concentration,parp)
anova(parp.lm)

#stats for l(3)80Fj
l380Fj <- read_csv("l380Fj.csv",col_names = TRUE)
l380Fj$concentration <- as.factor(l380Fj$concentration)
l380Fj.lm <- lm(asin(sqrt(prop))~ direction + KD + concentration + KD:concentration,l380Fj)
anova(l380Fj.lm)


#stats for l(3)80Fg
l380Fg <- read_csv("l(3)80Fg.csv",col_names = TRUE)
l380Fg$dose <- as.factor(l380Fg$dose)
l380Fg.lm <- lm(asin(sqrt(prop))~ cross + dose + cross:dose,l380Fg)
anova(l380Fg.lm)

names(l380Fg) <- c("cross","KD","concentration","prop")
l380Fg$direction <- "paternal"
l380Fg$background <- "attp2.V2"
plot.table <- rbind(VTD[-c(1)],FASN[-c(1)],l380Fj[-c(1)],parp[-c(1)],l380Fg)


as.factor(plot.table$cross)

x_labels <- c("36303xDa" = "attp2{}","Dax36303" = "attp2{}",
              "DaxFASN" = "attp40{shFASN}", "FASNxDa" = "attp40{shFASN}",
              "DaxVTD" = "attp40{shVTD}", "VTDxDa" = "attp40{shVTD}",
              "36304xDa" = "attp40{}", "Dax36304" = "attp40{}",
              "l(3)80FjxDa" = "attp2{shl(3)80Fj}", "Daxl(3)80Fj" = "attp2{shl(3)80Fj}",
              "ParpxDa" = "attp2{shParp1}", "DaxParp" = "attp2{shParp1}",
              "Da-Gal4xattp2{}" = "attp2{}", "Da-Gal4xattp2{l(3)80Fg}" = "attp2{shl(3)80Fg}"
              )

plot.table$facet.x <- interaction(plot.table$direction,plot.table$background)
plot.table$facet.x <- factor(plot.table$facet.x, levels = c("maternal.attp40","paternal.attp40","maternal.attp2","paternal.attp2","paternal.attp2.V2"))

background_label <- c("maternal.attp2" = "matGal4","paternal.attp2" = "patGal4",
                      "maternal.attp40" = "matGal4","paternal.attp40" = "patGal4",
                      "paternal.attp2.V2" = "patGal4")

dose_label <- c("0" = "0 Gy", "30" = "30 Gy")


ggplot(plot.table, aes(x=cross,y=prop,color=KD)) +
  stat_summary(fun=mean,geom="bar",fill="white",position="dodge") +
  geom_point(size=.75) +
  facet_grid(concentration~facet.x,scales="free_x",space="free_x",drop=TRUE,
             labeller=labeller(concentration = dose_label,facet.x = background_label)) + 
  theme_classic() + theme(legend.position="FALSE",axis.text.x=element_text(angle=45,hjust=1,face="italic"),strip.text.x=element_text(face="italic")) +
  scale_color_manual(values=c("#332F2C","#DB2F18","#332F2C","#DB2F18")) +
  scale_x_discrete(labels=x_labels) +
  xlab("") + ylab("proportion pupae eclosed\n ")
ggsave("DaGal4.pdf",width=4.5,height=3.25)


             