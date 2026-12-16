setwd("~/Documents/manuscripts/XQTL/G3_submission/github/final/KD/act-Gal4/data-files")
library(tidyverse)


actGal4 <- read_csv("actGal4.csv",col_names = TRUE)
actGal4$concentration <- as.factor(actGal4$concentration)

sph242.lm <- lm(asin(sqrt(prop)) ~ direction + phenotype + concentration + phenotype:concentration, filter(actGal4, Cross != "DBP80xAct5",Cross != "Alg2xact5C"))
anova(sph242.lm)

Dbp80.lm <- lm(asin(sqrt(prop)) ~ phenotype + concentration + phenotype:concentration, filter(actGal4, Cross == "DBP80xAct5"))
anova(Dbp80.lm)


Alg2.lm <- lm(asin(sqrt(prop)) ~ phenotype + concentration + phenotype:concentration, filter(actGal4, Cross == "Alg2xact5C"))
anova(Alg2.lm)

dose_label <- c("0" = "0 Gy", "20" = "20 Gy")
dir_label <- c("maternal" = "matGal4", "paternal" = "patGal4")

actGal4$label <- factor(actGal4$label,levels=c("CyO;attp40{Sph242}","actGal4;attp40{Sph242}",
                                               "CyO;UAS-Alg2RNAi", "actGal4;UAS-Alg2RNAi",
                                               "CyO;UAS-Dbp80RNAi","actGal4;UAS-Dbp80RNAi"
                                               ))




ggplot(actGal4, aes(x=label,y=prop,color=phenotype)) +
  stat_summary(fun=mean,geom="bar",fill="white",position="dodge") +
  geom_point(size=.75) +
  facet_grid(concentration~direction,scales="free_x",space="free_x",drop=TRUE,
             labeller=labeller(concentration = dose_label,direction=dir_label)) + 
  theme_classic() + theme(legend.position="FALSE",axis.text.x=element_text(angle=45,hjust=1,face="italic"),strip.text.x=element_text(face="italic")) +
  scale_color_manual(values=c("#332F2C","#DB2F18")) +
  xlab("") + ylab("proportion pupae eclosed\n ")
ggsave("actGal4.pdf",width=3.1,height=3.25)
