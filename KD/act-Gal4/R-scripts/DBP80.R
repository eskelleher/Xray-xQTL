setwd("~/Documents/manuscripts/XQTL/G3_submission/github/final/KD/act-Gal4/data-files")
library(tidyverse)


DBP80 <- read_csv("Dbp80.csv",col_names = TRUE)
DBP80$concentration <- as.factor(DBP80$concentration)

DBP80.KDvsCT.lm <- lm(asin(sqrt(prop)) ~ direction + crosstype + concentration + Cross:concentration, filter(DBP80, phenotype == "straight"))
anova(DBP80.KDvsCT.lm)

DBP80.KDvsCyO.lm <- lm(asin(sqrt(prop)) ~ direction + phenotype + concentration + phenotype:concentration, filter(DBP80, crosstype!="CT"))
anova(DBP80.KDvsCyO.lm)

dose_label <- c("0" = "0 Gy", "20" = "20 Gy")
dir_label <- c("maternal" = "matGal4", "paternal" = "patGal4")

DBP80$label <- factor(DBP80$label,levels=c("CyO;attp2{}","CyO;attp2{shDbp80}","actGal4;attp2{}","actGal4;attp2{shDbp80}"))




ggplot(DBP80, aes(x=label,y=prop,color=interaction(phenotype,crosstype))) +
  stat_summary(fun=mean,geom="bar",fill="white",position="dodge") +
  geom_point(size=.75) +
  facet_grid(concentration~direction,scales="free_x",drop=TRUE,
             labeller=labeller(concentration = dose_label,direction=dir_label)) + 
  theme_classic() + theme(legend.position="FALSE",axis.text.x=element_text(angle=45,hjust=1,face="italic"),strip.text.x=element_text(face="italic")) +
  scale_color_manual(values=c("#332F2C","#332F2C","#332F2C","#DB2F18")) +
  xlab("") + ylab("proportion pupae eclosed\n ")
ggsave("DBP80.pdf",width=2.8,height=3.25)
