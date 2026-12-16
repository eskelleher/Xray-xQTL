setwd("~/Documents/manuscripts/XQTL/G3_submission/github/final/KD/Da-Gal4/data-files")
library(tidyverse)

data <- read_csv("l(3)80Fg.csv",col_names = TRUE)
data$dose <- as.factor(data$dose)
l380Fg.lm <- lm(asin(sqrt(prop))~ cross + dose + cross:dose,data)
anova(l380Fg.lm)

dose_label <- c("0" = "0 Gy", "30" = "30 Gy")

ggplot(data, aes(x=label,y=prop,color=cross)) +
  stat_summary(fun=mean,geom="bar",fill="white",position="dodge") +
  geom_point() +
  facet_grid(dose~.,
             labeller=labeller(dose = dose_label)) + 
  theme_classic() + theme(legend.position="FALSE",axis.text.x=element_text(angle=45,hjust=1,face="italic"),strip.text.x=element_text(face="italic")) +
  scale_color_manual(values=c("#332F2C","#DB2F18")) +
  xlab("") + ylab("proportion pupae eclosed\n ")

ggsave("DaGal42.pdf",width=1.48,height=3.04)
