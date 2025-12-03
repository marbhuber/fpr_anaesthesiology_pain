############################################
# False Positive Risk (FPR)
# Trials in Anesthesiology and Pain Medicine
#
# Markus Huber (markus.huber@insel.ch)
# 02 Dec 2025
############################################

#######
# setup

rm(list=ls())
library(pCalibrate)
library(tidyverse)
library(compareGroups)
options(scipen = 999)
setwd("~/Desktop/research/Bayes/fpr_anesthesiology_cochrane/revisions")

# helper variables
bins       <- seq(-10,10,by=0.25)

# load van zwet data set
load("CDSR.RData")

df.cochrane <- data %>% 
  filter(
    specialty=="Anaesthesia & Pain" &
    RCT=="yes" &
    outcome.group %in% c("efficacy")
  )   %>% 
  mutate(
    p = z2p(z)) %>% 
  filter(p>0 & p<=1) %>% 
  mutate(
    minBF = zCalibrate(p=p)) %>% 
  filter(!is.na(minBF)) %>% 
  mutate(p = round(p,20), minBF = round(minBF,20)) %>% 
  mutate(
    mycut = cut(z,breaks = bins,include.lowest = TRUE)
  ) %>%
  separate(mycut,into = c("lower","upper"),sep=",",remove=FALSE) %>%
  mutate(lower = str_replace(lower,pattern="\\(",replacement="")) %>%
  mutate(upper = str_replace(upper,pattern="\\]",replacement="")) %>%
  mutate(bin.mid = (as.numeric(lower)+0.5*(as.numeric(upper)-as.numeric(lower)))) %>% 
  mutate(n.overall = n()) %>% 
  group_by(mycut) %>% 
  mutate(n.cut = n()) %>% 
  ungroup() %>% 
  mutate(cut.perc = n.cut/n.overall) %>% 
  mutate(lower = as.numeric(lower),upper = as.numeric(upper))

df.cochrane.bins <- df.cochrane %>% 
  select(lower,upper,bin.mid,cut.perc) %>% 
  unique()
df.cochrane.bins$cut.perc %>% sum() # equals to 1

# check selected data
df.cochrane$study.name %>% unique() %>% length() # 2570 studies
nrow(df.cochrane) # 8707 outcomes

# sample from standard normal distribution
df.sample <- data.frame(z = rnorm(1e6)) %>% 
  mutate(
    mycut = cut(z,breaks = bins,include.lowest = TRUE)
  ) %>% 
  separate(mycut,into = c("lower","upper"),sep=",",remove=FALSE) %>%
  mutate(lower = str_replace(lower,pattern="\\(",replacement="")) %>%
  mutate(upper = str_replace(upper,pattern="\\]",replacement="")) %>%
  mutate(bin.mid = (as.numeric(lower)+0.5*(as.numeric(upper)-as.numeric(lower)))) %>% 
  mutate(n.overall = n()) %>% 
  group_by(mycut) %>% 
  mutate(n.cut = n()) %>% 
  ungroup() %>% 
  mutate(cut.perc = n.cut/n.overall) %>% 
  select(bin.mid,cut.perc) %>% 
  unique()

# False positive rate
df.fpr <- data.frame()
h1.seq = seq(0,1,by=0.01)
for (h1 in h1.seq){
  rm(dummy)
  dummy <- df.cochrane %>% 
  rowwise() %>% 
  mutate(temp = minBF*((1-h1)/(h1))) %>% 
  mutate(fpr = temp/(1+temp)) %>% 
  ungroup() %>% 
  filter(!is.na(fpr)) %>% 
  transmute(
    h1,
    p,
    fpr)
  df.fpr <- rbind(df.fpr,dummy)
}

df.fpr.summary <- df.fpr %>% 
  filter(p<0.05) %>% 
  mutate(
    p.class = factor(case_when(
      p<0.005~"P<0.005",
      (p>=0.005 & p<0.01)~"0.005\u2264 P< 0.01",
      (p>=0.01 & p<0.05)~"0.01\u2264 P< 0.05"
    ), levels = c("P<0.005","0.005\u2264 P< 0.01","0.01\u2264 P< 0.05"))
  ) %>% 
  group_by(p.class,h1) %>% 
  summarise(
    mymedian = median(fpr),
    mylower  = quantile(fpr,c(0.25)),
    myupper  = quantile(fpr,c(1-0.25))
  ) %>% 
  ungroup()

########
########
# Figure
########
########

figA <- ggplot()+
  geom_line(data=df.sample,aes(x=bin.mid,y=cut.perc),linetype="dotted",size=0.7,alpha=0.8)
for (myrow in 1:nrow(df.cochrane.bins)){
  figA <- figA+
    annotate("rect",
             xmin = df.cochrane.bins$lower[myrow],
             xmax = df.cochrane.bins$upper[myrow],
             ymin = 0,
             ymax = df.cochrane.bins$cut.perc[myrow],
             alpha = .6)
}
figA <- figA +
  theme_classic()+
  scale_y_continuous(
    breaks = seq(0,0.1,by=0.01),
    name = "Relative distribution of z",
    labels = scales::percent_format(accuracy = 1)
  )+
  theme(
    text = element_text(size=16),
  )+
  xlab("Test statistic (z)")+
  scale_x_continuous(breaks = seq(-10,10,by=1))+
  annotate("rect",
           xmin = -10,
           xmax = -1.965,
           ymin = 0.095,
           ymax = 0.10,
           alpha = .2)+
  annotate("text", x = -6, y = 0.0975, label = "P<0.05")+
  annotate("rect",
           xmin = 10,
           xmax = 1.965,
           ymin = 0.095,
           ymax = 0.10,
           alpha = .2)+
  annotate("text", x = 6, y = 0.0975, label = "P<0.05")
figA

# (B) FPR

figB <- df.fpr.summary %>% 
  ggplot(aes(x=h1,y=mymedian,ymin=mylower,ymax=myupper,color=p.class,fill=p.class))+
  geom_ribbon(alpha=0.3,colour=NA)+
  geom_line()+
  theme_classic()+
  scale_y_continuous(
    breaks = seq(0,1,by=0.1),
    name = "False positive risk (FPR)",
    labels = scales::percent_format(accuracy = 1)
  )+
  scale_x_continuous(
    breaks = seq(0,1,by=0.1),
    name = "Prior of the alternative hypothesis being true: Pr(H1)",
    labels = scales::percent_format(accuracy = 1)
  )+
  theme(
    text = element_text(size=16),
    legend.position = c(0.7,0.7),
    legend.title = element_blank()
  )+
  ggsci::scale_fill_aaas()+
  ggsci::scale_color_aaas()

cowplot::plot_grid(figA, figB, ncol = 1, align = "v")
ggsave("figure1.jpeg",dpi = 600,height=7.5,width = 7)

#######
#######
# when crossing
df.fpr.summary %>%
  filter(mymedian<0.05) %>% 
  group_by(p.class) %>% 
  summarise(
    min.h1 = min(h1)
  )

#######
#######
# Table
#######
#######

library(gtsummary)

df.cochrane %>% 
  mutate(
    abs.z=abs(z),
    significance = case_when(p<0.05~"Significant",p>=0.05~"Non-significant"),
    p.class = factor(case_when(
      p<0.005~"P<0.005",
      (p>=0.005 & p<0.01)~"0.005\u2264 P< 0.01",
      (p>=0.01 & p<0.05)~"0.01\u2264 P< 0.05"
    ), levels = c("P<0.005","0.005\u2264 P< 0.01","0.01\u2264 P< 0.05"))) %>% 
  tbl_summary(
    include = c(study.year,z,abs.z,p,significance,minBF,p.class),
    type = all_continuous() ~ "continuous2",
    statistic = all_continuous() ~ c(
      "{median} ({p25}, {p75})[{min}, {max}]")
  ) %>% 
  as_flex_table() %>% 
  flextable::save_as_docx(path="overview.docx")

# get fpr for different classes (50%:50% priors)
df.fpr %>% 
  mutate(fpr=100*fpr) %>% 
  filter(p<0.05) %>% 
  mutate(
    p.class = factor(case_when(
      p<0.005~"P<0.005",
      (p>=0.005 & p<0.01)~"0.005\u2264 P< 0.01",
      (p>=0.01 & p<0.05)~"0.01\u2264 P< 0.05"
    ), levels = c("P<0.005","0.005\u2264 P< 0.01","0.01\u2264 P< 0.05"))
  ) %>% 
  filter(h1==0.5) %>% 
  tbl_summary(
    by = p.class,
    include = c(fpr),
    type = all_continuous() ~ "continuous2",
    statistic = all_continuous() ~ c(
      "{median} ({p25}, {p75})[{min}, {max}]")
  ) %>% 
  add_overall() %>% 
  as_flex_table() %>% 
  flextable::save_as_docx(path="overview_fpr.docx")


