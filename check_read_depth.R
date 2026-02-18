library(ggplot2)
library(dplyr)
library(reshape)
library(ggsci)
library(colorspace)

PROJECT_ROOT <- "." # put your working directory
setwd(PROJECT_ROOT)

avg_depth_total=read.table("data/depth_data.txt", header=T)
avg_depth_total$batch=factor(avg_depth_total$batch, levels=c("1","2","3","4","5","6"))

npg <- pal_npg("nrc", alpha = 0.9)(9)
cbp_batch <- npg
cbp_batch[4] = npg[5]
cbp_batch[5] = npg[4]
cbp_batch_dark <- darken(cbp_batch, amount = 0.3)

cbp_clinical <- c("lightgray","#604A64","#D55E00")
cbp_clinical_dark <- darken(cbp_clinical, amount = 0.3)

cbp_dedup <- c("#C9BC9C","#988D7E")
cbp_dedup_dark <- darken(cbp_dedup, amount = 0.3)

cbp_brainRegion <- pal_nejm()(7)
cbp_brainRegion_dark <- darken(cbp_brainRegion, amount = 0.3)

brainRegion_order = c("CB","BA4","PFC","BA6","SC","OC","AC")
summary_brainRegionCnt_clinical <- avg_depth_total %>% group_by(brainRegion, Clinical) %>% summarise(sampleCnt = n())
summary_brainRegionCnt_clinical$Clinical=factor(summary_brainRegionCnt_clinical$Clinical, levels=c("Control","ALS","FTD"))
summary_brainRegionCnt_clinical$brainRegion = factor(summary_brainRegionCnt_clinical$brainRegion, levels=brainRegion_order)

### Fig.1c
ggplot(summary_brainRegionCnt_clinical, aes(x=brainRegion, y=sampleCnt, fill=Clinical))+
  geom_bar(position=position_dodge(0.8),width=.8, stat="identity") +
  scale_fill_manual(values = cbp_clinical)+
  labs(x="Brain region", y="Sample count")+
  theme_classic()
ggsave(file="plots/main/Fig_1_c.png", width=10, height=8)

summarySE <- function(data, measurevar, groupvars,
                      na.rm = FALSE, conf.interval = 0.95) {
  
  length2 <- function(x, na.rm = FALSE) {
    if (na.rm) sum(!is.na(x)) else length(x)
  }
  
  data %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(groupvars))) %>%
    dplyr::summarise(
      N = length2(.data[[measurevar]], na.rm = na.rm),
      mean = mean(.data[[measurevar]], na.rm = na.rm),
      sd = sd(.data[[measurevar]], na.rm = na.rm),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      se = sd / sqrt(N),
      ci = se * qt(conf.interval/2 + .5, N - 1),
      !!measurevar := mean
    ) %>%
    dplyr::select(-mean)
}

avg_depth_total_excl_NA = filter(avg_depth_total, !is.na(avg_depth_total$avgDepth))
avg_depth_total_SE=summarySE(avg_depth_total_excl_NA,measurevar="avgDepth",groupvars=c("batch"))

### Fig.S1c
ggplot(avg_depth_total_SE, aes(x=batch, y=avgDepth, fill=batch))+
  geom_bar(position=position_dodge(0.7),width=.8, stat="identity") +
  geom_point(data=avg_depth_total_excl_NA, aes(x=batch,y=avgDepth,color=batch),
             position = position_jitterdodge(dodge.width = 0.7, jitter.width = 0.15), size = 1, alpha = 0.7) +
  geom_errorbar(aes(ymin=avgDepth-ci, ymax=avgDepth+ci),width=.2,position=position_dodge(0.7))+
  scale_fill_manual(values=cbp_batch)+
  scale_color_manual(values=cbp_batch_dark) +
  labs(x="Batch", y="Avg. on-target depth (X)")+
  theme_classic()
ggsave(file="plots/supplementary/Fig_S1_c.png", width=5, height=4)

avg_depth_total_excl_NA$Clinical = factor(avg_depth_total_excl_NA$Clinical, levels = c("Control","ALS","FTD"))
avg_depth_total_SE=summarySE(avg_depth_total_excl_NA,measurevar="avgDepth",groupvars=c("Clinical"))
avg_depth_total_SE$Clinical = factor(avg_depth_total_SE$Clinical, levels = c("Control","ALS","FTD"))

### Fig.S1b
ggplot(avg_depth_total_SE, aes(x=Clinical, y=avgDepth, fill=Clinical))+
  geom_bar(position=position_dodge(0.7),width=.8, stat="identity") +
  geom_point(data=avg_depth_total_excl_NA, aes(x=Clinical,y=avgDepth,color=Clinical),
             position = position_jitterdodge(dodge.width = 0.7, jitter.width = 0.15), size = 1, alpha = 0.7) +
  geom_errorbar(aes(ymin=avgDepth-ci, ymax=avgDepth+ci),width=.2,position=position_dodge(0.7))+
  scale_fill_manual(values=cbp_clinical)+
  scale_color_manual(values = cbp_clinical_dark)+
  labs(x="Clinical", y="Avg. on-target depth (X)")+
  theme_classic()
ggsave(file="plots/supplementary/Fig_S1_b.png", width=4, height=4)

avg_depth_total_excl_NA$brainRegion = factor(avg_depth_total_excl_NA$brainRegion, levels = brainRegion_order)
avg_depth_total_SE=summarySE(avg_depth_total_excl_NA,measurevar="avgDepth",groupvars=c("brainRegion"))
avg_depth_total_SE$brainRegion = factor(avg_depth_total_SE$brainRegion, levels = brainRegion_order)

### Fig.S1d
ggplot(avg_depth_total_SE, aes(x=brainRegion, y=avgDepth, fill=brainRegion))+
  geom_bar(position=position_dodge(0.7),width=.8, stat="identity") +
  geom_point(data=avg_depth_total_excl_NA, aes(x=brainRegion,y=avgDepth,color=brainRegion),
             position = position_jitterdodge(dodge.width = 0.7, jitter.width = 0.15), size = 1, alpha = 0.7) +
  geom_errorbar(aes(ymin=avgDepth-ci, ymax=avgDepth+ci),width=.2,position=position_dodge(0.7))+
  scale_fill_manual(values=cbp_brainRegion) +
  scale_color_manual(values=cbp_brainRegion_dark) +
  labs(x="Brain region", y="Avg. on-target depth (X)")+
  theme_classic()
ggsave(file="plots/supplementary/Fig_S1_d.png", width=6, height=4)

avg_depth_total_melt = melt(avg_depth_total)
avg_depth_total_melt_avgDepth = avg_depth_total_melt[avg_depth_total_melt$variable=="avgDepth",]
avg_depth_total_melt_rawDepth = avg_depth_total_melt[avg_depth_total_melt$variable=="rawDepth",]
avg_depth_total_melt_depth = rbind(avg_depth_total_melt_avgDepth, avg_depth_total_melt_rawDepth)
avg_depth_total_melt_depth_excl_NA = filter(avg_depth_total_melt_depth, !is.na(avg_depth_total_melt_depth$value))
avg_depth_total_melt_depth_excl_NA$variable = factor(avg_depth_total_melt_depth_excl_NA$variable, c("rawDepth","avgDepth"))
avg_depth_total_melt_SE=summarySE(avg_depth_total_melt_depth_excl_NA,measurevar="value",groupvars=c("variable"))
avg_depth_total_melt_SE$variable = factor(avg_depth_total_melt_SE$variable, c("rawDepth","avgDepth"))

### Fig.S1a
ggplot(avg_depth_total_melt_SE, aes(x=variable, y=value, fill=variable))+
  geom_bar(position=position_dodge(0.7),width=.8, stat="identity") +
  geom_point(data=avg_depth_total_melt_depth_excl_NA, aes(x=variable,y=value,color=variable),
             position = position_jitterdodge(dodge.width = 0.7, jitter.width = 0.15), size = 1, alpha = 0.7) +
  geom_errorbar(aes(ymin=value-ci, ymax=value+ci),width=.2,position=position_dodge(0.7))+
  scale_fill_manual(values=cbp_dedup) +
  scale_color_manual(values=cbp_dedup_dark) +
  scale_x_discrete(labels = c("rawDepth"="Raw","avgDepth"="UMI Dedup"))+
  labs(x="Depth", y="Avg. on-target depth (X)")+
  theme_classic()
ggsave(file="plots/supplementary/Fig_S1_a.png", width=3, height=4)

avg_depth_per_clinical_SE=summarySE(avg_depth_total_excl_NA,measurevar="avgDepth",groupvars=c("brainRegion","Clinical"))
avg_depth_per_clinical_SE$brainRegion = factor(avg_depth_per_clinical_SE$brainRegion, levels = brainRegion_order)
avg_depth_per_clinical_SE$Clinical = factor(avg_depth_per_clinical_SE$Clinical, levels = c("Control","ALS","FTD"))

### Fig.1b
ggplot(avg_depth_per_clinical_SE, aes(x=brainRegion, y=avgDepth, fill=Clinical))+
  geom_bar(position=position_dodge(0.8),width=.8, stat="identity") +
  geom_point(data=avg_depth_total_excl_NA, aes(x=brainRegion,y=avgDepth,color=Clinical),
             position = position_jitterdodge(dodge.width = 0.8, jitter.width = 0.15), size = 1, alpha = 0.7) +
  geom_errorbar(aes(ymin=avgDepth-ci, ymax=avgDepth+ci),width=.2,position=position_dodge(0.8))+
  scale_fill_manual(values = cbp_clinical)+
  scale_color_manual(values = cbp_clinical_dark)+
  labs(x="Brain region", y="Avg. on-target depth (X)")+
  theme_classic()
ggsave(file="plots/main/Fig_1_b.png", width=6, height=4)
