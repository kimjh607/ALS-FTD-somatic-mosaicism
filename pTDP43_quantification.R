library(ggplot2)
library(dplyr)
library(tidyr)
library(scales)
library(scico)

PROJECT_ROOT <- "." # put your working directory
setwd(PROJECT_ROOT)

tdp_data=read.table("data/pTDP43_levels.txt", header=T, sep="\t")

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

tdp_data_DYNC1H1=filter(tdp_data, gene=="DYNC1H1")
tdp_data_DYNC1H1_SE = summarySE(tdp_data_DYNC1H1,measurevar="value",groupvars=c("region"))
tdp_data_DYNC1H1_SE$region=factor(tdp_data_DYNC1H1_SE$region, levels=c("PFC","MC","HC","TC","PC","OC","SC"))

### Fig.5c_upper
ggplot(tdp_data_DYNC1H1_SE, aes(x=region, y=value))+
  geom_bar(position=position_dodge(0.7), width=.8, stat="identity", fill="#5B2E8C", color="black")+
  geom_segment(aes(x=region, xend=region, y=value, yend=value + ci), position=position_dodge(0.7), linewidth=0.6)+
  geom_segment(aes(x=as.numeric(region)-0.1, xend=as.numeric(region)+0.1, y=value+ci, yend=value+ci), position=position_dodge(0.7), linewidth=0.6)+
  geom_point(data=tdp_data_DYNC1H1, aes(x=region, y=value), position=position_jitter(width=0.1))+
  theme_classic()+
  labs(title="DYNC1H1 (p.R1962C)", x="Region", y="pTDP-43")+
  theme(plot.title=element_text(hjust = 0.5))
ggsave(file="plots/main/Fig_5_c_upper.png", width=6, height=5)

tdp_data_LMNA=filter(tdp_data, gene=="LMNA")
tdp_data_LMNA_SE = summarySE(tdp_data_LMNA,measurevar="value",groupvars=c("region"))
tdp_data_LMNA_SE$region=factor(tdp_data_LMNA_SE$region, levels=c("PFC","MC","HC","SC"))

### Fig.5c_lower
ggplot(tdp_data_LMNA_SE, aes(x=region, y=value))+
  geom_bar(position=position_dodge(0.7), width=.8, stat="identity", fill="#5B2E8C", color="black")+
  geom_segment(aes(x=region, xend=region, y=value, yend=value + ci), position=position_dodge(0.7), linewidth=0.6)+
  geom_segment(aes(x=as.numeric(region)-0.1, xend=as.numeric(region)+0.1, y=value+ci, yend=value+ci), position=position_dodge(0.7), linewidth=0.6)+
  geom_point(data=tdp_data_LMNA, aes(x=region, y=value), position=position_jitter(width=0.1))+
  theme_classic()+
  labs(title="LMNA (p.H566Y)", x="Region", y="pTDP-43")+
  theme(plot.title=element_text(hjust = 0.5))
ggsave(file="plots/main/Fig_5_c_lower.png", width=6, height=5)

tdp_data_TARDBP=filter(tdp_data, gene=="TARDBP")
tdp_data_TARDBP_SE = summarySE(tdp_data_TARDBP,measurevar="value",groupvars=c("region"))
tdp_data_TARDBP_SE$region=factor(tdp_data_TARDBP_SE$region, levels=c("PFC","MC","PC","HC","TC","OC","Pons"))

### Extended Data Fig.7b
ggplot(tdp_data_TARDBP_SE, aes(x=region, y=value))+
  geom_bar(position=position_dodge(0.7), width=.8, stat="identity", fill="#5B2E8C", color="black")+
  geom_segment(aes(x=region, xend=region, y=value, yend=value + ci), position=position_dodge(0.7), linewidth=0.6)+
  geom_segment(aes(x=as.numeric(region)-0.1, xend=as.numeric(region)+0.1, y=value+ci, yend=value+ci), position=position_dodge(0.7), linewidth=0.6)+
  geom_point(data=tdp_data_TARDBP, aes(x=region, y=value), position=position_jitter(width=0.1))+
  theme_classic()+
  labs(title="TARDBP (p.L248F)", x="Region", y="pTDP-43")+
  theme(plot.title=element_text(hjust = 0.5))
ggsave(file="plots/extendedDataFig/ExtDataFig_7_b.png", width=6, height=5)

cell_type_data_raw=read.table("data/celltype_amplicon.txt", header=T, sep="\t")
cell_type_data = cell_type_data_raw %>%
  pivot_longer(
    cols = -c(Gene, cellType),
    names_to = "replicate",
    values_to = "VAF"
  ) %>%
  mutate(
    VAF = VAF * 100,
    cellType = factor(cellType, levels = c("Neuronal","Non-neuronal","Hyperdiploid","Diploid","Hypodiploid")),
    Gene     = factor(Gene,     levels = c("MATR3","TIA1","ALS2"))
  )

cell_type_data_SE = summarySE(cell_type_data,measurevar="VAF",groupvars=c("Gene","cellType"))
color_batlow = scico(9, direction = -1, palette = "turku")[3:7]
color_batlow_light <- alpha(color_batlow, 0.4)

### Extended Data Fig.8c
ggplot(cell_type_data_SE, aes(x=cellType, y=VAF, fill=cellType))+
  geom_bar(position=position_dodge(0.7),width=.8, stat="identity") +
  geom_segment(aes(x=cellType, xend=cellType, y=VAF, yend=VAF + ci), position=position_dodge(0.7), linewidth=0.6)+
  geom_segment(aes(x=as.numeric(cellType)-0.1, xend=as.numeric(cellType)+0.1, y=VAF+ci, yend=VAF+ci), position=position_dodge(0.7), linewidth=0.6)+
  geom_point(data=cell_type_data, aes(x=cellType, y=VAF, color=cellType, fill=cellType),position=position_jitter(width=0.1))+
  scale_fill_manual(values = color_batlow_light)+
  scale_color_manual(values = color_batlow)+
  facet_wrap(~Gene, nrow=1, scales = "free_y")+
  theme_classic()+
  theme(
    strip.background = element_rect(fill="lightgrey", color=NA),
    strip.text = element_text(),
    axis.text.x = element_text(angle=45, hjust=1, vjust=1),
    legend.position="none"
  ) +
  xlab("Cell type")+
  ylab("VAF (%)")
ggsave(file="plots/extendedDataFig/ExtDataFig_8_c.png", width=12, height=4)

