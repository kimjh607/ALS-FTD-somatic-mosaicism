library(ggplot2)
library(dplyr)
library(gridExtra)
library(scales)
library(ggsci)

PROJECT_ROOT <- "." # put your working directory
setwd(PROJECT_ROOT)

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

vaf_info=read.table("data/spike_in_answer_set.txt", header=T)
vaf_info$targetVAF=factor(vaf_info$targetVAF, levels=c("10%","5%","2.5%","1%","0.5%"))
vaf_info$VAF_log10=log10(vaf_info$VAF)

cfg <- data.frame(
  targetVAF = c("10%","5%","2.5%","1%","0.5%"),
  ylim_max  = c(0.4, 0.2, 0.1, 0.04, 0.02),
  hline     = c(0.10, 0.05, 0.025, 0.01, 0.005),
  stringsAsFactors = FALSE
)

make_plot <- function(df, ylim_max, hline) {
  ggplot(df, aes(x = targetVAF, y = VAF)) +
    coord_cartesian(ylim = c(0, ylim_max)) +
    geom_violin(trim = FALSE, fill = "#DAE6F0", color = NA) +
    geom_boxplot(width = 0.1, fill = "lightgray", outlier.shape = NA) +
    geom_jitter(aes(color = genotype), shape = 16, size = 1,
                position = position_jitter(width = 0.1)) +
    geom_hline(yintercept = hline, linetype = "dashed", color = "red") +
    scale_color_nejm() +
    theme_classic() +
    theme(
      axis.text.x = element_text(size = 10, hjust = 0.5),
      legend.position = "none"
    ) +
    xlab("Target VAF") + ylab("Observed VAF")
}

plots <- lapply(seq_len(nrow(cfg)), function(i) {
  df_i <- subset(vaf_info, targetVAF == cfg$targetVAF[i])
  make_plot(df_i, cfg$ylim_max[i], cfg$hline[i])
})

g <- arrangeGrob(grobs = plots, ncol = 5)

### Extended Data Fig.1a
ggsave(file="plots/extendedDataFig/ExtDataFig_1_a.png", g, width=10, height=4)

benchmarking_info=read.table("data/spike_in_benchmarking_summary.txt", header=T)
benchmarking_info$targetVAF="10%"
benchmarking_info$targetVAF[benchmarking_info$tgtVAF==0.05]="5%"
benchmarking_info$targetVAF[benchmarking_info$tgtVAF==0.025]="2.5%"
benchmarking_info$targetVAF[benchmarking_info$tgtVAF==0.01]="1%"
benchmarking_info$targetVAF[benchmarking_info$tgtVAF==0.005]="0.5%"
benchmarking_info$targetVAF=factor(benchmarking_info$targetVAF,levels=c("10%","5%","2.5%","1%","0.5%"))
benchmarking_info$mode=factor(benchmarking_info$mode, levels=c("RePlow","MuTect2","Pisces","double_call_R-M","double_call_R-P","double_call_P-M","double_call_R","double_call_P","double_call_M","double_call_total","triple_call"))

base_cols <- c("#FFC425", "#00A1D5FF", "#79AF97FF")
color_tri <- c(
  scales::alpha(base_cols, 0.4),
  scales::alpha(base_cols, 1)
)

benchmarking_info_double_triple = filter(benchmarking_info, mode!="double_call_R-P"&mode!="double_call_R-M"&mode!="double_call_P-M")
benchmarking_info_double_only = filter(benchmarking_info_double_triple, mode!="double_call_total"&mode!="triple_call")
benchmarking_info_double_only$mode=factor(benchmarking_info_double_only$mode, levels=c("RePlow","MuTect2","Pisces","double_call_R","double_call_M","double_call_P"))

### Extended Data Fig.1c
ggplot(benchmarking_info_double_only, aes(x=targetVAF, y=Precision, fill=mode))+
  geom_bar(position=position_dodge(0.7),width=.6, stat="identity") +
  theme_classic()+
  coord_cartesian(ylim=c(0,1))+
  scale_fill_manual(values = color_tri)+
  ylab("PPV")
ggsave(file="plots/extendedDataFig/ExtDataFig_1_c_1.png", width=6, height=4)

ggplot(benchmarking_info_double_only, aes(x=targetVAF, y=Recall, fill=mode))+
  geom_bar(position=position_dodge(0.7),width=.6, stat="identity") +
  theme_classic()+
  coord_cartesian(ylim=c(0,1))+
  scale_fill_manual(values = color_tri)+
  ylab("Sensitivity")
ggsave(file="plots/extendedDataFig/ExtDataFig_1_c_2.png", width=6, height=4)

ggplot(benchmarking_info_double_only, aes(x=targetVAF, y=log10(FPR+1), fill=mode))+
  geom_bar(position=position_dodge(0.7),width=.6, stat="identity") +
  theme_classic()+
  scale_fill_manual(values = color_tri)+
  ylab("FPR (/Mb, log10)")
ggsave(file="plots/extendedDataFig/ExtDataFig_1_c_3.png", width=6, height=4)

simul_info=read.table("data/targetVAF_simul_100_trial.txt", header=T)
simul_info$tgtVAF="10%"
simul_info$tgtVAF[simul_info$targetVAF==0.05]="5%"
simul_info$tgtVAF[simul_info$targetVAF==0.025]="2.5%"
simul_info$tgtVAF[simul_info$targetVAF==0.01]="1%"
simul_info$tgtVAF[simul_info$targetVAF==0.005]="0.5%"
simul_info$tgtVAF=factor(simul_info$tgtVAF,levels=c("10%","5%","2.5%","1%","0.5%"))

simul_info_SE=summarySE(simul_info,measurevar="sensitivity",groupvars=c("tgtVAF","depth"))

### Extended Data Fig.1b
ggplot(data=simul_info_SE, aes(x=depth, y=sensitivity, color=tgtVAF, fill=tgtVAF))+
  geom_line()+
  theme_classic()+
  ylab("Sensitivity")+
  xlab("Depth")+
  labs(color="Target VAF")
ggsave(file="plots/extendedDataFig/ExtDataFig_1_b.png", width=6, height=4)

val_data=read.table("data/spike_in_validation.txt", header=T, sep="\t")
val_data$validated=factor(val_data$validated, levels=c("TRUE","FALSE"))
val_data$Type=factor(val_data$Type, levels=c("M-P","R-P","R-M","All"))
val_summary = val_data %>% group_by(Type, validated) %>% summarise(count = n())
color_q <- c("#D8D5D2", "#8C9CAA", "#7C8981", "#424F5C")

### Extended Data Fig.1d
ggplot(data=val_summary, aes(x=validated, y=count, fill=Type))+
  geom_bar(position="stack",width=.8, stat="identity")+
  xlab("Validation results")+
  ylab("Count")+
  scale_fill_manual(values=color_q)+
  theme_classic()
ggsave(file="plots/extendedDataFig/ExtDataFig_1_d.png", width=4, height=6)
