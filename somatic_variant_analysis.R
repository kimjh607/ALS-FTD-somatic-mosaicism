library(ggplot2)
library(dplyr)
library(scales)

PROJECT_ROOT <- "." # put your working directory
setwd(PROJECT_ROOT)

val_data=read.table("data/somatic_variant.validation_summary.txt", header=T, sep="\t")
val_data$mipsVAF=val_data$mipsVAF*100
val_data$valseqVAF=val_data$valseqVAF*100

### Fig.3a
ggplot(data=val_data, aes(x=mipsVAF, y=valseqVAF))+
  geom_point(data=val_data, aes(x=mipsVAF, y=valseqVAF), size=2)+
  xlab("MIPs VAF (%)")+
  ylab("validation VAF (%)")+
  geom_abline(intercept=0, slope=1, color="red", linetype="dashed")+
  theme_classic()+
  geom_smooth(method=lm, data=val_data, aes(x=mipsVAF, y=valseqVAF))
ggsave(file="plots/main/Fig_3_a.png", width=5, height=5)
summary(lm(valseqVAF~mipsVAF, data=val_data))
cor.test(val_data$valseqVAF, val_data$mipsVAF)

### zoom-in (VAF<5%)
ggplot(data=val_data, aes(x=mipsVAF, y=valseqVAF))+
  geom_point(data=val_data, aes(x=mipsVAF, y=valseqVAF), size=2)+
  xlab("MIPs VAF (%)")+
  ylab("validation VAF (%)")+
  geom_abline(intercept=0, slope=1, color="red", linetype="dashed")+
  coord_cartesian(xlim=c(0, 5), ylim=c(0, 5))+
  theme_classic()
ggsave(file="plots/main/Fig_3_a_zoom.png", width=5, height=5)

shared_cnt = read.table("data/somatic_variant_count_per_shared_brain_regions.txt", header=T,sep="\t")
shared_cnt$shared_region_cnt = factor(shared_cnt$shared_region_cnt, levels = c("5","4","3","2","1"))

### Fig.3b
ggplot(shared_cnt, aes(x=shared_region_cnt, y=mutation_cnt))+
  geom_bar(position=position_dodge(), stat="identity", fill="grey") +
  labs(x="Shared brain region count", y="Mutation count")+
  theme_classic()+
  coord_flip()
ggsave(file="plots/main/Fig_3_b.png", width=6, height=4)

gene_with_somVar = read.table("data/ALS_FTD_genes_with_somatic_variants.txt", header=T,sep="\t")
som_gene_list_reorder_rev = gene_with_somVar$Gene
som_gene_list_reorder <- rev(som_gene_list_reorder_rev)

somatic_candidates_rmdup=read.table("data/somatic_variants.rmdup.one_per_indiv.txt", header=T,sep="\t")
somatic_candidates_rmdup=filter(somatic_candidates_rmdup, somatic_candidates_rmdup$Gene.refGene %in% som_gene_list_reorder)
somatic_candidates_rmdup$subType = somatic_candidates_rmdup$Func.refGene
somatic_candidates_rmdup$subType[somatic_candidates_rmdup$Func.refGene=="exonic"] = somatic_candidates_rmdup$ExonicFunc.refGene[somatic_candidates_rmdup$Func.refGene=="exonic"]
somatic_candidates_rmdup$subType[somatic_candidates_rmdup$subType=="nonsynonymous SNV"] = "exonic_missense"
somatic_candidates_rmdup$subType[somatic_candidates_rmdup$subType=="synonymous SNV"] = "exonic_synonymous"
somatic_candidates_rmdup$subType[somatic_candidates_rmdup$subType=="stopgain"] = "exonic_nonsense"
somatic_candidates_rmdup$subType[somatic_candidates_rmdup$subType=="nonframeshift deletion"] = "exonic_nonframeshift"
somatic_candidates_rmdup$subType=factor(somatic_candidates_rmdup$subType, levels = c("downstream","upstream","UTR3","UTR5","intronic","exonic_synonymous","exonic_nonframeshift","exonic_missense","exonic_nonsense"))

summary_varCnt_per_gene_clinical_subType <- somatic_candidates_rmdup %>% group_by(Gene.refGene,clinical,subType) %>% summarise(varCnt = n())
summary_varCnt_per_gene_clinical_subType$clinical = factor(summary_varCnt_per_gene_clinical_subType$clinical, levels=c("Control","ALS","FTD"))
summary_varCnt_per_gene_clinical_subType$Gene.refGene = factor(summary_varCnt_per_gene_clinical_subType$Gene.refGene, levels=som_gene_list_reorder)
mycolors = c("#9ECAE1","#9ECAE1","#4292C6","#4292C6","#BFD87A","#8DC63F","#F6B800","#A50026","#67001F")

### Fig.3c
ggplot(summary_varCnt_per_gene_clinical_subType, aes(x=Gene.refGene, y=varCnt, fill=subType))+
  geom_bar(position=position_stack(), stat="identity") +
  facet_grid(cols=vars(clinical))+
  labs(x="Gene", y="Candidate count")+
  theme_bw()+
  scale_fill_manual(values = mycolors)+
  coord_flip()
ggsave(file="plots/main/Fig_3_c.png", width=10, height=8)

somatic_candidates_all=read.table("data/somatic_variants.incl.spanning_multi_regions.txt", header=T,sep="\t")
somatic_candidates_all$VAF = somatic_candidates_all$VAF*100
somatic_candidates_all$clinical = factor(somatic_candidates_all$clinical, levels=c("Control","ALS","FTD"))

### Extended Data Fig.2a
ggplot(data=somatic_candidates_all, aes(VAF))+
  geom_density(adjust = 3.0, fill="#DAE6F0", color=NA)+
  labs(x="VAF (%)", y="Density")+
  theme_classic()+
  xlim(c(0,35))
ggsave(file="plots/extendedDataFig/ExtDataFig_2_a.png", width=5, height=5)

### Extended Data Fig.2b
cbp_clinical <- c("lightgray","#604A64","#D55E00")
ggplot(data=somatic_candidates_all, aes(VAF, fill=clinical, alpha=0.3, color=NA))+
  geom_density(adjust = 1.2, color=NA)+
  facet_grid(rows=vars(clinical))+
  labs(x="VAF (%)", y="Density")+
  scale_fill_manual(values = cbp_clinical)+
  scale_color_manual(values = cbp_clinical)+
  theme_classic()+
  theme(
    strip.background = element_rect(fill="lightgrey", color=NA),
    strip.text = element_text()
  ) +
  xlim(c(0,35))
ggsave(file="plots/extendedDataFig/ExtDataFig_2_b.png", width=6, height=5)

