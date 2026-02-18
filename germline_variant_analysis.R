library(ggplot2)
library(dplyr)
library(scales)
library(RColorBrewer)
library(maftools)

PROJECT_ROOT <- "." # put your working directory
setwd(PROJECT_ROOT)

blank_theme <- theme_void() +
  theme(
    axis.title = element_blank(),
    axis.text  = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    panel.border = element_blank(),
    
    strip.background = element_blank(),
    strip.text = element_text(size = 10),
    
    panel.background = element_rect(fill = "white", color = NA),
    plot.background  = element_rect(fill = "white", color = NA),
    
    plot.title = element_text(size = 10)
  )

summary_indivCnt_final = read.table("data/germCarrier_mutType_summary.txt", header=T, sep="\t")
summary_indivCnt_final$prop = summary_indivCnt_final$indivCnt/summary_indivCnt_final$sum
summary_indivCnt_final$pathogenicity_detailed=factor(summary_indivCnt_final$pathogenicity_detailed,levels=c("C9 + Pathogenic","C9 + Predicted","C9 expansion","Multiple Pathogenic","Pathogenic + Predicted (VUS)","Pathogenic/Likely pathogenic","Multiple Predicted (VUS)","Predicted pathogenic (VUS)","No mutation"))
spec = brewer.pal(n = 9, name = "YlOrRd")
mycols <- c(spec[9:2], "#BAB0AC")

### Fig.2a
ggplot(summary_indivCnt_final, aes(x="", y=prop, fill=pathogenicity_detailed))+
  geom_bar(stat="identity", width=1,color="white")+
  facet_grid(cols=vars(Clinical))+
  coord_polar("y",start=0)+
  blank_theme+
  geom_text(aes(label = scales::percent(round(prop,3))), position = position_stack(vjust = 0.5), color = "black", size=2)+
  scale_fill_manual(values = mycols)
ggsave(file="plots/main/Fig_2_a.png", width=5, height=4)


### maf_germline ###
color_spectral = brewer.pal(11,"Spectral")
vc_cols = maftools:::get_vcColors()
vc_cols = c(vc_cols, "Repeat_expansion" = color_spectral[1])
vc_cols["Nonsense_Mutation"] = "#E31A1C"
vc_cols["Frame_Shift_Ins"] = "#FF7F00"
vc_cols["Frame_Shift_Del"] = "#1F78B4"
vc_cols["Missense_Mutation"] = "#FFC107"
vc_cols["Splice_Site"] = "#33A02C"
vc_cols["In_Frame_Ins"] = color_spectral[9]
vc_cols["In_Frame_Del"] = "#3F51B5"
vc_cols["Silent"] = "#81B27D"
vc_cols = c(vc_cols, "3'UTR" = "#B2DF8A")
vc_cols = c(vc_cols, "5'UTR" = "#A6CEE3")
vc_cols = c(vc_cols, "3'Flank" = "#D8EDC3")
vc_cols = c(vc_cols, "5'Flank" = "#CAE4EF")

ALS_genes_exclusive = read.table("data/ALS_gene_list_exclusive.txt", header=T,sep="\t")
FTD_AD_genes_exclusive = read.table("data/FTD_and_Tau_gene_list_exclusive.txt", header=T,sep="\t")

maf_germline_total = annovarToMaf(annovar = "data/maf_dmg_germline.ALS_FTD_genes.AD.txt", refBuild = 'hg19', tsbCol = 'indivID', table = 'refGene')

maf_germline_total$Variant_Type[is.na(maf_germline_total$Variant_Type)&maf_germline_total$Hugo_Symbol=="C9orf72"]="INS"
maf_germline_total$Variant_Type[is.na(maf_germline_total$Variant_Type)&maf_germline_total$Hugo_Symbol!="C9orf72"]="DEL"
maf_germline_total$Variant_Classification[maf_germline_total$Variant_Classification=="In_Frame_Ins"&maf_germline_total$Hugo_Symbol=="C9orf72"]="Repeat_expansion"
varClass_total <- c(unique(maf_germline_total$Variant_Classification))
maf_germline_ALS = filter(maf_germline_total, clinical=="ALS")
maf_germline_FTD = filter(maf_germline_total, clinical=="FTD")
laml_germline_total = read.maf(maf = maf_germline_total, vc_nonSyn = varClass_total)
laml_germline_ALS = read.maf(maf = maf_germline_ALS, vc_nonSyn = varClass_total)
laml_germline_FTD = read.maf(maf = maf_germline_FTD, vc_nonSyn = varClass_total)

### Fig.2b,c
png("plots/main/Fig_2_b_c.png", width = 3600, height = 1800, res = 300)
plotmafSummary(maf = laml_germline_total, rmOutlier = TRUE, addStat = 'median', dashboard = TRUE, titvRaw = FALSE, color = vc_cols)
dev.off()

gene_ALS <- c(as.matrix(getGeneSummary(laml_germline_ALS)[,1]))
gene_FTD <- c(as.matrix(getGeneSummary(laml_germline_FTD)[,1]))

gene_ALSFTD <- gene_ALS[!gene_ALS %in% ALS_genes_exclusive$gene & !gene_ALS %in% FTD_AD_genes_exclusive$gene]
gene_ALSFTD_added <- gene_FTD[!gene_FTD %in% ALS_genes_exclusive$gene & !gene_FTD %in% FTD_AD_genes_exclusive$gene & !gene_FTD %in% gene_ALSFTD]
gene_ALS_excl <- gene_ALS[gene_ALS %in% ALS_genes_exclusive$gene]
gene_ALS_excl_added <- gene_FTD[gene_FTD %in% ALS_genes_exclusive$gene & !gene_FTD %in% gene_ALS_excl]
gene_FTD_add <- gene_FTD[!gene_FTD %in% gene_ALSFTD & !gene_FTD %in% gene_ALSFTD_added & !gene_FTD %in% gene_ALS_excl & !gene_FTD %in% gene_ALS_excl_added]
gene_ALS_added <- c(gene_ALSFTD, gene_ALSFTD_added, gene_ALS_excl, gene_ALS_excl_added, gene_FTD_add)

### Fig.2d
png("plots/main/Fig_2_d.png", width = 3600, height = 1800, res = 300)
coOncoplot(m1 = laml_germline_ALS, m2 = laml_germline_FTD, m1Name = 'ALS', m2Name = 'FTD', genes = gene_ALS_added, removeNonMutated = TRUE, color = vc_cols)
dev.off()

