library(dplyr)
library(ggplot2)
library(lmerTest)

PROJECT_ROOT <- "." # put your working directory
setwd(PROJECT_ROOT)

variant_count_matrix_per_indiv=read.table("data/variant_count_matrix_per_indiv.txt", header=T)
variant_count_matrix_per_indiv$batch=factor(variant_count_matrix_per_indiv$batch, levels=c("1","2","3","4","5","6"))
variant_count_matrix_per_indiv$clinical=factor(variant_count_matrix_per_indiv$clinical, levels=c("Control","ALS","FTD"))

dat <- filter(variant_count_matrix_per_indiv, targetRegion == "Total_ND_genes")

extract_clinical_effects <- function(data, response, mutType_label, targetRegion, sampleSet, conf.interval = 0.95) {
  fml <- reformulate(
    termlabels = c("clinical", "avgDepth", "sex", "pmi", "regionCnt", "(1|batch)"),
    response = response
  )
  
  fit <- lmerTest::lmer(fml, data = data, REML = FALSE)
  coefs <- summary(fit)$coefficients
  
  z <- qnorm(0.5 + conf.interval / 2)
  
  get_row <- function(term, label) {
    est <- coefs[term, "Estimate"]
    se  <- coefs[term, "Std. Error"]
    p   <- coefs[term, "Pr(>|t|)"]
    
    data.frame(
      estimate = as.numeric(est),
      ci_low   = as.numeric(est - z * se),
      ci_high  = as.numeric(est + z * se),
      pval     = as.numeric(p),
      clinical = label,
      targetRegion = targetRegion,
      sampleSet = sampleSet,
      mutType = mutType_label,
      stringsAsFactors = FALSE
    )
  }
  
  bind_rows(
    get_row("clinicalFTD", "FTD"),
    get_row("clinicalALS", "ALS")
  )
}

mutTypes <- c(
  mutCnt_total         = "All",
  mutCnt_exonic        = "Exonic",
  mutCnt_functional    = "Protein-altering",
  mutCnt_intronic      = "Intronic",
  mutCnt_nonexonic     = "Non-coding",
  mutCnt_nonfunctional = "Non-functional"
)

ci_merged <- bind_rows(lapply(names(mutTypes), function(resp) {
  extract_clinical_effects(dat, response = resp, mutType_label = mutTypes[[resp]], targetRegion = "Total_ND_gene", sampleSet = "Non_carrier")
}))

mutType_list <- c("All","Exonic","Protein-altering","Synonymous","Intronic","Non-coding","Non-functional","dFdS","dFdNE","dFdNF")

ci_merged <- ci_merged %>%
  mutate(
    mutType  = factor(mutType, levels = rev(mutType_list)),
    clinical = factor(clinical, levels = c("FTD","ALS"))
  )

cbp <- c("FTD" = "#D55E00", "ALS" = "#604A64")

### Fig.4a
ggplot(ci_merged, aes(x=estimate, y=mutType, color=clinical))+
  geom_point(position=position_dodge(0.5))+
  geom_errorbar(aes(xmin=ci_low, xmax=ci_high),width=.2,position=position_dodge(0.5))+
  geom_vline(xintercept=0, color="black", linetype="dashed")+
  theme_classic()+
  scale_color_manual(values = cbp)+
  xlab("Disease effect size")+
  ylab("Variant type")
ggsave(file="plots/main/Fig_4_a.png", width=5, height=6)

dat <- filter(variant_count_matrix_per_indiv, targetRegion == "ALS_related_genes")
mutTypes_selected <- c(
  mutCnt_exonic        = "Exonic",
  mutCnt_functional    = "Protein-altering"
)
ci_merged=data.frame()
ci_merged <- bind_rows(lapply(names(mutTypes_selected), function(resp) {
  extract_clinical_effects(dat, response = resp, mutType_label = mutTypes_selected[[resp]], targetRegion = "ALS_related_genes", sampleSet = "Non_carrier")
}))

dat <- filter(variant_count_matrix_per_indiv, targetRegion == "FTD_genes_AD_exclusive")
mutTypes_selected <- c(
  mutCnt_exonic        = "Exonic",
  mutCnt_functional    = "Protein-altering"
)
ci_merged <- bind_rows(ci_merged, lapply(names(mutTypes_selected), function(resp) {
  extract_clinical_effects(dat, response = resp, mutType_label = mutTypes_selected[[resp]], targetRegion = "FTD_genes_AD_exclusive", sampleSet = "Non_carrier")
}))
ci_merged <- ci_merged %>%
  mutate(
    mutType  = factor(mutType, levels = rev(mutType_list)),
    clinical = factor(clinical, levels = c("FTD","ALS"))
  )

### Fig.4b
ggplot(ci_merged, aes(x=estimate, y=mutType, color=clinical))+
  geom_point(position=position_dodge(0.5))+
  geom_errorbar(aes(xmin=ci_low, xmax=ci_high),width=.2,position=position_dodge(0.5))+
  geom_vline(xintercept=0, color="black", linetype="dashed")+
  theme_classic()+
  theme(
    strip.background = element_rect(fill="lightgrey", color=NA),
    strip.text = element_text()
  ) +
  scale_color_manual(values = cbp)+
  xlab("Disease effect size")+
  ylab("Variant type")+
  facet_grid(
    cols = vars(targetRegion),
    scales = "free",
    labeller = labeller(
      targetRegion = c(
        "ALS_related_genes" = "ALS genes",
        "FTD_genes_AD_exclusive"  = "FTD genes"
      )
    )
  )
ggsave(file="plots/main/Fig_4_b.png", width=7, height=4)

dat <- filter(variant_count_matrix_per_indiv, targetRegion == "ALS_related_genes")
mutTypes_selected <- c(
  mutCnt_exonic        = "Exonic",
  mutCnt_functional    = "Protein-altering"
)
ci_merged=data.frame()
ci_merged <- bind_rows(lapply(names(mutTypes_selected), function(resp) {
  extract_clinical_effects(dat, response = resp, mutType_label = mutTypes_selected[[resp]], targetRegion = "ALS_related_genes", sampleSet = "Non_carrier")
}))

dat <- filter(variant_count_matrix_per_indiv, targetRegion == "non_ALS_FTD_genes")
mutTypes_selected <- c(
  mutCnt_exonic        = "Exonic",
  mutCnt_functional    = "Protein-altering"
)
ci_merged <- bind_rows(ci_merged, lapply(names(mutTypes_selected), function(resp) {
  extract_clinical_effects(dat, response = resp, mutType_label = mutTypes_selected[[resp]], targetRegion = "non_ALS_FTD_genes", sampleSet = "Non_carrier")
}))
ci_merged <- ci_merged %>%
  mutate(
    mutType  = factor(mutType, levels = rev(mutType_list)),
    clinical = factor(clinical, levels = c("FTD","ALS"))
  )

### Extended Data Fig.5
ggplot(ci_merged, aes(x=estimate, y=mutType, color=clinical))+
  geom_point(position=position_dodge(0.5))+
  geom_errorbar(aes(xmin=ci_low, xmax=ci_high),width=.2,position=position_dodge(0.5))+
  geom_vline(xintercept=0, color="black", linetype="dashed")+
  theme_classic()+
  theme(
    strip.background = element_rect(fill="lightgrey", color=NA),
    strip.text = element_text()
  ) +
  scale_color_manual(values = cbp)+
  xlab("Disease effect size")+
  ylab("Variant type")+
  facet_grid(
    cols = vars(targetRegion),
    scales = "free",
    labeller = labeller(
      targetRegion = c(
        "ALS_related_genes" = "ALS genes",
        "non_ALS_FTD_genes"  = "non-ALS/FTD genes"
      )
    )
  )
ggsave(file="plots/extendedDataFig/ExtDataFig_5.png", width=7, height=4)

dat <- filter(variant_count_matrix_per_indiv, targetRegion == "Total_ND_genes")

summary_tbl <- dat %>%
  group_by(clinical) %>%
  summarise(
    total_F  = sum(mutCnt_functional, na.rm = TRUE),
    total_NE = sum(mutCnt_nonexonic,  na.rm = TRUE),
    .groups = "drop"
  )

ctrl_vals <- filter(summary_tbl, clinical == "Control")

odds_tbl <- summary_tbl %>%
  filter(clinical %in% c("ALS","FTD")) %>%
  mutate(
    odds_ratio = (total_F / total_NE) /
      (ctrl_vals$total_F / ctrl_vals$total_NE),
    Log10_OR = log10(odds_ratio)
  ) %>%
  select(Clinical = clinical, Log10_OR)

### Extended Data Fig.4a
ggplot(odds_tbl, aes(x=Clinical, y=Log10_OR))+
  geom_bar(position=position_dodge(0.7),width=.6, stat="identity", fill="darkgrey")+
  theme_classic()+
  ylab("Log10(Odds ratio)")+
  xlab("Clinical")
ggsave(file="plots/extendedDataFig/ExtDataFig_4_a.png", width=3, height=6)

log_ratio_conf_interval <- function(X, Y,
                                    confidence_level = 0.95,
                                    n_bootstrap = 1000,
                                    pseudocount = 0.01,
                                    seed = 1) {
  stopifnot(length(X) == length(Y))
  
  X <- X + pseudocount
  Y <- Y + pseudocount
  n <- length(X)
  
  log_ratio_hat <- log10(mean(X / Y, na.rm = TRUE))
  
  set.seed(seed)
  idx <- replicate(n_bootstrap, sample.int(n, size = n, replace = TRUE))
  boot_stats <- apply(idx, 2, function(ii) log10(mean((X[ii] / Y[ii]), na.rm = TRUE)))
  
  alpha <- 1 - confidence_level
  ci <- as.numeric(stats::quantile(boot_stats, probs = c(alpha/2, 1 - alpha/2), na.rm = TRUE))
  
  list(
    log_ratio = log_ratio_hat,
    lower_log = ci[1],
    upper_log = ci[2],
    confidence_level = confidence_level,
    n = n
  )
}

dat <- variant_count_matrix_per_indiv %>%
  filter(targetRegion == "Total_ND_genes") %>%
  mutate(clinical = factor(clinical, levels = c("Control","ALS","FTD")))

run_one_group <- function(df, clinical_label) {
  res <- log_ratio_conf_interval(
    X = df$mutCnt_functional,
    Y = df$mutCnt_nonexonic,
    confidence_level = 0.95,
    n_bootstrap = 1000,
    pseudocount = 0.01,
    seed = 1
  )
  
  data.frame(
    estimate = res$log_ratio,
    ci_low   = res$lower_log,
    ci_high  = res$upper_log,
    pval     = NA_real_,
    clinical = clinical_label,
    targetRegion = "Total_ND_gene",
    sampleSet = "Non_carrier",
    mutType = "log10_dFdNE",
    n = res$n,
    stringsAsFactors = FALSE
  )
}

ci_merged <- bind_rows(
  run_one_group(filter(dat, clinical == "ALS"),     "ALS"),
  run_one_group(filter(dat, clinical == "FTD"),     "FTD"),
  run_one_group(filter(dat, clinical == "Control"), "Control")
) %>%
  mutate(
    clinical = factor(clinical, levels = c("Control","ALS","FTD"))
  )

cbp_clinical <- c("Control" = "lightgray", "ALS" = "#604A64", "FTD" = "#D55E00")

cbp_clinical <- c("lightgray","#604A64","#D55E00")
ci_merged$clinical=factor(ci_merged$clinical, levels=rev(c("Control","ALS","FTD")))

### Extended Data Fig.4b
ggplot(ci_merged, aes(x=estimate, y=mutType, color=clinical))+
  geom_point(position=position_dodge(0.5))+
  geom_errorbar(aes(xmin=ci_low, xmax=ci_high),width=.2,position=position_dodge(0.5))+
  geom_vline(xintercept=0, color="black", linetype="dashed")+
  theme_classic()+
  scale_color_manual(values = rev(cbp_clinical))+
  xlab("log10(nonsynonymous/noncoding)")+
  ylab("Clinical")+
  theme(axis.text.y = element_blank(), axis.ticks.y=element_blank())
ggsave(file="plots/extendedDataFig/ExtDataFig_4_b.png", width=8, height=6)


variant_count_matrix_per_brainRegion=read.table("data/variant_count_matrix_per_brain_region.txt", header=T)
mutTypes <- c("All","Exonic","Functional")
brainRegion_order = c("SC","CB","OC","AC","BA4","BA6","PFC")
variant_count_matrix_per_brainRegion$batch=factor(variant_count_matrix_per_brainRegion$batch, levels=c("1","2","3","4","5","6"))
variant_count_matrix_per_brainRegion$clinical=factor(variant_count_matrix_per_brainRegion$clinical, levels=c("Control","ALS","FTD"))
variant_count_matrix_per_brainRegion$mutType = factor(variant_count_matrix_per_brainRegion$mutType, levels=mutTypes)
variant_count_matrix_per_brainRegion$brainRegion = factor(variant_count_matrix_per_brainRegion$brainRegion, levels=brainRegion_order)

dat <- filter(variant_count_matrix_per_brainRegion, targetRegion == "ALS_FTD_genes")

extract_clinical_effects_per_brain_region <- function(data, response, mutType_label, brainRegion_label, targetRegion, sampleSet, conf.interval = 0.95) {
  sub <- data %>%
    filter(targetRegion == !!targetRegion,
           mutType == !!mutType_label,
           brainRegion  == !!brainRegion_label)
  
  if (nrow(sub) < 3 || dplyr::n_distinct(sub$clinical) < 2) return(NULL)
  
  sub$clinical <- factor(sub$clinical, levels = c("Control", "ALS", "FTD"))
  
  fml <- reformulate(
    termlabels = c("clinical", "avgDepth", "sex", "pmi", "(1|batch)"),
    response = response
  )
  
  z <- qnorm(0.5 + conf.interval / 2)
  
  out <- tryCatch({
    fit <- lmerTest::lmer(fml, data = sub)
    coefs <- summary(fit)$coefficients
    
    get_row <- function(term, label) {
      if (!term %in% rownames(coefs)) return(NULL)
      
      est <- coefs[term, "Estimate"]
      se  <- coefs[term, "Std. Error"]
      p   <- coefs[term, "Pr(>|t|)"]
      
      data.frame(
        estimate     = as.numeric(est),
        ci_low       = as.numeric(est - z * se),
        ci_high      = as.numeric(est + z * se),
        pval         = as.numeric(p),
        clinical     = label,
        mutType      = mutType_label,
        brainRegion  = brainRegion_label,
        targetRegion = targetRegion,
        sampleSet    = sampleSet,
        stringsAsFactors = FALSE
      )
    }
    
    dplyr::bind_rows(
      get_row("clinicalFTD", "FTD"),
      get_row("clinicalALS", "ALS")
    )
  }, error = function(e) {
    NULL
  })
  out
}

run_lmer_by_mutType_brainRegion <- function(data, response = "mutCnt", sampleSet, targetRegion, conf.interval = 0.95) {
  combos <- data %>%
    distinct(mutType, brainRegion)
  
  bind_rows(lapply(seq_len(nrow(combos)), function(i) {
    extract_clinical_effects_per_brain_region(
      data = data,
      response = response,
      mutType_label = combos$mutType[i],
      brainRegion_label = combos$brainRegion[i],
      sampleSet = sampleSet,
      targetRegion = targetRegion,
      conf.interval = conf.interval
    )
  }))
}

ci_merged <- run_lmer_by_mutType_brainRegion(
  data = dat,
  response = "mutCnt",
  sampleSet = "Non_carrier",
  targetRegion = "ALS_FTD_genes"
)

ci_merged <- ci_merged %>%
  mutate(
    mutType = recode(mutType,"Functional" = "Protein-altering"),
    clinical = factor(clinical, levels = c("FTD","ALS"))
  )

### Fig.4c
ggplot(ci_merged, aes(x=estimate, y=brainRegion, color=clinical))+
  geom_point(position=position_dodge(0.5))+
  geom_errorbar(aes(xmin=ci_low, xmax=ci_high),width=.2,position=position_dodge(0.5))+
  geom_vline(xintercept=0, color="black", linetype="dashed")+
  theme_classic()+
  theme(
    strip.background = element_rect(fill="lightgrey", color=NA),
    strip.text = element_text()
  ) +
  scale_color_manual(values = cbp)+
  xlab("Disease effect size")+
  ylab("Tissue region")+
  facet_grid(
    cols = vars(mutType),
    scales = "free",
    labeller = labeller(
      mutType = c(
        "All" = "All",
        "Exonic"  = "Exonic",
        "Protein-altering"  = "Protein-altering"
      )
    )
  )
ggsave(file="plots/main/Fig_4_c.png", width=6, height=8)


dat <- filter(variant_count_matrix_per_brainRegion, targetRegion == "Total_ND_genes")

ci_merged <- run_lmer_by_mutType_brainRegion(
  data = dat,
  response = "mutCnt",
  sampleSet = "Non_carrier",
  targetRegion = "Total_ND_genes"
)

ci_merged <- ci_merged %>%
  mutate(
    mutType = recode(mutType,"Functional" = "Protein-altering"),
    clinical = factor(clinical, levels = c("FTD","ALS"))
  )

### Extended Data Fig.6
ggplot(ci_merged, aes(x=estimate, y=brainRegion, color=clinical))+
  geom_point(position=position_dodge(0.5))+
  geom_errorbar(aes(xmin=ci_low, xmax=ci_high),width=.2,position=position_dodge(0.5))+
  geom_vline(xintercept=0, color="black", linetype="dashed")+
  theme_classic()+
  theme(
    strip.background = element_rect(fill="lightgrey", color=NA),
    strip.text = element_text()
  ) +
  scale_color_manual(values = cbp)+
  xlab("Disease effect size")+
  ylab("Tissue region")+
  facet_grid(
    cols = vars(mutType),
    scales = "free",
    labeller = labeller(
      mutType = c(
        "All" = "All",
        "Exonic"  = "Exonic",
        "Protein-altering"  = "Protein-altering"
      )
    )
  )
ggsave(file="plots/extendedDataFig/ExtDataFig_6.png", width=6, height=8)


