
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#        __//
#      /.__.\   Chicken BSFL feeding project
#     \ \/ /     20/05/2025
#  '__/    \       W.J.S.Edwards
#   \-      )
#    \_____/
# _____|_|____
#      " "
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# packages ----------------------------------------------------------------
library("devtools")
library("phyloseq")#phyloseq object
library("ggplot2")#most figures
library("dplyr")
library("ggpubr")
library("BiocManager")
library("microbiome")
library("tidyverse")
library("rstatix")
library("vegan")
library("pals")
library("microViz")#heatmaps,PCA
library("Polychrome")
library("ape")
library("corrplot")
library("microbial")#contains a LEFSE process among other things
library("ggrepel") # this is to make labels for ggplot that stick out
library(ggtext)
library("maaslin3")
library("ggforce")
library("ggfortify")
library("MetaboAnalystR")
library("EnhancedVolcano")
library(pairwiseAdonis)
library(patchwork)
library("car")
library(factoextra)
library(omu)
library(clusterProfiler)
library(KEGGREST)
library(mixOmics)
library(factoextra)
# carcass_weight_stats ----------------------------------------------------
# project colour scheme
"gray","#66c2a5","#8da0cb","#fc8d62"

#making carcass weight stats
view(chicken_weights_feed[1:5,1:5])
statframe_chicken<-data.frame(chicken_weights_feed_2)
statframe_chicken[statframe_chicken == "S_BSFL_wk1"] <- "BSFL_wk1"
statframe_chicken[statframe_chicken == "S_BSFL_wk2"] <- "BSFL_wk2"
statframe_chicken[statframe_chicken == "L_BSFL_wk1"] <- "Lactose_wk1"
statframe_chicken[statframe_chicken == "L_BSFL_wk2"] <- "Lactose_wk2"
statframe_chicken$Group
shapiro_weight<-shapiro_test(statframe_chicken$Weight)$p.value 
#9.616636e-05 
if(shapiro_weight<0.05){res.kruskal.weight<-statframe_chicken %>% kruskal_test(Weight ~ Group)}
if(shapiro_weight>0.05){res.anova.weight<-statframe_chicken %>% anova_test(Weight ~ Group)}

if(exists("res.kruskal.weight")){pwc.weight<- statframe_chicken %>% dunn_test(Weight ~ Group, p.adjust.method = "bonferroni")}
if(exists("res.anova.weight")){pwc.weight<- statframe_chicken %>% tukey_hsd(Weight ~ Group)}

#Making Feedconversion ratio plots and weight plots

pwc.weight <- pwc.weight %>% add_xy_position(x = "Group")
chicken_weight<-ggviolin(statframe_chicken,x = "Group",y = "Weight",  fill = "Group", palette = c("#66c2a5","#b1e0d1","#8da0cb","#c6cfe5","#fc8d62","#fdc6b0")) + 
  stat_pvalue_manual(pwc.weight,hide.ns = TRUE, step.increase = 0.05) + 
  labs(caption = get_pwc_label(pwc.weight)) +
  ggtitle(label = "Carcass Weight") +
  geom_boxplot(width=0.2) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
chicken_weight<-if(exists("res.kruskal.weight")){chicken_weight + labs(subtitle = get_test_label(res.kruskal.weight, detailed = FALSE))}
chicken_weight
#feed conversion ratio
FCR.frame<-data.frame(Group =c("Control","BSFL","Lactose"),FCR=c(2.808752,2.329442,2.583526))
FCR.frame$Group<-factor(x = FCR.frame$Group, levels = c("Control","BSFL","Lactose"))
FCR.plot<-ggbarplot(FCR.frame, x = "Group", y = "FCR", fill = "Group", palette = c("#66c2a5","#8da0cb","#fc8d62")) +
  ggtitle(label = "Feed Conversion Ratio (FCR)")
FCR.plot

weight_plots<-(chicken_weight|FCR.plot)
weight_plots

# plotting lactose qPCR data
statframe_lacto<-data.frame(lactose_copies_per_gram)
statframe_lacto[statframe_lacto == "Baseline_T0"] <- "pre-feed"
statframe_lacto[statframe_lacto == "Baseline_T1"] <- "pre-feed"
statframe_lacto[statframe_lacto == "Lacto"] <- "Lactose"

colnames(statframe_lacto)[colnames(statframe_lacto) == "X"] <- "Copies_per_Gram"

statframe_lacto$Treatment<-factor(x = statframe_lacto$Treatment, levels =c("pre-feed","Control","BSFL","Lactose"))
statframe_lacto$Timepoint <- gsub("(T[0-7]+).*", "\\1", statframe_lacto$sample_id)
statframe_lacto$log_copies_per_gram <- log(statframe_lacto$Copies_per_Gram + 1)
head(statframe_lacto)
print(statframe_lacto)
lactose_plot<-ggboxplot(statframe_lacto, x = "Timepoint", y = "log_copies_per_gram", fill = "Treatment", palette = c("gray","#66c2a5","#8da0cb","#fc8d62")) +
  ggtitle(label = "Lactobacillus qPCR",subtitle = "LogCopies per gram")
lactose_plot
"gray","#66c2a5","#8da0cb","#fc8d62"

# microbiome_data_carpentry -----------------------------------------------

#read in your OTU, TAX and META tables
rm(chicken_OTU_rarefied)
data.otu<-(chicken_OTU_rarefied2)
data.tax<-Chicken_TAX
data.meta<-Chicken_META
colnames(data.meta)
rownames(data.meta)<-data.meta$sample_name
data.meta[1:5,1:5]  

data.tax.m<-as(data.tax,"matrix")
OTU = otu_table(data.otu, taxa_are_rows = TRUE)
TAX = tax_table(data.tax.m)
META = sample_data(data.meta)
physeq1 = phyloseq(OTU, TAX, META)
sample_data(physeq1)

#check sample
sums<-as.data.frame(sample_sums(physeq1))
class(sums)
min(sums$`sample_sums(physeq1)`)
#lowest read count = 45872
#will rarefy to 45872

#rarefaction curves#
curvedata<-as(t(otu_table(physeq1)), "matrix")
class(curvedata)
curve<-rarecurve(curvedata, step=100, col="blue", label = NULL)
print(curve)

#actual rarefaction performed off-script and then re-submitted into here

# assembled pre-rarefied BSFL AR dataset
# data was rarefied to 42,057 reads, lowest in dataset
tAR_OTU<-t(AR_OTU)
AR_data.otu<-(tAR_OTU)
AR_data.tax<-AR_TAX
AR_data.meta<-AR_META
colnames(AR_data.meta)
rownames(AR_data.meta)
AR_data.meta[1:5,1:5]  

AR_data.tax.m<-as(AR_data.tax,"matrix")
AR_OTU = otu_table(AR_data.otu, taxa_are_rows = TRUE)
AR_TAX = tax_table(AR_data.tax.m)
AR_META = sample_data(AR_data.meta)
AR_physeq1 = phyloseq(AR_OTU, AR_TAX, AR_META)
sample_data(AR_physeq1)

# distance based RedunDancy Analaysis -------------------------------------
# colinearity check VIF (Variance Inflation Factor)
# due to the pre-feed section being aliased with T0 and T1, remove those here first
physeq1_VIF<-subset_samples(physeq = physeq1, exp_group != "pre_feed")
sample_data(physeq1_VIF)
model_data<-data.frame(sample_data(physeq1_VIF))
class(model_data)
print(model_data)
model_data$exp_group <- as.factor(model_data$exp_group)
model_data$timepoint <- as.factor(model_data$timepoint)
model_data$y_dummy<-1
#this column is here to represent the response variable (usually the ASV table data)
head(model_data)
model<-lm(y_dummy ~ exp_group + timepoint,data = model_data)
vif(model) # no colinearity between timepoint and exp_group

#redundancy analysis (RDA) instead, will determine importance of the metadata variables
RDA_test <- physeq1_VIF
RDA_test <- RDA_test %>% ps_select(exp_group,timepoint)
sample_variables(RDA_test)
#RDA_test is the physeq object with un-needed variables  
fDSGENUS <- t(as.data.frame(RDA_test@otu_table@.Data)) #.data is not a part of this phyloseq object so this might be causing an error later
p.variables <- data.frame(sample_data(RDA_test))
dim(p.variables)
dim(p.variables)  # 132 variables
dim(fDSGENUS)
#first create a vector to store resultant p-values and other values
all <- c()
### STEP2 run capscale ###
for (i in 1:ncol(p.variables)) {
  capscale.results <- capscale(fDSGENUS ~ p.variables[, i], distance = "bray", na.action = na.omit)
  anova.capscale.results <- anova.cca(capscale.results)
  pval <- anova.capscale.results["Pr(>F)"][[1]][[1]]
  Fa <- anova.capscale.results["F"][[1]][[1]]
  r2 <- RsquareAdj(capscale.results)[[1]]
  adjr2 <- RsquareAdj(capscale.results)[[2]]
  all <- rbind(all, cbind(Fa, r2, adjr2, pval)) 
}

print(all)
#m = p.variables (in case confusion), add back the variable names from the original phyloseq object
colnames(all) <- c("F", "r2", "adjr2", "p-value")
row.names(all) <- colnames(p.variables)
print(all)

#run a p-adjust for the p-values
qval <- p.adjust(all[,"p-value"], method = "BH")
all <- data.frame(all)
capscale.all.padjust <- cbind(all, qval)
# Subset the significant results into a seperate dataframe
capscale.all.padjust.signifcant <- capscale.all.padjust
capscale.all.padjust.signifcant$covariate <- row.names(capscale.all.padjust.signifcant)
capscale.all.padjust.signifcant <- subset(capscale.all.padjust.signifcant, qval < 0.05)
print(capscale.all.padjust.signifcant)
#check how many variables are significantly associated to community distance
significant_capscale <- row.names(capscale.all.padjust.signifcant)
print(significant_capscale)
# subset p.variables metadata to a new frame with only the rows containing signifcant variables
#which is data from the previous capscale analysis, MET is also set to remove rows with null names
MET=p.variables[,significant_capscale] 
MET=na.exclude(MET) 
head(MET)
GEN=fDSGENUS[which(row.names(fDSGENUS)%in%row.names(MET)),]
#produce a bray-curtis distance matrix from this new subset of data
distmat=vegdist(GEN,method="bray")
attach(MET)
#define capscale models
mod0=capscale(distmat ~ 1)           #mod0: unconstrained ordination
mod1=capscale(distmat ~ ., data=MET) #mod1: full constrained ordination, all metadata in MET
print(mod0)
print(mod1)
### stepwise RDA ordination (check pedro script for details) ###
step.res<-ordiR2step(object = mod0, scope=formula(mod1), data=MET ,direction="forward", Pin = 0.05, R2scope = TRUE, pstep = 100, perm.max = 200, trace = F) #forward stepwise dbRDA
step.res$call 
step.res$anova
stepwise.capscale.res<-as.data.frame(step.res$anova)                          
print(stepwise.capscale.res)
write.csv(stepwise.capscale.res, file = "stepwise.capscale.res.csv")

#                R2.adj     Df AIC      F         Pr(>F)
#+ timepoint     0.1728999  5  628.9047 7.982053  0.002
#+ exp_group     0.2186068  3  622.2141 4.158682  0.002

# statframe construction --------------------------------------------------

richness.data<-estimate_richness(physeq1)
sample.data.current<-sample_data(physeq1)
sample_data(physeq1)
#run shapiro tests to determine data normality and run staistical tests
score.shannon<-richness.data$Shannon
score.chao1<-richness.data$Chao1
score.simpson<-richness.data$Simpson
score.observed<-richness.data$Observed
smpls<-rownames(sample_data(physeq1))
sample_name<-sample.data.current$sample_name
sample_type<-sample.data.current$sample_type
Feed_group<-sample.data.current$exp_group
Timepoint<-sample.data.current$timepoint

statframe<-data.frame(smpls,
                      score.shannon,
                      score.observed,
                      score.simpson,
                      score.chao1,
                      sample_name,
                      sample_type,
                      Feed_group,
                      Timepoint
                      )

statframe<-statframe %>% filter(!(Feed_group=="null"))
statframe<-statframe %>% filter(!(sample_type=="Cecum"))
statframe<-statframe %>% filter(!(sample_type=="Null_control"))

# a seperate statframe will be needed to analyse cecum samples
statframe.cecum<-data.frame(smpls,
                      score.shannon,
                      score.observed,
                      score.simpson,
                      score.chao1,
                      sample_name,
                      sample_type,
                      Feed_group,
                      Timepoint
)
statframe<-statframe %>% filter(!(sample_type=="Faecal"))
statframe<-statframe %>% filter(!(sample_type=="Null_control"))
# shapiro-wilkes test -----------------------------------------------------

#feed group histograms
shapiro.shan<-shapiro_test(statframe$score.shannon)$p.value
shapiro.chao<-shapiro_test(statframe$score.chao1)$p.value
shapiro.simp<-shapiro_test(statframe$score.simpson)$p.value
shapiro.observed<-shapiro_test(statframe$score.observed)$p.value

plot1<-gghistogram(statframe, x= "score.shannon",fill = "grey", bins = 50) +
  ggtitle(label = "C_shannon_index", subtitle = shapiro.shan)
plot2<-gghistogram(statframe, x= "score.simpson",fill = "grey", bins = 50) +
  ggtitle(label = "C_simpson_index", subtitle = shapiro.simp)
plot3<-gghistogram(statframe, x= "score.chao1",fill = "grey", bins = 50) +
  ggtitle(label = "C_chao1_index", subtitle = shapiro.chao)
plot4<-gghistogram(statframe, x= "score.observed",fill = "grey", bins = 50) +
  ggtitle(label = "C_observed_index", subtitle = shapiro.observed)

shapiro_plots<-plot1+plot2+plot3+plot4+plot_layout(nrow = 2,ncol = 2)
shapiro_plots<-shaprio_plots +
  ggtitle(label = "Histograms for Faecal shapiro scores")

#feed group histograms
shapiro.shan<-shapiro_test(richness.data$Shannon)$p.value
shapiro.chao<-shapiro_test(richness.data$Chao1)$p.value
shapiro.simp<-shapiro_test(richness.data$Simpson)$p.value
shapiro.observed<-shapiro_test(richness.data$Observed)$p.value

# statistical tests -------------------------------------------------------

# comparisons between feed groups
if(shapiro.shan<0.05){res.kruskal.shan<-statframe %>% kruskal_test(score.shannon ~ Feed_group)}
if(shapiro.shan>0.05){res.anova.shan<-statframe %>% anova_test(score.shannon ~ Feed_group)}
if(shapiro.simp<0.05){res.kruskal.simp<-statframe %>% kruskal_test(score.simpson ~ Feed_group)}
if(shapiro.simp>0.05){res.anova.simp<-statframe %>% anova_test(score.simpson ~ Feed_group)}
if(shapiro.chao<0.05){res.kruskal.chao<-statframe %>% kruskal_test(score.chao1 ~ Feed_group)}
if(shapiro.chao>0.05){res.anova.chao<-statframe %>% anova_test(score.chao1 ~ Feed_group)}
if(shapiro.observed<0.05){res.kruskal.observed<-statframe %>% kruskal_test(score.observed ~ Feed_group)}
if(shapiro.observed>0.05){res.anova.observed<-statframe %>% anova_test(score.observed ~ Feed_group)}

# post hoc statistical tests ----------------------------------------------

if(exists("res.kruskal.shan")){pwc.shan<- statframe %>% dunn_test(score.shannon ~ Feed_group, p.adjust.method = "bonferroni")}
if(exists("res.anova.shan")){pwc.shan<- statframe %>% tukey_hsd(score.shannon ~ Feed_group)}
if(exists("res.kruskal.simp")){pwc.simp<- statframe %>% dunn_test(score.simpson ~ Feed_group, p.adjust.method = "bonferroni")}
if(exists("res.anova.simp")){pwc.simp<- statframe %>% tukey_hsd(score.simpson ~ Feed_group)}
if(exists("res.kruskal.chao")){pwc.chao<- statframe %>% dunn_test(score.chao1 ~ Feed_group, p.adjust.method = "bonferroni")}
if(exists("res.anova.chao")){pwc.chao<- statframe %>% tukey_hsd(score.chao1 ~ Feed_group)}
if(exists("res.kruskal.observed")){pwc.observed<- statframe %>% dunn_test(score.observed ~ Feed_group, p.adjust.method = "bonferroni")}
if(exists("res.anova.observed")){pwc.observed<- statframe %>% tukey_hsd(score.observed ~ Feed_group)}

# statistical plots -------------------------------------------------------
#statframe<-statframe %>% filter(!(Feed_group=="null"))
#statframe<-statframe %>% filter(!(sample_type=="Cecum"))
statframe$Feed_group<-factor(statframe$Feed_group,
                             levels = c("pre_feed","Control","BSFL","Lactose"))
#this first one is just to get the legend

pwc.shan <- pwc.shan %>% add_xy_position(x = "Feed_group")
statplot.shan<-ggviolin(statframe,x = "Feed_group",y = "score.shannon",  fill = "Feed_group") +
  geom_boxplot(width=0.1) +
  stat_pvalue_manual(pwc.shan,hide.ns = TRUE, step.increase = 0.1) + 
  labs(caption = get_pwc_label(pwc.shan)) +
  ggtitle(label = "A Feed: Shannon diversity") +
  scale_fill_manual(values = c("gray","#66c2a5","#8da0cb","#fc8d62")) +
  labs(col="Feed group") + 
  labs(subtitle = get_test_label(res.kruskal.shan, detailed = FALSE)) 

pwc.simp <- pwc.simp %>% add_xy_position(x = "Feed_group")
statplot.simp<-ggviolin(statframe,x = "Feed_group",y = "score.simpson",  fill = "Feed_group") +
  geom_boxplot(width=0.1) +
  stat_pvalue_manual(pwc.simp,hide.ns = TRUE, step.increase = 0.1) + 
  labs(caption = get_pwc_label(pwc.simp)) +
  ggtitle(label = "B Feed: Gini-Simpson diversity") +
  scale_fill_manual(values = c("gray","#66c2a5","#8da0cb","#fc8d62")) +
  labs(col="Feed group") + 
  labs(subtitle = get_test_label(res.kruskal.simp, detailed = FALSE))  
  
pwc.chao <- pwc.chao %>% add_xy_position(x = "Feed_group")
statplot.chao<-ggviolin(statframe,x = "Feed_group",y = "score.chao1",  fill = "Feed_group") +
  geom_boxplot(width=0.1) +
  stat_pvalue_manual(pwc.chao,hide.ns = TRUE, step.increase = 0.1) + 
  labs(caption = get_pwc_label(pwc.chao)) +
  ggtitle(label = "C Feed: Chao1 diversity") +
  scale_fill_manual(values = c("gray","#66c2a5","#8da0cb","#fc8d62")) +
  labs(col="Feed group") + 
  labs(subtitle = get_test_label(res.kruskal.chao, detailed = FALSE)) 

pwc.observed <- pwc.observed %>% add_xy_position(x = "Feed_group")
statplot.observed<-ggviolin(statframe,x = "Feed_group",y = "score.observed",  fill = "Feed_group") +
  geom_boxplot(width=0.1) +
  stat_pvalue_manual(pwc.observed,hide.ns = TRUE, step.increase = 0.1) + 
  labs(caption = get_pwc_label(pwc.observed)) +
  ggtitle(label = "D Feed: Observed taxa") +
  scale_fill_manual(values = c("gray","#66c2a5","#8da0cb","#fc8d62")) +
  labs(col="Feed group") + 
  labs(subtitle = get_test_label(res.kruskal.observed, detailed = FALSE)) 

biochar_stat_plots<-(statplot.shan|statplot.simp)/
  (statplot.chao|statplot.observed) +
  plot_layout(ncol = 1)
biochar_stat_plots


# alpha statistical plots timepoint ---------------------------------------
# alpha diversity timepoint plots
#this top one is just to get the legend
statplot.shan.time<-ggboxplot(statframe,x = "Timepoint",y = "score.shannon",  fill = "Feed_group") +
  ggtitle(label = "A. Timepoint: Shannon diversity") +
  scale_fill_manual(values = c("gray","#66c2a5","#8da0cb","#fc8d62")) 

leg2 <- get_legend(statplot.shan.time)
leg2<-as_ggplot(leg2)

statplot.shan.time<-ggboxplot(statframe,x = "Timepoint",y = "score.shannon",  fill = "Feed_group") +
  ggtitle(label = "A. Timepoint: Shannon diversity") +
  scale_fill_manual(values = c("gray","#66c2a5","#8da0cb","#fc8d62")) +
  theme(legend.position="none")

statplot.chao.time<-ggboxplot(statframe,x = "Timepoint",y = "score.chao1",  fill = "Feed_group") +
  ggtitle(label = "B. Timepoint: Chao1 diversity") +
  scale_fill_manual(values = c("gray","#66c2a5","#8da0cb","#fc8d62")) +
  theme(legend.position="none")

statplot.simp.time<-ggboxplot(statframe,x = "Timepoint",y = "score.simpson",  fill = "Feed_group") +
  ggtitle(label = "C. Timepoint: Gini-Simpson diversity") +
  scale_fill_manual(values = c("gray","#66c2a5","#8da0cb","#fc8d62")) +
  theme(legend.position="none")

statplot.obs.time<-ggboxplot(statframe,x = "Timepoint",y = "score.observed",  fill = "Feed_group") +
  ggtitle(label = "D. Timepoint: Observed taxa") +
  scale_fill_manual(values = c("gray","#66c2a5","#8da0cb","#fc8d62")) +
  theme(legend.position="none")

alpha_stats_timepoint<- statplot.shan.time+
  statplot.chao.time +
  statplot.simp.time +
  statplot.obs.time +
  leg2 +
  plot_layout(ncol = 1)
alpha_stats_timepoint


# Compostional plotting ---------------------------------------------------

#compositional realtive abundance plots
#16s is not accurate enough to predict species levels so do not run at species
physeq2<-physeq1 %>% 
  subset_samples(exp_group !="null") %>%
  subset_samples(sample_type !="Null_control") %>%
  subset_samples(sample_type !="Cecum")
view(sample_data(physeq2))

# ~~~ custom colour palette for these plots ~~~
# consistent across all 3
print(unique(comp.plot2$data$Tax))
comp_palette<-c(
  "Other" = "#5a5156",
  "Lactobacillus" = "#f9212c",
  "Streptococcus" = "#ff00fe",
  "Lactobacillaceae.?" = "#18fd33",
  "Lactobacillales.?.?" = "#1cffcf",
  "Ligilactobacillus" = "#2f84ff",
  "Limosilactobacillus" = "#f3af2e",
  "Corynebacterium" = "#b00067",
  "Staphylococcus" = "#90ae1c",
  "Enterobacteriaceae_A.?" = "#f9a19f",
  "Aerococcus" = "#aa0dfe",
  "Bifidobacterium_388775" = "#c7441a",
  "Escherichia_710834" = "#2dd9ff",
  "Faecalibacterium" = "#dda0fd",
  "Romboutsia_B" = "#31599e")
  
# ~~~ CONTROL FEED GROUP ~~~
physeq2.control<-physeq2 %>% 
  subset_samples(exp_group !="BSFL") %>%
  subset_samples(exp_group !="Lactose")
print(sample_data(physeq2.control))

# below keeps taxa that make up 1% in at least 10% of samples
physeq2.control<- transform_sample_counts(physeq2.control,function(x) x / sum(x))
physeq2.control.G <- aggregate_rare(
  physeq2.control,
  level = "Genus",
  detection = 0.01,
  prevalence = 10/40
)
nrow(tax_table(physeq2.control.G))

comp.plot1<-plot_composition(physeq2.control.G,
                             average_by = "timepoint",
                             #group_by = "timepoint",
                             otu.sort = "abundance") + 
  scale_fill_manual(values = comp_palette, drop = FALSE) +
  ylab("% relative abundance") + 
  xlab("Timepoint") + 
  ggtitle(label = "Control feed group", subtitle = "Genus (taxa >1% RA, >25% Prev)")
comp.plot1

# ~~~ BSFL FEED GROUP ~~~
physeq2.bsfl<-physeq2 %>%
  subset_samples(exp_group !="Control") %>%
  subset_samples(exp_group !="Lactose")
print(sample_data(physeq2.bsfl))

# below keeps taxa that make up 1% in at least 10% of samples
physeq2.bsfl<- transform_sample_counts(physeq2.bsfl,function(x) x / sum(x))
physeq2.bsfl.G <- aggregate_rare(
  physeq2.bsfl,
  level = "Genus",
  detection = 0.01,
  prevalence = 10/40
)
nrow(tax_table(physeq2.bsfl.G))

comp.plot2<-plot_composition(physeq2.bsfl.G,
                             average_by = "timepoint",
                             #group_by = "timepoint",
                             otu.sort = "abundance") + 
  scale_fill_manual(values = comp_palette, drop = FALSE) +
  ylab("% relative abundance") + 
  xlab("Timepoint") + 
  ggtitle(label = "BSFL feed group", subtitle = "Genus (taxa >1% RA, >25% Prev)")
comp.plot2

# ~~~ LACTOSE FEED GROUP ~~~
physeq2.lactose<-physeq2 %>% 
  subset_samples(exp_group !="Control") %>%
  subset_samples(exp_group !="BSFL")
print(sample_data(physeq2.lactose))

# below keeps taxa that make up 1% in at least 10% of samples
physeq2.lactose<- transform_sample_counts(physeq2.lactose,function(x) x / sum(x))
physeq2.lactose.G <- aggregate_rare(
  physeq2.lactose,
  level = "Genus",
  detection = 0.01,
  prevalence = 10/39
)
nrow(tax_table(physeq2.lactose.G))

comp.plot3<-plot_composition(physeq2.lactose.G,
                             average_by = "timepoint",
                             #group_by = "timepoint",
                             otu.sort = "abundance") + 
  scale_fill_manual(values = comp_palette, drop = FALSE) +
  ylab("% relative abundance") + 
  xlab("Timepoint") + 
  ggtitle(label = "Lactose feed group", subtitle = "Genus (taxa >1% RA, >25% Prev)")
comp.plot3

compositional_plots<-(comp.plot1/comp.plot2/comp.plot3)
compositional_plots

# supplementary composition plots -----------------------------------------
supp.comp.plot1<-plot_composition(physeq2.control.G,
                             group_by = "timepoint",
                             otu.sort = "abundance") + 
  scale_fill_manual(values = comp_palette, drop = FALSE) +
  ylab("% relative abundance") + 
  xlab("Timepoint") + 
  ggtitle(label = "Control feed group", subtitle = "Genus (taxa >1% RA, >10% Prev)")
supp.comp.plot1

supp.comp.plot2<-plot_composition(physeq2.bsfl.G,
                             group_by = "timepoint",
                             otu.sort = "abundance") + 
  scale_fill_manual(values = comp_palette, drop = FALSE) +
  ylab("% relative abundance") + 
  xlab("Timepoint") + 
  ggtitle(label = "BSFL feed group", subtitle = "Genus (taxa >1% RA, >10% Prev)")
supp.comp.plot2

supp.comp.plot3<-plot_composition(physeq2.lactose.G,
                             group_by = "timepoint",
                             otu.sort = "abundance") + 
  scale_fill_manual(values = comp_palette, drop = FALSE) +
  ylab("% relative abundance") + 
  xlab("Timepoint") + 
  ggtitle(label = "Lactose feed group", subtitle = "Genus (taxa >1% RA, >10% Prev)")
supp.comp.plot3

supplementary_compositional_plots<-(supp.comp.plot1/supp.comp.plot2/supp.comp.plot3)
supplementary_compositional_plots

# cecum composition plotting ----------------------------------------------

physeq2.cecum<-physeq1 %>% 
  subset_samples(Feed_group !="null") %>%
  subset_samples(sample_type !="Null_control") %>%
  subset_samples(sample_type !="Faecal")
print(sample_data(physeq2.cecum))

physeq2.cecum<- transform_sample_counts(physeq2.cecum,function(x) x / sum(x))
physeq2.cecum.G <- aggregate_rare(
  physeq2.cecum,
  level = "Genus",
  detection = 1/100,
  prevalence = 3.75/15
)
taxa.number.g<-nrow(tax_table(physeq2.cecum.G))
taxa.number.g

supp.comp.plot4<-plot_composition(physeq2.cecum.G,
                                group_by = "exp_group",
                                #group_by = "timepoint",
                                otu.sort = "abundance") + 
  scale_fill_manual(values=as.vector(polychrome(taxa.number.g))) +
  ylab("% relative abundance") + 
  xlab("Timepoint") + 
  ggtitle(label = "Cecum samples", subtitle = "Genus (taxa >1% RA, >25% Prev)")
supp.comp.plot4

# AR_Milk comp plots ------------------------------------------------------
# remove frass group
AR_data.meta$milk_type
AR_physeq1_g<-AR_physeq1 %>% subset_samples(milk_type !="Milk_frass")
sample_data(AR_physeq1_g)
AR_physeq1_g<- transform_sample_counts(AR_physeq1_g,function(x) x / sum(x))
AR_physeq1_g <- aggregate_rare(
  AR_physeq1_g,
  level = "Genus",
  detection = 0.01,
  prevalence = 10/40
)
nrow(tax_table(AR_physeq1_g))
taxa.number.AR<-nrow(tax_table(AR_physeq1_g))
taxa.number.AR
AR_comp.plot1<-plot_composition(AR_physeq1_g,
                             average_by = "milk_type",
                             #group_by = "timepoint",
                             otu.sort = "abundance") + 
  scale_fill_manual(values=as.vector(polychrome(taxa.number.AR))) +
  #scale_fill_manual(values = comp_palette, drop = FALSE) +
  ylab("% relative abundance") + 
  xlab("Timepoint") + 
  ggtitle(label = "BSFL milk groups", subtitle = "Genus (taxa >1% RA, >25% Prev)")
AR_comp.plot1
# same plot but individual samples
AR_comp.plot2<-plot_composition(AR_physeq1_g,
                                group_by = "milk_type",
                                #group_by = "timepoint",
                                otu.sort = "abundance") + 
  scale_fill_manual(values=as.vector(polychrome(taxa.number.AR))) +
  #scale_fill_manual(values = comp_palette, drop = FALSE) +
  ylab("% relative abundance") + 
  xlab("Timepoint") + 
  ggtitle(label = "BSFL milk groups (samples)", subtitle = "Genus (taxa >1% RA, >25% Prev)")
AR_comp.plot2

#  Microbiome Principle component analysis PCA ---------------------------------
# ~~~ microbiome PCA plot with loading scores ~~~
# unconstrained ordination
physeq2.ord<-physeq1 %>% 
  subset_samples(exp_group !="null") %>%
  subset_samples(sample_type !="Null_control")%>%
  subset_samples(sample_type !="Cecum")
view(sample_data(physeq2.ord))

physeq2.ord.H<-microbiome::transform(physeq2.ord,transform = "hellinger",target = "OTU")
PCA1<- physeq2.ord.H %>% 
  tax_transform("identity", rank = "Genus") %>%
  ord_calc(method= "PCA") %>%
  ord_plot(fill = "timepoint",
           shape = "exp_group",
           color = "black",
           plot_taxa = 1:5,
           size = 5)+
  scale_shape_manual(values=c(23,24,22,21)) +
  guides(fill = guide_legend(override.aes = list(
        shape  = 21,
        colour = "black",
        size   = 5,
        stroke = 1.2))) +
  ggtitle(label = "A: PCA: Feed Group", subtitle = "Hellinger-transformed")
PCA1

perm.exp.2.<-physeq2.ord.H %>%  
  tax_transform("identity", rank = "Genus") %>% 
  dist_calc("euclidean") %>% 
  dist_permanova(seed = 1, variables = c("exp_group"), n_processes = 1, n_perms = 999 )
perm.exp.2..values<-perm_get(perm.exp.2.)
perm.exp.2..pvalue<- perm.exp.2..values$`Pr(>F)`
exp.name.string1<-"P-value exp_group:"
exp.name.string2<-perm.exp.2..pvalue[1]

perm.exp.3.<-physeq2.ord.H %>%  
  tax_transform("identity", rank = "Genus") %>% 
  dist_calc("euclidean") %>% 
  dist_permanova(seed = 1, variables = c("timepoint"), n_processes = 1, n_perms = 999 )
perm.exp.3..values<-perm_get(perm.exp.3.)
perm.exp.3..pvalue<- perm.exp.3..values$`Pr(>F)`
time.name.string1<-"P-value timepoint:"
time.name.string2<-perm.exp.3..pvalue[1]
PCA1_name_string<-paste(time.name.string1,time.name.string2,exp.name.string1,exp.name.string2)

PCA1<-PCA1 +ggtitle(label = "A: PCA-Hellinger transformed: Feed group", subtitle = PCA1_name_string)
PCA1

# Principle coordinate analysis PCoA  --------------------------------------
# ~~~ BRAY CURTIS  DISTANCE ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
PCoA1<- physeq2.ord %>% 
  tax_transform("identity", rank = "Genus") %>%
  dist_calc("bray") %>%
  ord_calc(method= "PCoA") %>%
  ord_plot(fill = "timepoint",
           shape = "exp_group",
           color = "black",
           size = 5)+
  scale_shape_manual(values=c(23,24,22,21)) +
  guides(fill = guide_legend(override.aes = list(
    shape  = 21,
    colour = "black",
    size   = 5,
    stroke = 1.2)))
PCoA1
perm.time<-physeq2.ord %>%  
  tax_transform("identity", rank = "Genus") %>% 
  dist_calc("bray") %>% 
  dist_permanova(seed = 1, variables = c("timepoint"), n_processes = 1, n_perms = 999 )
perm.time.values<-perm_get(perm.time)
perm.time.pvalue<- perm.time.values$`Pr(>F)`
time.name.string1<-"PERMANOVA P-value timepoint:"
time.name.string2<-perm.time.pvalue[1]

perm.exp<-physeq2.ord %>%  
  tax_transform("identity", rank = "Genus") %>% 
  dist_calc("bray") %>% 
  dist_permanova(seed = 1, variables = c("exp_group"), n_processes = 1, n_perms = 999 )
perm.exp.values<-perm_get(perm.exp)
perm.exp.pvalue<- perm.exp.values$`Pr(>F)`
exp.name.string1<-"P-value exp_group:"
exp.name.string2<-perm.exp.pvalue[1]
PCoA1_name_string<-paste(time.name.string1,time.name.string2,exp.name.string1,exp.name.string2)

PCoA1<-PCoA1 +ggtitle(label = "PCoA-Bray Curtis: Feed group", subtitle = PCoA1_name_string)
PCoA1
# ~~~ JACCARD DISTANCE ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
PCoA2<- physeq2.ord %>% 
  tax_transform("identity", rank = "Genus") %>%
  dist_calc("jaccard") %>%
  ord_calc(method= "PCoA") %>%
  ord_plot(fill = "timepoint",
           shape = "exp_group",
           color = "black",
           size = 5)+
  scale_shape_manual(values=c(23,24,22,21)) +
  guides(fill = guide_legend(override.aes = list(
    shape  = 21,
    colour = "black",
    size   = 5,
    stroke = 1.2)))
PCoA2
perm.time2<-physeq2.ord %>%  
  tax_transform("identity", rank = "Genus") %>% 
  dist_calc("jaccard") %>% 
  dist_permanova(seed = 1, variables = c("timepoint"), n_processes = 1, n_perms = 999 )
perm.time2.values<-perm_get(perm.time2)
perm.time2.pvalue<- perm.time2.values$`Pr(>F)`
time2.name.string1<-"PERMANOVA P-value timepoint:"
time2.name.string2<-perm.time2.pvalue[1]

perm.exp2<-physeq2.ord %>%  
  tax_transform("identity", rank = "Genus") %>% 
  dist_calc("jaccard") %>% 
  dist_permanova(seed = 1, variables = c("exp_group"), n_processes = 1, n_perms = 999 )
perm.exp2.values<-perm_get(perm.exp2)
perm.exp2.pvalue<- perm.exp2.values$`Pr(>F)`
exp2.name.string1<-"P-value exp_group:"
exp2.name.string2<-perm.exp2.pvalue[1]
PCoA2_name_string<-paste(time2.name.string1,time2.name.string2,exp.name.string1,exp.name.string2)

PCoA2<-PCoA2 +ggtitle(label = "PCoA-Jaccard Distance: Feed group", subtitle = PCoA2_name_string)
PCoA2

# ordination plot combined ------------------------------------------------
PCoA1<-PCoA1+theme(
  legend.direction = "horizontal",
  legend.background = element_rect(fill = "lightgray"),
  legend.key.height = unit(2,"cm"),
  legend.key.width = unit(0.5,"cm"),
  legend.text = element_text(size = 8),
  legend.title = element_text(size = 8)
  )

leg4<-get_legend(PCoA1)
leg4<-as_ggplot(leg4)
leg4
PCoA1<-PCoA1+theme(legend.position = "none")
PCoA2<-PCoA2+theme(legend.position = "none")
PCA1<-PCA1+theme(legend.position = "none")

ordination_plots<-PCA1+
  PCoA1+
  PCoA2+
  leg4+
  plot_layout(nrow = 2, ncol = 2)
ordination_plots

# adonis scores -----------------------------------------------------------
# ~~~~~~ Bray Curtis
dist.b.data<-otu_table(physeq2.ord)
dist.b.timepoint <- phyloseq::distance(physeq2.ord, method = "bray")
class(dist.b.timepoint)
meta.dist.b<-data.frame(sample_data(physeq2.ord))
class(meta.dist.b)
# ~~~ Timepoint
adonis.b.timepoint <- pairwise.adonis(dist.b.timepoint, meta.dist.b$timepoint, perm = 999)
write.csv(adonis.b.timepoint, file = "adonis.scores.bray.timepoint.csv")
# ~~~ exp_group
adonis.b.exp_group <- pairwise.adonis(dist.b.timepoint, meta.dist.b$exp_group, perm = 999)
write.csv(adonis.b.exp_group, file = "adonis.scores.bray.exp_group.csv")

# ~~~~~~ Jaccard distance
dist.j.data<-otu_table(physeq2.ord)
dist.j.timepoint <- phyloseq::distance(physeq2.ord, method = "jaccard")
class(dist.j.timepoint)
meta.dist.b<-data.frame(sample_data(physeq2.ord))
class(meta.dist.b)
# ~~~ Timepoint
adonis.j.timepoint <- pairwise.adonis(dist.j.timepoint, meta.dist.b$timepoint, perm = 999)
write.csv(adonis.j.timepoint, file = "adonis.scores.jaccard.timepoint.csv")
# ~~~ exp_group
adonis.j.exp_group <- pairwise.adonis(dist.j.timepoint, meta.dist.b$exp_group, perm = 999)
write.csv(adonis.j.exp_group, file = "adonis.scores.jaccard.exp_group.csv")

# ~~~~~~ PCA
dist.p.data<-otu_table(physeq2.ord.H)
dist.p.timepoint <- phyloseq::distance(physeq2.ord.H, method = "euclidean")
class(dist.p.timepoint)
meta.dist.p<-data.frame(sample_data(physeq2.ord.H))
class(meta.dist.p)
# ~~~ Timepoint
adonis.p.timepoint <- pairwise.adonis(dist.p.timepoint, meta.dist.p$timepoint, perm = 999)
write.csv(adonis.p.timepoint, file = "adonis.scores.pca.timepoint.csv")
# ~~~ exp_group
adonis.p.exp_group <- pairwise.adonis(dist.p.timepoint, meta.dist.p$exp_group, perm = 999)
write.csv(adonis.p.exp_group, file = "adonis.scores.pca.exp_group.csv")

# maaslin3 faecal samples -------------------------------------------------

# remove pre-feed samples as they are aliased with timepoint
# also remove cecum as those samples were so different
physeq3<-physeq1 %>% 
  subset_samples(exp_group != "pre_feed") %>% 
  subset_samples(Feed_group !="null") %>%
  subset_samples(sample_type !="Null_control") %>%
  subset_samples(sample_type !="Cecum")

# aggregate to genus
physeq3.G<-aggregate_taxa(physeq3,level = "Genus")
physeq3.G<-t(physeq3.G)
otu_table(physeq3.G)[1:5,1:5]

maaslin.otu_table.G <- otu_table(physeq3.G)
maaslin.otu_table.G[1:5,1:5]                         
class(maaslin.otu_table.G)
maaslin.otu_table.G  <-  as.data.frame(maaslin.otu_table.G)
class(maaslin.otu_table.G)
maaslin.otu_table.G[1:5, 1:5]
#change names to Genus names of the ASVs
taxonomy.maaslin.G<-as.data.frame(tax_table(physeq3.G))
head(taxonomy.maaslin.G)
maaslin.Genus.names<-as.data.frame(taxonomy.maaslin.G[,7])
print(maaslin.Genus.names)
maaslin.otu_table.G.rename <-maaslin.otu_table.G
ncol(maaslin.otu_table.G.rename)
nrow(maaslin.Genus.names)
colnames(maaslin.otu_table.G.rename)<-maaslin.Genus.names[,1]
maaslin.otu_table.G.rename[1:5,1:5] 
ncol(maaslin.otu_table.G)
#this will be the input file for maaslin3
#Create metadata data.frame from transposed non-rarefied phyloseq object
maaslin.meta_data.G <- sample_data(physeq3.G)
maaslin.meta_data.G
maaslin.meta_data.G <- data.frame(maaslin.meta_data.G)
class(maaslin.meta_data.G)
(maaslin.meta_data.G)

# run maaslin3
maaslin.meta_data.G$timepoint <- as.factor(maaslin.meta_data.G$timepoint)

mas3.output <- maaslin3::maaslin3(input_data = maaslin.otu_table.G.rename,
                                      input_metadata = maaslin.meta_data.G,
                                      output = 'mas3.output.310326',
                                      formula = "~ exp_group + timepoint",
                                      reference = c("exp_group,Control"), 
                                      coef_plot_vars = c("exp_group Lactose"),
                                      plot_summary_plot = TRUE,
                                      plot_associations = TRUE,
                                      normalization = "TSS",
                                      correction = "BH",
                                      max_significance = 0.05,
                                      max_pngs = 1000,
                                      #summary_plot_first_n = 20,
                                      summary_plot_balanced = FALSE
)

# import the significant_results table

# i think i need to show the control taxa as well, as a lot of these sig taxa are just vs BSFL no vs control
head(significant_results_310326)

lactose_sig_results2<-subset(significant_results_310326, name == "exp_groupLactose")
lactose_sig_results3<-subset(significant_results_310326, name == "exp_groupControl")
comb_sig_results<-
print(lactose_sig_results)
maas3.sig.list.lactose<-unique(lactose_sig_results2$feature)
maas3.sig.list.control<-unique(lactose_sig_results3$feature) #<- i hadnt removed the cecal samples use this one
maas3.sig.list<-c(maas3.sig.list.lactose,maas3.sig.list.control)
maas3.sig.list<-unique(maas3.sig.list.lactose)
maas3.sig.list
write.csv(x = maas3.sig.list, "maas3.sig.list.csv")

# THERE ARE 13 SIGNIFICANTLY ASSOCIATED TAXA WITH LACTOSE SUPPLEMENTATION fecal samples

# plot summary 2
sig_plot_data2<-maaslin3::maaslin_plot_results_from_output(
  output = "mas3.output.310326",
  metadata = maslin.meta_data.s,
  normalization = "TSS",
  transform = "LOG",
  coef_plot_vars = c("exp_group Lactose"),
  heatmap_vars   = c("exp_group Lactose, exp_group Control"),
  plot_summary_plot = TRUE,
  plot_associations = FALSE,
  summary_plot_first_n = 36, 
  balanced = FALSE
)

maas3.plot3<-sig_plot_data2$summary_plot$final +ggtitle(label = "A: Maaslin3 Faecal samples", subtitle = "exp_group + timepoint")
maas3.plot3
#as.list(levels(sig_plot_data2$summary_plot$coefficient$data$feature))
#maas3.sig.list<-as.list(levels(sig_plot_data2$summary_plot$coefficient$data$feature))
#write.csv(x = maas3.sig.list, "maas3.sig.list.csv")

# maaslin3 faecal vs pre_feed samples -------------------------------------

# remove pre-feed samples as they are aliased with timepoint
# also remove cecum as those samples were so different
physeq4<-physeq1 %>% 
  subset_samples(Feed_group !="null") %>%
  subset_samples(sample_type !="Null_control") #%>%
#subset_samples(sample_type !="Cecum")

# aggregate to genus
physeq4.PF<-aggregate_taxa(physeq4,level = "Genus")
physeq4.PF<-t(physeq4.PF)
otu_table(physeq4.PF)[1:5,1:5]

maaslin.otu_table.PF <- otu_table(physeq4.PF)
maaslin.otu_table.PF[1:5,1:5]                         
class(maaslin.otu_table.PF)
maaslin.otu_table.PF  <-  as.data.frame(maaslin.otu_table.PF)
class(maaslin.otu_table.PF)
maaslin.otu_table.PF[1:5, 1:5]
#change names to Genus names of the ASVs
taxonomy.maaslin.PF<-as.data.frame(tax_table(physeq4.PF))
head(taxonomy.maaslin.PF)
maaslin.PFenus.names<-as.data.frame(taxonomy.maaslin.PF[,7])
print(maaslin.PFenus.names)
maaslin.otu_table.PF.rename <-maaslin.otu_table.PF
ncol(maaslin.otu_table.PF.rename)
nrow(maaslin.PFenus.names)
colnames(maaslin.otu_table.PF.rename)<-maaslin.PFenus.names[,1]
maaslin.otu_table.PF.rename[1:5,1:5]  #this will be the input file for maaslin3
#Create metadata data.frame from transposed non-rarefied phyloseq object
maaslin.meta_data.PF <- sample_data(physeq4.PF)
maaslin.meta_data.PF
maaslin.meta_data.PF <- data.frame(maaslin.meta_data.PF)
class(maaslin.meta_data.PF)
(maaslin.meta_data.PF)

# run maaslin3
maaslin.meta_data.PF$timepoint <- as.factor(maaslin.meta_data.PF$timepoint)

mas3.output.prefeed <- maaslin3::maaslin3(input_data = maaslin.otu_table.PF.rename,
                                  input_metadata = maaslin.meta_data.PF,
                                  output = 'mas3.output.prefeed',
                                  formula = "~ exp_group + timepoint",
                                  reference = c("exp_group,pre-feed"), 
                                  #coef_plot_vars = c("exp_group BSFL","exp_group Lactose"),
                                  plot_summary_plot = TRUE,
                                  plot_associations = TRUE,
                                  normalization = "TSS",
                                  correction = "BH",
                                  max_significance = 0.05,
                                  max_pngs = 1000,
                                  summary_plot_first_n = 20,
                                  summary_plot_balanced = FALSE
)

# replotting maaslin summary plot
sig_plot_data.prefeed<-maaslin3::maaslin_plot_results_from_output(
  output = "mas3.output.prefeed",
  metadata = maslin.meta_data.s,
  normalization = "TSS",
  transform = "LOG",
  coef_plot_vars = c("exp_group Control,exp_group Lactose"),
  heatmap_vars   = c("exp_group Control,exp_group Lactose"),
  plot_summary_plot = TRUE,
  plot_associations = FALSE,
  summary_plot_first_n = 35, 
  balanced = FALSE
)

sig_plot_data
maas3.plot3<-sig_plot_data.prefeed$summary_plot$final +ggtitle(label = "Maaslin3", subtitle = "exp_group + timepoint")
maas3.plot3


# maaslin3 caecal samples -------------------------------------------------
# remove all non-caecal samples
physeq_c3<-physeq1 %>% 
  subset_samples(exp_group != "pre_feed") %>% 
  subset_samples(Feed_group !="null") %>%
  subset_samples(sample_type !="Null_control") %>%
  subset_samples(sample_type !="Faecal")
sample_data(physeq_c3)
# aggregate to genus
physeq_c3.G<-aggregate_taxa(physeq_c3,level = "Genus")
physeq_c3.G<-t(physeq_c3.G)
otu_table(physeq_c3.G)[1:5,1:5]

maaslin.otu_table.G <- otu_table(physeq_c3.G)
maaslin.otu_table.G[1:5,1:5]                         
class(maaslin.otu_table.G)
maaslin.otu_table.G  <-  as.data.frame(maaslin.otu_table.G)
class(maaslin.otu_table.G)
maaslin.otu_table.G[1:5, 1:5]
#change names to Genus names of the ASVs
taxonomy.maaslin.G<-as.data.frame(tax_table(physeq_c3.G))
head(taxonomy.maaslin.G)
maaslin.Genus.names<-as.data.frame(taxonomy.maaslin.G[,7])
print(maaslin.Genus.names)
maaslin.otu_table.G.rename <-maaslin.otu_table.G
ncol(maaslin.otu_table.G.rename)
nrow(maaslin.Genus.names)
colnames(maaslin.otu_table.G.rename)<-maaslin.Genus.names[,1]
maaslin.otu_table.G.rename[1:5,1:5] 
ncol(maaslin.otu_table.G)
#this will be the input file for maaslin3
#Create metadata data.frame from transposed non-rarefied phyloseq object
maaslin.meta_data.G <- sample_data(physeq_c3.G)
maaslin.meta_data.G
maaslin.meta_data.G <- data.frame(maaslin.meta_data.G)
class(maaslin.meta_data.G)
(maaslin.meta_data.G)

# run maaslin3
maaslin.meta_data.G$timepoint <- as.factor(maaslin.meta_data.G$timepoint)

mas3.output <- maaslin3::maaslin3(input_data = maaslin.otu_table.G.rename,
                                  input_metadata = maaslin.meta_data.G,
                                  output = 'mas3.output.C.270326',
                                  #formula = "~ exp_group",
                                  fixed_effects = c("exp_group"),
                                  reference = c("exp_group,Control"), 
                                  coef_plot_vars = c("exp_group Lactose"),
                                  plot_summary_plot = TRUE,
                                  plot_associations = TRUE,
                                  normalization = "TSS",
                                  correction = "BH",
                                  max_significance = 0.05,
                                  max_pngs = 1000,
                                  #summary_plot_first_n = 20,
                                  summary_plot_balanced = FALSE
)


# no need to import sig table as there are only 2 taxa associateed
maas3.sig.list.cecum<-c("Peptococcus","Bacteroidia......")
maas3.sig.list.cecum
# plot summary 2
sig_plot_data3<-maaslin3::maaslin_plot_results_from_output(
  output = "mas3.output.C.270326",
  metadata = maslin.meta_data.s,
  normalization = "TSS",
  transform = "LOG",
  coef_plot_vars = c("exp_group BSFL"),
  heatmap_vars   = c("exp_group BSFL"),
  plot_summary_plot = TRUE,
  plot_associations = FALSE,
  summary_plot_first_n = 2, 
  balanced = FALSE
)

maas3.plot3.C<-sig_plot_data3$summary_plot$final +ggtitle(label = "B: Maaslin3 Caecal samples", subtitle = "exp_group + timepoint")
maas3.plot3.C


# maaslin3 with BSFL removed ----------------------------------------------
# remove pre-feed samples as they are aliased with timepoint
# also remove BSFL as they had no sig taxa in main plot so control vs lactose compariosn clearer
physeq3.nb<-physeq1 %>% 
  subset_samples(exp_group != "pre_feed") %>% 
  subset_samples(Feed_group !="null") %>%
  subset_samples(sample_type !="Null_control") %>%
  subset_samples(sample_type !="Cecum") %>%
  subset_samples(Feed_group != "BSFL")%>%
  subset_samples(exp_group != "BSFL")
print(sample_data(physeq3.nb))

# aggregate to genus
physeq3.nb.G<-aggregate_taxa(physeq3.nb,level = "Genus")
physeq3.nb.G<-t(physeq3.nb.G)
otu_table(physeq3.nb.G)[1:5,1:5]

maaslin.otu_table.G <- otu_table(physeq3.nb.G)
maaslin.otu_table.G[1:5,1:5]                         
class(maaslin.otu_table.G)
maaslin.otu_table.G  <-  as.data.frame(maaslin.otu_table.G)
class(maaslin.otu_table.G)
maaslin.otu_table.G[1:5, 1:5]
#change names to Genus names of the ASVs
taxonomy.maaslin.G<-as.data.frame(tax_table(physeq3.nb.G))
head(taxonomy.maaslin.G)
maaslin.Genus.names<-as.data.frame(taxonomy.maaslin.G[,7])
print(maaslin.Genus.names)
maaslin.otu_table.G.rename <-maaslin.otu_table.G
ncol(maaslin.otu_table.G.rename)
nrow(maaslin.Genus.names)
colnames(maaslin.otu_table.G.rename)<-maaslin.Genus.names[,1]
maaslin.otu_table.G.rename[1:5,1:5] 
ncol(maaslin.otu_table.G)
#this will be the input file for maaslin3
#Create metadata data.frame from transposed non-rarefied phyloseq object
maaslin.meta_data.G <- sample_data(physeq3.nb.G)
maaslin.meta_data.G
maaslin.meta_data.G <- data.frame(maaslin.meta_data.G)
class(maaslin.meta_data.G)
(maaslin.meta_data.G)

# run maaslin3
maaslin.meta_data.G$timepoint <- as.factor(maaslin.meta_data.G$timepoint)

mas3.output.nb <- maaslin3::maaslin3(input_data = maaslin.otu_table.G.rename,
                                  input_metadata = maaslin.meta_data.G,
                                  output = 'mas3.output.NB.310326',
                                  formula = "~ exp_group + timepoint",
                                  reference = c("exp_group,Control"), 
                                  coef_plot_vars = c("exp_group Lactose"),
                                  plot_summary_plot = TRUE,
                                  plot_associations = TRUE,
                                  normalization = "TSS",
                                  correction = "BH",
                                  max_significance = 0.05,
                                  max_pngs = 1000,
                                  #summary_plot_first_n = 20,
                                  summary_plot_balanced = FALSE
)

# import the significant_results table

# i think i need to show the control taxa as well, as a lot of these sig taxa are just vs BSFL no vs control
head(significant_results_NB_270326)

lactose_sig_results_NB<-subset(significant_results_310326_NB, name == "exp_groupLactose")

print(lactose_sig_results_NB)
maas3.sig.list.NB<-unique(lactose_sig_results_NB$feature)
maas3.sig.list.NB
write.csv(x = maas3.sig.list, "maas3.sig.list.csv")

# THERE ARE 25 SIGNIFICANTLY ASSOCIATED TAXA WITH LACTOSE SUPPLEMENTATION -BSFL fecal samples

# plot summary 2
sig_plot_data3<-maaslin3::maaslin_plot_results_from_output(
  output = "mas3.output.NB.310326",
  metadata = maslin.meta_data.s,
  normalization = "TSS",
  transform = "LOG",
  coef_plot_vars = c("exp_group Lactose"),
  heatmap_vars   = c("exp_group Lactose"),
  plot_summary_plot = TRUE,
  plot_associations = FALSE,
  summary_plot_first_n = 25, 
  balanced = FALSE
)

maas3.plot3.NB<-sig_plot_data3$summary_plot$final +ggtitle(label = "Maaslin3 Faecal samples (-BSFL)", subtitle = "exp_group + timepoint")
maas3.plot3.NB

comb_plot<-(maas3.plot3.NB|maas3.plot3.C)
comb_plot<-(maas3.plot3|maas3.plot3.C)
comb_plot
# metabolomics data prep --------------------------------------------------
rm(raw_metabolite_concs)
rm(raw_metabolite_concs2)
rm(raw_metabolite_concs3)

raw_metabolite_concs.data<-raw_metabolite_concs2
rownames(raw_metabolite_concs.data)<-gsub("-","_",rownames(raw_metabolite_concs.data))
#raw_metabolite_concs.data <- raw_metabolite_concs.data %>% replace(is.na(.), 0)
raw_metabolite_concs.data[1:5,1:5]

# Make sure the concentration table is numeric
rownames(raw_metabolite_concs.data)<-raw_metabolite_concs.data[,1]
raw_metabolite_concs.data<-raw_metabolite_concs.data[,-1]
raw_metabolite_concs.data[1:5,1:5]
raw_metabolite_concs.data[] <- lapply(raw_metabolite_concs.data, function(z) as.numeric(as.character(z)))

# Normalise metabolite concentrations by DSS concentration
dss_name <- "DSS-d6 (Chemical Shape Indicator)"
# Pull DSS values (one per sample column)
dss <- as.numeric(raw_metabolite_concs.data[dss_name, ])

# Select all rows except DSS
non_dss <- raw_metabolite_concs.data[rownames(raw_metabolite_concs.data) != dss_name, , drop = FALSE]

# Divide each sample (row) by its DSS value to normalise
norm_metabolite_concs.data <- sweep(as.matrix(non_dss), 2, dss, "/")
norm_metabolite_concs.data <- as.data.frame(norm_metabolite_concs.data)
raw_metabolite_concs.data[1:5,1:5]
norm_metabolite_concs.data[1:5,1:5]

# Impute the data to replace missing values with half the minimum positive value of that metabolite (standard in metabolomics)
imputed_metabolite_concs.data <- norm_metabolite_concs.data %>%
  mutate(across(everything(), ~ {
    x <- .
    min_pos <- suppressWarnings(min(x[x > 0], na.rm = TRUE))
    ifelse(is.na(x), min_pos/2, x)
  }))

imputed_metabolite_concs.data <- as.data.frame(imputed_metabolite_concs.data)
raw_metabolite_concs.data[1:5,1:5]
norm_metabolite_concs.data[1:5,1:5]
imputed_metabolite_concs.data[1:5,1:5]

# Log transformation - stabilises variance and reduces skew from large peaks
imputed_log_metabolite_concs.data <- log1p(imputed_metabolite_concs.data)   # log(1+x) avoids log(0)
imputed_log_metabolite_concs.data[1:5,1:5]

write.csv(imputed_log_metabolite_concs.data, "pre_autoscaling_metabolite_concs.csv") #<- you NEED this for anything using log fold change

#Autoscaling - Autoscale per metabolite (ROW-wise): mean 0, sd 1 across samples, ensuring all metabolites contribute equally, not just the abundant ones
imputed_log_auto_metabolite_concs.data <- 
  scale(t(imputed_log_metabolite_concs.data), center = TRUE, scale = TRUE)
imputed_log_auto_metabolite_concs.data[1:5,1:5]

#Transpose the file so samples are rows
#concs_norm_log_auto <- t(concs_norm_log_auto)

# Create a Sample_ID column from rownames
#concs_norm_log_auto_df <- as.data.frame(concs_norm_log_auto) %>%
#  rownames_to_column("Sample_ID")

write.csv(imputed_log_auto_metabolite_concs.data, file = "normalised_metabolite_concs.csv")


# metabolomics PCA biplot -------------------------------------------------

# first import metabolomics data
# metaboanalyst found no missing values requiring imputation
# data was normalised by sum (TSS), and auto-scaling (mean centred and divided by standard deviation of each metabolite), then log10'd 
raw_metabolite_metadata[1:3,1:3]
imputed_log_auto_metabolite_concs.data[1:3,1:3]

#remove cecal samples (separate biplot)
raw_metabolite_metadata_F<-subset(raw_metabolite_metadata, timepoint != "T7")
raw_metabolite_metadata_F<-subset(raw_metabolite_metadata, exp_group != "pre_feed")

raw_metabolite_metadata_F

nrow(imputed_log_auto_metabolite_concs.data)
nrow(raw_metabolite_metadata)
setdiff(rownames(raw_metabolite_metadata), rownames(imputed_log_auto_metabolite_concs.data))

#only keep samples in the metadata
imputed_log_auto_metabolite_concs.data_F <- imputed_log_auto_metabolite_concs.data[
  rownames(raw_metabolite_metadata_F),
]
nrow(imputed_log_auto_metabolite_concs.data_F)
nrow(raw_metabolite_metadata_F)


#colnames(raw_metabolite_concs2)<-rownames(raw_metabolite_metadata)
# ~~~ prcomp metabolites ~~~
metabolite.pca_F<-prcomp(imputed_log_auto_metabolite_concs.data_F)
autoplot(metabolite.pca_F)
raw_metabolite_metadata_F$exp_group<-factor(raw_metabolite_metadata_F$exp_group, levels = c("pre_feed","Control","BSFL","Lactose"))
metabolite_biplot_F<-fviz_pca_biplot(metabolite.pca_F,
                              geom.ind = "point",
                              pointsize =4,
                              label = "var",
                              addEllipses = TRUE,
                              ellipse.level=0.65,
                              alpha.var="contrib",
                              col.var = "black",
                              select.var = list(contrib = 5),
                              labelsize=3,
                              ellipse.alpha = 0,
                              ellipse.width = 4,
                              repel = TRUE,
                              mean.point = FALSE,
                              habillage = raw_metabolite_metadata_F$exp_group) +
  scale_color_manual(values=c("#66c2a5","#8da0cb","#fc8d62")) +
  #scale_shape_manual(values=c(18,15,16,19)) +
  ggtitle(label = "A: PCA-Biplot", subtitle = "Faecal metabolite concentrations-Experiment Group, PERMANOVA P-value: 0.005")
metabolite_biplot_F

metabolite_biplot_FT<-fviz_pca_biplot(metabolite.pca_F,
                                   geom.ind = "point",
                                   pointsize =4,
                                   label = "var",
                                   addEllipses = TRUE,
                                   ellipse.level=0.65,
                                   alpha.var="contrib",
                                   col.var = "black",
                                   select.var = list(contrib = 20),
                                   labelsize=3,
                                   ellipse.alpha = 0,
                                   ellipse.width = 4,
                                   repel = TRUE,
                                   mean.point = FALSE,
                                   habillage = raw_metabolite_metadata_F$timepoint)
  #scale_color_manual(values=c("gray","#66c2a5","#8da0cb","#fc8d62")) +
  #scale_shape_manual(values=c(18,15,16,19)) +

# PCA PERMANOVA
# convert original data into distance matrix
dist_mat_PCA <- dist(imputed_log_auto_metabolite_concs.data_F, method = "euclidean")
# run adonis on timepoint
adonis_result_timepoint <- adonis2(
  dist_mat ~ timepoint,
  data = raw_metabolite_metadata_F,
  permutations = 999
)
adonis_result_timepoint
metabolite_biplot_FT<-metabolite_biplot_FT+
  ggtitle(label = "B: PCA-Biplot: Faecal metabolite concentrations-Timepoint",
          subtitle = "PERMANOVA P-value: 0.001")
metabolite_biplot_FT

# run adonis on exp_group
adonis_result_exp <- adonis2(
  dist_mat_PCA ~ exp_group,
  data = raw_metabolite_metadata_F,
  permutations = 999
)
adonis_result_exp
# permanova pr (p-value) score was also 0.001
metabolite_biplot_F<-metabolite_biplot_F+
  ggtitle(label = "A: PCA-Biplot: Faecal metabolite concentrations-exp_group",
          subtitle = "PERMANOVA P-value: 0.001")
metabolite_biplot_F

#faecal_biplot_combined<-metabolite_biplot_F + metabolite_biplot_FT + plot_layout(nrow = 1)
#faecal_biplot_combined

# Metabolite PCA pairwise adonis ------------------------------------------
# pairwise adonis exp_group
pair_adonis_result_exp <- pairwise.adonis(
  x = dist_mat,
  factors = raw_metabolite_metadata_F$exp_group,
  perm = 999
)
pair_adonis_result_exp
write.csv(x = pair_adonis_result_exp,file = "metabolite_adonis_scores_exp.csv")
# pairwise adonis timepoint
pair_adonis_result_timepoint <- pairwise.adonis(
  x = dist_mat,
  factors = raw_metabolite_metadata_F$timepoint,
  perm = 999
)
pair_adonis_result_timepoint
write.csv(x = pair_adonis_result_timepoint,file = "metabolite_adonis_scores_time.csv")


# # ~~~~~ cecum metabolite PCA ~~~~~~ -------------------------------------
raw_metabolite_metadata_C<-subset(raw_metabolite_metadata, timepoint == "T7")
raw_metabolite_metadata_C

nrow(imputed_log_auto_metabolite_concs.data)
nrow(raw_metabolite_metadata)
setdiff(rownames(raw_metabolite_metadata), rownames(imputed_log_auto_metabolite_concs.data))

#only keep samples in the metadata
imputed_log_auto_metabolite_concs.data_C <- imputed_log_auto_metabolite_concs.data[
  rownames(raw_metabolite_metadata_C),
]

#colnames(raw_metabolite_concs2)<-rownames(raw_metabolite_metadata)
# ~~~ prcomp metabolites ~~~
metabolite.pca_C<-prcomp(imputed_log_auto_metabolite_concs.data_C)
autoplot(metabolite.pca_C)
raw_metabolite_metadata_C$exp_group<-factor(raw_metabolite_metadata_C$exp_group, levels = c("pre_Feed","Control","BSFL","Lactose"))
metabolite_biplot_C<-fviz_pca_biplot(metabolite.pca_C,
                                     geom.ind = "point",
                                     pointsize =4,
                                     label = "var",
                                     addEllipses = TRUE,
                                     ellipse.level=0.65,
                                     alpha.var="contrib",
                                     col.var = "black",
                                     select.var = list(contrib = 20),
                                     labelsize=3,
                                     ellipse.alpha = 0,
                                     ellipse.width = 4,
                                     repel = TRUE,
                                     mean.point = FALSE,
                                     habillage = raw_metabolite_metadata_C$exp_group) +
  scale_color_manual(values=c("#66c2a5","#8da0cb","#fc8d62")) +
  #scale_shape_manual(values=c(18,15,16,19)) +
  ggtitle("A: PCA-Biplot: Faecal metabolite concentrations-Experiment Group")
metabolite_biplot_C


# metabolomics PLS-DA -----------------------------------------------------
# metabolite concs
imputed_log_auto_metabolite_concs.data_F[1:5,1:5]
# metabolite metadata
raw_metabolite_metadata_F
plsda_metadata<-raw_metabolite_metadata_F %>% select(exp_group)
plsda_metadata<-factor(plsda_metadata$exp_group)

keep_idx <- plsda_metadata != "pre_feed"

plsda_X_main <- imputed_log_auto_metabolite_concs.data_F[keep_idx, ]
plsda_Y_main <- droplevels(plsda_metadata[keep_idx])

plsda_model <- plsda(plsda_X_main, plsda_Y_main, ncomp = 2)

#plsda_model <- plsda(imputed_log_auto_metabolite_concs.data_F,
#                     plsda_metadata, ncomp = 2)

# check permutations (if results are not random error)
# first check pls-da model performance
set.seed(123)

perf_plsda <- perf(plsda_model,
                   validation = "Mfold",
                   folds = 5,
                   nrepeat = 10,
                   progressBar = TRUE)
perf_plsda$error.rate
# BER (balanced error rate)
#THIS CAME BACK AS 0.5 which means there is basically no pattern here and its random
#      max.dist       centroids.dist   mahalanobis.dist
#comp1 0.5825833      0.5589167        0.5589167
#comp2 0.5093611      0.5250278        0.5023889

# visualise pls-da
scores <- plsda_model$variates$X
# Build plotting dataframe
plsda_plot_df <- data.frame(
  Sample = rownames(scores),
  Comp1 = scores[,1],
  Comp2 = scores[,2],
  Group = plsda_Y_main
)
# Add timepoint (very useful for your dataset)
plsda_plot_df$Timepoint <- sub("_.*", "", plot_df$Sample)
# plot ggplot plsa-da
plsada_plot<-ggplot(plot_df, aes(x = Comp1, y = Comp2, color = Group)) +
  geom_point(size = 3, alpha = 0.8) +
  stat_ellipse(type = "norm", linewidth = 1) +
  #theme_classic(base_size = 14) +
  labs(
    x = "Component 1",
    y = "Component 2",
    color = "Treatment"
  ) +
  scale_color_manual(values=c("#66c2a5","#8da0cb","#fc8d62")) +
  scale_shape_manual(values=c(18,15,16,19)) +
  ggtitle(label = "B: PLS-DA",subtitle = "Faecal metabolite concentrations-Experiment Group, BER = 0.558")+
  theme_minimal()
plsada_plot

# metabolomics volcano plot -----------------------------------------------

# importing data for OMU metabolomics
# import pre dss-normalised but not autoscaled data
metabolite_count <- read_metabo(filepath = "pre_autoscaling_metabolite_concs.csv")
metabolite_count[1:5,1:5]
metabolite_metadata <- read.csv("raw_metabolite_metadata.csv")

metabolite_kegg <- assign_hierarchy(count_data = metabolite_count,
                       keep_unknowns = TRUE,
                       identifier = "KEGG")
head(metabolite_kegg)

# calculating statistical changes 
metabolite_count_nk<-metabolite_count[,-2]
metabolite_count_nk[1:5,1:5]

# remove cecal samples
# only keep samples in the metadata
metabolite_count_nk <- metabolite_count_nk[,colnames(metabolite_count_nk) %in% rownames(raw_metabolite_metadata_F)
]
metabolite_count_nk$Metabolite<-metabolite_count$Metabolite
metabolite_count_nk[1:5,1:5]
ncol(metabolite_count_nk)
ncol(metabolite_count)

raw_metabolite_metadata_F$Sample<-rownames(raw_metabolite_metadata_F)
raw_metabolite_metadata_F

# ~~~~~~~~~ VOLCANO BSFL vs LACTOSE ~~~~~~~~~~~~~~
DF_stats <- omu_summary(count_data = metabolite_count_nk,
                        metadata = raw_metabolite_metadata_F,
                        numerator = "BSFL",              # variable of interest (e.g. lactose)
                        denominator = "Lactose",             # reference of variable (e.g. Control)
                        response_variable = "Metabolite",
                        Factor = "exp_group",
                        log_transform = FALSE,
                        p_adjust = "BH",
                        test_type = "welch")
view(DF_stats)

# Add a column to the data frame to specify if they are UP- or DOWN- regulated (log2fc respectively positive or negative)<br /><br /><br />
DF_stats$diffexpressed <- "NO"
# if log2Foldchange > 0.6 and pvalue < 0.05, set as "UP"
DF_stats$diffexpressed[DF_stats$log2FoldChange > 1 & DF_stats$pval < 0.05] <- "UP"
# if log2Foldchange < -0.6 and pvalue < 0.05, set as "DOWN"
DF_stats$diffexpressed[DF_stats$log2FoldChange < -1 & DF_stats$pval < 0.05] <- "DOWN"
DF_stats$diffexpressed

# add labels to the metabolites that changeed
DF_stats$delabel <- ifelse(DF_stats$diffexpressed %in% c("UP", "DOWN"),
                           DF_stats$Metabolite,
                           NA)
DF_stats$delabel

bsfl_vs_lactose_volcano <- ggplot(data = DF_stats, aes(x = log2FoldChange,
                              y = -log10(pval),
                              col = diffexpressed)) +
    geom_vline(xintercept = c(-1, 1),
               col = "black",
               linetype = "dashed") +
    geom_hline(yintercept = -log10(0.05),
               col = "black",
               linetype = "dashed") +
    geom_point(size = 3) +
    geom_text_repel(aes(label = delabel),
                    max.overlaps = Inf, colour = "black") +
    scale_color_manual(values = c("#8da0cb", "grey", "#fc8d62"),
                       labels = c("Downregulated", "Not significant", "Upregulated")) +
    ggtitle("Log2 Fold Change: BSFL vs Lactose")+
  theme_minimal() +
  theme (axis.line = element_line(color = "black"),
         legend.position = "bottom")

bsfl_vs_lactose_volcano

# ~~~~~~~~~ VOLCANO CONTROL vs BSFL ~~~~~~~~~~~~~~
DF_stats2 <- omu_summary(count_data = metabolite_count_nk,
                        metadata = raw_metabolite_metadata_F,
                        numerator = "BSFL",              # variable of interest (e.g. lactose)
                        denominator = "Control",             # reference of variable (e.g. Control)
                        response_variable = "Metabolite",
                        Factor = "exp_group",
                        log_transform = FALSE,
                        p_adjust = "BH",
                        test_type = "welch")
view(DF_stats2)

# Add a column to the data frame to specify if they are UP- or DOWN- regulated (log2fc respectively positive or negative)<br /><br /><br />
DF_stats2$diffexpressed <- "NO"
# if log2Foldchange > 0.6 and pvalue < 0.05, set as "UP"
DF_stats2$diffexpressed[DF_stats2$log2FoldChange > 1 & DF_stats2$pval < 0.05] <- "UP"
# if log2Foldchange < -0.6 and pvalue < 0.05, set as "DOWN"
DF_stats2$diffexpressed[DF_stats2$log2FoldChange < -1 & DF_stats2$pval < 0.05] <- "DOWN"
unique(DF_stats2$diffexpressed)
DF_stats2$diffexpressed

# add labels to the metabolites that changeed
DF_stats2$delabel <- ifelse(DF_stats2$diffexpressed %in% c("UP", "DOWN"),
                           DF_stats2$Metabolite,
                           NA)
DF_stats2$delabel

bsfl_vs_control_volcano <- ggplot(data = DF_stats2, aes(x = log2FoldChange,
                            y = -log10(pval),
                            col = diffexpressed)) +
  geom_vline(xintercept = c(-1, 1),
             col = "black",
             linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05),
             col = "black",
             linetype = "dashed") +
  geom_point(size = 3) +
  geom_text_repel(aes(label = delabel),
                  max.overlaps = Inf, colour = "black") +
  scale_color_manual(values = c("#8da0cb", "grey", "#fc8d62"),
                     labels = c("Downregulated", "Not significant", "Upregulated")) +
  ggtitle(label = "C: Log2 Fold Change",subtitle ="BSFL vs Control" ) +
  theme_minimal() +
  theme (axis.line = element_line(color = "black"),
         legend.position = "bottom")
bsfl_vs_control_volcano


# ORA BSFL vs control  ----------------------------------------------------

DF_stats2_p<-data.frame(DF_stats2)
class(DF_stats2_p)
sig_metabs <- DF_stats2_p %>%
  filter(pval < 0.05) %>%             #note that this is not p-adjusted values
  select(Metabolite, log2FoldChange)

# using the metabolite_kegg file from earlier that has the KEGG values
metabolite_kegg_p<-data.frame(metabolite_kegg)
class(metabolite_kegg_p)
sig_metabs_kegg <- sig_metabs %>%
  left_join(metabolite_kegg_p %>% select(Metabolite, KEGG), 
            by = "Metabolite")
# remove any metabolites that did not have KEGG values
sig_metabs_kegg<-subset(sig_metabs_kegg, KEGG != "NA")
# also remove ibuprofen because thats weird
sig_metabs_kegg<-subset(sig_metabs_kegg, Metabolite != "Ibuprofen")

# KEGGREST
kegg_ids <- sig_metabs_kegg$KEGG
# Get compound mapping for chicken
pathway2compound <- keggLink("compound", "pathway")

df_map <- data.frame(
  pathway = names(pathway2compound),      # keep "path:ggaXXXXX"
  compound = pathway2compound             # keep "cpd:CXXXXX"
)
head(df_map$compound)

# KEGGREST requires highly specific inputs so alter my table
kegg_ids_prefixed <- paste0("cpd:", sig_metabs_kegg$KEGG)
head(kegg_ids_prefixed)
# over reperesentation analysis
ora_res <- enricher(
  gene = kegg_ids_prefixed,
  TERM2GENE = df_map,
  pvalueCutoff = 0.05
)
head(ora_res@result)
print(ora_res@result)
# Get pathway names
pathway_names <- keggList("pathway")

pathway_df <- data.frame(
  pathway = sub("path:", "", names(pathway_names)),  # IMPORTANT FIX
  name = pathway_names
)
head(pathway_df$pathway)
head(ora_res@result$ID)
# these have a weird naming issue where "path:" is still preserved, remove this
ora_res@result$ID <- sub("path:", "", ora_res@result$ID)
head(ora_res@result$ID)

results <- merge(ora_res@result, pathway_df, by.x="ID", by.y="pathway")
head(results)
# quickly try barplots before GSEA
# rename the barplot map IDs
id_to_name <- setNames(pathway_df$name, pathway_df$pathway)
ora_res@result$Description <- id_to_name[ora_res@result$ID]
plotA1<-barplot(ora_res, showCategory=10)
plotA1<-plotA1+ggtitle(label = "C: Over-representation analysis",subtitle = "BSFL vs control")
plotA1

# gene set enrichment analysis (GSEA)
fc_vector <- sig_metabs_kegg$log2FoldChange
names(fc_vector) <- paste0("cpd:", sig_metabs_kegg$KEGG)
fc_vector <- sort(fc_vector, decreasing = TRUE)

gsea_res <- GSEA(
  fc_vector,
  TERM2GENE = df_map,
  pvalueCutoff = 0.5
)
dotplot(gsea_res, showCategory = 10)
ridgeplot(gsea_res, showCategory = 10)
# ~~~~~~~~~ VOLCANO CONTROL vs LACTOSE ~~~~~~~~~~~~~~
DF_stats3 <- omu_summary(count_data = metabolite_count_nk,
                         metadata = raw_metabolite_metadata_F,
                         numerator = "Lactose",              # variable of interest (e.g. lactose)
                         denominator = "Control",             # reference of variable (e.g. Control)
                         response_variable = "Metabolite",
                         Factor = "exp_group",
                         log_transform = FALSE,
                         p_adjust = "BH",
                         test_type = "welch")
view(DF_stats3)

# Add a column to the data frame to specify if they are UP- or DOWN- regulated (log2fc respectively positive or negative)<br /><br /><br />
DF_stats3$diffexpressed <- "NO"
# if log2Foldchange > 0.6 and pvalue < 0.05, set as "UP"
DF_stats3$diffexpressed[DF_stats3$log2FoldChange > 1 & DF_stats3$pval < 0.05] <- "UP"
# if log2Foldchange < -0.6 and pvalue < 0.05, set as "DOWN"
DF_stats3$diffexpressed[DF_stats3$log2FoldChange < -1 & DF_stats3$pval < 0.05] <- "DOWN"
unique(DF_stats3$diffexpressed)
DF_stats3$diffexpressed

# add labels to the metabolites that changeed
DF_stats3$delabel <- ifelse(DF_stats3$diffexpressed %in% c("UP", "DOWN"),
                            DF_stats3$Metabolite,
                            NA)
DF_stats3$delabel

lactose_vs_control_volcano <- ggplot(data = DF_stats3, aes(x = log2FoldChange,
                                                        y = -log10(pval),
                                                        col = diffexpressed)) +
  geom_vline(xintercept = c(-1, 1),
             col = "black",
             linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05),
             col = "black",
             linetype = "dashed") +
  geom_point(size = 3) +
  geom_text_repel(aes(label = delabel),
                  max.overlaps = Inf, colour = "black") +
  scale_color_manual(values = c("#8da0cb", "grey", "#fc8d62"),
                     labels = c("Downregulated", "Not significant", "Upregulated")) +
  ggtitle(label = "D: Log2 Fold Change", subtitle =  "Lactose vs Control") +
  theme_minimal() +
  theme (axis.line = element_line(color = "black"),
         legend.position = "bottom")
lactose_vs_control_volcano

#exp_group_vs_combined_plot<-bsfl_vs_control_volcano +
#  bsfl_vs_lactose_volcano +
#  lactose_vs_control_volcano +
#  plot_layout(nrow = 1)
#exp_group_vs_combined_plot

# ********* pathway analysis LACTOSE vs control **********
DF_stats3_p<-data.frame(DF_stats3)
class(DF_stats3_p)
sig_metabs <- DF_stats3_p %>%
  filter(pval < 0.05) %>%             #note that this is not p-adjusted values
  select(Metabolite, log2FoldChange)

# using the metabolite_kegg file from earlier that has the KEGG values
metabolite_kegg_p<-data.frame(metabolite_kegg)
class(metabolite_kegg_p)
sig_metabs_kegg <- sig_metabs %>%
  left_join(metabolite_kegg_p %>% select(Metabolite, KEGG), 
            by = "Metabolite")
# remove any metabolites that did not have KEGG values
print(sig_metabs_kegg)
sig_metabs_kegg<-subset(sig_metabs_kegg, KEGG != "NA")
# also remove ibuprofen because thats weird
sig_metabs_kegg<-subset(sig_metabs_kegg, Metabolite != "Ibuprofen")

# KEGGREST
kegg_ids <- sig_metabs_kegg$KEGG
# Get compound mapping for chicken
pathway2compound <- keggLink("compound", "pathway")

df_map <- data.frame(
  pathway = names(pathway2compound),      # keep "path:ggaXXXXX"
  compound = pathway2compound             # keep "cpd:CXXXXX"
)
head(df_map$compound)

# KEGGREST requires highly specific inputs so alter my table
kegg_ids_prefixed <- paste0("cpd:", sig_metabs_kegg$KEGG)
head(kegg_ids_prefixed)
# over reperesentation analysis
ora_res <- enricher(
  gene = kegg_ids_prefixed,
  TERM2GENE = df_map,
  pvalueCutoff = 0.05
)
head(ora_res@result)
print(ora_res@result)
# Get pathway names
pathway_names <- keggList("pathway")

pathway_df <- data.frame(
  pathway = sub("path:", "", names(pathway_names)),  # IMPORTANT FIX
  name = pathway_names
)
head(pathway_df$pathway)
head(ora_res@result$ID)
# these have a weird naming issue where "path:" is still preserved, remove this
ora_res@result$ID <- sub("path:", "", ora_res@result$ID)
head(ora_res@result$ID)

results <- merge(ora_res@result, pathway_df, by.x="ID", by.y="pathway")
head(results)
# quickly try barplots before GSEA
# rename the barplot map IDs
id_to_name <- setNames(pathway_df$name, pathway_df$pathway)
ora_res@result$Description <- id_to_name[ora_res@result$ID]
plotB1<-barplot(ora_res, showCategory=10)
plotB1<-plotB1+ggtitle(label = "B: Over-representation analysis",subtitle = "Lactose enriched BSFL vs control")
plotB1

# VOLCANO AND METABOLITE ORDINATION -----------------------------------------
metabolite_volcano_ord_plot<-(metabolite_biplot_F|plsada_plot)/(bsfl_vs_control_volcano|lactose_vs_control_volcano)
metabolite_volcano_ord_plot

#this will be a supplementary by itself
bsfl_vs_lactose_volcano

# volcano plots vs pre_feed -----------------------------------------------
# ~~~~~~~ PRE-FEED vs CONTROL ~~~~~~~~~~~~~

DF_stats4 <- omu_summary(count_data = metabolite_count_nk,
                         metadata = raw_metabolite_metadata_F,
                         numerator = "Control",              # variable of interest (e.g. lactose)
                         denominator = "pre_feed",             # reference of variable (e.g. Control)
                         response_variable = "Metabolite",
                         Factor = "exp_group",
                         log_transform = FALSE,
                         p_adjust = "BH",
                         test_type = "welch")
view(DF_stats4)

# Add a column to the data frame to specify if they are UP- or DOWN- regulated (log2fc respectively positive or negative)<br /><br /><br />
DF_stats4$diffexpressed <- "NO"
# if log2Foldchange > 0.6 and pvalue < 0.05, set as "UP"
DF_stats4$diffexpressed[DF_stats4$log2FoldChange > 1 & DF_stats4$pval < 0.05] <- "UP"
# if log2Foldchange < -0.6 and pvalue < 0.05, set as "DOWN"
DF_stats4$diffexpressed[DF_stats4$log2FoldChange < -1 & DF_stats4$pval < 0.05] <- "DOWN"
unique(DF_stats4$diffexpressed)
DF_stats4$diffexpressed

# add labels to the metabolites that changeed
DF_stats4$delabel <- ifelse(DF_stats4$diffexpressed %in% c("UP", "DOWN"),
                            DF_stats4$Metabolite,
                            NA)
DF_stats4$delabel

prefeed_vs_Control_volcano <- ggplot(data = DF_stats4, aes(x = log2FoldChange,
                                                           y = -log10(pval),
                                                           col = diffexpressed)) +
  geom_vline(xintercept = c(-1, 1),
             col = "black",
             linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05),
             col = "black",
             linetype = "dashed") +
  geom_point(size = 3) +
  geom_text_repel(aes(label = delabel),
                  max.overlaps = Inf, colour = "black") +
  scale_color_manual(values = c("#8da0cb", "grey", "#fc8d62"),
                     labels = c("Downregulated", "Not significant", "Upregulated")) +
  ggtitle("Log2 Fold Change: Pre-Feed vs Control") +
  theme_minimal() +
  theme (axis.line = element_line(color = "black"),
         legend.position = "bottom")
prefeed_vs_Control_volcano

# ~~~~~~~ PRE-FEED vs BSFL ~~~~~~~~~~~

DF_stats5 <- omu_summary(count_data = metabolite_count_nk,
                         metadata = raw_metabolite_metadata_F,
                         numerator = "BSFL",              # variable of interest (e.g. lactose)
                         denominator = "pre_feed",             # reference of variable (e.g. Control)
                         response_variable = "Metabolite",
                         Factor = "exp_group",
                         log_transform = FALSE,
                         p_adjust = "BH",
                         test_type = "welch")
view(DF_stats5)

# Add a column to the data frame to specify if they are UP- or DOWN- regulated (log2fc respectively positive or negative)<br /><br /><br />
DF_stats5$diffexpressed <- "NO"
# if log2Foldchange > 0.6 and pvalue < 0.05, set as "UP"
DF_stats5$diffexpressed[DF_stats5$log2FoldChange > 1 & DF_stats5$pval < 0.05] <- "UP"
# if log2Foldchange < -0.6 and pvalue < 0.05, set as "DOWN"
DF_stats5$diffexpressed[DF_stats5$log2FoldChange < -1 & DF_stats5$pval < 0.05] <- "DOWN"
unique(DF_stats5$diffexpressed)
DF_stats5$diffexpressed

# add labels to the metabolites that changeed
DF_stats5$delabel <- ifelse(DF_stats5$diffexpressed %in% c("UP", "DOWN"),
                            DF_stats5$Metabolite,
                            NA)
DF_stats5$delabel

prefeed_vs_BSFL_volcano <- ggplot(data = DF_stats5, aes(x = log2FoldChange,
                                                           y = -log10(pval),
                                                           col = diffexpressed)) +
  geom_vline(xintercept = c(-1, 1),
             col = "black",
             linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05),
             col = "black",
             linetype = "dashed") +
  geom_point(size = 3) +
  geom_text_repel(aes(label = delabel),
                  max.overlaps = Inf, colour = "black") +
  scale_color_manual(values = c("#8da0cb", "grey", "#fc8d62"),
                     labels = c("Downregulated", "Not significant", "Upregulated")) +
  ggtitle("Log2 Fold Change: Pre-Feed vs BSFL") +
  theme_minimal() +
  theme (axis.line = element_line(color = "black"),
         legend.position = "bottom")
prefeed_vs_BSFL_volcano

# ~~~~~~~ PRE-FEED vs LACTOSE ~~~~~~~~~~~

DF_stats6 <- omu_summary(count_data = metabolite_count_nk,
                         metadata = raw_metabolite_metadata_F,
                         numerator = "Lactose",              # variable of interest (e.g. lactose)
                         denominator = "pre_feed",             # reference of variable (e.g. Control)
                         response_variable = "Metabolite",
                         Factor = "exp_group",
                         log_transform = FALSE,
                         p_adjust = "BH",
                         test_type = "welch")
view(DF_stats6)

# Add a column to the data frame to specify if they are UP- or DOWN- regulated (log2fc respectively positive or negative)
DF_stats6$diffexpressed <- "NO"
# if log2Foldchange > 0.6 and pvalue < 0.05, set as "UP"
DF_stats6$diffexpressed[DF_stats6$log2FoldChange > 1 & DF_stats6$pval < 0.05] <- "UP"
# if log2Foldchange < -0.6 and pvalue < 0.05, set as "DOWN"
DF_stats6$diffexpressed[DF_stats6$log2FoldChange < -1 & DF_stats6$pval < 0.05] <- "DOWN"
unique(DF_stats6$diffexpressed)
DF_stats6$diffexpressed

# add labels to the metabolites that changeed
DF_stats6$delabel <- ifelse(DF_stats6$diffexpressed %in% c("UP", "DOWN"),
                            DF_stats6$Metabolite,
                            NA)
DF_stats6$delabel

prefeed_vs_Lactose_volcano <- ggplot(data = DF_stats6, aes(x = log2FoldChange,
                                                        y = -log10(pval),
                                                        col = diffexpressed)) +
  geom_vline(xintercept = c(-1, 1),
             col = "black",
             linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05),
             col = "black",
             linetype = "dashed") +
  geom_point(size = 3) +
  geom_text_repel(aes(label = delabel),
                  max.overlaps = Inf, colour = "black") +
  scale_color_manual(values = c("#8da0cb", "grey", "#fc8d62"),
                     labels = c("Downregulated", "Not significant", "Upregulated")) +
  ggtitle("Log2 Fold Change: Pre-Feed vs BSFL") +
  theme_minimal() +
  theme (axis.line = element_line(color = "black"),
         legend.position = "bottom")
prefeed_vs_Lactose_volcano

prefeed_vs_combined_plot<-prefeed_vs_Control_volcano +
  prefeed_vs_BSFL_volcano +
  prefeed_vs_Lactose_volcano +
  plot_layout(nrow = 1)
prefeed_vs_combined_plot

# metabolomics chemical analysis -------------------------------------------
# collect changes in chemical data, increases and decreases
metabolite_count[1:5,1:5]
metabolite_count_pie <- metabolite_count[,colnames(metabolite_count) %in% rownames(raw_metabolite_metadata_F)
]
metabolite_count_pie[1:5,175:180]
metabolite_count_pie$Metabolite<-metabolite_count[,1]
metabolite_count_pie$KEGG<-metabolite_count[,2]
# all the above is a bad way of doing this but re-bolting kegg and metabo columns back on

DF_stats.pie1 <- omu_summary(count_data = metabolite_count_pie,
                        metadata = raw_metabolite_metadata_F,
                        numerator = "BSFL",              # variable of interest (e.g. lactose)
                        denominator = "Control",             # reference of variable (e.g. Control)
                        response_variable = "Metabolite",
                        Factor = "exp_group",
                        log_transform = FALSE,
                        p_adjust = "BH",
                        test_type = "welch")
DF_stats.pie1$KEGG # confirm its still there
#collect chemical classes

DF_class.pie1<-assign_hierarchy(count_data = DF_stats.pie1,
                 keep_unknowns = TRUE,
                 identifier = "KEGG")
DF_class.pie1$Class

# si_threshold uses qval i think, and BH made everything insignificant, so im going to switch qval-values to pval
DF_class.pie1$padj<-DF_class.pie1$pval
DF_class.pie1$pval[1:5]
DF_class.pie1$padj[1:5]

view(DF_class.pie1)
# here we have Class, Subclass_1 > 3
DF_stats.piecounts1 <- count_fold_changes(count_data = DF_class.pie1,
                                          column = "Class",
                                          sig_threshold = 0.05,
                                          keep_unknowns = FALSE)
DF_stats.piecounts1
DF_pie <- ra_table(fc_data = DF_stats_counts, variable = "Class")

# spearmans_microbiome_metabolome_spearmans -----------------------------------------
# collect all significant metabolites from delabel in the metabolite volcano plot
# lactose vs control plot

sig_metabolite_list<-as.list(na.omit(DF_stats3$delabel))
sig_metabolite_list
subset_metabolite_table <- metabolite_count_nk[metabolite_count_nk$Metabolite %in% sig_metabolite_list,]
nrow(subset_metabolite_table)
subset_metabolite_table$Metabolite

rownames(subset_metabolite_table)<-subset_metabolite_table$Metabolite
ncol(subset_metabolite_table)
subset_metabolite_table<-subset_metabolite_table[,-179]
subset_metabolite_table<-t(subset_metabolite_table)
subset_metabolite_table[1:5,1:5]
# collect significant taxa from the lactose associated taxa maaslin3/control
maaslin.otu_table.G.rename[1:5,1:5] #<- table from that maaslin3 run

# import the significant.taxa.tsv from the maaslin3 run
# produce significant taxa list
significant_results_310326

maas3.sig.list
#subset_list_1<-as.list(c("exp_groupLactose"))
#class(subset_list_1)
#subset_list_1
#subset_list_2 <- significant_results[significant_results$name %in% subset_list_1,]
#nrow(subset_list_2)


#sig_taxa_list<-as.list(significant_results_310326$feature)
significant_results_310326
sig_taxa_list
unique(sig_taxa_list)
# this list is from the maaslin plot whwere bSFL had not been removed yet
sig_taxa_list2<-as.list(c("Peptococcus","Selenomonadaceae_42771.?","Yaniella","Corynebacterium",
                          "Bacteroidia.?.?.?","Ochrobactrum_A_499024","Sphingobacteriaceae.?","Nanoperiomorbus",               
                          "Peptostreptococcaceae_256921.?","Cyclobacteriaceae_902095.?","Rarobacter","Ochrobactrum_A_499084",        
                          "Turicibacter"))

# this list is for the maaslin plot whwere bsfl HAD been removed
significant_results_310326_NB
lactose_sig_results4<-subset(significant_results_310326_NB, name == "exp_groupLactose")
sig_taxa_list3<-unique(lactose_sig_results4$feature)
sig_taxa_list3
sig_taxa_list3<-as.list(c( "Nosocomiicoccus","Limosilactobacillus","Enterococcus_A","Oceanobacillus","Enterobacteriaceae_A.?",  
                           "Klebsiella_724518","Lactobacillus","Lactiplantibacillus","Morganella","Salinicoccaceae.?",       
                           "Staphylococcales.?.?","Ligilactobacillus","Paenibacillus_J_366884","Clostridiales.?.?","Secundilactobacillus",    
                           "Enterococcus_F","Heyndrickxia","Enterococcus_H_360604","Clostridioides_A","Campylobacter_D",         
                           "Sphingomonadales.?.?","Mammaliicoccus_319276","Selenomonadaceae_42771.?","Yaniella","Coprenecus","Bacillus_J" ))

#sig_taxa_list2<-as.list(c("Leuconostoc_B","Ochrobactrum_A_499084","Sphingobacteriaceae.?",
#                        "Rarobacter","Ochrobactrum_A_499024","Bartonella",
#                        "Planococcaceae.?","Planococcus","Burkholderiaceae_A_595422.?",
#                        "Microbacteriaceae.?","Beutenbergiaceae.?",
#                        "Alphaproteobacteria.?.?.?","Stenotrophomonas_A_615274",
#                        "Sedimentibacter","Caulobacter_487784","Brachybacterium",
#                        "Prevotella","Bacteroidia.?.?.?","Corynebacterium",
#                        "Rhodococcus_C_375578","Oceanobacillus",
#                        "Peptostreptococcaceae_256921.?","Aliicoccus","Turicibacter",
#                        "Selenomonadaceae_42771.?","Yaniella","Nosocomiicoccus","OLB9",
#                        "Cyclobacteriaceae_902095.?","Cryptobacteroides",
#                        "Nanoperiomorbus","Peptococcus","Neoscardovia","Oerskovia",
#                        "Agrobacterium"))
#sig_taxa_list2

# subset otu table by list
write.csv(maaslin.otu_table.G.rename, "maaslin3_sig_table.csv")
subset_OTU_table<-(maaslin.otu_table.G.rename)
subset_OTU_table[1:5,1:5]

# if generating the plot with BSFL use this line
subset_OTU_table <- subset_OTU_table[,colnames(subset_OTU_table) %in% sig_taxa_list2]
# if generating the plot without BSFL use this line
subset_OTU_table <- subset_OTU_table[,colnames(subset_OTU_table) %in% sig_taxa_list3]

nrow(subset_OTU_table)
ncol(subset_OTU_table)
colnames(subset_OTU_table)
setdiff(sig_taxa_list3,colnames(subset_OTU_table))

#subset_OTU_table<-t(subset_OTU_table)
rownames(subset_OTU_table)

# final checks
subset_OTU_table[1:5,1:5]
rownames(subset_OTU_table)
subset_metabolite_table[1:5,1:5]
rownames(subset_metabolite_table)
# remove T7 from the OTU table
subset_OTU_table <- subset_OTU_table[!grepl("T7", rownames(subset_OTU_table)), ]
rownames(subset_OTU_table)
#r emove pre-feed from the metabolite table
subset_metabolite_table <- subset_metabolite_table[!grepl("pre_feed", rownames(subset_metabolite_table)), ]
rownames(subset_metabolite_table)
# alter names so that samples names match
rownames(subset_metabolite_table) <- gsub("Lactose", "L", rownames(subset_metabolite_table))
rownames(subset_metabolite_table) <- gsub("BSFL", "B", rownames(subset_metabolite_table))
rownames(subset_metabolite_table) <- gsub("Control", "C", rownames(subset_metabolite_table))

rownames(subset_metabolite_table)
setdiff(rownames(subset_metabolite_table),rownames(subset_OTU_table))
subset_metabolite_table <- subset_metabolite_table[!grepl("T2_L_E2", rownames(subset_metabolite_table)), ]
subset_metabolite_table <- subset_metabolite_table[!grepl("T2_B_K", rownames(subset_metabolite_table)), ]

nrow(subset_metabolite_table)
nrow(subset_OTU_table)
subset_OTU_table <- subset_OTU_table[rownames(subset_OTU_table) %in% rownames(subset_metabolite_table),]

# Run spearmans correlations
mas3.spear <- microbiome::associate(subset_OTU_table, subset_metabolite_table, method = "spearman", mode = "table", p.adj.method = "none")
mas3.spear.bh <- microbiome::associate(subset_OTU_table, subset_metabolite_table, method = "spearman", mode = "table", p.adj.method = "BH")
mas3.spear.correlations <- cbind(mas3.spear, mas3.spear.bh$p.adj)
mas3.spear.correlations<-set_names(mas3.spear.correlations, c("X1", "X2", "Correlation", "P", "p.adj"))
mas3.spear.correlations
mas3.spear.correlations$X1 <- gsub("_", ".", mas3.spear.correlations$X1)
write.csv(x = mas3.spear.correlations, file = "Spearmans_correlation_values.csv")
mas3.spear.correlations$p.adj<-mas3.spear.correlations$P

mas3.spear.plot2 <- heat(mas3.spear.correlations, "X2", "X1", 
                        fill = "Correlation",
                        star = "p.adj",
                        star.size = 5,
                        p.adj.threshold = 0.05,
                        #order.cols =col.order,
                        #order.rows = row.order,
                        filter.significant = FALSE
) +
  scale_y_discrete(labels = y.labels.coloured) +
  scale_x_discrete(labels = x.labels.coloured) +
  theme(text = element_text(size = 15),
        axis.text.x = ggtext::element_markdown(hjust = 1),
        #axis.text.x = element_text(angle = 90, hjust = 1, colour = x.axis_colours),
        axis.text.y = ggtext::element_markdown(hjust = 1),
        #axis.text.y = element_text(hjust = 1, colour = y.axis_colours2),
        legend.key.size = unit(1.3, "cm")) +
  ggtitle(label = "Metabolite/Microbiome Lactose correlation",
          subtitle = "Spearmans rank correlation")
mas3.spear.plot2

# create custom colouring for X axis text
DF_stats3_subset<-DF_stats3
rownames(DF_stats3_subset)<-DF_stats3$Metabolite
DF_stats3_subset[1:5,1:5]
DF_stats3_subset <- DF_stats3_subset[rownames(DF_stats3_subset) %in% sig_metabolite_list,]
view(DF_stats3_subset)
DF_stats3_subset$diffexpressed

x.axis_colours <- ifelse(DF_stats3_subset$diffexpressed
 == "UP", "red", "blue")

# create custom colouring for Y axis text
# custom Y axis colouring
y.axis_colours2<-c("Nosocomiicoccus" ="red",
                  "Enterococcus.A" ="red",
                  "Oceanobacillus" ="red",
                  "Enterobacteriaceae.A.?" ="red",
                  "Klebsiella.724518" ="red",
                  "Lactiplantibacillus" ="red",
                  "Morganella" ="red",
                  "Staphylococcales.?.?" ="red",
                  "Paenibacillus.J.366884" ="red",
                  "Clostridiales.?.?" ="red",
                  "Secundilactobacillus" ="red",
                  "Enterococcus.F" ="red",
                  "Heyndrickxia" ="red",
                  "Enterococcus.H.360604" ="red",
                  "Clostridioides.A" ="red",
                  "Mammaliicoccus.319276" ="red",
                  "Selenomonadaceae.42771.?" ="red",
                  "Yaniella" ="red",
                  "Coprenecus" ="red",
                  "Bacillus.J" ="red",
                  "Lactobacillus" ="blue",
                  "Salinicoccaceae.?" ="blue",
                  "Ligilactobacillus" ="blue",
                  "Campylobacter.D" ="blue",
                  "Limosilactobacillus" ="blue",
                  "Sphingomonadales.?.?" ="blue")

y.labels.coloured <- setNames(
  paste0(
    "<span style='color:", y.axis_colours2, "'>",      # this funky lil trick came from the clanker
    names(y.axis_colours2),
    "</span>"
  ),
  names(y.axis_colours2)
)

# custom X axis colouring
DF_stats3_subset$Metabolite

x.axis_colours2<-c("1,3-Dimethylurate"="red",
                   "2-Furoate"="red",
                   "3-Phenyllactate"="blue",
                   "4-Aminohippurate"="blue",
                   "5-Hydroxytryptophan"="blue",
                   "5-Methoxysalicylate"="red",  
                   "Arabinitol"="red",
                   "Arabinose"="red",
                   "Ascorbate"="red",
                   "Beta-Alanine"="red",
                   "Epicatechin"="red",
                   "Formate"="red",              
                   "Galactose"="red",
                   "Gluconate"="red",
                   "Methylsuccinate"="blue",
                   "N-Acetylglycine"="red",
                   "N-Methylhydantoin"="red",
                   "N-Phenylacetylglycine"="red",
                   "Propionate"="red",
                   "Quinolinate"="red",
                   "Ribose"="red",
                   "Sucrose"="red",
                   "Tau-Methylhistidine"="blue",
                   "Threonate"="red",
                   "Trehalose"="red",
                   "Trimethylamine"="red",
                   "Valerate"="red"
                   )

x.labels.coloured <- setNames(
  paste0(
    "<span style='color:", x.axis_colours2, "'>",
    names(x.axis_colours2),
    "</span>"
  ),
  names(x.axis_colours2)
)




sig_taxa_list<-as.list(subset_list_2$feature)
sig_taxa_list
unique(sig_taxa_list)
subset_list_3 <- subset_list_2
rownames(subset_list_3)<-subset_list_2$feature
subset_list_3 <- subset_list_2[subset_list_2$feature %in% sig_taxa_list,]
subset_list_3 <- subset_list_3[subset_list_3$model == "abundance",]
nrow(subset_list_3)
write.csv(subset_list_3, "subset_list_3.csv")






# bones CSG biplots ----------------------------------------------------

# first import the pre-prepped CSG values
CSG_values_selection
CSG_values_PCA
CSG_values_PCA$bone<-CSG_values_selection$bone
class(CSG.PCA.data)


tibia_CSG_values_selection<-subset(CSG_values_selection, bone=="Tibia")
tibia_CSG_values_selection$exp_group<-factor(tibia_CSG_values_selection$exp_group, 
                                   levels = c("Control","BSFL","Lactose"))
tibia_CSG_values_selection
tibia_CSG_values_PCA<-subset(CSG_values_PCA, bone=="Tibia")
tibia_CSG_values_PCA<-tibia_CSG_values_PCA[,-8]
tibia_CSG_values_PCA

# subset metrics 
colnames(tibia_CSG_values_PCA)
# CA, Ix and Iy
tibia_CSG_values_PCA1<-select(tibia_CSG_values_PCA, -c(J, Zmax, Zmin))
colnames(tibia_CSG_values_PCA1)
# J and CA
tibia_CSG_values_PCA2<-select(tibia_CSG_values_PCA, -c(Ix, Iy, Zmin, Zmax))
colnames(tibia_CSG_values_PCA2)


femur_CSG_values_selection<-subset(CSG_values_selection, bone=="Femur")
femur_CSG_values_selection$exp_group<-factor(femur_CSG_values_selection$exp_group, 
                                             levels = c("Control","BSFL","Lactose"))
femur_CSG_values_selection
femur_CSG_values_PCA<-subset(CSG_values_PCA, bone=="Femur")
femur_CSG_values_PCA<-femur_CSG_values_PCA[,-8]
femur_CSG_values_PCA

# subset metrics 
colnames(femur_CSG_values_PCA)
# CA, Ix and Iy
femur_CSG_values_PCA1<-select(femur_CSG_values_PCA, -c(J, Zmax, Zmin))
colnames(femur_CSG_values_PCA1)
# J and CA
femur_CSG_values_PCA2<-select(femur_CSG_values_PCA, -c(Ix, Iy, Zmin, Zmax))
colnames(femur_CSG_values_PCA2)

# ~~~ prcomp tibia 1~~~
tibia.pca1<-prcomp(tibia_CSG_values_PCA1, scale. = TRUE)
tibia_biplot<-fviz_pca_biplot(tibia.pca1,
                geom.ind = "point",
                pointsize =5,
                label = "var",
                addEllipses = TRUE,
                ellipse.level=0.65,
                alpha.var="contrib",
                col.var = "black",
                labelsize=5,
                ellipse.alpha = 0,
                ellipse.width = 4,
                repel = TRUE,
                mean.point = FALSE,
                habillage = tibia_CSG_values_selection$exp_group) +
                scale_color_manual(values=c("#66c2a5","#8da0cb","#fc8d62")) +
                ggtitle("A: PCA-Biplot: Tibia CSG")
tibia_biplot
# ~~~ prcomp tibia 2~~~
tibia.pca2<-prcomp(tibia_CSG_values_PCA2, scale. = TRUE)
tibia_biplot2<-fviz_pca_biplot(tibia.pca2,
                geom.ind = "point",
                pointsize =5,
                label = "var",
                addEllipses = TRUE,
                ellipse.level=0.65,
                alpha.var="contrib",
                col.var = "black",
                labelsize=5,
                ellipse.alpha = 0,
                ellipse.width = 4,
                repel = TRUE,
                mean.point = FALSE,
                habillage = tibia_CSG_values_selection$exp_group) +
                scale_color_manual(values=c("#66c2a5","#8da0cb","#fc8d62")) +
                ggtitle("B: PCA-Biplot: Tibia CSG")
tibia_biplot2
# ~~~ prcomp femur 1 ~~~
femur.pca1<-prcomp(femur_CSG_values_PCA1, scale. = TRUE)
femur_biplot<-fviz_pca_biplot(femur.pca1,
                geom.ind = "point",
                pointsize =5,
                label = "var",
                addEllipses = TRUE,
                ellipse.level=0.65,
                alpha.var="contrib",
                col.var = "black",
                labelsize=5,
                ellipse.alpha = 0,
                ellipse.width = 4,
                repel = TRUE,
                mean.point = FALSE,
                habillage = femur_CSG_values_selection$exp_group) +
                scale_color_manual(values=c("#66c2a5","#8da0cb","#fc8d62")) +
                ggtitle("C: PCA-Biplot: femur CSG")
femur_biplot
# ~~~ prcomp femur 1 ~~~
femur.pca2<-prcomp(femur_CSG_values_PCA2, scale. = TRUE)
femur_biplot2<-fviz_pca_biplot(femur.pca2,
                geom.ind = "point",
                pointsize =5,
                label = "var",
                addEllipses = TRUE,
                ellipse.level=0.65,
                alpha.var="contrib",
                col.var = "black",
                labelsize=5,
                ellipse.alpha = 0,
                ellipse.width = 4,
                repel = TRUE,
                mean.point = FALSE,
                habillage = femur_CSG_values_selection$exp_group) +
                scale_color_manual(values=c("#66c2a5","#8da0cb","#fc8d62")) +
                ggtitle("D: PCA-Biplot: femur CSG")
femur_biplot2
# bone CSG statistics -----------------------------------------------------
# note that these are small sample sizes so the effect size is very low and tests will be underpowered
# might be worth going back and reporting anova/kruskal effect size too
# ~~~ TIBIA ~~~
tibia_CSG_values_selection

shapiro_tibia_CSG_CA<-shapiro_test(tibia_CSG_values_selection$CA)$p.value
shapiro_tibia_CSG_CA
anova_tibia_CSG_CA<-tibia_CSG_values_selection %>% anova_test(CA ~ exp_group)
tibia_CSG_CA_plot<-ggboxplot(tibia_CSG_values_selection,
                        x = "exp_group",
                        y = "CA",
                        fill = "exp_group",
                        palette = c("#66c2a5","#8da0cb","#fc8d62")) +
  ggtitle(label = "E: Tibia: CA") +
  theme(legend.position = "none", ) +
  theme(plot.title = element_text(hjust = 0.5)) + 
  labs(subtitle = get_test_label(anova_tibia_CSG_CA, detailed = FALSE))
tibia_CSG_CA_plot

shapiro_tibia_CSG_Ix<-shapiro_test(tibia_CSG_values_selection$Ix)$p.value 
shapiro_tibia_CSG_Ix
kruskal_tibia_CSG_Ix<-tibia_CSG_values_selection %>% kruskal_test(Ix ~ exp_group)
tibia_CSG_Ix_plot<-ggboxplot(tibia_CSG_values_selection,
                             x = "exp_group",
                             y = "Ix",
                             fill = "exp_group",
                             palette = c("#66c2a5","#8da0cb","#fc8d62")) +
  ggtitle(label = "Tibia: Ix") +
  theme(legend.position = "none", ) +
  theme(plot.title = element_text(hjust = 0.5)) + 
  labs(subtitle = get_test_label(kruskal_tibia_CSG_Ix, detailed = FALSE))
tibia_CSG_Ix_plot

shapiro_tibia_CSG_Iy<-shapiro_test(tibia_CSG_values_selection$Iy)$p.value 
shapiro_tibia_CSG_Iy
anova_tibia_CSG_Iy<-tibia_CSG_values_selection %>% anova_test(Iy ~ exp_group)
tibia_CSG_Iy_plot<-ggboxplot(tibia_CSG_values_selection,
                             x = "exp_group",
                             y = "Iy",
                             fill = "exp_group",
                             palette = c("#66c2a5","#8da0cb","#fc8d62")) +
  ggtitle(label = "Tibia: Iy") +
  theme(legend.position = "none", ) +
  theme(plot.title = element_text(hjust = 0.5)) + 
  labs(subtitle = get_test_label(anova_tibia_CSG_Iy, detailed = FALSE))
tibia_CSG_Iy_plot

shapiro_tibia_CSG_J<-shapiro_test(tibia_CSG_values_selection$J)$p.value 
shapiro_tibia_CSG_J
anova_tibia_CSG_J<-tibia_CSG_values_selection %>% anova_test(J ~ exp_group)
tibia_CSG_J_plot<-ggboxplot(tibia_CSG_values_selection,
                             x = "exp_group",
                             y = "J",
                             fill = "exp_group",
                             palette = c("#66c2a5","#8da0cb","#fc8d62")) +
  ggtitle(label = "Tibia: J") +
  theme(legend.position = "none", ) +
  theme(plot.title = element_text(hjust = 0.5)) + 
  labs(subtitle = get_test_label(anova_tibia_CSG_J, detailed = FALSE))
tibia_CSG_J_plot

shapiro_tibia_CSG_Zmax<-shapiro_test(tibia_CSG_values_selection$Zmax)$p.value 
shapiro_tibia_CSG_Zmax
anova_tibia_CSG_Zmax<-tibia_CSG_values_selection %>% anova_test(Zmax ~ exp_group)
tibia_CSG_Zmax_plot<-ggboxplot(tibia_CSG_values_selection,
                            x = "exp_group",
                            y = "Zmax",
                            fill = "exp_group",
                            palette = c("#66c2a5","#8da0cb","#fc8d62")) +
  ggtitle(label = "Tibia: Zmax") +
  theme(legend.position = "none", ) +
  theme(plot.title = element_text(hjust = 0.5)) + 
  labs(subtitle = get_test_label(anova_tibia_CSG_Zmax, detailed = FALSE))
tibia_CSG_Zmax_plot

shapiro_tibia_CSG_Zmin<-shapiro_test(tibia_CSG_values_selection$Zmin)$p.value 
shapiro_tibia_CSG_Zmin
anova_tibia_CSG_Zmin<-tibia_CSG_values_selection %>% anova_test(Zmin ~ exp_group)
tibia_CSG_Zmin_plot<-ggboxplot(tibia_CSG_values_selection,
                               x = "exp_group",
                               y = "Zmin",
                               fill = "exp_group",
                               palette = c("#66c2a5","#8da0cb","#fc8d62")) +
  ggtitle(label = "Tibia: Zmin") +
  theme(legend.position = "none", ) +
  theme(plot.title = element_text(hjust = 0.5)) + 
  labs(subtitle = get_test_label(anova_tibia_CSG_Zmin, detailed = FALSE))
tibia_CSG_Zmin_plot

shapiro_tibia_CSG_Meanthick<-shapiro_test(tibia_CSG_values_selection$Mean_thick)$p.value 
shapiro_tibia_CSG_Meanthick
anova_tibia_CSG_Meanthick<-tibia_CSG_values_selection %>% anova_test(Mean_thick ~ exp_group)
tibia_CSG_Meanthick_plot<-ggboxplot(tibia_CSG_values_selection,
                               x = "exp_group",
                               y = "Mean_thick",
                               fill = "exp_group",
                               palette = c("#66c2a5","#8da0cb","#fc8d62")) +
  ggtitle(label = "Tibia: Mean_thick") +
  theme(legend.position = "none", ) +
  theme(plot.title = element_text(hjust = 0.5)) + 
  labs(subtitle = get_test_label(anova_tibia_CSG_Meanthick, detailed = FALSE))
tibia_CSG_Meanthick_plot
 
# ~~~ FEMUR ~~~
femur_CSG_values_selection

shapiro_femur_CSG_CA<-shapiro_test(femur_CSG_values_selection$CA)$p.value
shapiro_femur_CSG_CA
anova_femur_CSG_CA<-femur_CSG_values_selection %>% anova_test(CA ~ exp_group)
femur_CSG_CA_plot<-ggboxplot(femur_CSG_values_selection,
                                    x = "exp_group",
                                    y = "CA",
                                    fill = "exp_group",
                                    palette = c("#66c2a5","#8da0cb","#fc8d62")) +
  ggtitle(label = "F: Femur: CA") +
  theme(legend.position = "none", ) +
  theme(plot.title = element_text(hjust = 0.5)) + 
  labs(subtitle = get_test_label(anova_femur_CSG_CA, detailed = FALSE))
femur_CSG_CA_plot

shapiro_femur_CSG_Ix<-shapiro_test(femur_CSG_values_selection$Ix)$p.value 
shapiro_femur_CSG_Ix
kruskal_femur_CSG_Ix<-femur_CSG_values_selection %>% anova_test(Ix ~ exp_group)
femur_CSG_Ix_plot<-ggboxplot(femur_CSG_values_selection,
                                    x = "exp_group",
                                    y = "Ix",
                                    fill = "exp_group",
                                    palette = c("#66c2a5","#8da0cb","#fc8d62")) +
  ggtitle(label = "Femur: Ix") +
  theme(legend.position = "none", ) +
  theme(plot.title = element_text(hjust = 0.5)) + 
  labs(subtitle = get_test_label(kruskal_femur_CSG_Ix, detailed = FALSE))
femur_CSG_Ix_plot

shapiro_femur_CSG_Iy<-shapiro_test(femur_CSG_values_selection$Iy)$p.value 
shapiro_femur_CSG_Iy
anova_femur_CSG_Iy<-femur_CSG_values_selection %>% anova_test(Iy ~ exp_group)
femur_CSG_Iy_plot<-ggboxplot(femur_CSG_values_selection,
                             x = "exp_group",
                             y = "Iy",
                             fill = "exp_group",
                             palette = c("#66c2a5","#8da0cb","#fc8d62")) +
  ggtitle(label = "Femur: Iy") +
  theme(legend.position = "none", ) +
  theme(plot.title = element_text(hjust = 0.5)) + 
  labs(subtitle = get_test_label(anova_femur_CSG_Iy, detailed = FALSE))
femur_CSG_Iy_plot

shapiro_femur_CSG_J<-shapiro_test(femur_CSG_values_selection$J)$p.value 
shapiro_femur_CSG_J
anova_femur_CSG_J<-femur_CSG_values_selection %>% anova_test(J ~ exp_group)
femur_CSG_J_plot<-ggboxplot(femur_CSG_values_selection,
                            x = "exp_group",
                            y = "J",
                            fill = "exp_group",
                            palette = c("#66c2a5","#8da0cb","#fc8d62")) +
  ggtitle(label = "Femur: J") +
  theme(legend.position = "none", ) +
  theme(plot.title = element_text(hjust = 0.5)) + 
  labs(subtitle = get_test_label(anova_femur_CSG_J, detailed = FALSE))
femur_CSG_J_plot

shapiro_femur_CSG_Zmax<-shapiro_test(femur_CSG_values_selection$Zmax)$p.value 
shapiro_femur_CSG_Zmax
anova_femur_CSG_Zmax<-femur_CSG_values_selection %>% anova_test(Zmax ~ exp_group)
femur_CSG_Zmax_plot<-ggboxplot(femur_CSG_values_selection,
                               x = "exp_group",
                               y = "Zmax",
                               fill = "exp_group",
                               palette = c("#66c2a5","#8da0cb","#fc8d62")) +
  ggtitle(label = "Femur: Zmax") +
  theme(legend.position = "none", ) +
  theme(plot.title = element_text(hjust = 0.5)) + 
  labs(subtitle = get_test_label(anova_femur_CSG_Zmax, detailed = FALSE))
femur_CSG_Zmax_plot

shapiro_femur_CSG_Zmin<-shapiro_test(femur_CSG_values_selection$Zmin)$p.value 
shapiro_femur_CSG_Zmin
anova_femur_CSG_Zmin<-femur_CSG_values_selection %>% anova_test(Zmin ~ exp_group)
femur_CSG_Zmin_plot<-ggboxplot(femur_CSG_values_selection,
                               x = "exp_group",
                               y = "Zmin",
                               fill = "exp_group",
                               palette = c("#66c2a5","#8da0cb","#fc8d62")) +
  ggtitle(label = "Femur: Zmin") +
  theme(legend.position = "none", ) +
  theme(plot.title = element_text(hjust = 0.5)) + 
  labs(subtitle = get_test_label(anova_femur_CSG_Zmin, detailed = FALSE))
femur_CSG_Zmin_plot

shapiro_femur_CSG_Meanthick<-shapiro_test(femur_CSG_values_selection$Mean_thick)$p.value 
shapiro_femur_CSG_Meanthick
anova_femur_CSG_Meanthick<-femur_CSG_values_selection %>% anova_test(Mean_thick ~ exp_group)
femur_CSG_Meanthick_plot<-ggboxplot(femur_CSG_values_selection,
                                    x = "exp_group",
                                    y = "Mean_thick",
                                    fill = "exp_group",
                                    palette = c("#66c2a5","#8da0cb","#fc8d62")) +
  ggtitle(label = "Femur: Mean_thick") +
  theme(legend.position = "none", ) +
  theme(plot.title = element_text(hjust = 0.5)) + 
  labs(subtitle = get_test_label(anova_femur_CSG_Meanthick, detailed = FALSE))
femur_CSG_Meanthick_plot

# bone stats + CSG combined plot ------------------------------------------

combined_bone_plot<-(tibia_biplot|tibia_biplot2|femur_biplot|femur_biplot2)/((tibia_CSG_CA_plot|tibia_CSG_Ix_plot|tibia_CSG_Iy_plot|tibia_CSG_J_plot|tibia_CSG_Meanthick_plot)/(femur_CSG_CA_plot|femur_CSG_Ix_plot|femur_CSG_Iy_plot|femur_CSG_J_plot|femur_CSG_Meanthick_plot))
combined_bone_plot



# presence absence plots --------------------------------------------------
# got this off gemini so may need some tinkering

sig_taxa_list3 # this has all the taxa we need for this

# may be best to run this as a loop which pulls each taxa from the list

# i need to pull out the 12 taxa present in the bug dataset
# these are the only ones from the maaslin3 dataset that were also in the bugs
PA_list<-as.list(c("Limosilactobacillus",     # wasnt upregulated
                   "Enterococcus_A",          # done
                   "Oceanobacillus",          # done
                   "Klebsiella_724518",       # done
                   "Lactobacillus",           # wasnt upregulated
                   "Lactiplantibacillus",     # done
                   "Morganella",              # done
                   "Ligilactobacillus",       # wasnt upregulated
                   "Paenibacillus_J_366884",  # done
                   "Clostridiales.?.?",       # done
                   "Enterococcus_F",          # done
                   "Enterococcus_H_360604",   # done (may need a read count plot)
                   "Clostridioides_A",        # done
                   "Coprenecus"))             # done

# first generate dataset from AR_physeq1
PA_physeq1<-AR_physeq1
sig_taxa1 <- unlist(PA_list)
genus_vec1 <- as.vector(tax_table(PA_physeq1)[, "Genus"])
genus_vec1 %in% sig_taxa1
sig_taxa1 %in% genus_vec1
PA_physeq_trim1 <- prune_taxa(genus_vec1 %in% sig_taxa1, PA_physeq1)
PA_physeq_trim1<-aggregate_taxa(x = PA_physeq_trim1, level = "Genus")
PA_physeq_trim1<-PA_physeq_trim1 %>% 
  subset_samples(milk_type !="Milk_frass") %>%
  subset_samples(milk_type !="Skim_Milk") %>%
  subset_samples(milk_type !="Skim_Milk_150") %>%
  subset_samples(milk_type !="Skim_Milk_powder")
sample_data(PA_physeq_trim1)
view(otu_table(PA_physeq_trim1))

PA_OTU1<-otu_table(PA_physeq_trim1)
PA_OTU1<-data.frame(PA_OTU1)
#PA_OTU1<-t(PA_OTU)
PA_OTU1[1:5,1:5]
class(PA_OTU1)
rownames(PA_OTU1)

#also generate metadata for the trimmed object
PA_metadata1<-sample_data(PA_physeq_trim1)
PA_metadata1<-data.frame(PA_metadata1)
PA_metadata1[,1:5]

# then generate dataset from physeq2.ord
PA_physeq2<-physeq2.ord
sig_taxa2 <- unlist(PA_list)
genus_vec2 <- as.vector(tax_table(PA_physeq2)[, "Genus"])
genus_vec2 %in% sig_taxa2
sig_taxa2 %in% genus_vec2
PA_physeq_trim2 <- prune_taxa(genus_vec2 %in% sig_taxa2, PA_physeq2)
PA_physeq_trim2<-aggregate_taxa(x = PA_physeq_trim2, level = "Genus")
view(otu_table(PA_physeq_trim2))

PA_OTU2<-otu_table(PA_physeq_trim2)
PA_OTU2<-data.frame(PA_OTU2)
#PA_OTU2<-t(PA_OTU)
PA_OTU2[1:5,1:5]
class(PA_OTU2)
rownames(PA_OTU2)

#also generate metadata for the trimmed object
PA_metadata2<-sample_data(PA_physeq_trim2)
PA_metadata2<-data.frame(PA_metadata2)
PA_metadata2[,1:5]


# merge both PA_OTUs
PA_OTU3<-merge(PA_OTU1,PA_OTU2, by = 0)
colnames(PA_OTU3) # check it has all the combined samples
view(PA_OTU3)
rownames(PA_OTU3)<-PA_OTU3[,1]
PA_OTU3<-PA_OTU3[,-1]
PA_OTU3[,1:3]
# merge both PA-metadatas
PA_metadata3 <- bind_rows(PA_metadata2, PA_metadata1)
rownames(PA_metadata3)
head(PA_metadata3)

PA_metadata3$Group<-paste(PA_metadata3$exp_group,PA_metadata3$milk_type)
PA_metadata3$Group<-str_remove_all(string = PA_metadata3$Group,pattern = " NA")
PA_metadata3$Group<-str_remove_all(string = PA_metadata3$Group,pattern = "NA ")
# had to do it twice to remove NA with the space before and aferwards
PA_metadata3$Group
# quick check
nrow(PA_metadata3)
ncol(PA_OTU3)
setdiff(rownames(PA_metadata3),colnames(PA_OTU3))


# PA Paenibacillus_J_366884 -----------------------------------------------
# dataset OTU and metadata should be prepped
# prepare dataframe of specific microbe
PA_OTU3.t<-t(PA_OTU3)
view(PA_OTU3.t)
PA_OTU3.t<-PA_OTU3.t[rownames(PA_metadata3), ]
rownames(PA_OTU3.t)
rownames(PA_metadata3)

padf.Paenibacillus_J_366884<-data.frame(PA_OTU3.t[,"Paenibacillus_J_366884"])
padf.Paenibacillus_J_366884$Group<-PA_metadata3$Group
colnames(padf.Paenibacillus_J_366884)[1] <- "Abundance"
print(padf.Paenibacillus_J_366884)

# run this for each individual taxa in the list
# Abundance = numeric value, Group = metadata 
padf_df.Paenibacillus_J_366884 <- padf.Paenibacillus_J_366884 %>%
  mutate(Status = ifelse(Abundance > 0, "Present", "Absent")) %>%
  group_by(Group, Status) %>%
  summarise(n = n()) %>%
  mutate(Percentage = n / sum(n))
padf_df.Paenibacillus_J_366884
padf_df.Paenibacillus_J_366884$Group<-as.character(padf_df.Paenibacillus_J_366884$Group)
padf_df.Paenibacillus_J_366884$Group <- gsub("H2O", "water", padf_df.Paenibacillus_J_366884$Group)
padf_df.Paenibacillus_J_366884$Group<-factor(x = padf_df.Paenibacillus_J_366884$Group,
                                             levels = c(
                                               "water","Milk","Milk_frass",
                                             "Skim_Milk","Skim_Milk_150",
                                             "Skim_Milk_powder","pre_feed",
                                             "BSFL","Lactose","Control"))


# Paenibacillus_J_366884 stacked prevalence plot
padf_plot_Paenibacillus_J_366884<-ggplot(padf_df.Paenibacillus_J_366884, aes(x = Group, y = Percentage, fill = Status)) +
  geom_bar(stat = "identity", width = 0.7) +
  # Customizing colors: typically blue for present, light grey for absent
  scale_fill_manual(values = c("Present" = "#fc8d62", "Absent" = "#c6cfe5")) +
  scale_y_continuous(labels = scales::percent) +
  labs(title = "Paenibacillus_J_366884 Prevelance",
      y = "Percentage of Samples") +
  geom_text(
    aes(label = n),
    position = position_stack(vjust = 0.5),
    size = 3
  ) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1, size = 6)) +
  theme(axis.title.x = element_blank())
  
padf_plot_Paenibacillus_J_366884

# PA Lactiplantibacillus -----------------------------------------------
# dataset OTU and metadata should be prepped
# prepare dataframe of specific microbe

padf.Lactiplantibacillus<-data.frame(PA_OTU3.t[,"Lactiplantibacillus"])
padf.Lactiplantibacillus$Group<-PA_metadata3$Group
colnames(padf.Lactiplantibacillus)[1] <- "Abundance"
print(padf.Lactiplantibacillus)

# run this for each individual taxa in the list
# Abundance = numeric value, Group = your metadata categories
padf_df.Lactiplantibacillus <- padf.Lactiplantibacillus %>%
  mutate(Status = ifelse(Abundance > 0, "Present", "Absent")) %>%
  group_by(Group, Status) %>%
  summarise(n = n()) %>%
  mutate(Percentage = n / sum(n))
padf_df.Lactiplantibacillus
padf_df.Lactiplantibacillus$Group<-as.character(padf_df.Lactiplantibacillus$Group)
padf_df.Lactiplantibacillus$Group <- gsub("H2O", "water", padf_df.Lactiplantibacillus$Group)
padf_df.Lactiplantibacillus$Group<-factor(x = padf_df.Lactiplantibacillus$Group,
                                             levels = c(
                                               "water","Milk","Milk_frass",
                                               "Skim_Milk","Skim_Milk_150",
                                               "Skim_Milk_powder","pre_feed",
                                               "BSFL","Lactose","Control"))


# Lactiplantibacillus stacked prevalence plot
padf_plot_Lactiplantibacillus<-ggplot(padf_df.Lactiplantibacillus, aes(x = Group, y = Percentage, fill = Status)) +
  geom_bar(stat = "identity", width = 0.7) +
  # Customizing colors: typically blue for present, light grey for absent
  scale_fill_manual(values = c("Present" = "#fc8d62", "Absent" = "#c6cfe5")) +
  scale_y_continuous(labels = scales::percent) +
  labs(title = "Lactiplantibacillus Prevelance",
       y = "Percentage of Samples") +
  geom_text(
    aes(label = n),
    position = position_stack(vjust = 0.5),
    size = 3
  ) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1, size = 6)) +
  theme(axis.title.x = element_blank())

padf_plot_Lactiplantibacillus

# PA Klebsiella_724518 -----------------------------------------------
# dataset OTU and metadata should be prepped
# prepare dataframe of specific microbe

padf.Klebsiella_724518<-data.frame(PA_OTU3.t[,"Klebsiella_724518"])
padf.Klebsiella_724518$Group<-PA_metadata3$Group
colnames(padf.Klebsiella_724518)[1] <- "Abundance"
print(padf.Klebsiella_724518)

# run this for each individual taxa in the list
# Abundance = numeric value, Group = your metadata categories
padf_df.Klebsiella_724518 <- padf.Klebsiella_724518 %>%
  mutate(Status = ifelse(Abundance > 0, "Present", "Absent")) %>%
  group_by(Group, Status) %>%
  summarise(n = n()) %>%
  mutate(Percentage = n / sum(n))
padf_df.Klebsiella_724518
padf_df.Klebsiella_724518$Group<-as.character(padf_df.Klebsiella_724518$Group)
padf_df.Klebsiella_724518$Group <- gsub("H2O", "water", padf_df.Klebsiella_724518$Group)
padf_df.Klebsiella_724518$Group<-factor(x = padf_df.Klebsiella_724518$Group,
                                          levels = c(
                                            "water","Milk","Milk_frass",
                                            "Skim_Milk","Skim_Milk_150",
                                            "Skim_Milk_powder","pre_feed",
                                            "BSFL","Lactose","Control"))


# Klebsiella_724518 stacked prevalence plot
padf_plot_Klebsiella_724518<-ggplot(padf_df.Klebsiella_724518, aes(x = Group, y = Percentage, fill = Status)) +
  geom_bar(stat = "identity", width = 0.7) +
  # Customizing colors: typically blue for present, light grey for absent
  scale_fill_manual(values = c("Present" = "#fc8d62", "Absent" = "#c6cfe5")) +
  scale_y_continuous(labels = scales::percent) +
  labs(title = "Klebsiella_724518 Prevelance",
       y = "Percentage of Samples") +
  geom_text(
    aes(label = n),
    position = position_stack(vjust = 0.5),
    size = 3
  ) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1, size = 6)) +
  theme(axis.title.x = element_blank())

padf_plot_Klebsiella_724518

# PA Enterococcus_A -----------------------------------------------
# dataset OTU and metadata should be prepped
# prepare dataframe of specific microbe

padf.Enterococcus_A<-data.frame(PA_OTU3.t[,"Enterococcus_A"])
padf.Enterococcus_A$Group<-PA_metadata3$Group
colnames(padf.Enterococcus_A)[1] <- "Abundance"
print(padf.Enterococcus_A)

# run this for each individual taxa in the list
# Abundance = numeric value, Group = your metadata categories
padf_df.Enterococcus_A <- padf.Enterococcus_A %>%
  mutate(Status = ifelse(Abundance > 0, "Present", "Absent")) %>%
  group_by(Group, Status) %>%
  summarise(n = n()) %>%
  mutate(Percentage = n / sum(n))
padf_df.Enterococcus_A
padf_df.Enterococcus_A$Group<-as.character(padf_df.Enterococcus_A$Group)
padf_df.Enterococcus_A$Group <- gsub("H2O", "water", padf_df.Enterococcus_A$Group)
padf_df.Enterococcus_A$Group<-factor(x = padf_df.Enterococcus_A$Group,
                                        levels = c(
                                          "water","Milk","Milk_frass",
                                          "Skim_Milk","Skim_Milk_150",
                                          "Skim_Milk_powder","pre_feed",
                                          "BSFL","Lactose","Control"))


# Enterococcus_A stacked prevalence plot
padf_plot_Enterococcus_A<-ggplot(padf_df.Enterococcus_A, aes(x = Group, y = Percentage, fill = Status)) +
  geom_bar(stat = "identity", width = 0.7) +
  # Customizing colors: typically blue for present, light grey for absent
  scale_fill_manual(values = c("Present" = "#fc8d62", "Absent" = "#c6cfe5")) +
  scale_y_continuous(labels = scales::percent) +
  labs(title = "Enterococcus_A Prevelance",
       y = "Percentage of Samples") +
  geom_text(
    aes(label = n),
    position = position_stack(vjust = 0.5),
    size = 3
  ) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1, size = 6)) +
  theme(axis.title.x = element_blank())

padf_plot_Enterococcus_A

# PA Oceanobacillus -----------------------------------------------
# dataset OTU and metadata should be prepped
# prepare dataframe of specific microbe

padf.Oceanobacillus<-data.frame(PA_OTU3.t[,"Oceanobacillus"])
padf.Oceanobacillus$Group<-PA_metadata3$Group
colnames(padf.Oceanobacillus)[1] <- "Abundance"
print(padf.Oceanobacillus)

# run this for each individual taxa in the list
# Abundance = numeric value, Group = your metadata categories
padf_df.Oceanobacillus <- padf.Oceanobacillus %>%
  mutate(Status = ifelse(Abundance > 0, "Present", "Absent")) %>%
  group_by(Group, Status) %>%
  summarise(n = n()) %>%
  mutate(Percentage = n / sum(n))
padf_df.Oceanobacillus
padf_df.Oceanobacillus$Group<-as.character(padf_df.Oceanobacillus$Group)
padf_df.Oceanobacillus$Group <- gsub("H2O", "water", padf_df.Oceanobacillus$Group)
padf_df.Oceanobacillus$Group<-factor(x = padf_df.Oceanobacillus$Group,
                                     levels = c(
                                       "water","Milk","Milk_frass",
                                       "Skim_Milk","Skim_Milk_150",
                                       "Skim_Milk_powder","pre_feed",
                                       "BSFL","Lactose","Control"))


# Oceanobacillus stacked prevalence plot
padf_plot_Oceanobacillus<-ggplot(padf_df.Oceanobacillus, aes(x = Group, y = Percentage, fill = Status)) +
  geom_bar(stat = "identity", width = 0.7) +
  # Customizing colors: typically blue for present, light grey for absent
  scale_fill_manual(values = c("Present" = "#fc8d62", "Absent" = "#c6cfe5")) +
  scale_y_continuous(labels = scales::percent) +
  labs(title = "Oceanobacillus Prevelance",
       y = "Percentage of Samples") +
  geom_text(
    aes(label = n),
    position = position_stack(vjust = 0.5),
    size = 3
  ) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1, size = 6)) +
  theme(axis.title.x = element_blank())

padf_plot_Oceanobacillus

# PA Morganella -----------------------------------------------
# dataset OTU and metadata should be prepped
# prepare dataframe of specific microbe

padf.Morganella<-data.frame(PA_OTU3.t[,"Morganella"])
padf.Morganella$Group<-PA_metadata3$Group
colnames(padf.Morganella)[1] <- "Abundance"
print(padf.Morganella)

# run this for each individual taxa in the list
# Abundance = numeric value, Group = your metadata categories
padf_df.Morganella <- padf.Morganella %>%
  mutate(Status = ifelse(Abundance > 0, "Present", "Absent")) %>%
  group_by(Group, Status) %>%
  summarise(n = n()) %>%
  mutate(Percentage = n / sum(n))
padf_df.Morganella
padf_df.Morganella$Group<-as.character(padf_df.Morganella$Group)
padf_df.Morganella$Group <- gsub("H2O", "water", padf_df.Morganella$Group)
padf_df.Morganella$Group<-factor(x = padf_df.Morganella$Group,
                                     levels = c(
                                       "water","Milk","Milk_frass",
                                       "Skim_Milk","Skim_Milk_150",
                                       "Skim_Milk_powder","pre_feed",
                                       "BSFL","Lactose","Control"))


# Morganella stacked prevalence plot
padf_plot_Morganella<-ggplot(padf_df.Morganella, aes(x = Group, y = Percentage, fill = Status)) +
  geom_bar(stat = "identity", width = 0.7) +
  # Customizing colors: typically blue for present, light grey for absent
  scale_fill_manual(values = c("Present" = "#fc8d62", "Absent" = "#c6cfe5")) +
  scale_y_continuous(labels = scales::percent) +
  labs(title = "Morganella Prevelance",
       y = "Percentage of Samples") +
  geom_text(
    aes(label = n),
    position = position_stack(vjust = 0.5),
    size = 3
  ) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1, size = 6)) +
  theme(axis.title.x = element_blank())

padf_plot_Morganella

# PA Clostridiales.?.? -----------------------------------------------
# dataset OTU and metadata should be prepped
# prepare dataframe of specific microbe

padf.Clostridiales....<-data.frame(PA_OTU3.t[,"Clostridiales.?.?"])
padf.Clostridiales....$Group<-PA_metadata3$Group
colnames(padf.Clostridiales....)[1] <- "Abundance"
print(padf.Clostridiales....)

# run this for each individual taxa in the list
# Abundance = numeric value, Group = your metadata categories
padf_df.Clostridiales.... <- padf.Clostridiales.... %>%
  mutate(Status = ifelse(Abundance > 0, "Present", "Absent")) %>%
  group_by(Group, Status) %>%
  summarise(n = n()) %>%
  mutate(Percentage = n / sum(n))
padf_df.Clostridiales....
padf_df.Clostridiales....$Group<-as.character(padf_df.Clostridiales....$Group)
padf_df.Clostridiales....$Group <- gsub("H2O", "water", padf_df.Clostridiales....$Group)
padf_df.Clostridiales....$Group<-factor(x = padf_df.Clostridiales....$Group,
                                 levels = c(
                                   "water","Milk","Milk_frass",
                                   "Skim_Milk","Skim_Milk_150",
                                   "Skim_Milk_powder","pre_feed",
                                   "BSFL","Lactose","Control"))


# Clostridiales.... stacked prevalence plot
padf_plot_Clostridiales....<-ggplot(padf_df.Clostridiales...., aes(x = Group, y = Percentage, fill = Status)) +
  geom_bar(stat = "identity", width = 0.7) +
  # Customizing colors: typically blue for present, light grey for absent
  scale_fill_manual(values = c("Present" = "#fc8d62", "Absent" = "#c6cfe5")) +
  scale_y_continuous(labels = scales::percent) +
  labs(title = "Clostridiales.?.? Prevelance",
       y = "Percentage of Samples") +
  geom_text(
    aes(label = n),
    position = position_stack(vjust = 0.5),
    size = 3
  ) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1, size = 6)) +
  theme(axis.title.x = element_blank())

padf_plot_Clostridiales....

# PA Enterococcus_F -----------------------------------------------
# dataset OTU and metadata should be prepped
# prepare dataframe of specific microbe

padf.Enterococcus_F<-data.frame(PA_OTU3.t[,"Enterococcus_F"])
padf.Enterococcus_F$Group<-PA_metadata3$Group
colnames(padf.Enterococcus_F)[1] <- "Abundance"
print(padf.Enterococcus_F)

# run this for each individual taxa in the list
# Abundance = numeric value, Group = your metadata categories
padf_df.Enterococcus_F <- padf.Enterococcus_F %>%
  mutate(Status = ifelse(Abundance > 0, "Present", "Absent")) %>%
  group_by(Group, Status) %>%
  summarise(n = n()) %>%
  mutate(Percentage = n / sum(n))
padf_df.Enterococcus_F
padf_df.Enterococcus_F$Group<-as.character(padf_df.Enterococcus_F$Group)
padf_df.Enterococcus_F$Group <- gsub("H2O", "water", padf_df.Enterococcus_F$Group)
padf_df.Enterococcus_F$Group<-factor(x = padf_df.Enterococcus_F$Group,
                                        levels = c(
                                          "water","Milk","Milk_frass",
                                          "Skim_Milk","Skim_Milk_150",
                                          "Skim_Milk_powder","pre_feed",
                                          "BSFL","Lactose","Control"))


# Enterococcus_F stacked prevalence plot
padf_plot_Enterococcus_F<-ggplot(padf_df.Enterococcus_F, aes(x = Group, y = Percentage, fill = Status)) +
  geom_bar(stat = "identity", width = 0.7) +
  # Customizing colors: typically blue for present, light grey for absent
  scale_fill_manual(values = c("Present" = "#fc8d62", "Absent" = "#c6cfe5")) +
  scale_y_continuous(labels = scales::percent) +
  labs(title = "Enterococcus_F Prevelance",
       y = "Percentage of Samples") +
  geom_text(
    aes(label = n),
    position = position_stack(vjust = 0.5),
    size = 3
  ) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1, size = 6)) +
  theme(axis.title.x = element_blank())

padf_plot_Enterococcus_F

# PA Enterococcus_H_360604 -----------------------------------------------
# dataset OTU and metadata should be prepped
# prepare dataframe of specific microbe

padf.Enterococcus_H_360604<-data.frame(PA_OTU3.t[,"Enterococcus_H_360604"])
padf.Enterococcus_H_360604$Group<-PA_metadata3$Group
colnames(padf.Enterococcus_H_360604)[1] <- "Abundance"
print(padf.Enterococcus_H_360604)

# run this for each individual taxa in the list
# Abundance = numeric value, Group = your metadata categories
padf_df.Enterococcus_H_360604 <- padf.Enterococcus_H_360604 %>%
  mutate(Status = ifelse(Abundance > 0, "Present", "Absent")) %>%
  group_by(Group, Status) %>%
  summarise(n = n()) %>%
  mutate(Percentage = n / sum(n))
padf_df.Enterococcus_H_360604
padf_df.Enterococcus_H_360604$Group<-as.character(padf_df.Enterococcus_H_360604$Group)
padf_df.Enterococcus_H_360604$Group <- gsub("H2O", "water", padf_df.Enterococcus_H_360604$Group)
padf_df.Enterococcus_H_360604$Group<-factor(x = padf_df.Enterococcus_H_360604$Group,
                                     levels = c(
                                       "water","Milk","Milk_frass",
                                       "Skim_Milk","Skim_Milk_150",
                                       "Skim_Milk_powder","pre_feed",
                                       "BSFL","Lactose","Control"))


# Enterococcus_H_360604 stacked prevalence plot
padf_plot_Enterococcus_H_360604<-ggplot(padf_df.Enterococcus_H_360604, aes(x = Group, y = Percentage, fill = Status)) +
  geom_bar(stat = "identity", width = 0.7) +
  # Customizing colors: typically blue for present, light grey for absent
  scale_fill_manual(values = c("Present" = "#fc8d62", "Absent" = "#c6cfe5")) +
  scale_y_continuous(labels = scales::percent) +
  labs(title = "Enterococcus_H_360604 Prevelance",
       y = "Percentage of Samples") +
  geom_text(
    aes(label = n),
    position = position_stack(vjust = 0.5),
    size = 3
  ) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1, size = 6)) +
  theme(axis.title.x = element_blank())

padf_plot_Enterococcus_H_360604

# PA Clostridioides_A -----------------------------------------------
# dataset OTU and metadata should be prepped
# prepare dataframe of specific microbe

padf.Clostridioides_A<-data.frame(PA_OTU3.t[,"Clostridioides_A"])
padf.Clostridioides_A$Group<-PA_metadata3$Group
colnames(padf.Clostridioides_A)[1] <- "Abundance"
print(padf.Clostridioides_A)

# run this for each individual taxa in the list
# Abundance = numeric value, Group = your metadata categories
padf_df.Clostridioides_A <- padf.Clostridioides_A %>%
  mutate(Status = ifelse(Abundance > 0, "Present", "Absent")) %>%
  group_by(Group, Status) %>%
  summarise(n = n()) %>%
  mutate(Percentage = n / sum(n))
padf_df.Clostridioides_A
padf_df.Clostridioides_A$Group<-as.character(padf_df.Clostridioides_A$Group)
padf_df.Clostridioides_A$Group <- gsub("H2O", "water", padf_df.Clostridioides_A$Group)
padf_df.Clostridioides_A$Group<-factor(x = padf_df.Clostridioides_A$Group,
                                            levels = c(
                                              "water","Milk","Milk_frass",
                                              "Skim_Milk","Skim_Milk_150",
                                              "Skim_Milk_powder","pre_feed",
                                              "BSFL","Lactose","Control"))


# Clostridioides_A stacked prevalence plot
padf_plot_Clostridioides_A<-ggplot(padf_df.Clostridioides_A, aes(x = Group, y = Percentage, fill = Status)) +
  geom_bar(stat = "identity", width = 0.7) +
  # Customizing colors: typically blue for present, light grey for absent
  scale_fill_manual(values = c("Present" = "#fc8d62", "Absent" = "#c6cfe5")) +
  scale_y_continuous(labels = scales::percent) +
  labs(title = "Clostridioides_A Prevelance",
       y = "Percentage of Samples") +
  geom_text(
    aes(label = n),
    position = position_stack(vjust = 0.5),
    size = 3
  ) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1, size = 6)) +
  theme(axis.title.x = element_blank())

padf_plot_Clostridioides_A

# PA Coprenecus -----------------------------------------------
# dataset OTU and metadata should be prepped
# prepare dataframe of specific microbe

padf.Coprenecus<-data.frame(PA_OTU3.t[,"Coprenecus"])
padf.Coprenecus$Group<-PA_metadata3$Group
colnames(padf.Coprenecus)[1] <- "Abundance"
print(padf.Coprenecus)

# run this for each individual taxa in the list
# Abundance = numeric value, Group = your metadata categories
padf_df.Coprenecus <- padf.Coprenecus %>%
  mutate(Status = ifelse(Abundance > 0, "Present", "Absent")) %>%
  group_by(Group, Status) %>%
  summarise(n = n()) %>%
  mutate(Percentage = n / sum(n))
padf_df.Coprenecus
padf_df.Coprenecus$Group<-as.character(padf_df.Coprenecus$Group)
padf_df.Coprenecus$Group <- gsub("H2O", "water", padf_df.Coprenecus$Group)
padf_df.Coprenecus$Group<-factor(x = padf_df.Coprenecus$Group,
                                       levels = c(
                                         "water","Milk","Milk_frass",
                                         "Skim_Milk","Skim_Milk_150",
                                         "Skim_Milk_powder","pre_feed",
                                         "BSFL","Lactose","Control"))


# Coprenecus stacked prevalence plot
padf_plot_Coprenecus<-ggplot(padf_df.Coprenecus, aes(x = Group, y = Percentage, fill = Status)) +
  geom_bar(stat = "identity", width = 0.7) +
  # Customizing colors: typically blue for present, light grey for absent
  scale_fill_manual(values = c("Present" = "#fc8d62", "Absent" = "#c6cfe5")) +
  scale_y_continuous(labels = scales::percent) +
  labs(title = "Coprenecus Prevelance",
       y = "Percentage of Samples") +
  geom_text(
    aes(label = n),
    position = position_stack(vjust = 0.5),
    size = 3
  ) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1, size = 6)) +
  theme(axis.title.x = element_blank())

padf_plot_Coprenecus


# combined PA plots -------------------------------------------------------
# 11 plots
padf_combined_plot<-((
padf_plot_Clostridiales....|
padf_plot_Clostridioides_A|
padf_plot_Coprenecus)) /
(padf_plot_Enterococcus_A|
padf_plot_Enterococcus_F|
padf_plot_Enterococcus_H_360604) /
(padf_plot_Klebsiella_724518|
padf_plot_Lactiplantibacillus|
padf_plot_Morganella) /
(padf_plot_Oceanobacillus|
padf_plot_Paenibacillus_J_366884 |
plot_spacer())
)
padf_combined_plot
