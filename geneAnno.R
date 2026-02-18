library(reshape2)
library(ggplot2)

my.clinical <- function()
{
	id_clinical=read.delim("als_id_clinical.tsv",header=F,stringsAsFactors=F)
	colnames(id_clinical)=c("ID","Individual","TargetID","Gender","Cogdx","Cogdx2","FTD","Age","Tissue","RIN","PMI","C9expansion")
	id_clinical$Cogdx[grepl("ALS Spectrum MND",id_clinical$Cogdx)]="ALS"
	id_clinical$Cogdx[id_clinical$Cogdx=="Non-Neurological Control"]="Normal"
	id_clinical$Cogdx[grepl("Other",id_clinical$Cogdx)]="Other"
	id_clinical$Cogdx=factor(id_clinical$Cogdx,levels=c("Normal","ALS","Other"))
	id_clinical$ID=as.character(id_clinical$ID)
	id_clinical$Age[id_clinical$Age=="90 or Older"]=90
	id_clinical$Age=as.numeric(id_clinical$Age)
	id_clinical$Tissue=gsub("-","",id_clinical$Tissue)
	id_clinical$Tissue[id_clinical$Tissue=="cerebellum"]="Cerebellum"
	id_clinical$Tissue=factor(id_clinical$Tissue)
	id_clinical$RIN=as.numeric(id_clinical$RIN)
	id_clinical$PMI=as.numeric(id_clinical$PMI)
	id_clinical$Gender=factor(id_clinical$Gender,levels=c("Female","Male"))
	id_clinical$C9expansion=factor(id_clinical$C9expansion,levels=c("Yes","No"))
	id_clinical=id_clinical[order(id_clinical$ID),]
	id_clinical
}

my.summary <- function(input_tsv,output_header)
{
	input=read.delim(input_tsv,header=F,stringsAsFactors=F)
	colnames(input)=c("Chr","Pos","Ref","Alt","Ref_num","Alt_num","ID")
	input$MAF=input$Alt_num/(input$Ref_num+input$Alt_num)
	
	id_clinical=my.clinical()
	id_clinical$Tissue=factor(id_clinical$Tissue,levels=c("Cerebellum","CortexFrontal","CortexMotorLateral","CortexMotorMedial","CortexOccipital","SpinalCordCervical","SpinalCordLumbar","SpinalCordThoracic"))
	id_clinical=id_clinical[!is.na(id_clinical$Tissue),]
	# exclude germline mutation samples
	id_excluded=read.delim("als.germline.id",header=F,stringsAsFactors=F)
	id_clinical=id_clinical[!id_clinical$ID %in% id_excluded$V1,]
	id_clinical=id_clinical[id_clinical$C9expansion=="No"|is.na(id_clinical$C9expansion),]
	
	id_coverage=read.delim("als_id_coverage.tsv",header=F,stringsAsFactors=F)
	colnames(id_coverage)=c("ID","Depth","Coverage")
	# the proportion of bases covered by 10 or more reads
	
	gene_anno=read.delim("als.all_candidate.gene_anno.junho.tsv",header=F,stringsAsFactors=F)
	colnames(gene_anno)=c("Chr","Pos","Ref","Alt","Symbol","Type","Change","Impact","Impact_Junho")
	gene_anno$Impact_Junho[gene_anno$Impact_Junho==TRUE]="deleterious"
	gene_anno$Impact_Junho[gene_anno$Impact_Junho==FALSE]="neutral"
	
	print(table(id_clinical$Cogdx))
	print(table(id_clinical$Tissue,id_clinical$Cogdx))
	
	merged=merge(merge(gene_anno,input,by=c("Chr","Pos","Ref","Alt")),id_clinical,by="ID")
	print(table(merged$Tissue,merged$Cogdx))
	print(table(merged$Tissue[which(merged$Impact_Junho=="deleterious")],merged$Cogdx[which(merged$Impact_Junho=="deleterious")]))
	
	deduped1=unique(merged[,-c(2:13)])
	print(table(deduped1$Tissue,deduped1$Cogdx))
	deduped2=unique(merged[which(merged$Impact_Junho=="deleterious"),-c(2:13)])
	print(table(deduped2$Tissue,deduped2$Cogdx))
	
	write.table(merged,file=sprintf("%s.gene_anno.tsv",output_header),quote=F,sep="\t",row.names=F)
	
	id_clinical_freq=merge(merge(id_clinical,as.data.frame(table(merged$ID)),all.x=T,by.x="ID",by.y="Var1"),as.data.frame(table(merged$ID[merged$Impact_Junho=="deleterious"])),all.x=T,by.x="ID",by.y="Var1")
	colnames(id_clinical_freq)[(ncol(id_clinical_freq)-1):ncol(id_clinical_freq)]=c("Freq","Freq_del")
	final=merge(id_clinical_freq,id_coverage,by="ID")
	final$Freq[is.na(final$Freq)]=0
	final$Freq_del[is.na(final$Freq_del)]=0
	final$Rate=final$Freq/final$Coverage
	final$Rate_del=final$Freq_del/final$Coverage
	final=final[!is.na(final$Cogdx),]
	
	write.table(final,file=sprintf("%s.summary.tsv",output_header),quote=F,sep="\t",row.names=F)

	rate_table=cbind(melt(table(merged$Cogdx)),table(merged$Cogdx[which(merged$Impact_Junho=="deleterious")]),table(id_clinical$Cogdx),aggregate(Coverage ~ Cogdx,merge(id_clinical,id_coverage),FUN=sum))[,c(1:2,4,6,8)]
	colnames(rate_table)=c("Cogdx","Count1","Count2","Total","Coverage")
	rate_table$Rate1=rate_table$Count1/rate_table$Coverage
	rate_table$Rate1_LB=sapply(1:nrow(rate_table),function(x){prop.test(rate_table$Count1[x],rate_table$Coverage[x])$conf.int[1]})
	rate_table$Rate1_UB=sapply(1:nrow(rate_table),function(x){prop.test(rate_table$Count1[x],rate_table$Coverage[x])$conf.int[2]})
	rate_table$Rate2=rate_table$Count2/rate_table$Coverage
	rate_table$Rate2_LB=sapply(1:nrow(rate_table),function(x){prop.test(rate_table$Count2[x],rate_table$Coverage[x])$conf.int[1]})
	rate_table$Rate2_UB=sapply(1:nrow(rate_table),function(x){prop.test(rate_table$Count2[x],rate_table$Coverage[x])$conf.int[2]})
	
	print(prop.test(c(rate_table$Count1[1],rate_table$Count1[2]),c(rate_table$Coverage[1],rate_table$Coverage[2])))
	
	print(prop.test(c(rate_table$Count2[1],rate_table$Count2[2]),c(rate_table$Coverage[1],rate_table$Coverage[2])))
	
	pdf(sprintf("%s.1.pdf",output_header),width=8,height=6)
	
	p <- ggplot(rate_table[rate_table$Cogdx!="Other",],aes(x=Cogdx,y=Rate1,fill=Cogdx))
	print(p + geom_bar(stat="identity",color="black") + geom_errorbar(aes(ymin=Rate1_LB,ymax=Rate1_UB),width=0.2) + scale_fill_manual(values=c("royalblue1","indianred3")) + theme(text=element_text(size=15)) + ylab("Somatic mutation rate per bp"))
	p <- ggplot(rate_table[rate_table$Cogdx!="Other",],aes(x=Cogdx,y=Rate2,fill=Cogdx))
	print(p + geom_bar(stat="identity",color="black") + geom_errorbar(aes(ymin=Rate2_LB,ymax=Rate2_UB),width=0.2) + scale_fill_manual(values=c("royalblue1","indianred3")) + theme(text=element_text(size=15)) + ylab("Deleterious somatic mutation rate per bp"))
	
	dev.off()
	
	rate_table_tissue=cbind(melt(table(merged$Tissue,merged$Cogdx)),table(merged$Tissue[which(merged$Impact_Junho=="deleterious")],merged$Cogdx[which(merged$Impact_Junho=="deleterious")]),table(id_clinical$Tissue,id_clinical$Cogdx),aggregate(Coverage ~ Tissue + Cogdx,merge(id_clinical,id_coverage),FUN=sum))[,c(1:3,6,9,12)]
	colnames(rate_table_tissue)=c("Tissue","Cogdx","Count1","Count2","Total","Coverage")
	rate_table_tissue$Rate1=rate_table_tissue$Count1/rate_table_tissue$Coverage
	rate_table_tissue$Rate1_LB=sapply(1:nrow(rate_table_tissue),function(x){prop.test(rate_table_tissue$Count1[x],rate_table_tissue$Coverage[x])$conf.int[1]})
	rate_table_tissue$Rate1_UB=sapply(1:nrow(rate_table_tissue),function(x){prop.test(rate_table_tissue$Count1[x],rate_table_tissue$Coverage[x])$conf.int[2]})
	rate_table_tissue$Rate2=rate_table_tissue$Count2/rate_table_tissue$Coverage
	rate_table_tissue$Rate2_LB=sapply(1:nrow(rate_table_tissue),function(x){prop.test(rate_table_tissue$Count2[x],rate_table_tissue$Coverage[x])$conf.int[1]})
	rate_table_tissue$Rate2_UB=sapply(1:nrow(rate_table_tissue),function(x){prop.test(rate_table_tissue$Count2[x],rate_table_tissue$Coverage[x])$conf.int[2]})
		
	pdf(sprintf("%s.2.pdf",output_header),width=15,height=6)
	
	p <- ggplot(rate_table_tissue[rate_table_tissue$Cogdx!="Other",],aes(x=Cogdx,y=Rate1,fill=Cogdx))
	print(p + geom_bar(stat="identity",color="black") + geom_errorbar(aes(ymin=Rate1_LB,ymax=Rate1_UB),width=0.2) + scale_fill_manual(values=c("royalblue1","indianred3")) + theme(text=element_text(size=15)) + ylab("Somatic mutation rate per bp") + facet_grid(. ~ Tissue))
	p <- ggplot(rate_table_tissue[rate_table_tissue$Cogdx!="Other",],aes(x=Cogdx,y=Rate2,fill=Cogdx))
	print(p + geom_bar(stat="identity",color="black") + geom_errorbar(aes(ymin=Rate2_LB,ymax=Rate2_UB),width=0.2) + scale_fill_manual(values=c("royalblue1","indianred3","darkorchid1")) + theme(text=element_text(size=15)) + ylab("Deleterious somatic mutation rate per bp") + facet_grid(. ~ Tissue))
		
	dev.off()

	deduped=unique(merged[,c(2:5,10,14:20,23,24)])
	print(table(deduped$Cogdx))
	print(table(deduped$Cogdx[deduped$Impact_Junho=="deleterious"]))
	
	individual_clinical=merge(unique(id_clinical[-c(1,9,10)]),as.data.frame(table(id_clinical$Individual)),by.x="Individual",by.y="Var1")
	colnames(individual_clinical)[ncol(individual_clinical)]="Tissue_num"
	individual_coverage=merge(aggregate(Depth ~ Individual,merge(id_clinical,id_coverage),FUN=sum),aggregate(Coverage ~ Individual,merge(id_clinical,id_coverage),FUN=sum))
	
	individual_clinical_freq=merge(merge(individual_clinical,as.data.frame(table(deduped$Individual)),all.x=T,by.x="Individual",by.y="Var1"),as.data.frame(table(deduped$Individual[deduped$Impact_Junho=="deleterious"])),all.x=T,by.x="Individual",by.y="Var1")
	colnames(individual_clinical_freq)[(ncol(individual_clinical_freq)-1):ncol(individual_clinical_freq)]=c("Freq","Freq_del")
	final2=merge(individual_clinical_freq,individual_coverage,by="Individual")
	final2$Freq[is.na(final2$Freq)]=0
	final2$Freq_del[is.na(final2$Freq_del)]=0
	final2=final2[!is.na(final2$Cogdx),]
	
	model1=lm(Freq ~ Cogdx + Gender + scale(Age) + scale(Depth) + scale(PMI),final2[final2$Cogdx!="Other",])
	model2=lm(Freq_del ~ Cogdx + Gender + scale(Age) + scale(Depth) + scale(PMI),final2[final2$Cogdx!="Other",])
	print(summary(model1))
	print(summary(model2))
	
	ready1=data.frame(coef(summary(model1)))[-1,]
	colnames(ready1)=c("Estimate","SE","Tvalue","Pvalue")
	ready1$Coefficient=factor(rownames(ready1),levels=rev(rownames(ready1)))
	ready1$LowCI=ready1$Estimate-ready1$SE*2
	ready1$HighCI=ready1$Estimate+ready1$SE*2

	ready2=data.frame(coef(summary(model2)))[-1,]
	colnames(ready2)=c("Estimate","SE","Tvalue","Pvalue")
	ready2$Coefficient=factor(rownames(ready2),levels=rev(rownames(ready2)))
	ready2$LowCI=ready2$Estimate-ready2$SE*2
	ready2$HighCI=ready2$Estimate+ready2$SE*2

	pdf(sprintf("%s.3.pdf",output_header),width=3.5,height=5)
	
	p <- ggplot(ready1,aes(x=Coefficient,y=Estimate))
	print(p + geom_errorbar(aes(ymin=LowCI,ymax=HighCI),width=0.2) + geom_point(shape=16,size=3,fill="white") + geom_hline(yintercept=0,linetype="dashed") + scale_fill_discrete(name="") + xlab("") + ylab("Estimate") + coord_flip() + theme_classic() + theme(text=element_text(size=12)) + ggtitle("All mutations"))
	p <- ggplot(ready2,aes(x=Coefficient,y=Estimate))
	print(p + geom_errorbar(aes(ymin=LowCI,ymax=HighCI),width=0.2) + geom_point(shape=16,size=3,fill="white") + geom_hline(yintercept=0,linetype="dashed") + scale_fill_discrete(name="") + xlab("") + ylab("Estimate") + coord_flip() + theme_classic() + theme(text=element_text(size=12)) + ggtitle("Deleterious mutations"))
	
	dev.off()
}

my.summary("als_strict.mosaic.tsv","als_strict.mosaic")
