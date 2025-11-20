source('/tmpdata/LyuLin/script/AnTuDatabase/AnTuDatabase_core.R')
library(dplyr)
library(ggplot2)
library(ggsci)
library(cowplot)

# 2025.10.28
table_test<-readKraken2Result('/tmpdata/LyuLin/analysis/AnTuDatabase/kraken2results/嗜麦芽窄食单胞菌.Taxid_40324_GCF_000455625.1_1_10000.bwa.read1.tsv')
summariseKrakenResult(table_test,int.groundTruthTaxid = 40324)

setwd('/tmpdata/LyuLin/analysis/AnTuDatabase/kraken2results/')
files<-list.files('/tmpdata/LyuLin/analysis/AnTuDatabase/kraken2results/') %>% grep("Taxid",.,value = T)
#all.result=NULL
for (this.file in files[16:30]) {
  table_test=readKraken2Result(this.file)
  if(is.null(all.result)){
    all.result=summariseResult(table_test,char.method = "kraken",int.groundTruthTaxid=getField(this.file,"_",2))
  }else{
    this.result=summariseResult(table_test,char.method = "kraken",int.groundTruthTaxid=getField(this.file,"_",2))
    all.result=rbind(all.result,this.result)
  }
}
all.result$source_id<-getField(files,"_",c(3,4))
all.result$source_id<-gsub("_1","",all.result$source_id)

#taxid2name<-c("40324"="嗜麦芽窄食单胞菌","2955291"="甲型流感病毒","1280"="金黄色葡萄球菌")
#taxid2name<-c("40324"="S. maltophilia","2955291"="Influenza A virus","1280"="S. aureus")
#all.result$name<-taxid2name[as.character(all.result$trueTaxid)]

sequence_meta<-read.delim('/tmpdata2/郑州安图生物-mNGS/batch2@simulation.data/simulation.meta.new.tsv',header = T)
sequence_meta<-sequence_meta[c("安图ID","in.kraken2.database","Chinese.name")]
colnames(sequence_meta)[1]<-"source_id"
all.result<-left_join(all.result,sequence_meta)


ggplot(all.result)+geom_boxplot(aes(x=Chinese.name,y=proportion.classified,fill=in.kraken2.database))+
  geom_hline(yintercept=0.9,linetype="dashed",color="red")+
  theme_classic(base_size = 12)+theme(axis.text.x = element_text(angle=60,hjust=1))+xlab("")+
  ylab("proportion of classified\nsimulated read")+labs(fill="in database")+scale_y_continuous(limits=c(0,1),n.breaks = 10)

ggplot(all.result)+geom_boxplot(aes(x=Chinese.name,y=proportion.genusLevel,fill=in.kraken2.database))+
  geom_hline(yintercept=0.9,linetype="dashed",color="red")+
  theme_classic(base_size = 12)+theme(axis.text.x = element_text(angle=60,hjust=1))+xlab("")+
  ylab("proportion of genus level\nsimulated read")+labs(fill="in database")+scale_y_continuous(limits=c(0,1),n.breaks = 10)

ggplot(all.result)+geom_boxplot(aes(x=Chinese.name,y=accuracy,fill=in.kraken2.database))+
  geom_hline(yintercept=0.9,linetype="dashed",color="red")+
  theme_classic(base_size = 12)+theme(axis.text.x = element_text(angle=60,hjust=1))+xlab("")+
  ylab("accuracy")+labs(fill="in database")+scale_y_continuous(limits=c(0,1),n.breaks = 10)

ggplot(all.result)+geom_boxplot(aes(x=Chinese.name,y=sensitivity,fill=in.kraken2.database))+
  geom_hline(yintercept=0.9,linetype="dashed",color="red")+
  theme_classic(base_size = 12)+theme(axis.text.x = element_text(angle=60,hjust=1))+xlab("")+
  ylab("sensitivity")+labs(fill="in database")+scale_y_continuous(limits=c(0,1),n.breaks = 10)

saveRDS(all.result,"/tmpdata/LyuLin/analysis/AnTuDatabase/kraken.summarise.rds")

# 2025.10.30
table_test<-readBlastResult(char.path='/tmpdata/LyuLin/analysis/AnTuDatabase/blastResults/甲型流感病毒.Taxid_2955291_LC699142.1_1_10000.bwa.read1.tsv',
                            char.raw.fasta.path = '/tmpdata2/郑州安图生物-mNGS/batch2@simulation.data/甲流_金葡_嗜麦芽.simulation_data/FASTA/甲型流感病毒.Taxid_2955291_LC699142.1_1_10000.bwa.read1.fasta')
summariseResult(table_test,"blast",int.groundTruthTaxid = 40324)
setwd('/tmpdata/LyuLin/analysis/AnTuDatabase/blastResults/')
files<-list.files('/tmpdata/LyuLin/analysis/AnTuDatabase/blastResults/') %>% grep("Taxid",.,value = T)
all.result.blast=NULL
for (this.file in files[15:30]) {
  fasta.file=gsub(".tsv",".fasta",this.file)
  table_test=readBlastResult(this.file,file.path('/tmpdata2/郑州安图生物-mNGS/batch2@simulation.data/甲流_金葡_嗜麦芽.simulation_data/FASTA',fasta.file))
  if(is.null(all.result.blast)){
    all.result.blast=summariseResult(table_test,"blast",int.groundTruthTaxid=getField(this.file,"_",2))
  }else{
    this.result=summariseResult(table_test,"blast",int.groundTruthTaxid=getField(this.file,"_",2))
    all.result.blast=rbind(all.result.blast,this.result)
  }
}
all.result.blast$source_id<-getField(files,"_",c(3,4))
all.result.blast$source_id<-gsub("_1","",all.result.blast$source_id)

sequence_meta<-read.delim('/tmpdata2/郑州安图生物-mNGS/batch2@simulation.data/simulation.meta.new.tsv',header = T)
sequence_meta<-sequence_meta[c("安图ID","in.NT.database","Chinese.name")]
colnames(sequence_meta)[1]<-"source_id"
all.result.blast<-left_join(all.result.blast,sequence_meta)


ggplot(all.result.blast)+geom_boxplot(aes(x=Chinese.name,y=proportion.classified,fill=in.NT.database))+
  theme_classic(base_size = 12)+theme(axis.text.x = element_text(angle=60,hjust=1))+xlab("")+
  ylab("proportion of classified\nsimulated read")+labs(fill="in database")+
  geom_hline(yintercept=0.9,linetype="dashed",color="red")+
  scale_y_continuous(limits=c(0,1),n.breaks = 10)

ggplot(all.result.blast)+geom_boxplot(aes(x=Chinese.name,y=proportion.genusLevel,fill=in.NT.database))+
  theme_classic(base_size = 12)+theme(axis.text.x = element_text(angle=60,hjust=1))+xlab("")+
  ylab("proportion of genus level\nsimulated read")+labs(fill="in database")+
  geom_hline(yintercept=0.9,linetype="dashed",color="red")+
  scale_y_continuous(limits=c(0,1),n.breaks = 10)

ggplot(all.result.blast)+geom_boxplot(aes(x=Chinese.name,y=accuracy,fill=in.NT.database))+
  theme_classic(base_size = 12)+theme(axis.text.x = element_text(angle=60,hjust=1))+xlab("")+
  ylab("accuracy")+labs(fill="in database")+
  geom_hline(yintercept=0.9,linetype="dashed",color="red")+
  scale_y_continuous(limits=c(0,1),n.breaks = 10)

ggplot(all.result.blast)+geom_boxplot(aes(x=Chinese.name,y=sensitivity,fill=in.NT.database))+
  theme_classic(base_size = 12)+theme(axis.text.x = element_text(angle=60,hjust=1))+xlab("")+
  ylab("sensitivity")+labs(fill="in database")+
  geom_hline(yintercept=0.9,linetype="dashed",color="red")+
  scale_y_continuous(limits=c(0,1),n.breaks = 10)

saveRDS(all.result.blast,"/tmpdata/LyuLin/analysis/AnTuDatabase/blast.summarise.rds")

# 'no rank' is very problematic we need to construct a table for those taxid from 'no rank' to a known taxa level taxid

# 2025.11.11
# cat1A data, blast results
testResults<-readAllBlastResult(char.blast.out.dir ='/tmpdata/LyuLin/analysis/AnTuDatabase/blastResults/',
                                 char.fasta.dir = '/tmpdata2/郑州安图生物-mNGS/batch1@cat1AB/cat1A/FASTA/',"Taxid_2697049")
plotSummarise(testResults$summarise,"BLAST\nTaxid_2697049\nSARS-COV-2")
testResults<-readAllKrakenResult(char.out.dir ="/tmpdata/LyuLin/analysis/AnTuDatabase/kraken2results2/",
                                 char.pattern = "2697049_2901879_10_100.fq")
plotSummarise(testResults$summarise,"Kraken2\nTaxid_2697049\nSARS-COV-2")
classification(1396,db="ncbi")
plotSummarise(testResults$summarise,"Taxid_102793\nInfluenza A virus\nserotype H5N1")
plotSummarise(testResults$summarise,"Taxid_10515\nHuman adenovirus 2")
plotSummarise(testResults$summarise,"Taxid_10519\nHuman adenovirus 7")
plotSummarise(testResults$summarise,"Taxid_2098\nMetamycoplasma hominis")
plotSummarise(testResults$summarise,"Taxid_2104\nMycoplasmoides pneumoniae")
plotSummarise(testResults$summarise,"Taxid_45659\nHuman adenovirus B3")
plotSummarise(testResults$summarise,"Taxid_2697049\nSARS-COV-2")
plotSummarise(testResults$summarise,"Taxid_936053\nRhizopus delemar")

testResults2<-readBlastResult(char.path = '/tmpdata/LyuLin/analysis/AnTuDatabase/blastResults/Taxid_102793_KU971615.1_1_10000.bwa.read1.tsv',
                char.raw.fasta.path = '/tmpdata2/郑州安图生物-mNGS/batch1@cat1AB/cat1A/FASTA/Taxid_102793_KU971615.1_1_10000.bwa.read1.fasta')

summariseResult(testResults,char.method = "kraken",int.groundTruthTaxid = 2697049)


# 2025.11.20
# Streptococcus pneumoniae: 1313
testResults1313<-readAllKrakenResult(char.out.dir ="/tmpdata/LyuLin/analysis/AnTuDatabase/kraken2results/",
                                 char.pattern = "Taxid_1313")
plotSummarise(testResults1313$summarise,"Kraken2\nTaxid_1313\nStreptococcus pneumoniae")
testResults1313b<-readAllBlastResult(char.blast.out.dir ="/tmpdata/LyuLin/analysis/AnTuDatabase/blastResults/",
                                     char.fasta.dir = "/tmpdata2/郑州安图生物-mNGS/batch1@cat1AB/cat1A/FASTA/",
                                     char.pattern = "Taxid_1313")
plotSummarise(testResults1313b$summarise,"Blast\nTaxid_1313\nStreptococcus pneumoniae")


testResults1314<-readAllKrakenResult(char.out.dir ="/tmpdata/LyuLin/analysis/AnTuDatabase/kraken2results/",
                                 char.pattern = "Taxid_1314")
plotSummarise(testResults1314$summarise,"Taxid_1314\nStreptococcus pyogenes")

testResults5476<-readAllKrakenResult(char.out.dir ="/tmpdata/LyuLin/analysis/AnTuDatabase/kraken2results/",
                                     char.pattern = "Taxid_5476")
plotSummarise(testResults5476$summarise,"Taxid_5476\nCandida albicans")
testResults5476$raw[,c("adj.rank","adj.taxid")] %>% table() %>% as.data.frame() %>% arrange(Freq) %>% tail()

testResults5061<-readAllKrakenResult(char.out.dir ="/tmpdata/LyuLin/analysis/AnTuDatabase/kraken2results/",
                                     char.pattern = "Taxid_5061")
plotSummarise(testResults5061$summarise,"Taxid_5061\nAspergillus niger")
testResults5061$raw[,c("adj.rank","adj.taxid")] %>% table() %>% as.data.frame() %>% arrange(Freq) %>% tail()
classification(1069201,db="ncbi")

testResults5059<-readAllKrakenResult(char.out.dir ="/tmpdata/LyuLin/analysis/AnTuDatabase/kraken2results/",
                                     char.pattern = "Taxid_5059")
plotSummarise(testResults5059$summarise,"Taxid_5059\nAspergillus flavus")
testResults5059$raw[,c("adj.rank","adj.taxid")] %>% table() %>% as.data.frame() %>% arrange(Freq) %>% tail()
classification(5062,db="ncbi")

testResults615<-readAllKrakenResult(char.out.dir ="/tmpdata/LyuLin/analysis/AnTuDatabase/kraken2results/",
                                     char.pattern = "Taxid_615")
plotSummarise(testResults615$summarise,"Taxid_615\nSerratia marcescens")
testResults615$raw[,c("adj.rank","adj.taxid")] %>% table() %>% as.data.frame() %>% arrange(Freq) %>% tail()


testResults727<-readAllKrakenResult(char.out.dir ="/tmpdata/LyuLin/analysis/AnTuDatabase/kraken2results/",
                                     char.pattern = "Taxid_727")
plotSummarise(testResults727$summarise,"Taxid_727\nHaemophilus influenzae")
testResults727$raw[,c("adj.rank","adj.taxid")] %>% table() %>% as.data.frame() %>% arrange(Freq) %>% tail()
classification(5062,db="ncbi")

# cat1B data
