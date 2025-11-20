# install.packages("taxize")
library(taxize)
library(dplyr)
library(ggplot2)
library(tidyverse)

taxid2taxlevel_filepath='/tmpdata/LyuLin/script/AnTuDatabase/taxid2taxclass.tsv'
taxid2htaxid_filepath='/tmpdata/LyuLin/script/AnTuDatabase/taxid2higherTaxid.tsv'
noRank2stdtaxid_filepath='/tmpdata/LyuLin/script/AnTuDatabase/noRank2stdTaxid.tsv'

DB_INFO='/tmpdata/LyuLin/analysis/AnTuDatabase/checkdb.tsv'

DB_INFO<-read.delim(DB_INFO,header = F,col.names = c("file","in.blast.db","in.kraken.db"))
DB_INFO$seqid<-DB_INFO$file %>% getField(.,"_",c(3,4)) %>% gsub("_1","",.)
DB_INFO$file<-NULL

# block1
## a block of code creating taxid -> taxrank mappings
# block1 start
taxid2taxlevels<-read.delim(taxid2taxlevel_filepath,header=F,col.names=c("taxid","rank"))
taxid2taxlevels.ids<-taxid2taxlevels$taxid
taxid2taxlevels.ids<-c(taxid2taxlevels.ids,0)
taxid2taxlevels<-taxid2taxlevels$rank
taxid2taxlevels<-c(taxid2taxlevels,"unclassified")
names(taxid2taxlevels)<-taxid2taxlevels.ids
rm(taxid2taxlevels.ids)
# block1 end

# block2
## a block of code creating taxid -> higherRankTaxid mappings
# block2 start
taxid2htaxid<-read.delim(taxid2htaxid_filepath,header=F,col.names=c("taxid","htaxid"))
taxid2htaxid$htaxid<-as.character(taxid2htaxid$htaxid)
taxid2htaxid$taxid<-as.character(taxid2htaxid$taxid)
htaxids<-taxid2htaxid$htaxid
names(htaxids)<-taxid2htaxid$taxid
taxid2htaxid<-htaxids
rm(htaxids)
# block2 end

# block3
## a block of code creating no rank taxid -> nearest standard tax level mappings
stdtaxids=NULL
if(file.exists(noRank2stdtaxid_filepath)){
  noRank2stdtaxid=read.delim(noRank2stdtaxid_filepath,header=F,col.names=c("taxid","stdtaxid"))
  noRank2stdtaxid$taxid=as.character(noRank2stdtaxid$taxid)
  noRank2stdtaxid$stdtaxid=as.character(noRank2stdtaxid$stdtaxid)
  stdtaxids=noRank2stdtaxid$stdtaxid
  names(stdtaxids)=noRank2stdtaxid$taxid
}
rm(noRank2stdtaxid)
# block3 end

STANDARD_LEVELS=c("species","genus","family","order","class","phylum","kingdom","domain")
VIRUS_LEVELS=c("serotype","species","genus","family","order","class","phylum","kingdom","domain")

# function: readKraken2Result
##
# upstream: kraken2
# downstream: 
# caller: null
# dependency: taxid2taxlevels, taxid2htaxid, standarizeResultTable
readKraken2Result<-function(char.path){
  using.taxlevels=NULL
  table=read.delim(char.path,header=F)
  colnames(table)=c("status","sequence_id","taxid","length","hit_info")
  table$rank=taxid2taxlevels[as.character(table$taxid)]
  table$adj.taxid=NA
  table[table$taxid==1,"rank"]="root"
  table=standarizeResultTable(table)
  #if(nrow(table[is.na(table$rank)|table$rank=="no rank",])>0){
  #  message("looking up taxid that not included in native DB ...")
  #  unknow_taxids=table[is.na(table$rank)|table$rank=="no rank","taxid"]
  #  result_taxids=classification(unknow_taxids, db = "ncbi")
  #  last_ranks=sapply(result_taxids, function(df) tail(df[df$rank %in% STANDARD_LEVELS,"rank"], 1))
  #  last_taxids=sapply(result_taxids, function(df) tail(df[df$rank %in% STANDARD_LEVELS,"id"], 1))
  #  assign("runtime.readKraken2Result.unknow_taxids",unknow_taxids,envir = .GlobalEnv)
  #  assign("runtime.readKraken2Result.last_taxids",last_taxids,envir = .GlobalEnv)
  #  table[is.na(table$rank)|table$rank=="no rank","adj.taxid"]=last_taxids
  #  table[is.na(table$rank)|table$rank=="no rank","rank"]=last_ranks
  #}
  #assign("runtime.readKraken2Result.table",table,envir = .GlobalEnv)
  #table[table$rank!="strain","adj.taxid"]=table[table$rank!="strain","taxid"]
  #table[table$rank%in%c("strain","forma"),"adj.taxid"]=taxid2htaxid[as.character(table[table$rank%in%c("strain","forma"),"taxid"])]
  #table[is.na(table$adj.taxid),"adj.taxid"]=as.character(table[is.na(table$adj.taxid),"taxid"])
  print(head(table))
  return(table)
}

# function: readBlastResult
##
# upstream: blastn -query $QUERY_FASTA $NT_DATABASE -outfmt '6 qaccver saccver stitle staxid pident qcovs qlen qstart qend slen sstart send evalue gapopen mismatch sstrand' 
# -num_alignments $num_align -num_threads 48 -max_hsps 1 | sed '1i\query\tsubject_accession\tsubject\ttaxid\tidentity\tcoverage\tqlength\tqstart\tqend\tslength\tsstart\t
# send\tevalue\tnum_gaps\tmismatch\tsstrand'
# downstream: 
# caller: readAllBlastResult
# dependency: queryNoRankTaxid, taxid2taxlevels, taxid2htaxid, standarizeResultTable
readBlastResult<-function(char.path,char.raw.fasta.path){
  using.taxlevels=NULL
  table=read.delim(char.path,header=T)
  table$rank=taxid2taxlevels[as.character(table$taxid)]
  fasta.file=scan(char.raw.fasta.path,what="char")
  seq_ids=grep("^>",fasta.file,value = T)
  seq_ids=gsub("^>","",seq_ids)
  unmapped_seqs=setdiff(seq_ids,unique(table$query))
  table$rank=taxid2taxlevels[as.character(table$taxid)]
  assign("runtime.readBlastResult.table",table,envir = .GlobalEnv)
  table=standarizeResultTable(table)
  #if(nrow(table[is.na(table$rank)|table$rank %in% c("no rank"),])>0){
  #  message("looking up taxid that not included in native DB ...")
  #  unknow_taxids=unique(table[is.na(table$rank)|table$rank%in% c("no rank","serotype"),"taxid"])
  #  message(paste0("totally ",length(unknow_taxids)," unknown/under-species taxids, such as:"))
  #  print(head(unknow_taxids))
  #  result_taxids=classification(unknow_taxids, batch_size = 100,db = "ncbi")
  #  message("looking up done.")
  #  last_ranks=sapply(result_taxids, function(df) tail(df[df$rank %in% STANDARD_LEVELS,"rank"], 1))
  #  last_taxids=sapply(result_taxids, function(df) tail(df[df$rank %in% STANDARD_LEVELS,"id"], 1))
  #  # create a index
  #  names(last_ranks)=as.character(unknow_taxids)
  #  names(last_taxids)=as.character(unknow_taxids)
  #  assign("runtime.readBlastResult.last_ranks",last_ranks,envir = .GlobalEnv)
  #  assign("runtime.readBlastResult.last_taxids",last_taxids,envir = .GlobalEnv)
  #  table[is.na(table$rank)|table$rank %in% c("no rank","serotype"),"adj.taxid"]=last_taxids[as.character(table[is.na(table$rank)|table$rank=="no rank","taxid"])]
  #  table[is.na(table$rank)|table$rank %in% c("no rank","serotype"),"adj.rank"]=last_ranks[as.character(table[is.na(table$rank)|table$rank=="no rank","taxid"])]
  #}
  #assign("runtime.readBlastResult.table",table,envir = .GlobalEnv)
  #table[table$rank%in%c("strain","forma"),"adj.taxid"]=taxid2htaxid[as.character(table[table$rank%in%c("strain","forma","serotype"),"taxid"])]
  #table[is.na(table$adj.taxid),"adj.taxid"]=as.character(table[is.na(table$adj.taxid),"taxid"])
  
  table=group_by(table,query,adj.taxid)
  table=mutate(table,n.count=n())
  table=top_n(table,1,n.count) 
  table=slice(table,1)
  table=top_n(group_by(table,query),1,n.count)
  table$n.count=NULL
  if(length(unmapped_seqs)>0){
    message(paste0(length(unmapped_seqs)," read not mapped.."))
    supplementary_lines=data.frame("query"=unmapped_seqs,"subject_accession"=rep(NA,length(unmapped_seqs)),"subject"=rep(NA,length(unmapped_seqs)),
                                   "taxid"=rep("0",length(unmapped_seqs)),"identity"=rep(NA,length(unmapped_seqs)),"coverage"=rep(NA,length(unmapped_seqs)),
                                   "qlength"=rep(NA,length(unmapped_seqs)),"qstart"=rep(NA,length(unmapped_seqs)),"qend"=rep(NA,length(unmapped_seqs)),
                                   "slength"=rep(NA,length(unmapped_seqs)),"sstart"=rep(NA,length(unmapped_seqs)),"send"=rep(NA,length(unmapped_seqs)),
                                   "evalue"=rep(NA,length(unmapped_seqs)),"num_gaps"=rep(NA,length(unmapped_seqs)),"mismatch"=rep(NA,length(unmapped_seqs)),
                                   "sstrand"=rep(NA,length(unmapped_seqs)),"rank"=rep("unclassified",length(unmapped_seqs)),"adj.taxid"=rep("0",length(unmapped_seqs)))
  }
  table=rbind(table,supplementary_lines)
  print(head(table))
  message("......")
  print(tail(table))
  return(table)
}

# function: summariseResult
##
# upstream: readKraken2Result/readBlastResult
# downstream: 
# caller:
# dependency:
##
# historical name: summariseKrakenResult
summariseResult<-function(dataframe.input,char.method,int.groundTruthTaxid,bool.strict.groundTruth=T,char.TN.flag="^rand"){
  sensitivity=NULL
  accuracy=NULL
  ground.truths=NULL
  proportion.classified=NULL
  proportion.genusLevel=NULL
  ground.truth.raw=as.character(int.groundTruthTaxid)
  ground.truth.init=ground.truth.raw
  genus.ground.truth=ground.truth.init
  while(taxid2taxlevels[taxid2htaxid[ground.truth.init]]!="family"){
    genus.ground.truth=c(genus.ground.truth,as.vector(taxid2htaxid[ground.truth.init]))
    ground.truth.init=as.vector(taxid2htaxid[ground.truth.init])
  }
  ground.truth.init=ground.truth.raw
  species.ground.truth=ground.truth.init
  while(taxid2taxlevels[taxid2htaxid[ground.truth.init]]!="genus"){
    species.ground.truth=c(species.ground.truth,as.vector(taxid2htaxid[ground.truth.init]))
    ground.truth.init=as.vector(taxid2htaxid[ground.truth.init])
  }
  
  true.dataframe.input=NULL
  if(char.method=="kraken"){
    dataframe.input$is.N=grepl(char.TN.flag,dataframe.input$sequence_id)
    true.dataframe.input=dataframe.input[!(dataframe.input$is.N),]
    proportion.classified=as.vector(table(true.dataframe.input$status)["C"]/nrow(true.dataframe.input))
  }else if(char.method=="blast"){
    dataframe.input$is.N=grepl(char.TN.flag,dataframe.input$query)
    true.dataframe.input=dataframe.input[!(dataframe.input$is.N),]
    proportion.classified=as.vector((nrow(true.dataframe.input)-table(true.dataframe.input$adj.taxid)["0"])/nrow(true.dataframe.input))
  }else{
    stop("unknown method, it should be 'kraken' or 'blast'")
  }
  print(genus.ground.truth)
  proportion.genusLevel=nrow(true.dataframe.input[true.dataframe.input$adj.taxid %in% genus.ground.truth,])/nrow(true.dataframe.input)
  proportion.speciesLevel=nrow(true.dataframe.input[true.dataframe.input$adj.taxid %in% species.ground.truth,])/nrow(true.dataframe.input)

  if(!is.null(int.groundTruthTaxid)){
    if(!bool.strict.groundTruth){
      while(int.groundTruthTaxid!=1){
        if(is.null(ground.truths)){
          ground.truths=int.groundTruthTaxid
        }else{
          ground.truths=c(ground.truths,as.vector(taxid2htaxid[as.character(int.groundTruthTaxid)]))
          int.groundTruthTaxid=as.vector(taxid2htaxid[as.character(int.groundTruthTaxid)])
        }
      } #while(int.groundTruthTaxid!=1)
    }else{
      ground.truths=int.groundTruthTaxid
    } #if(!bool.strict.groundTruth){

    message("ground truths provided:")
    print(ground.truths)
    
    TP=nrow(dataframe.input[(!dataframe.input$is.N)&(dataframe.input$adj.taxid%in%ground.truths),])
    FP=nrow(dataframe.input[dataframe.input$is.N&(dataframe.input$adj.taxid%in%ground.truths),])
    TN=nrow(dataframe.input[dataframe.input$is.N&!(dataframe.input$adj.taxid%in%ground.truths),])
    FN=nrow(dataframe.input[!dataframe.input$is.N&!(dataframe.input$adj.taxid%in%ground.truths),])
    sensitivity=TP/(TP+FN)
    accuracy=(TP+TN)/(TP+TN+FP+FN)
  }
  #message(proportion.classified)
  #message(proportion.genusLevel)
  #message(sensitivity)
  #message(accuracy)
  source_seqid=dataframe.input$source[1] %>% getField(.,"_",c(3,4)) %>% gsub("_1","",.)
  res=data.frame("proportion.classified"=proportion.classified,
                 "proportion.genusLevel"=proportion.genusLevel,
                 "proportion.speciesLevel"=proportion.speciesLevel,
                 "sensitivity"=sensitivity,
                 "accuracy"=accuracy,
                 "seqid"=source_seqid)
  if(char.method=="blast"){
    res=left_join(res,DB_INFO[c("in.blast.db","seqid")],by="seqid")
    colnames(res)[colnames(res)=="in.blast.db"]="in.db"
  }else if(char.method=="kraken"){
    res=left_join(res,DB_INFO[c("in.kraken.db","seqid")],by="seqid")
    colnames(res)[colnames(res)=="in.kraken.db"]="in.db"
  }else{
    stop("wrong method")
  }
  
  return(res)
}

# function: getField
# upstream: null
# downstream: null
# caller: NULL
# dependency: NULL
getField<-function(vec,sep,field){
  if(length(field)>1){
    result=strsplit(vec,sep,fixed=T)
    result=lapply(result,`[`,field)
    result=lapply(result,paste0,collapse=sep)
    result=unlist(result)
  }else{
    result=strsplit(vec,sep,fixed=T)
    result=lapply(result,`[`,field)
    result=unlist(result)
  }
  return(result)
}

# function: queryNoRankTaxid
##
# upstream: null
# downstream: null
# caller: 
# dependency: taxid2taxlevels, taxid2htaxid, <package>parallel
queryNoRankTaxid<-function(vector.taxids){
  vector.taxids=as.character(vector.taxids)
  result=NULL
  i=1
  for (taxid in vector.taxids) {
    if(taxid%in%c("1","2","131567")){
      result=c(result,taxid)
      i=i+1
      next
    }
    if(is.na(taxid2htaxid[taxid])){
      result=c(result,"no record")
      i=i+1
      next
    }
    message(paste0(i,"/",length(vector.taxids),": ",vector.taxids[i]))
    while(!(as.vector(taxid2taxlevels[taxid]) %in% STANDARD_LEVELS)){
      taxid=as.character(as.vector(taxid2htaxid[taxid]))
    }
    i=i+1
    result=c(result,taxid)
  }
  return(result)
}

# Function: standarizeResultTable
## 
# upstream: null
# downstream: null
# dependency: STANDARD_LEVELS, stdtaxids, taxid2taxlevels, queryNoRankTaxid, updateNoRankDict
# caller: readBlastResult
standarizeResultTable<-function(df.table){
  df.table$taxid=as.character(df.table$taxid)
  noRankTaxids=unique(df.table[!(df.table$rank%in%STANDARD_LEVELS),"taxid"])
  df.table$adj.taxid=NA
  df.table$adj.rank=NA
  if(length(noRankTaxids)>0){
    historically.checked=stdtaxids[noRankTaxids%in%names(stdtaxids)]
    historically.unchecked.ids=noRankTaxids[!(noRankTaxids%in%names(stdtaxids))]
    adj.taxids=NULL
    if(length(historically.unchecked.ids>0)){
      adj.taxids=queryNoRankTaxid(historically.unchecked.ids)
      names(adj.taxids)=historically.unchecked.ids
      updateNoRankDict(c(adj.taxids,stdtaxids))
    }
    ready.taxids=c(adj.taxids,historically.checked)
    df.table[!(df.table$rank%in%STANDARD_LEVELS),"adj.taxid"]=ready.taxids[df.table[!(df.table$rank%in%STANDARD_LEVELS),"taxid"]]
    df.table[!(df.table$rank%in%STANDARD_LEVELS),"adj.rank"]=taxid2taxlevels[df.table[!(df.table$rank%in%STANDARD_LEVELS),"adj.taxid"]]
  }
  df.table[(df.table$rank%in%STANDARD_LEVELS),"adj.taxid"]=df.table[(df.table$rank%in%STANDARD_LEVELS),"taxid"]
  df.table[(df.table$rank%in%STANDARD_LEVELS),"adj.rank"]=df.table[(df.table$rank%in%STANDARD_LEVELS),"rank"]
  
  #if(nrow(df.table[df.table$rank=="unclassified",])>0){
  #  df.table[df.table$rank=="unclassified","adj.rank"]="unclassified"
  #}
  
  return(df.table)
}

# Function: readAllBlastResult
##
# upstream: blastn -query $QUERY_FASTA $NT_DATABASE -outfmt '6 qaccver saccver stitle staxid pident qcovs qlen qstart qend slen sstart send evalue gapopen mismatch sstrand' 
# -num_alignments $num_align -num_threads 48 -max_hsps 1 | sed '1i\query\tsubject_accession\tsubject\ttaxid\tidentity\tcoverage\tqlength\tqstart\tqend\tslength\tsstart\t
# send\tevalue\tnum_gaps\tmismatch\tsstrand'
# downstream:
# caller: null
# dependency: readBlastResult, getField
readAllBlastResult<-function(char.blast.out.dir,char.fasta.dir,char.pattern=NULL){
  files=list.files(char.blast.out.dir) %>% grep("Taxid",.,value = T)
  if(!is.null(char.pattern)){
    files=grep(char.pattern,files,value = T)
  }
  result=list()
  all.result.raw=NULL
  all.result.blast=NULL
  i=1
  for (this.file in files[1:length(files)]) {
    print(paste0(i,"/",length(files)))
    fasta.file=gsub(".tsv",".fasta",this.file)
    table_test=readBlastResult(file.path(char.blast.out.dir,this.file),file.path(char.fasta.dir,fasta.file))
    table_test$source=fasta.file
    if(is.null(all.result.raw)){
      all.result.raw=table_test
    }else{
      all.result.raw=rbind(all.result.raw,table_test)
    }
    if(is.null(all.result.blast)){
      all.result.blast=summariseResult(table_test,"blast",int.groundTruthTaxid=getField(this.file,"_",2))
    }else{
      this.result=summariseResult(table_test,"blast",int.groundTruthTaxid=getField(this.file,"_",2))
      all.result.blast=rbind(all.result.blast,this.result)
    }
    i=i+1
  }
  result$raw=all.result.raw
  result$summarise=all.result.blast
  return(result)
}

# Function: readAllKrakenResult
##
# upstream: kraken2
# downstream:
# caller: null
# dependency: readKraken2Result, getField
readAllKrakenResult<-function(char.out.dir,char.pattern=NULL,mixture.mode=F){
  files=list.files(char.out.dir)
  if(!is.null(char.pattern)){
    files=grep(char.pattern,files,value = T)
  }else{
    files=grep("Taxid",files,value = T)
  }
  result=list()
  all.result.raw=NULL
  all.result.kraken=NULL
  i=1
  for (this.file in files[1:length(files)]) {
    print(paste0(i,"/",length(files)))
    table_test=readKraken2Result(file.path(char.out.dir,this.file))
    table_test$source=this.file
    if(is.null(all.result.raw)){
      all.result.raw=table_test
    }else{
      all.result.raw=rbind(all.result.raw,table_test)
    }
    if(is.null(all.result.kraken)){
      all.result.kraken=summariseResult(table_test,"kraken",int.groundTruthTaxid=getField(this.file,"_",2))
    }else{
      this.result=summariseResult(table_test,"kraken",int.groundTruthTaxid=getField(this.file,"_",2))
      all.result.kraken=rbind(all.result.kraken,this.result)
    }
    i=i+1
  }
  result$raw=all.result.raw
  result$summarise=all.result.kraken
  return(result)
}

# Function: updateNoRankDict
##
# upstream: null
# downstream: null
# caller: standarizeResultTable
# dependency: noRank2stdtaxid_filepath
updateNoRankDict<-function(new.dict){
  write.table(data.frame("row1"=names(new.dict),"row2"=as.vector(new.dict)),
    file=noRank2stdtaxid_filepath,sep = "\t",col.names = F,row.names = F,quote = F)
  noRank2stdtaxid=read.delim(noRank2stdtaxid_filepath,header=F,col.names=c("taxid","stdtaxid"))
  noRank2stdtaxid$taxid=as.character(noRank2stdtaxid$taxid)
  noRank2stdtaxid$stdtaxid=as.character(noRank2stdtaxid$stdtaxid)
  stdtaxids=noRank2stdtaxid$stdtaxid
  names(stdtaxids)=noRank2stdtaxid$taxid
  assign("stdtaxids",stdtaxids,envir = .GlobalEnv)
}

# Function: plotSummarise
# upstream: readAllBlastResult/summariseResult/readAllKrakenResult
# downstream: null
# caller:
# dependency: 
plotSummarise<-function(df.summarise,title=NULL){
  plotdata=gather(df.summarise,key="feature",value="value",-c("seqid","in.db"))
  plotdata$in.db=factor(plotdata$in.db)
  ggplot(plotdata)+geom_boxplot(aes(x=feature,y=value,fill=in.db))+xlab("")+ggtitle(title)+
    geom_hline(yintercept=0.9,linetype="dashed",color="red")+ylim(c(0,1))+
    scale_x_discrete(limits=c("proportion.classified","proportion.genusLevel","proportion.speciesLevel","sensitivity","accuracy"))+
    theme_classic(base_size = 13)+theme(axis.text.x = element_text(angle=60,hjust=1),
                                        plot.title=element_text(hjust=0.5,size=13),
                                        plot.margin = margin(0.3,0.3,0.3,0.3,"cm"))
}
