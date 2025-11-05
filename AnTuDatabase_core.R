# install.packages("taxize")
library(taxize)

taxid2taxlevel_filepath='/tmpdata/LyuLin/script/AnTuDatabase/taxid2taxclass.tsv'
taxid2htaxid_filepath='/tmpdata/LyuLin/script/AnTuDatabase/taxid2higherTaxid.tsv'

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
htaxids<-taxid2htaxid$htaxid
names(htaxids)<-taxid2htaxid$taxid
taxid2htaxid<-htaxids
rm(htaxids)
# block1 end

STANDARD_LEVELS=c("species","genus","family","order","class","phylum","kingdom")
VIRUS_LEVELS=c("serotype","species","genus","family","order","class","phylum","kingdom")

# function: readKraken2Result
##
# upstream: kraken2
# downstream: summariseKrakenResult
# caller: null
# dependency: taxid2taxlevels, taxid2htaxid
readKraken2Result<-function(char.path){
  using.taxlevels=NULL
  table=read.delim(char.path,header=F)
  colnames(table)=c("status","sequence_id","taxid","length","hit_info")
  table$rank=taxid2taxlevels[as.character(table$taxid)]
  table$adj.taxid=NA
  table[table$taxid==1,"rank"]="root"
  if(nrow(table[is.na(table$rank)|table$rank=="no rank",])>0){
    message("looking up taxid that not included in native DB ...")
    unknow_taxids=table[is.na(table$rank)|table$rank=="no rank","taxid"]
    result_taxids=classification(unknow_taxids, db = "ncbi")
    last_ranks=sapply(result_taxids, function(df) tail(df[df$rank %in% STANDARD_LEVELS,"rank"], 1))
    last_taxids=sapply(result_taxids, function(df) tail(df[df$rank %in% STANDARD_LEVELS,"id"], 1))
    assign("runtime.readKraken2Result.unknow_taxids",unknow_taxids,envir = .GlobalEnv)
    assign("runtime.readKraken2Result.last_taxids",last_taxids,envir = .GlobalEnv)
    table[is.na(table$rank)|table$rank=="no rank","adj.taxid"]=last_taxids
    table[is.na(table$rank)|table$rank=="no rank","rank"]=last_ranks
  }
  #assign("runtime.readKraken2Result.table",table,envir = .GlobalEnv)
  #table[table$rank!="strain","adj.taxid"]=table[table$rank!="strain","taxid"]
  table[table$rank%in%c("strain","forma"),"adj.taxid"]=taxid2htaxid[as.character(table[table$rank%in%c("strain","forma"),"taxid"])]
  table[is.na(table$adj.taxid),"adj.taxid"]=as.character(table[is.na(table$adj.taxid),"taxid"])
  print(head(table))
  return(table)
}

# function: readBlastResult
##
# upstream: blastn -query $QUERY_FASTA $NT_DATABASE -outfmt '6 qaccver saccver stitle staxid pident qcovs qlen qstart qend slen sstart send evalue gapopen mismatch sstrand' 
# -num_alignments $num_align -num_threads 48 -max_hsps 1 | sed '1i\query\tsubject_accession\tsubject\ttaxid\tidentity\tcoverage\tqlength\tqstart\tqend\tslength\tsstart\t
# send\tevalue\tnum_gaps\tmismatch\tsstrand'
# downstream:
# caller:
# dependency: queryNoRankTaxid, taxid2taxlevels, taxid2htaxid
readBlastResult<-function(char.path,char.raw.fasta.path){
  using.taxlevels=NULL
  table=read.delim(char.path,header=T)
  table$rank=taxid2taxlevels[as.character(table$taxid)]
  fasta.file=scan(char.raw.fasta.path,what="char")
  seq_ids=grep("^>",fasta.file,value = T)
  seq_ids=gsub("^>","",seq_ids)
  unmapped_seqs=setdiff(seq_ids,unique(table$query))
  table$rank=taxid2taxlevels[as.character(table$taxid)]
  table$adj.taxid=NA
  assign("runtime.readBlastResult.table",table,envir = .GlobalEnv)
  if(nrow(table[is.na(table$rank)|table$rank %in% c("no rank","serotype"),])>0){
    message("looking up taxid that not included in native DB ...")
    unknow_taxids=unique(table[is.na(table$rank)|table$rank%in% c("no rank","serotype"),"taxid"])
    message(paste0("totally ",length(unknow_taxids)," unknown/under-species taxids."))
    result_taxids=classification(unknow_taxids, batch_size = 100,db = "ncbi")
    message("looking up done.")
    last_ranks=sapply(result_taxids, function(df) tail(df[df$rank %in% STANDARD_LEVELS,"rank"], 1))
    last_taxids=sapply(result_taxids, function(df) tail(df[df$rank %in% STANDARD_LEVELS,"id"], 1))
    # create a index
    names(last_ranks)=as.character(unknow_taxids)
    names(last_taxids)=as.character(unknow_taxids)
    assign("runtime.readBlastResult.last_ranks",last_ranks,envir = .GlobalEnv)
    assign("runtime.readBlastResult.last_taxids",last_taxids,envir = .GlobalEnv)
    table[is.na(table$rank)|table$rank %in% c("no rank","serotype"),"adj.taxid"]=last_taxids[as.character(table[is.na(table$rank)|table$rank=="no rank","taxid"])]
    table[is.na(table$rank)|table$rank %in% c("no rank","serotype"),"rank"]=last_ranks[as.character(table[is.na(table$rank)|table$rank=="no rank","taxid"])]
  }
  #assign("runtime.readBlastResult.table",table,envir = .GlobalEnv)
  table[table$rank%in%c("strain","forma"),"adj.taxid"]=taxid2htaxid[as.character(table[table$rank%in%c("strain","forma"),"taxid"])]
  table[is.na(table$adj.taxid),"adj.taxid"]=as.character(table[is.na(table$adj.taxid),"taxid"])
  
  table=group_by(table,query,adj.taxid)
  table=mutate(table,n.count=n())
  table=top_n(table,1,n.count) 
  table=slice(table,1)
  table=top_n(group_by(table,query),1,n.count)
  table$n.count=NULL
  if(length(unmapped_seqs)>0){
    message(paste0(length(unmapped_seqs)," read not mapped.."))
    supplementary_lines=data.frame("query"=unmapped_seqs,"subject_accession"=rep(NA,length(unmapped_seqs)),"subject"=rep(NA,length(unmapped_seqs)),
                                   "taxid"=rep(0,length(unmapped_seqs)),"identity"=rep(NA,length(unmapped_seqs)),"coverage"=rep(NA,length(unmapped_seqs)),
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
  
  proportion.genusLevel=sum(table(true.dataframe.input$rank)[names(table(true.dataframe.input$rank)) %in% c("genus","species", "strain","serotype")])/nrow(true.dataframe.input)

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
  return(data.frame("proportion.classified"=proportion.classified,
                    "proportion.genusLevel"=proportion.genusLevel,
                    "sensitivity"=sensitivity,
                    "accuracy"=accuracy))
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
    if(taxid=="1"){
      result=c(result,taxid)
      next
    }
    message(paste0(i,"/",length(vector.taxids)))
    while(!(as.vector(taxid2taxlevels[taxid]) %in% STANDARD_LEVELS)){
      taxid=as.character(as.vector(taxid2htaxid[taxid]))
    }
    i=i+1
    result=c(result,taxid)
  }
  return(result)
}
