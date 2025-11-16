source('/tmpdata/LyuLin/script/AnTuDatabase/AnTuDatabase_core.R')

blastResults<-readAllBlastResult(char.blast.out.dir ='/tmpdata/LyuLin/analysis/AnTuDatabase/blastResults/',
                                 char.fasta.dir = '/tmpdata2/郑州安图生物-mNGS/batch1@cat1AB/cat1A/FASTA/')
saveRDS(blastResults,"/tmpdata/LyuLin/analysis/AnTuDatabase/cat1A.blast.summarise.rds")