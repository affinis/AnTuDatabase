#!/bin/bash

set -e
set -u

cd /tmpdata2/郑州安图生物-mNGS/batch1@cat1AB/cat1A
for file in `ls | grep 'gz'`
do
	id=`cut -d '_' -f 3,4 <<< $file | sed 's/_1//g'`
	inblastdb=`blastdbcmd -db /tmpdata/LyuLin/download/database/nt -entry "$id" | head -1 | wc -l`
	inkrakendb=`grep "$id" /tmpdata/LyuLin/tool/kraken2/NCBI_db/seqid2taxid.map | wc -l`
	echo -e "$file\t$inblastdb\t$inkrakendb" >> /tmpdata/LyuLin/analysis/AnTuDatabase/checkdb.tsv
done
