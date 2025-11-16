#!/bin/bash

set -e
set -u

taxid=$1
result_dir=/tmpdata/LyuLin/analysis/AnTuDatabase/kraken2results2

for file in `ls /tmpdata2/郑州安图生物-mNGS/batch1@cat1AB/cat1B/| grep "gz" | grep "$1"`
do
	prefix=${file%.fastq.gz}
       	kraken2 --db /tmpdata/LyuLin/tool/kraken2/NCBI_db --output $result_dir/${prefix}.tsv /tmpdata2/郑州安图生物-mNGS/batch1@cat1AB/cat1B/$file
done
