#!/bin/bash

set -e
set -u

taxid=$1
input_dir=/tmpdata2/郑州安图生物-mNGS/batch1@cat1AB/cat1A/
result_dir=/tmpdata/LyuLin/analysis/AnTuDatabase/kraken2results

for file in `ls $input_dir | grep "gz" | grep "$1"`
do
	prefix=${file%.fastq.gz}
	if [ -f $result_dir/${prefix}.tsv ]
	then
		echo "skipping $file"
		continue
	fi
       	kraken2 --db /tmpdata/LyuLin/tool/kraken2/NCBI_db --output $result_dir/${prefix}.tsv /tmpdata2/郑州安图生物-mNGS/batch1@cat1AB/cat1A/$file
done
