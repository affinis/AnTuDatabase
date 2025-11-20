#!/bin/bash

set -e
set -u

taxid=$1
input_dir=/tmpdata2/郑州安图生物-mNGS/batch1@cat1AB/cat1B/
result_dir=/tmpdata/LyuLin/analysis/AnTuDatabase/blastResultsCat1B

for file in `ls $input_dir | grep "gz" | grep "$1"`
do
	prefix=${file%.fq.gz}
	if [ -f $result_dir/${prefix}.tsv ]
	then
		echo "skipping $file"
		continue
	fi
       	sb $input_dir/FASTA/$prefix.fasta > $result_dir/$prefix.tsv
done
