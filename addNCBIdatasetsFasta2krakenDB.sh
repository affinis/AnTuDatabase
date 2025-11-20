#!/bin/bash

set -e
set -u

FASTA=$1
TARGET_DB=$2



kraken2-build --add-to-library $FASTA --db $TARGET_DB
