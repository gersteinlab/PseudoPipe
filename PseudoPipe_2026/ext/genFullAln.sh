#!/bin/sh
if [ ! -d "$1" ]; then echo 'Please specify pgenes directory'; exit 0; fi
if [ -z "$2" ]; then echo 'Please specify output file'; exit 0; fi
if [ -f "$2" ]; then rm -f $2; fi

cat `cd $1; pwd`/pgenes/*/pgenes/*.all.fa | gzip > $1/$2






echo Finished generating pgene full alignment
