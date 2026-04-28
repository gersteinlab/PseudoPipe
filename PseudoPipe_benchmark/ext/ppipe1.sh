#!/bin/sh
# mpdified version 
if [ $# -lt 5 ]
then
        echo "Usage: ppipe [output dir] [masked dna dir] [input dna dir] [input pep dir] [exon mask dir] [PBS?]"
        exit 1
fi

. `dirname $0`/../bin/env.sh  # THIS LINE EDITED TO POINT TO MY env.sh file

outDir=`if [ ! -d $1 ]; then mkdir -p $1; fi;cd $1;pwd`
rmkDir=`if [ -d $2 ]; then echo \`cd $2;pwd\`; else echo $2; fi`
pepDir=`if [ -d $4 ]; then echo \`cd $4;pwd\`; else echo $4; fi`
dnaTmp=`if [ -d $3 ]; then echo \`cd $3;pwd\`/%s.fa; else echo $3; fi`
emkTmp=`if [ -d $5 ]; then echo \`cd $5;pwd\`/%s_exLocs; else echo $5; fi`

echo $rmkDir


inputDNA=$outDir/dna/dna_all.fa # this creates an empty file to contain stuff. Interesting use of bash
inputPEP=$outDir/pep/pep_all.fa

jobsExec=$sqDummy; if [ "$6" = "1" ]; then jobsExec=$sqDedicated; fi


echo Making directories
cd $outDir
if [ ! -d dna ]; then mkdir dna; fi
if [ ! -d pep ]; then mkdir pep; fi
if [ ! -d blast ]
then
        mkdir blast
        cd blast
        mkdir stamps
        mkdir output
        mkdir status
        mkdir processed
        cd ..
fi
if [ ! -d pgenes ]
then
        mkdir pgenes
        cd pgenes
        mkdir minus plus
        cd minus
        mkdir log stamp
        cd ../plus
        mkdir log stamp
        cd ../../
fi

echo Copying sequences
if [ ! -f $inputDNA ]
then
        if [ -f $rmkDir ]
        then
		echo 'rmkdir is file' 
                inputDNA=$rmkDir
        else
		
                cat $rmkDir/*.fa > $inputDNA
        fi
fi
if [ ! -f $inputPEP ]
then
        if [ -f $pepDir ]
        then
                inputPEP=$pepDir
        else
                cat $pepDir/*.fa > $inputPEP
        fi
fi

echo Fomatting the DNAs
cd dna
if [ ! -f formatdb.log ]
then
        if [ -f $rmkDir -a -f $rmkDir.nin ] # -a means logic AND -> formatting x.fa will make x.nin, so this line is checking whether rmkDir is already formatted 
        then
		echo formatted fa exists
                for i in $rmkDir.*
                do
                        ext=`echo $i | sed 's/.*\.\(.*\)/\1/'`
                        if [ ! -e $inputDNA.$ext ] # -e true if file exists
                        then
				echo making symbolic link
                                ln -s $i $inputDNA.$ext # use inputDNA.$ext as a simbolic link of $i
                        fi
                done
                touch formatdb.log #change the time stamp
        else
		echo format fa
                /gpfs/gibbs/pi/gerstein/yz2478/PseudoPipe/dependencies/blast-2.2.13/bin/formatdb -i $inputDNA -o T -p F
        fi
fi
cd ..

echo Preparing the blast jobs
cd blast

if [ ! -f jobs ]
then
        pepNum=`grep '>' $inputPEP | wc | sed 's/\s*\([0-9]*\).*/\1/'`
        /gpfs/gibbs/pi/gerstein/yz2478/python2.0.1/bin/python /gpfs/gibbs/pi/gerstein/yz2478/PseudoPipe/ext/splitFasta.py $inputPEP $((($pepNum+359)/360)) 'split%04d'
	for f in `ls split*`
        do
                echo " cd $(pwd); touch stamps/${f}.Start ; ( /gpfs/gibbs/pi/gerstein/yz2478/PseudoPipe/dependencies/blast-2.2.13/bin/blastall -p tblastn -m 8 -z 3.1e9 -e .1 -d $inputDNA -i $f -o output/${f}.Out ; touch stamps/${f}.Stamp ) >status/${f}.Status 2>&1 " 
        done > jobs
fi

