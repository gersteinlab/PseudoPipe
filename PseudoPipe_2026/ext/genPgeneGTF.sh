#/bin/sh

if [ $# -lt 2 ]
then
        echo "usage: ppResult [output dir] [output file prefix]"
        exit 0
fi

OUTDIR=$1
OUTFILE=$2

echo -e "##gtf-version 2.2" > ${OUTDIR}/${OUTFILE}.gtf

(
for t in minus plus
do
        for i in `find $OUTDIR/pgenes/${t}/pgenes -name '*.all.gff'`
        do
                # Extract raw columns and clean up PSSD/FP labels like the original script
                sed '1d' $i | \
                cut -f 1,5-8,14-21,29 | \
                grep -v 'GENE' | \
                sed 's/\(.*PSSD\)[0-9]/\1/' | \
                sed 's/\tFP$/\tFRAG/' | \
                awk -v OFS="\t" '
                {
                    chr=$1;
                    start=$2;
                    end=$3;
                    strand=$4;
                    query=$5;
                    type=$14;

                    feature="pseudogene";
                    score=".";
                    frame=".";

                    # Canonical GTF attributes
                    attr = "parent_protein_id \""query"\"; ";
                    attr = attr "gene_type \"pseudogene\"; ";
                    attr = "parent_transcript_id \""."\"; ";
                    attr = "parent_gene_id \""."\"; ";

                    print "chr" chr, "PseudoPipe", feature, start, end, score, strand, frame, attr;
                }'

        done
done
) | sort -k1,1V -k4,4n >> ${OUTDIR}/${OUTFILE}.gtf
