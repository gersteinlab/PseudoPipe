#!/bin/bash
if [ $# -lt 2 ]; then
    echo "usage: ppResult [output dir] [output file]"
    exit 0
fi

OUTDIR=$1
OUTFILE=$2

# 1. Define the Header (Added the 'id' column at the start)
echo -e "id\\tchr\\tstart\\tend\\tstrand\\tquery\\tfrac\\tins\\tdel\\tshift\\tstop\\texpect\\tident\\tpolya\\ttype" > "$OUTDIR/$OUTFILE.tsv"

# 2. Gather and Process all GFF files into a subshell
(
for t in 'minus' 'plus'; do
    # Search for all .all.gff files
    find "$OUTDIR/pgenes/${t}/pgenes" -name '*.all.gff' -print0 | xargs -0 -I {} sh -c "sed '1d' {} | cut -f 1,5-8,14-21,29 | grep -v 'GENE'"
done
) | \
# 3. Standardize types (PSSD and FRAG) as per your original logic
sed 's/\(.*PSSD\)[0-9]/\1/' | sed 's/\tFP$/\tFRAG/' | \
# 4. Sort by Chromosome (col 1) and Start Position (col 2 numerically)
sort -V -k1,1 -k2,2n | \
# 5. Use awk to generate the ID and print the final table
awk -F'\t' 'BEGIN { OFS="\t" } { 
    count++; 
    printf("PGHUM%011d\t%s\n", count, $0) 
}' >> "$OUTDIR/$OUTFILE.tsv"

echo "[DONE] Generated $OUTDIR/$OUTFILE.tsv with sorted PGHUM IDs."