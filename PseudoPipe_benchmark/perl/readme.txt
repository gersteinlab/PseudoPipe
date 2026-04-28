One issue in running the pseudopipe on human genome is that the huge amount of patch DNA sequences takes a lot of run time. However, most part of the patch DNA sequences
are simply repeats. So this means a lot of run time is wasted on aligning query sequences to the repeats. As a rough estimate, it takes the pipeline five fold of time
to run on patch sequences than on "regular" sequences.

I wrote a list of perl scripts to deal with this issue. The basic idea is to remove the starting and end repeats from the patch, run the pipeline, and adjust the
pseudogene results regarding to their positions in the original patch sequences. This idea is implemented in the following scripts.

Before running the pipeline:

0.1. Fetch all the necessary sequences from ensembl;
0.2. In the "dna" folder, unzip all the repeat masked sequences;

1. Copy the cleanDNAPatch.pl and renameDNAPatch to the "dna" folder;
2. Copy the updateEXLOCS.pl to "mysql" folder;
3. Run the cleanDNAPatch.pl to get the number of leading nucleotide repeats in
each patch, cut off the leading and trailing repeats and rename each
patch;
4. Run the renameDNAPatch.pl to rename each "clean" patch to its original
name;

5. Process the the seqeunces, such as blast preparation, find out exon
locations, etc.
6. Run the updateEXLOCS.pl to adjust the exon positions on patch after
removing the leading repeats.

RUN THE PIPELINE.

After running the pipeline:
1. Copy updateGFF.pl to the output fodler, such as
ppipe_output/homo_sapiens_69_37.
2. Run updateGFF.pl to change the coordinates of pseudogenes on patch back to
their original values before removing the repeats.

