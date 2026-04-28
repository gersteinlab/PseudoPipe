#! /usr/bin/perl;
use strict;

###
# This script "cleans" patch DNA sequences downloaded from ENSEMBL.
# Each patch DNA sequence has a large numbe of leading and trailing N's, which significantly slow down the blast procedure.
# This script removes the N's at the beginning and end of each sequence, and hence improve the efficiency of blast.
# The number of N's removed from beginning of each sequence is saved into "output.txt" file
###

open OUTPUT, ">output.txt" or die( "Fail open output.txt" );

my %start = ();
my %end = ();
my %length = ();

while( <*> ) {
	next unless /fa$/ and /dna\.chr/;	# read leading and trailing N's from the un-masked chromosomes

	open IN, $_ or die( "Fail open $_" );

	m/chromosome\.(.*)\.fa/;
	my $file = $1;

	my $firstSeqLine = 0;
	my $firstDone = 0;
	my $lastSeqLine = 0;
	my $lastSeqLength = 0;

	my $line_index = 0;
	<IN>;
	while( <IN> ) {
		chomp;
		if (m/[A|G|C|T]/) {
			if( $firstDone == 0 ) {
				$firstSeqLine = $line_index;
				$firstDone = 1;
			}

			$lastSeqLine = $line_index;
			$lastSeqLength = length $_;
		}

		$line_index++;
	}

	my $totalSeqLength = ($lastSeqLine - $firstSeqLine) * 60 + $lastSeqLength;
print "$file:\t$firstSeqLine\t$totalSeqLength\t$lastSeqLine\n";	
	$start{$file} = $firstSeqLine;
	$end{$file} = $lastSeqLine;
	$length{$file} = $totalSeqLength;	# number of leading N's, trailing N's and sequence length after removing the leading and trailing N's.
}

while( <*> ) {
	next unless /fa$/;

        open INFILE, $_ or die( "Fail open input file: $_");
	my $file_name = $_;

	m/chromosome\.(.*)\.fa/;
        my $file_index = $1;

	my $output = substr( $_, 0, -3).".clean.fa";
        open OUTFILE, ">$output" or die( "Fail open outout file" );	

	
	my $head = <INFILE>;
        $head =~ s/:(\d+):(\d+):(\d+)/:1:$length{$file_index}:$3/;
	print OUTFILE "$head";

	my $index = 0;
	while( <INFILE> ) {
		print OUTFILE $_ if $index >= $start{$file_index} and $index <= $end{$file_index};
		$index++;
	}

	my $prefix = $start{$file_index} * 60;
	print OUTPUT "$file_name\t$prefix\n";
}
