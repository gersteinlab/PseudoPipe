#! /usr/bin/perl;
use strict;

# This script removes start and end repeats from DNA, where the start and end coordinates are in the first comment line of fasta file
# It also creates a file with two columns showing chromosome and number of leading nt removed. This file is used later for exon location
# update and result gff files update

open OUTPUT, ">output.txt" or die( "Fail create output file" );

while( <*> ) {
	next unless /.fa$/;

	open INFILE, $_ or die( "Fail open input file: $_");

	my $output = substr( $_, 0, -3).".clean.fa";
	open OUTFILE, ">$output" or die( "Fail open outout file" );

	print "Processing file $_\n";

	my $head = <INFILE>;
	$head =~ m/:(\d+):(\d+):(\d+)/;
	my ($start, $end) = ($1, $2);
print "Start: $start\tEnd: $end\n";
	my $prefix_bp = $start - $start % 60;
	my $prefix_line = $prefix_bp / 60;
	my $end_line_index = int($end / 60) + 1;

	my $length = $end - $start;
	$start %= 60;
	$end = $start + $length; 

	print "Original: $head"; 
	$head =~ s/:(\d+):(\d+):(\d+)/:$start:$end:$3/;
	print "Replaced: $head\n";
	print OUTFILE $head;
	print OUTPUT "$_\t$prefix_bp\n";

	my $line_index = 0;
	while( <INFILE> ) {
		$line_index++;

		next if $line_index <= $prefix_line;
		last if $line_index > $end_line_index;

		print OUTFILE $_;
	}

	close INFILE or die $!;
}
