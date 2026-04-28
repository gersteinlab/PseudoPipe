#! /usr/bin/perl;
use strict;

open OUTPUT, ">output.txt" or die( "Fail create output file" );

while( <*> ) {
	next unless /chromosome/ and /.fa$/;

	open INFILE, $_ or die( "Fail open input file: $_");

	print "Processing file $_\n";

	my $head = <INFILE>;
	$head =~ m/:(\d+):(\d+):(\d+)/;
	my ($start, $end) = ($1, $2);

	my $prefix_bp = $start - $start % 60;

	my $length = $end - $start;
	$start %= 60;
	$end = $start + $length; 

	print "Original: $head"; 
	$head =~ s/:(\d+):(\d+):(\d+)/:$start:$end:$3/;
	print "Replaced: $head\n";
	print OUTPUT "$_\t$prefix_bp\n";

	close INFILE or die $!;
}
