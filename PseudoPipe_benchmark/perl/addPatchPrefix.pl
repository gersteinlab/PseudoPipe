#! /usr/bin/perl;
use strict;

open PGENE, "homo_sapiens_65_37_pgenes.txt" or die( "Fail open pgene input" );
open PREFIX, "patchDNA.prefix.txt" or die( "Fail open prefix" );

open OUTPUT, ">output.txt" or die( "Fail create output file" );

my %prefix = ();
while( <PREFIX> ) {
	chomp;

	my ($file, $bp) = split /\t/;
	$file =~ m/chromosome.([\d|\w]+).fa$/;
	my $chr = $1;

	$prefix{$chr} = $bp;
}

my $head = <PGENE>;
print OUTPUT $head;

while( <PGENE> ) {
	my @values = split /\t/;

	$values[1] += $prefix{$values[0]};
	$values[2] += $prefix{$values[0]};

	my $line = join( "\t", @values);
	print OUTPUT $line;
}
