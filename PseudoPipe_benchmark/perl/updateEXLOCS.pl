#! /usr/bin/perl;
use strict;

#This file has two columns: chromsome and number of prefix nt removed. This file is generated when "cleanning" patch DNA.
open PREFIX, "../dna_patch/output.txt" or die( "Fail open prefix file" );

my %patch_prefix = ();
while( <PREFIX> ) {
	chomp;

	my ($file_name, $prefix) = split /\t/;

	$file_name =~ m/chromosome\.(.*)\.fa$/;
	my $chr = $1;

	$patch_prefix{ $chr } = $prefix;
}

while( <*> ) {
	next unless m/exLocs/;

	m/chr(.*)_exLocs/;
	my $chr = $1;

	open EXLOCS, $_ or die( "Fail open $_" );
	my $exlocs_file = $_;

	my $temp_file = "temp.exLocs";
	open OUTPUT, ">$temp_file" or die( "Fail open output file" );

	while( <EXLOCS> ) {
		chomp;
		my @values = split /\t/;
	
		my $prefix = $patch_prefix{$chr};

		$values[2] -= $prefix;
		$values[3] -= $prefix;	# start and end

		$values[2] = 0 if $values[2] < 0;
		$values[3] = 0 if $values[3] < 0;

		my $new_line = join "\t", @values;
		print OUTPUT "$new_line\n";
	}

	system( "rm $exlocs_file" );
	system( "mv $temp_file $exlocs_file" );
}
