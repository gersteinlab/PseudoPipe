#! /usr/bin/perl;
use strict;

# This script update the result gff files by adding number of removed prefix nt back. These files will be uploaded to tables

open PREFIX, "/net/gerstein/bp272/DATA/PPIPE/ppipe_input/homo_sapiens_70_37/dna/output.txt" or die( "Fail open prefix file" );

my %patch_prefix = ();
while( <PREFIX> ) {
	chomp;

	my ($file_name, $prefix) = split /\t/;

	$file_name =~ m/chromosome\.(.*)\.fa$/;
	my $chr = $1;

	$patch_prefix{ $chr } = $prefix;
}

chdir "pgenes/plus/pgenes";
while( <*> ) {
	next unless m/all.gff/;

	open GFF, $_ or die( "Fail open $_" );
	my $gff_file = $_;

	my $head = <GFF>;

	my $temp_file = "temp.all.gff";
	open OUTPUT, ">$temp_file" or die( "Fail open output file" );
	print OUTPUT $head;

	while( <GFF> ) {
		chomp;
		my @values = split /\t/;
		my ($chr, $start, $end, $exons, $introns) = ($values[0], $values[4], $values[5], $values[23], $values[25]);
	
		my $prefix = $patch_prefix{$chr};

		$values[4] += $prefix;
		$values[5] += $prefix;	# start and end

		my @coords = split /\s/, $values[23];
		my @temps = ();
		foreach my $coord ( @coords ) {
			$coord =~ m/(\d+)\.\.(\d+)/;
			my $s = $1 + $prefix;
			my $e = $2 + $prefix;
			$coord =~ s/(\d+)\.\.(\d+)/$s\.\.$e/;
			push @temps, $coord;
		}
		$values[23] = join " ", @temps;

		@coords = split /\s/, $values[25];
                @temps = ();
                foreach my $coord ( @coords ) {
                        $coord =~ m/(\d+)\.\.(\d+)/;
                        my $s = $1 + $prefix;
                        my $e = $2 + $prefix;
                        $coord =~ s/(\d+)\.\.(\d+)/$s\.\.$e/;
                        push @temps, $coord;
                }
                $values[25] = join " ", @temps;

		my $new_line = join "\t", @values;
		print OUTPUT "$new_line\n";
	}

	print "$gff_file\t$temp_file\n";

	system( "rm $gff_file" );
	system( "mv $temp_file $gff_file" );
}
