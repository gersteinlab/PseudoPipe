#! /usr/bin/perl;
use strict;

# Replace original patch files with "cleaned" DNA patch

while( <*> ) {
	next unless /clean.fa$/;

	my $name = substr( $_, 0, -8 )."fa";
	system( "mv $_ $name" );
}
