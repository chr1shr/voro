#!/usr/bin/perl
# This script will take a .vor file created by voro++, and it will sum up the
# volumes of all the Voronoi cells. In many cases, this will equal the volume
# of the container, and it can be a useful check.
#
# It assumes that the volume is stored in the fifth column, as in the default
# output format, so it works with both regular and polydisperse calculations.
# (With the -r option, the final column holds the particle radius.)

open A,"$ARGV[0]" or die "Can't open input file";
while(<A>) {
	@A=split;
	$c+=$A[4];
}
print "$c\n";
