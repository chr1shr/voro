#!/usr/bin/perl
# This script takes a .vor file that has neighbor information, created by the
# command-line utility with the custom output string "%i %q %v %n", and creates
# a map of the network, by drawing a line between all particles which are
# neighbors. For example, the commands
#
#   voro++ -c "%i %q %v %n" 0 1 0 1 0 1 pack
#   perl network.pl pack
#
# read the file pack.vor and create the file pack.net, which can be plotted
# in gnuplot using the command "splot 'pack.net' with lines".

open A,"$ARGV[0].vor" or die "Can't open input file";
open B,">$ARGV[0].net" or die "Can't open output file";

$maxn=0;

while(<A>) {
	@A=split;
	$n=$A[0];
	$x[$n]=$A[1];
	$y[$n]=$A[2];
	$z[$n]=$A[3];
	$c[$n]=$#A-5;
	$l[$n][$_-5]=$A[$_] foreach 5..$#A;
	$maxn=$n if $n>$maxn;
}

foreach $n (0..$maxn) {

	# Skip any IDs that are not present in the file
	next unless defined $c[$n];

	# Draw a line to each neighbor with a larger ID, so that each line is
	# only drawn once. Negative IDs, which correspond to walls, are skipped.
	foreach (0..$c[$n]) {
		$j=$l[$n][$_];
		print B "$x[$j] $y[$j] $z[$j]\n$x[$n] $y[$n] $z[$n]\n\n\n" if $j>=$n;
	}
}
