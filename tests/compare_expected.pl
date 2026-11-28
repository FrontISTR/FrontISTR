#!/usr/bin/perl
#
# Compare a result of fistr1 with the values in expected.txt
#
# Usage: compare_expected.pl EXPECTED VARIANT RESULT [MESH]
#   EXPECTED  expected.txt of the problem
#   VARIANT   mesh name without the extension, e.g. 361
#   RESULT    merged result without the step, e.g. 361.res (361.res.<step> is read)
#   MESH      mesh file, needed only for a coordinate in the "at" column
#
# expected.txt has one comparison per line. '#' starts a comment.
#
#   # variant  step  item            at       reference  tolerance
#   3??        1     DISPLACEMENT.3  maxabs   1.0        2%
#   *          1     EIGENVALUE      global   5.1446e8   2%
#   36?        1     DISPLACEMENT.1  10,0,0   1.0e-3     1.0e-6
#
#   variant    mesh names, with * and ?
#   step       result step
#   item       label in the result file; LABEL.k is its k-th component (from 1)
#   at         global               value in the *global block
#              max, min, maxabs, sum over all nodes (or all elements)
#              x,y,z                the node at this point, which every matching mesh must have
#   reference  value from outside FrontISTR
#   tolerance  N% relative to |reference|, otherwise absolute
#
# maxabs ignores the sign, which can depend on the mesh.
# Every variant must match a line. Otherwise that mesh would pass whatever it computes.
#
# Exit status: 0 all pass, 1 a comparison fails, 2 wrong usage

use strict;
use warnings;

my ($path_expected, $variant, $result, $path_mesh) = @ARGV;
if (!defined $result) {
  print STDERR "usage: compare_expected.pl EXPECTED VARIANT RESULT [MESH]\n";
  exit 2;
}

sub fail_use {
  print "    error: $_[0]\n";
  exit 2;
}

sub glob_to_regex {
  my $p = quotemeta(shift);
  $p =~ s/\\\*/.*/g;
  $p =~ s/\\\?/./g;
  return qr/^$p$/;
}

my @checks;
open(my $fe, '<', $path_expected) or fail_use("cannot open $path_expected");
while (my $line = <$fe>) {
  $line =~ s/#.*//;
  next if $line =~ /^\s*$/;
  my @c = split(' ', $line);
  fail_use("expected.txt line $.: 6 columns are needed") if @c != 6;
  next if $variant !~ glob_to_regex($c[0]);
  push(@checks, { line => $., step => $c[1], item => $c[2], at => $c[3], reference => $c[4], tolerance => $c[5] });
}
close($fe);
fail_use("no line of expected.txt matches $variant") if !@checks;

my %results;
sub read_result {
  my $path = shift;
  open(my $fr, '<', $path) or fail_use("result file not found: $path");
  my @t;
  while (my $line = <$fr>) { push(@t, $line =~ /^\*/ ? $line =~ s/\s+$//r : split(' ', $line)); }
  close($fr);
  my %r = (global => {}, node => {}, elem => {});
  my $i = 0;
  my $take = sub { my $n = shift; my @v = @t[$i .. $i + $n - 1]; $i += $n; return @v; };
  # a block: the component counts of the items, the item names, then each entity
  # (an id and its values; no id in the *global block)
  my $read_block = sub {
    my ($kind, $nitem, $count, $with_id) = @_;
    return if $nitem == 0;
    my @ncomp = $take->($nitem);
    my @names = $take->($nitem);
    for (1 .. $count) {
      my $id = $with_id ? $t[$i++] : 0;
      $r{$kind}{$names[$_]}{$id} = [ $take->($ncomp[$_]) ] for 0 .. $nitem - 1;
    }
  };
  while ($i < @t) {
    my $w = $t[$i++];
    if ($w eq '*global') {
      $read_block->('global', $t[$i++], 1, 0);
    } elsif ($w eq '*data') {
      my ($nnode, $nelem, $nnitem, $neitem) = $take->(4);
      $read_block->('node', $nnitem, $nnode, 1);
      $read_block->('elem', $neitem, $nelem, 1);
    }
  }
  return \%r;
}

my %coords;
sub read_coords {
  fail_use("a coordinate is given but no mesh file") if !defined $path_mesh;
  open(my $fm, '<', $path_mesh) or fail_use("cannot open $path_mesh");
  my $in = 0;
  while (my $line = <$fm>) {
    if ($line =~ /^\s*[!*]/) {
      next if $line =~ /^\s*(!!|\*\*|#)/;
      $in = ($line =~ /^\s*[!*]NODE\b/i);
      next;
    }
    next if !$in;
    my @c = split(/\s*,\s*|\s+/, $line =~ s/^\s+//r);
    $coords{$c[0]} = [ @c[1 .. 3] ] if @c >= 4;
  }
  close($fm);
  fail_use("no node in $path_mesh") if !%coords;
}

sub node_at {
  my @x = split(/,/, shift);
  read_coords() if !%coords;
  my ($best, $dmin, @lo, @hi);
  for my $id (keys %coords) {
    my $p = $coords{$id};
    my $d = 0;
    for my $k (0 .. 2) {
      $d += ($p->[$k] - $x[$k])**2;
      $lo[$k] = $p->[$k] if !defined $lo[$k] || $p->[$k] < $lo[$k];
      $hi[$k] = $p->[$k] if !defined $hi[$k] || $p->[$k] > $hi[$k];
    }
    ($best, $dmin) = ($id, $d) if !defined $dmin || $d < $dmin;
  }
  my $size = 0; $size += ($hi[$_] - $lo[$_])**2 for 0 .. 2;
  return $dmin <= 1e-12 * $size ? $best : undef;
}

my $failures = 0;
for my $c (@checks) {
  my $r = $results{$c->{step}} //= read_result("$result.$c->{step}");
  my ($label, $k) = $c->{item} =~ /^(.*?)(?:\.(\d+))?$/;
  my $kind = $c->{at} eq 'global' ? 'global' : exists $r->{node}{$label} ? 'node' : 'elem';
  my $values = $r->{$kind}{$label};
  fail_use("expected.txt line $c->{line}: $label is not in $result.$c->{step}") if !$values;
  my $component = sub {
    my $v = $values->{shift()} or return undef;
    return defined $k ? $v->[$k - 1] : (@$v == 1 ? $v->[0] : undef);
  };
  my $value;
  if ($c->{at} eq 'global') {
    $value = $component->(0);
  } elsif ($c->{at} =~ /^(max|min|maxabs|sum)$/) {
    for my $id (keys %$values) {
      my $v = $component->($id);
      $v = abs($v) if $c->{at} eq 'maxabs';
      if ($c->{at} eq 'sum') { $value += $v; }
      elsif (!defined $value || ($c->{at} eq 'min' ? $v < $value : $v > $value)) { $value = $v; }
    }
  } else {
    fail_use("expected.txt line $c->{line}: a coordinate takes a node item") if $kind ne 'node';
    my $id = node_at($c->{at});
    fail_use("expected.txt line $c->{line}: no node of $variant lies at $c->{at}") if !defined $id;
    $value = $component->($id);
  }
  fail_use("expected.txt line $c->{line}: give the component of $label as $label.k") if !defined $value;

  my $reference = $c->{reference};
  $reference = abs($reference) if $c->{at} eq 'maxabs';
  my $error = $value - $reference;
  my ($ok, $shown);
  if ($c->{tolerance} =~ /^(.*)%$/) {
    fail_use("expected.txt line $c->{line}: a relative tolerance needs a nonzero reference") if $reference == 0;
    $ok = abs($error) <= $1 / 100 * abs($reference);
    $shown = sprintf("%+.3f%%", 100 * $error / abs($reference));
  } else {
    $ok = abs($error) <= $c->{tolerance};
    $shown = sprintf("%+.4e", $error);
  }
  printf("    %s step %s %s %s: %.6e (reference %s, error %s, tolerance %s): %s\n",
    $variant, $c->{step}, $c->{item}, $c->{at}, $value, $c->{reference}, $shown, $c->{tolerance},
    $ok ? 'success' : 'failure');
  $failures++ if !$ok;
}
exit($failures ? 1 : 0);
