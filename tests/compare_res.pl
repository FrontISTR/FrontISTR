#!/usr/bin/perl
#
# Compare a result file of fistr1 with its reference result
#
# Usage: compare_res.pl REFERENCE RESULT
#
# Each item of the reference must meet both of the following.
#   norm   With N the L2 norm of all its values (the square root of the sum of their squares),
#            |N_ref - N_result| / N_ref < 1e-4     (without dividing when N_ref < 1e-8)
#   value  With v each value of each node or element, paired by its ID, and V_ref the largest |v_ref|,
#            max |v_ref - v_result| / V_ref < 1e-2 (without dividing when V_ref < 1e-8)
#          This finds values that move between nodes or change sign, which keep the norm.
# An item, node or element that is not in RESULT is a failure, and those only in RESULT are ignored.
# A NaN is a failure, also if both have it.
# A REFERENCE without an item is a failure.
# An eigenvalue result is compared by EIGENVALUE only.
#

my $path_ref  = shift;
my $path_test = shift;
use Data::Dumper;

my $eps = 1e-8;

my ($r_norm, $r_val)=func($path_ref);
my %r=%$r_norm;
#print Dumper {%r};
my ($t_norm, $t_val)=func($path_test);
my %t=%$t_norm;
#print Dumper {%t};
my $return=0;
if (!%r) { print "    error: no item in $path_ref\n"; exit(1); }

foreach my $key(sort keys(%r)){
  my $res;
  if ($r{$key} < $eps){
    $res = $r{$key} - $t{$key};
  }else{
    $res = ($r{$key} - $t{$key})/$r{$key};
  }
  next if (exists $r{"EIGENVALUE"} and $key ne "EIGENVALUE");
  my ($diff, $id) = max_diff($r_val->{$key}, $t_val->{$key});
  if (abs($res) < 1e-4 and defined $diff and $diff < 1e-2){
    print "    $key: \n";
    print "      result:   success\n";
  }else{
    print "    $key: \n";
    print "      result:   failure\n";
    $return=1;
  }
  print "      residual: $res   \n";
  print "      max diff: ", (!defined $diff ? "no value for ID $id" : $diff == 0 ? 0 : "$diff at ID $id"), "\n";
}
exit($return);

# The largest difference of the values of an item and the ID where it is,
# or undef and an ID whose values are not in the result
sub max_diff{
  my ($ref, $test) = @_;
  my ($max, $diff, $at) = (0, 0, "");
  foreach my $id(sort { $a <=> $b } keys(%$ref)){
    my ($v, $w) = ($ref->{$id}, $test->{$id});
    return (undef, $id) if (!defined $w or @$w != @$v);
    for (my $k=0;$k<@$v;$k++){
      my $d = abs($v->[$k] - $w->[$k]);
      return ($d, $id) if ($d != $d); # NaN
      ($diff, $at) = ($d, $id) if ($d > $diff);
      $max = abs($v->[$k]) if (abs($v->[$k]) > $max);
    }
  }
  return (($max < $eps ? $diff : $diff/$max), $at);
}


sub func{
  my %ref;
  my $node, $elem, $node_header_cnt, $elem_header_cnt, $global_header_cnt;
  my @global_header_num,  @global_header_name;
  my @node_header_num,  @elem_header_num;
  my @node_header_name, @elem_header_name;
  my %norm;
  my %val;    # item name -> ID -> values
  $path = shift;
  if (! -e $path) { print "    error: FILE_NOT_FOUND\n"; exit(127); }
  open(DF, "< $path") or die("Error");
  while(my $lin = <DF>){
    if ($lin =~ /\*global/) {
      ($global_header_cnt)=split(/\s+/,<DF>);
      @global_header_num=(); @global_header_name=();
      for (my $i=0;$i<int(($global_header_cnt+9)/10);$i++){ push(@global_header_num,split(/\s+/,<DF>)) }
      for (my $i=0;$i<$global_header_cnt;$i++) { chomp($line=<DF>); push(@global_header_name,$line);}
      my $ii = 0;
      my $l;
      my $pline; $pline += $_ for @global_header_num; $pline = int(($pline+(5-1))/5);
      for (my $i=0;$i<$pline;$i++) { my $line = <DF>; $l .= $line; }
      my @p = split(/\s+/,$l);
      for (my $j=0;$j<=$#global_header_num;$j++){
        for (my $k=0;$k<$global_header_num[$j];$k++){
          $norm{$global_header_name[$j]} += $p[$ii]**2;
          push(@{$val{$global_header_name[$j]}{0}}, $p[$ii]);
          $ii++;
        }
      }
    }

    if ($lin =~ /\*data/) {
      ($node,$elem)          =split(/\s+/,<DF>);
      ($node_header_cnt,$elem_header_cnt)=split(/\s+/,<DF>);
      #print "$node, $elem\n";
      #print "$node_header_cnt, $elem_header_cnt\n\n";
      @node_header_num=(); @node_header_name=();
      for (my $i=0;$i<int(($node_header_cnt+9)/10);$i++){ push(@node_header_num,split(/\s+/,<DF>)) }
      for (my $i=0;$i<$node_header_cnt;$i++) { chomp($line=<DF>); push(@node_header_name,$line);}
      #for (my $i=0;$i<$node_header_cnt;$i++) { print $node_header_num[$i].", ";print $node_header_name[$i]."\n";}
      my $pline; $pline += $_ for @node_header_num; $pline = int(($pline+(5-1))/5);
      #print $pline ."\n\n";
      for (my $i=0;$i<$node;$i++) {
        my $nodei=int(<DF>);
        my $l;
        for (my $j=0;$j<$pline;$j++) { my $line = <DF>; $l .= $line; }
        my @p = split(/\s+/,$l);
        my $ii;
        for (my $j=0;$j<=$#node_header_num;$j++){
          #print $node_header_name[$j]. " " . $node_header_num[$j]."\n";
          for (my $k=0;$k<$node_header_num[$j];$k++){
            #print $p[$ii] . "\n";
            $norm{$node_header_name[$j]} += $p[$ii]**2;
            push(@{$val{$node_header_name[$j]}{$nodei}}, $p[$ii]);
            $ii++;
          }
        }
      }
      @elem_header_num=(); @elem_header_name=();
      for (my $i=0;$i<int(($elem_header_cnt+9)/10);$i++){ push(@elem_header_num,split(/\s+/,<DF>)) }
      for (my $i=0;$i<$elem_header_cnt;$i++) { chomp($line=<DF>); push(@elem_header_name,$line);}
      #for (my $i=0;$i<$elem_header_cnt;$i++) { print $elem_header_num[$i].", ";print $elem_header_name[$i]."\n";}
      my $pline; $pline += $_ for @elem_header_num; $pline = int(($pline+(5-1))/5);
      for (my $i=0;$i<$elem;$i++) {
        my $elemi=int(<DF>);
        my $l;
        for (my $j=0;$j<$pline;$j++) { my $line = <DF>; $l .= $line; }
        my @p = split(/\s+/,$l);
        my $ii;
        for (my $j=0;$j<=$#elem_header_num;$j++){
          #print $elem_header_name[$j]. " " . $elem_header_num[$j]."\n";
          for (my $k=0;$k<$elem_header_num[$j];$k++){
            #print $p[$ii] . "\n";
            $norm{$elem_header_name[$j]} += $p[$ii]**2;
            push(@{$val{$elem_header_name[$j]}{$elemi}}, $p[$ii]);
            $ii++;
          }
        }
      }
    }
  }
  close(DF);
  foreach my $key(keys(%norm)){
    $norm{$key} = $norm{$key}**0.5;
  }
  return (\%norm, \%val);
}
