	});
	#Checking cache for objects
	my $newrefs = [];
	for (my $i=0; $i < @{$refs}; $i++) {
		if ($refs->[$i] =~ m/^489\/6\/\d+$/ || $refs->[$i] =~ m/^kbase\/default\/\d+$/) {
			$refs->[$i] = "kbase/default";
		} elsif ($refs->[$i] =~ m/(.+;)489\/6\/\d+$/ || $refs->[$i] =~ m/(.+;)kbase\/default\/\d+$/) {
			$refs->[$i] = $1."kbase/default";
		}
		my $array = [split(/;/,$refs->[$i])];
		my $finalref = pop(@{$array});
