sub translate_to_localrefs {
	my $self = shift;
	my %seen = ();
	$self->initialize_attributes();
	my $compartments = $self->modelcompartments();
    for (my $i=0; $i < @{$compartments}; $i++) {
		if ($compartments->[$i]->compartment_ref() =~ m/\/([^\/]+)$/) {
			my $ind = $compartments->[$i]->compartmentIndex();
			if (! $seen{ $1.$ind }++) {
				$compartments->[$i]->compartment_ref("~/template/compartments/id/" . $1);
			} else {
				print "Removeing duplicated compartment: ".$compartments->[$i]->label()."\n";
				$self->remove("modelcompartments",$compartments->[$i]);
			}
		}
    }
	my $compounds = $self->modelcompounds();
    for (my $i=0; $i < @{$compounds}; $i++) {
		if ($compounds->[$i]->compound_ref() =~ m/\/([^\/]+)$/) {
			$compounds->[$i]->compound_ref("~/template/compounds/id/".$1);
		}
    }
    my $reactions = $self->modelreactions();
    for (my $i=0; $i < @{$reactions}; $i++) {
		my $array = [split(/_/,$reactions->[$i]->id())];
	 	my $comp = pop(@{$array});
	 	$comp =~ s/\d+//;
		if ($reactions->[$i]->reaction_ref() =~ m/\/([^\/]+?)(_[^\/])?$/) {
			$reactions->[$i]->reaction_ref("~/template/reactions/id/".$1."_".$comp);
		}
		my $prots = $reactions->[$i]->modelReactionProteins();
    	for (my $j=0; $j < @{$prots}; $j++) {
    		if (defined($prots->[$j]->complex_ref()) && $prots->[$j]->complex_ref() =~ m/\/([^\/]+)$/) {
    			$prots->[$j]->complex_ref("~/template/complexes/name/".$1);
    		}
    		my $subunits = $prots->[$j]->modelReactionProteinSubunits();
    		for (my $k=0; $k < @{$subunits}; $k++) {
    			my $ftrrefs = $subunits->[$k]->feature_refs();
    			for (my $m=0; $m < @{$ftrrefs}; $m++) {
    				if ($ftrrefs->[$m] =~ m/\/([^\/]+)$/) {
    					$ftrrefs->[$m] = "~/genome/features/id/".$1;
    				}
    			}
    		}
    	}
    }
}
