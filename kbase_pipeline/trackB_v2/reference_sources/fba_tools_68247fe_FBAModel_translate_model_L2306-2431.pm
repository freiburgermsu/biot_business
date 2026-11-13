sub translate_model {
	my $self = shift;
	my $args = Bio::KBase::ObjectAPI::utilities::args(["proteome_comparison"], {
		keep_nogene_rxn => 1,
		translation_policy => "translate_only"
	}, @_);
	my $protcomp = $args->{proteome_comparison};
	my $genome = $self->genome();
	my $ftrs = $genome->features();
	my $numftrs = @{$ftrs};
	my $ftrhash;
	for (my $i=0; $i < @{$ftrs}; $i++) {
		$ftrhash->{$ftrs->[$i]->id()} = 1;
	}
	my $onewgenome = $self->getLinkedObject($protcomp->{genome1ref});
	$ftrs = $onewgenome->features();
	my $matchcount = 0;
	for (my $i=0; $i < @{$ftrs}; $i++) {
		if (defined($ftrhash->{$ftrs->[$i]->id()})) {
			$matchcount++;
		}
	}
	my $newgenome = $self->getLinkedObject($protcomp->{genome2ref});
	$ftrs = $newgenome->features();
	my $omatchcount = 0;
	for (my $i=0; $i < @{$ftrs}; $i++) {
		if (defined($ftrhash->{$ftrs->[$i]->id()})) {
			$omatchcount++;
		}
	}
	my $ref = $protcomp->{genome2ref};
	my $map = $protcomp->{proteome1map};
	my $list = $protcomp->{proteome1names};
	my $data = $protcomp->{data1};
	my $omap = $protcomp->{proteome2map};
	my $olist = $protcomp->{proteome2names};
	my $odata = $protcomp->{data2};
	if ($omatchcount >  $matchcount) {
		$newgenome = $onewgenome;
		$matchcount = $omatchcount;
		$ref = $protcomp->{genome1ref};
		$map = $protcomp->{proteome2map};
		$list = $protcomp->{proteome2names};
		$data = $protcomp->{data2};
		$omap = $protcomp->{proteome1map};
		$olist = $protcomp->{proteome1names};
		$odata = $protcomp->{data1};
	}
	if ($numftrs == 0) {
		Bio::KBase::ObjectAPI::utilities::error("The model is associated with a genome that contains no features!");
	}
	print "Fraction of matching features between model genomes and proteome comparison:".$matchcount/$numftrs."\n";
	if ($matchcount/$numftrs < 0.8) {
		Bio::KBase::ObjectAPI::utilities::error("Proteome comparison does not involve genome used in model!");
	}
	my $translate;
	$ftrhash = {};
	for(my $i=0; $i < @{$data}; $i++) {
		for (my $j=0; $j < @{$data->[$i]}; $j++) {
			if ($data->[$i]->[$j]->[2] == 100) {
				push(@{$translate->{$list->[$i]}},$olist->[$data->[$i]->[$j]->[0]]);
				if ($args->{translation_policy} eq "add_reactions_for_unique_genes") {
					$ftrhash->{$olist->[$data->[$i]->[$j]->[0]]} = 1;
				}
			}
		}
	}
	my $reactions = $self->modelreactions();
	for (my $i=0; $i < @{$reactions}; $i++) {
		my $rxn = $reactions->[$i];
		my $prots = $rxn->modelReactionProteins();
		my $keeprxn = 0;
		my $rxnftrs = 0;
		for (my $j=0; $j < @{$prots}; $j++) {
			my $sus = $prots->[$j]->modelReactionProteinSubunits();
			my $keep = 0;
			for (my $k=0; $k < @{$sus}; $k++) {
				my $ftrs = $sus->[$k]->features();
				my $newftrs = [];
				for (my $m=0; $m < @{$ftrs}; $m++) {
					$rxnftrs = 1;
					if (defined($translate->{$ftrs->[$m]->id()})) {
						foreach my $gene (@{$translate->{$ftrs->[$m]->id()}}) {
							my $newftr = $newgenome->getObject("features",$gene);
							if ($args->{translation_policy} eq "reconcile") {
								$ftrhash->{$newftr->id()} = 1;
							}
							push(@{$newftrs},$newftr->_reference());
						}
					}
				}
				if (@{$newftrs} > 0) {
					$keep = 1;
					$keeprxn = 1;
				}
				$sus->[$k]->feature_refs($newftrs);
			}
			if ($keep == 0) {
				$rxn->removeLinkArrayItem("modelReactionProteins",$prots->[$j]);
			}
		}
		if (@{$rxn->modelReactionProteins()} == 0 || $keeprxn == 0) {
			if ($rxnftrs == 1 || $args->{keep_nogene_rxn} == 0) {
				$self->remove("modelreactions",$rxn);
			}
		}
	}
	$self->genome_ref($protcomp->{'_reference'}.";".$ref);
	$self->name($newgenome->scientific_name());
	$self->genome($newgenome);
	if ($args->{translation_policy} ne "translate_only") {
		my $extra_features = [];
		$ftrs = $newgenome->features();
		for (my $i=0; $i < @{$ftrs}; $i++) {
			if (!defined($ftrhash->{$ftrs->[$i]->id()})) {
				push(@{$extra_features},$ftrs->[$i]);
			}
		}
		$self->template()->extend_model_from_features({
			model => $self,
			features => $extra_features
		});
	}
	return {};
}

