sub loadGPRFromString {
	my $self = shift;
	my $gprstring = shift;
	my $genetranslation = shift;
	my $geneAliases = $self->parent()->genome()->geneAliasHash();
	my $gpr = Bio::KBase::ObjectAPI::utilities::translateGPRHash(Bio::KBase::ObjectAPI::utilities::parseGPR($gprstring));
	my $missingGenes;
	for (my $m=0; $m < @{$gpr}; $m++) {
		my $protObj = $self->add("modelReactionProteins",{
			complex_ref => "",
			note => "Imported GPR",
			modelReactionProteinSubunits => []
		});		
		for (my $j=0; $j < @{$gpr->[$m]}; $j++) {
			my $subObj = $protObj->add("modelReactionProteinSubunits",{
				role => "",
				triggering => 0,
				optionalSubunit => 0,
				note => "Imported GPR",
				feature_refs => []
			});		
			for (my $k=0; $k < @{$gpr->[$m]->[$j]}; $k++) {
				my $ftrID = $gpr->[$m]->[$j]->[$k];
				if (defined($genetranslation) && defined($genetranslation->{$ftrID})) {
					for (my $n=0; $n < @{$genetranslation->{$ftrID}}; $n++) {
						my $newftrID = $genetranslation->{$ftrID}->[$n];
						if (!defined($geneAliases->{$newftrID}) && $newftrID =~ m/(.+\d)\.\d+$/) {
							 if (defined($geneAliases->{$1})) {
							 	$newftrID = $1;
							 }
						}
						if (!defined($geneAliases->{$newftrID}) && defined($geneAliases->{"kb|".$newftrID})) {
							 $newftrID = "kb|".$newftrID;
						}
						if (!defined($geneAliases->{$newftrID}) && defined($geneAliases->{"fig|".$newftrID})) {
							 $newftrID = "fig|".$newftrID;
						}
						if (!defined($geneAliases->{$newftrID})) {
							$missingGenes->{$newftrID} = 1;
						} else {
							$subObj->addLinkArrayItem("features",$geneAliases->{$newftrID});
						}
					}
				} else {
					if (!defined($geneAliases->{$ftrID}) && $ftrID =~ m/(.+\d)\.\d+$/) {
						 if (defined($geneAliases->{$1})) {
						 	$ftrID = $1;
						 }
					}
					if (!defined($geneAliases->{$ftrID}) && defined($geneAliases->{"kb|".$ftrID})) {
						 $ftrID = "kb|".$ftrID;
					}
					if (!defined($geneAliases->{$ftrID}) && defined($geneAliases->{"fig|".$ftrID})) {
						 $ftrID = "fig|".$ftrID;
					}
					if (!defined($geneAliases->{$ftrID})) {
						$missingGenes->{$ftrID} = 1;
					} else {
						$subObj->addLinkArrayItem("features",$geneAliases->{$ftrID});
					}
				}
			}
		}
