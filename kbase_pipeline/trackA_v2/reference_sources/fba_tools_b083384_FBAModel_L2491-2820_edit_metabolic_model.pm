sub edit_metabolic_model {
	my ($self,$params) = @_;
    $params = Bio::KBase::ObjectAPI::utilities::args([], {
    	compounds_to_add => [],
    	compounds_to_change => [],
    	biomasses_to_add => [],
    	biomass_compounds_to_change => [],
    	reactions_to_remove => [],
    	reactions_to_change => [],
    	reactions_to_add => [],
    	edit_compound_stoichiometry => []
    },$params);
	my $output = {
		id => Data::UUID->new()->create_str(),
    	timestamp => DateTime->now()->datetime(),
		compounds_added => [],
		compounds_changed => [],
		biomass_added => [],
		biomass_compounds_removed => [],
		biomass_compounds_added => [],
		biomass_compounds_changed => [],
		reactions_added => [],
		reactions_changed => [],
		reactions_removed => []
	};
	Bio::KBase::utilities::log("Adding specified compounds");
	my $uuid = Data::UUID->new()->create_str();
	my $translation = {};
	for (my $i=0; $i < @{$params->{compounds_to_add}}; $i++) {
		if (defined($params->{compounds_to_add}->[$i]->{add_compartment_id})) {
			if (ref($params->{compounds_to_add}->[$i]->{add_compartment_id}) eq "ARRAY") {
				$params->{compounds_to_add}->[$i]->{add_compartment_id} = $params->{compounds_to_add}->[$i]->{add_compartment_id}->[0];
			}
		}
		my $cpdref = "~/template/compounds/id/cpd00000";
		$params->{compounds_to_add}->[$i]->{add_compound_id} =~ s/_[a-z]\d+$//;
		if ($params->{compounds_to_add}->[$i]->{add_compound_id} =~ m/cpd\d+/) {
			my $cpdobj = $self->template()->getObject("compounds",$params->{compounds_to_add}->[$i]->{add_compound_id});
			if (defined($cpdobj)) {
				$cpdref = "~/template/compounds/id/".$params->{compounds_to_add}->[$i]->{add_compound_id};
				if (!defined($params->{compounds_to_add}->[$i]->{add_compound_charge}) || $params->{compounds_to_add}->[$i]->{add_compound_charge} eq "") {
					$params->{compounds_to_add}->[$i]->{add_compound_charge} = $cpdobj->defaultCharge();
				}
				if (!defined($params->{compounds_to_add}->[$i]->{add_compound_name}) || $params->{compounds_to_add}->[$i]->{add_compound_name} eq "") {
					$params->{compounds_to_add}->[$i]->{add_compound_name} = $cpdobj->name();
				}
				if (!defined($params->{compounds_to_add}->[$i]->{add_compound_formula}) || $params->{compounds_to_add}->[$i]->{add_compound_formula} eq "") {
					$params->{compounds_to_add}->[$i]->{add_compound_formula} = $cpdobj->formula();
				}
			}
		}
		if (!defined $params->{compounds_to_add}->[$i]->{add_compartment_id}){
			Bio::KBase::utilities::error("Must specify a compartment id for new compounds");
		}
		my $mdlcpd = $self->add("modelcompounds",{
			id => $params->{compounds_to_add}->[$i]->{add_compound_id}."_".$params->{compounds_to_add}->[$i]->{add_compartment_id},
			modelcompartment_ref => "~/modelcompartments/id/".$params->{compounds_to_add}->[$i]->{add_compartment_id},
			compound_ref => $cpdref,
			charge => $params->{compounds_to_add}->[$i]->{add_compound_charge},
			formula => $params->{compounds_to_add}->[$i]->{add_compound_formula},
			name => $params->{compounds_to_add}->[$i]->{add_compound_name}
		});
		$translation->{$params->{compounds_to_add}->[$i]->{add_compound_id}} = $mdlcpd->id();
		push(@{$output->{compounds_added}},$mdlcpd->id());
	}
	Bio::KBase::utilities::log("Changing specified compounds");
	for (my $i=0; $i < @{$params->{compounds_to_change}}; $i++) {
		if (defined($params->{compounds_to_change}->[$i]->{compound_id})) {
			if (ref($params->{compounds_to_change}->[$i]->{compound_id}) eq "ARRAY") {
				$params->{compounds_to_change}->[$i]->{compound_id} = $params->{compounds_to_change}->[$i]->{compound_id}->[0];
			}
		}
		my $id = $params->{compounds_to_change}->[$i]->{compound_id};
		if (defined($translation->{$id})) {
			$id = $translation->{$id};
		}
		my $cpd = $self->getObject("modelcompounds",$id);
		if (defined($cpd)) {
			if (defined($params->{compounds_to_change}->[$i]->{compound_name}) && $params->{compounds_to_change}->[$i]->{compound_name} ne "") {
				$cpd->name($params->{compounds_to_change}->[$i]->{compound_name});
			}
			if (defined($params->{compounds_to_change}->[$i]->{compound_charge}) && $params->{compounds_to_change}->[$i]->{compound_charge} ne "") {
				$cpd->charge($params->{compounds_to_change}->[$i]->{compound_charge});
			}
			if (defined($params->{compounds_to_change}->[$i]->{compound_formula}) && $params->{compounds_to_change}->[$i]->{compound_formula} ne "") {
				$cpd->formula($params->{compounds_to_change}->[$i]->{compound_formula});
			}
			push(@{$output->{compounds_changed}},$cpd->id());
		}
	}
	Bio::KBase::utilities::log("Adding biomass reactions");
	my $tbio = $self->template()->biomasses()->[0];
	my $hash;
	my $list = ["name","dna","rna","protein","lipid","cellwall","cofactor","energy","other"];
	for (my $j=0; $j < @{$list}; $j++) {
		my $function = $list->[$j];
		$hash->{$function} = $tbio->$function();
	}
	for (my $i=0; $i < @{$params->{biomasses_to_add}}; $i++) {
		for (my $j=0; $j < @{$list}; $j++) {
			my $function = $list->[$j];
			$tbio->$function($hash->{$function});
			if (defined($params->{biomasses_to_add}->[$i]->{"biomass_".$list->[$j]})) {
				$tbio->$function($params->{biomasses_to_add}->[$i]->{"biomass_".$list->[$j]});
			}
		}
		my $bio = $tbio->addBioToModel({
			gc => $self->genome()->gc_content(),
			model => $self
		});
		push(@{$output->{biomass_added}},$bio->id());
	}
	Bio::KBase::utilities::log("Changing specified biomass compounds");
	for (my $i=0; $i < @{$params->{biomass_compounds_to_change}}; $i++) {
		if (defined($params->{biomass_compounds_to_change}->[$i]->{biomass_id})) {
			if (ref($params->{biomass_compounds_to_change}->[$i]->{biomass_id}) eq "ARRAY") {
				$params->{biomass_compounds_to_change}->[$i]->{biomass_id} = $params->{biomass_compounds_to_change}->[$i]->{biomass_id}->[0];
			}
		}
		if (defined($params->{biomass_compounds_to_change}->[$i]->{biomass_compound_id})) {
			if (ref($params->{biomass_compounds_to_change}->[$i]->{biomass_compound_id}) eq "ARRAY") {
				$params->{biomass_compounds_to_change}->[$i]->{biomass_compound_id} = $params->{biomass_compounds_to_change}->[$i]->{biomass_compound_id}->[0];
			}
		}
		my $biocpd = $params->{biomass_compounds_to_change}->[$i];
		my $bio = $self->getObject("biomasses",$biocpd->{biomass_id});
		if (defined($bio)) {
			my $biocpds = $bio->biomasscompounds();
			my $found = 0;
			for (my $j=0; $j < @{$biocpds}; $j++) {
				if ($biocpds->[$j]->modelcompound_ref() =~ m/([^\/]+)$/) {
					if ($1 eq $biocpd->{biomass_compound_id}) {
						$found = 1;
						if ($biocpd->{biomass_coefficient} == 0) {
							push(@{$output->{biomass_compounds_removed}},$biocpd->{biomass_compound_id});
							$bio->remove("biomasscompounds",$biocpds->[$j]);
						} else {
							push(@{$output->{biomass_compounds_changed}},$biocpd->{biomass_compound_id});
							$biocpds->[$j]->coefficient($biocpd->{biomass_coefficient});
						}
					}
				}
			}
			if ($found == 0 && $biocpd->{biomass_coefficient} != 0) {
				push(@{$output->{biomass_compounds_added}},$biocpd->{biomass_compound_id});
				$bio->add("biomasscompounds",{
					modelcompound_ref => "~/modelcompounds/id/".$biocpd->{biomass_compound_id},
					coefficient => $biocpd->{biomass_coefficient}
				});
			}
		}
	}
	Bio::KBase::utilities::log("Removing reactions");
	for (my $i=0; $i < @{$params->{reactions_to_remove}}; $i++) {
		my $rxnobj = $self->getObject("modelreactions",$params->{reactions_to_remove}->[$i]);
    	if (defined($rxnobj)) {
#    		if (!defined($self->deleted_reactions()->{$rxnobj->id()})) {
#    			$self->deleted_reactions()->{$rxnobj->id()} = $rxnobj->serializeToDB();
#    		}
#    		$self->deleted_reactions()->{$rxnobj->id()}->{edits}->{$uuid} = {
#				status => "deleted",
#				reaction => $params->{reactions_to_remove}->[$i],
#			    compartment => $rxnobj->modelCompartmentLabel(),
#			    direction => [$rxnobj->direction(),undef],
#			    gpr => [$rxnobj->gprString(),undef],
#			    equation => [$rxnobj->equation(),undef],
#			    pathway => [$rxnobj->pathway(),undef],
#			    name => [$rxnobj->name(),undef],
#			    reference => [$rxnobj->reference(),undef],
#			};
    		$self->remove("modelreactions",$rxnobj);
    		push(@{$output->{reactions_removed}},$params->{reactions_to_remove}->[$i]);
    	}
	}
	Bio::KBase::utilities::log("Adding reactions");
	for (my $i=0; $i < @{$params->{reactions_to_add}}; $i++) {
		if (defined($params->{reactions_to_add}->[$i]->{reaction_compartment_id})) {
			if (ref($params->{reactions_to_add}->[$i]->{reaction_compartment_id}) eq "ARRAY") {
				$params->{reactions_to_add}->[$i]->{reaction_compartment_id} = $params->{reactions_to_add}->[$i]->{reaction_compartment_id}->[0];
			}
		}
		my $rxnadd = $params->{reactions_to_add}->[$i];
		$rxnadd->{add_reaction_id} =~ s/_[a-z]\d+$//;
		if (!defined($rxnadd->{reaction_compartment_id}) || $rxnadd->{reaction_compartment_id} eq "") {
			$rxnadd->{reaction_compartment_id} = "c0";
		}
		my $rxnobj = $self->template()->getObject("reactions",$rxnadd->{add_reaction_id}."_".substr($rxnadd->{reaction_compartment_id},0,1));
		if (!defined($rxnobj) && $rxnadd->{add_reaction_id} =~ m/rxn\d+/) {
			$rxnobj = $self->template()->biochemistry()->getObject("reactions",$rxnadd->{add_reaction_id});
		}
		my $rxnref = "~/template/reactions/id/rxn00000_c";
		if (!defined $rxnadd->{reaction_compartment_id}){
			Bio::KBase::utilities::error("Must specify a compartment id for new reactions");
		}
		if (defined($rxnobj)) {
			if (!defined($rxnadd->{add_reaction_name}) || $rxnadd->{add_reaction_name} eq "") {
				$rxnadd->{add_reaction_name} = $rxnobj->name();
			}
			if (!defined($rxnadd->{add_reaction_direction}) || $rxnadd->{add_reaction_direction} eq "") {
				$rxnadd->{add_reaction_direction} = $rxnobj->direction();
			}
			if ($rxnobj->id() =~ m/rxn\d+_[a-z]+/) {
				$rxnref = "~/template/reactions/id/".$rxnobj->id();
			}
		} else {
			if (!defined($rxnadd->{add_reaction_name}) || $rxnadd->{add_reaction_name} eq "") {
				$rxnadd->{add_reaction_name} = $rxnadd->{add_reaction_id};
			}
			if (!defined($rxnadd->{add_reaction_direction}) || $rxnadd->{add_reaction_direction} eq "") {
				$rxnadd->{add_reaction_direction} = "=";
			}
		}
		my $mdlrxnobj = $self->add("modelreactions",{
			id => $rxnadd->{add_reaction_id}."_".$rxnadd->{reaction_compartment_id},
			reaction_ref => $rxnref,
			name => $rxnadd->{add_reaction_name},
			direction => $rxnadd->{add_reaction_direction},
			modelcompartment_ref => "~/modelcompartments/id/".$rxnadd->{reaction_compartment_id}
		});		
		if (defined($rxnadd->{equation})) {
			$self->LoadExternalReactionEquation({
				equation => $rxnadd->{equation},
				compounds => {},
				reaction => $mdlrxnobj
			});
		} elsif (defined($rxnobj)) {
			my $reactants;
			if ($rxnobj->id() =~ m/rxn\d+_[a-z]+/) {
				$reactants = $rxnobj->templateReactionReagents();
				for (my $i=0; $i < @{$reactants}; $i++) {
					my $reactantobj = $self->getObject("modelcompounds",$reactants->[$i]->templatecompcompound()->id().substr($rxnadd->{reaction_compartment_id},1));
					if (!defined($reactantobj)) {
						$reactantobj = $self->add("modelcompounds",{
							id => $reactants->[$i]->templatecompcompound()->id().substr($rxnadd->{reaction_compartment_id},1),
							compound_ref => "~/template/compounds/".$reactants->[$i]->templatecompcompound()->templatecompound()->id(),
							aliases => [],
							name => $reactants->[$i]->templatecompcompound()->templatecompound()->name(),
							charge => $reactants->[$i]->templatecompcompound()->charge(),
							maxuptake => $reactants->[$i]->templatecompcompound()->maxuptake(),
							formula => $reactants->[$i]->templatecompcompound()->formula(),
							modelcompartment_ref => "~/modelcompartments/id/".$reactants->[$i]->templatecompcompound()->templatecompartment()->id().substr($rxnadd->{reaction_compartment_id},1)
						});
					}
					$mdlrxnobj->add("modelReactionReagents",{
						modelcompound_ref => "~/modelcompounds/id/".$reactantobj->id(),
						coefficient => $reactants->[$i]->coefficient()
					});
				}
			} else {
				$reactants = $rxnobj->reagents();
				my $multicomp = 0;
				my $firstcomp = $reactants->[0]->compartment()->id();
				for (my $i=1; $i < @{$reactants}; $i++) {
					if ($reactants->[$i]->compartment()->id() ne $firstcomp) {
						$multicomp = 1;
					}
				}
				for (my $i=0; $i < @{$reactants}; $i++) {
					my $rxnindex = substr($rxnadd->{reaction_compartment_id},1);
					my $templatecomp = $reactants->[$i]->compartment()->id();
					my $reactcomp = $templatecomp.$rxnindex;
					if ($multicomp == 0 || $templatecomp eq "c") {
						$reactcomp = $rxnadd->{reaction_compartment_id};
					}
					my $cpdid = $reactants->[$i]->compound()->id();
					$cpdid = $cpdid."_".$reactcomp;
					my $rxnname = $reactants->[$i]->compound()->name();
					$rxnname = $rxnname."_".$reactcomp;
					my $reactantobj = $self->getObject("modelcompounds",$cpdid);
					if (!defined($reactantobj)) {
						my $cpdref = "~/template/compounds/cpd00000";
						if (defined($self->template()->getObject("compounds",$reactants->[$i]->compound()->id()))) {
							$cpdref = "~/template/compounds/".$reactants->[$i]->compound()->id();
						}
						$reactantobj = $self->add("modelcompounds",{
							id => $cpdid,
							compound_ref => $cpdref,
							aliases => [],
							name => $rxnname,
							charge => $reactants->[$i]->compound()->defaultCharge(),
							maxuptake => 100,
							formula => $reactants->[$i]->compound()->formula(),
							modelcompartment_ref => "~/modelcompartments/id/".$reactcomp
						});
					}
					$mdlrxnobj->add("modelReactionReagents",{
						modelcompound_ref => "~/modelcompounds/id/".$reactantobj->id(),
						coefficient => $reactants->[$i]->coefficient()
					});
				}
			}
		}
		if (defined($rxnadd->{add_reaction_gpr})) {
			$mdlrxnobj->loadGPRFromString($rxnadd->{add_reaction_gpr});
		}
		push(@{$output->{reactions_added}},$mdlrxnobj->id());
	}
	Bio::KBase::utilities::log("Changing reactions");
	my $rxntranslation;
	for (my $i=0; $i < @{$params->{reactions_to_change}}; $i++) {
		if (defined($params->{reactions_to_change}->[$i]->{change_reaction_id})) {
			if (ref($params->{reactions_to_change}->[$i]->{change_reaction_id}) eq "ARRAY") {
				$params->{reactions_to_change}->[$i]->{change_reaction_id} = $params->{reactions_to_change}->[$i]->{change_reaction_id}->[0];
			}
		}
		my $mdlrxn = $self->getObject("modelreactions",$params->{reactions_to_change}->[$i]->{change_reaction_id});
		if (defined($mdlrxn)) {
			if (defined($params->{reactions_to_change}->[$i]->{change_reaction_name})) {
				$mdlrxn->name($params->{reactions_to_change}->[$i]->{change_reaction_name});
			}
			if (defined($params->{reactions_to_change}->[$i]->{change_reaction_direction})) {
				$mdlrxn->direction($params->{reactions_to_change}->[$i]->{change_reaction_direction});
			}
			if (defined($params->{reactions_to_change}->[$i]->{change_reaction_gpr})) {
				$mdlrxn->loadGPRFromString($params->{reactions_to_change}->[$i]->{change_reaction_gpr});
			}
			$rxntranslation->{$params->{reactions_to_change}->[$i]->{change_reaction_id}} = $mdlrxn->id();
			push(@{$output->{reactions_changed}},$mdlrxn->id());
		}
	}
	Bio::KBase::utilities::log("Editing reactants");
	for (my $i=0; $i < @{$params->{edit_compound_stoichiometry}}; $i++) {
		if (defined($params->{edit_compound_stoichiometry}->[$i]->{stoich_reaction_id})) {
			if (ref($params->{edit_compound_stoichiometry}->[$i]->{stoich_reaction_id}) eq "ARRAY") {
				$params->{edit_compound_stoichiometry}->[$i]->{stoich_reaction_id} = $params->{edit_compound_stoichiometry}->[$i]->{stoich_reaction_id}->[0];
			}
		}
		if (defined($params->{edit_compound_stoichiometry}->[$i]->{stoich_compound_id})) {
			if (ref($params->{edit_compound_stoichiometry}->[$i]->{stoich_compound_id}) eq "ARRAY") {
				$params->{edit_compound_stoichiometry}->[$i]->{stoich_compound_id} = $params->{edit_compound_stoichiometry}->[$i]->{stoich_compound_id}->[0];
