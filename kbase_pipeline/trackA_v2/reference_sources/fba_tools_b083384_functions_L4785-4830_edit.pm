sub func_edit_metabolic_model {
	my ($params,$model) = @_;
	$params = Bio::KBase::utilities::args($params,["workspace","fbamodel_id"],{
		compounds_to_add => [],
		compounds_to_change => [],
		biomasses_to_add => [],
		biomass_compounds_to_change => [],
		reactions_to_remove => "",
		reactions_to_change => [],
		reactions_to_add => [],
		edit_compound_stoichiometry => [],
		fbamodel_workspace => $params->{workspace},
		fbamodel_output_id => $params->{fbamodel_id}
	});
	if (defined($params->{reactions_to_remove}) && length($params->{reactions_to_remove}) > 0) {
		$params->{reactions_to_remove} = [split(/,/,$params->{reactions_to_remove})];
	} else {
		$params->{reactions_to_remove} = [];
	}
	#Getting genome
	$handler->util_log("Loading model from workspace");
	if (!defined($model)) {
		$model = $handler->util_get_object(Bio::KBase::utilities::buildref($params->{fbamodel_id},$params->{fbamodel_workspace}));
	}
	(my $editresults,my $detaileditresults) = $model->edit_metabolic_model({
		compounds_to_add => $params->{compounds_to_add},
		compounds_to_change => $params->{compounds_to_change},
		biomasses_to_add => $params->{biomasses_to_add},
		biomass_compounds_to_change => $params->{biomass_compounds_to_change},
		reactions_to_remove => $params->{reactions_to_remove},
		reactions_to_change => $params->{reactions_to_change},
		reactions_to_add => $params->{reactions_to_add},
		edit_compound_stoichiometry => $params->{edit_compound_stoichiometry}
	});
	#Creating message to report all modifications made
	$handler->util_log("Saving edited model to workspace");
	my $wsmeta = $handler->util_save_object($model,$params->{workspace}."/".$params->{fbamodel_output_id},{type => "KBaseFBA.FBAModel"});
	my $message = "Name of edited model: ".$params->{fbamodel_output_id}."\n";
	$message .= "Starting from: ".$params->{fbamodel_id}."\n";
	$message .= "Compounds added:".join("\n",@{$editresults->{compounds_added}})."\n";
	$message .= "Compounds changed:".join("\n",@{$editresults->{compounds_changed}})."\n";
	$message .= "Biomass added:".join("\n",@{$editresults->{biomass_added}})."\n";
	$message .= "Biomass compounds removed:".join("\n",@{$editresults->{biomass_compounds_removed}})."\n";
	$message .= "Biomass compounds added:".join("\n",@{$editresults->{biomass_compounds_added}})."\n";
	$message .= "Biomass compounds changed:".join("\n",@{$editresults->{biomass_compounds_changed}})."\n";
	$message .= "Reactions added:".join("\n",@{$editresults->{reactions_added}})."\n";
