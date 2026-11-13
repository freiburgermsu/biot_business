        print "Custom template model not selected, please re-run the app 1.) Select 'Custom' from the dropdown and then 2.) select the custom model in advance options. \n";
        die;
    }


    my $tran_policy;
    if (defined $params->{translation_policy}){
      $tran_policy = $params->{translation_policy};

    }


    my $dr_model =$params->{genome_ref}."_draftModel";
    my $protComp;

    if (defined $params->{proteintr_ref}){

      $protCompId = $params->{proteintr_ref};

    }else {

        #=head # commenting the protein comparison
        print "producing a proteome comparison object between $params->{genome_ref} and $tmpGenome\n";
        print $tmpModel. "\t". $params->{genome_ref}."\t". $tmpGenome . "\n";
        $protComp =  $protC->blast_proteomes({
            genome1ws => $params->{workspace},
            genome1id => $params->{genome_ref},
            genome2ws => $template_ws,
            genome2id => $tmpGenome,
            output_ws => $params->{workspace},
            output_id => $protCompId
        });

    }

    my $gpModelFromSource;


    if ($params->{gapfill_model} == 1){
        my $fba_modelProp =  $fbaO->propagate_model_to_new_genome({
            fbamodel_id => $tmpModel,
            fbamodel_workspace => $template_ws,
            proteincomparison_id =>  $protCompId, #'proteinCompAspergillus_oryzae',
            proteincomparison_workspace => $params->{workspace},
            fbamodel_output_id =>  $dr_model,
            workspace => $params->{workspace},
            keep_nogene_rxn => 1,
            #media_id =>
            #media_workspace =>
            minimum_target_flux => 0.1,
            translation_policy => $tran_policy
        });
    }
    elsif ($params->{gapfill_model} == 0 && $params->{template_model} ne 'default_temp'){

        print  "\n\ntemplate_model_ws\t $template_ws\t $protCompId $params->{workspace}\t $tmpModel\t$dr_model\n\n";
         my $fba_modelProp =  $fbaO->propagate_model_to_new_genome({
            fbamodel_id => $tmpModel,
            fbamodel_workspace => $template_ws,
            proteincomparison_id =>  $protCompId, #'proteinCompAspergillus_oryzae',
            proteincomparison_workspace => $params->{workspace},
            fbamodel_output_id =>  $dr_model,
            workspace => $params->{workspace},
            keep_nogene_rxn => 1,
            #media_id =>
            #media_workspace =>
            minimum_target_flux => 0.1,
            translation_policy => $tran_policy
        });
    }
    elsif ($params->{gapfill_model} == 0 && $params->{template_model} eq 'default_temp'){

        print  "\n\ntemplate_model_ws\t $template_ws\t $protCompId $params->{workspace}\t $tmpModel\t$dr_model\n\n";

         my $fba_modelProp =  $fbaO->propagate_model_to_new_genome({
            fbamodel_id => $tmpModel,
            fbamodel_workspace => $template_ws,
            proteincomparison_id =>  $protCompId, #'proteinCompAspergillus_oryzae',
            proteincomparison_workspace => $params->{workspace},
            fbamodel_output_id =>  $dr_model,
            workspace => $params->{workspace},
            keep_nogene_rxn => 1,
            #media_id =>
            #media_workspace =>
            minimum_target_flux => 0.1,
            translation_policy => $tran_policy
        });
    }
    else{

          print "unknown template and gapfill combination: $params->{template_model}\t$params->{gapfill_model}\n";
