sub _build_inchikey {
	my ($self) = @_;
	if ($self->compound_ref() =~ m/(cpd\d+)/) {
		my $id = $1;
		my $cpdhash = Bio::KBase::utilities::compound_hash();
		if (defined($cpdhash->{$id}->{inchikey})) {
			return $cpdhash->{$id}->{inchikey};
		}
	}
}
sub _build_inchi {
	my ($self) = @_;
	if ($self->compound_ref() =~ m/(cpd\d+)/) {
		my $id = $1;
		my $cpdhash = Bio::KBase::utilities::compound_hash();
		if (defined($cpdhash->{$id}->{search_inchi})) {
			return $cpdhash->{$id}->{search_inchi};
		}
	}
}
sub _build_smiles {
	my ($self) = @_;
	if ($self->compound_ref() =~ m/(cpd\d+)/) {
		my $id = $1;
		my $cpdhash = Bio::KBase::utilities::compound_hash();
		if (defined($cpdhash->{$id}->{smiles})) {
			return $cpdhash->{$id}->{smiles};
		}
	}
