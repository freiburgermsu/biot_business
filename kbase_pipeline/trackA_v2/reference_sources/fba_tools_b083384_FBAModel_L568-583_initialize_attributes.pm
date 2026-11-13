sub initialize_attributes {
	my $self = shift;
	my $attributes = $self->attributes();
	if (!defined($attributes->{gene_count})) {
		$attributes->{gene_count} = $self->gene_count();
	}
	if (!defined($attributes->{fbas})) {
		$attributes->{fbas} = {};
	}
	if (!defined($attributes->{auxotrophy})) {
		$attributes->{auxotrophy} = {};
	}
	if (!defined($attributes->{pathways})) {
		$attributes->{pathways} = {};
	}
}
