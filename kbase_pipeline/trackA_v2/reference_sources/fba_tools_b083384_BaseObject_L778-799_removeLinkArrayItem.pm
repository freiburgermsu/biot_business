sub removeLinkArrayItem {
	my ($self,$link,$object) = @_;
	my $linkdata = $self->_links($link);
	if (defined($linkdata) && $linkdata->{array} == 1) {
		my $method = $linkdata->{attribute};
		my $data = $self->$method();
		my $id = $object->id();
		for (my $i=0; $i < @{$data}; $i++) {
			if ($data->[$i] =~ m/$id$/) {
				Bio::KBase::ObjectAPI::utilities::verbose("Removing object from link array.");
				if (@{$data} == 1) {
					$self->$method([]);
				} else {
					splice(@{$data},$i,1);
					$self->$method($data);
				}
				my $clearer = "clear_".$link;
				$self->$clearer();
			}
		}
	}
}
