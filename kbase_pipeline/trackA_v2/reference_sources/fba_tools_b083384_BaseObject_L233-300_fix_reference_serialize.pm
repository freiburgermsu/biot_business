sub fix_reference {
	my ($self,$ref) = @_;
	# can't use "self" in refpaths
	$ref =~ s/^~;//;
	if ($ref =~ m/^~/) {
		return $ref;
	} elsif ($ref =~ m/^([A-Fa-f0-9]{8}-[A-Fa-f0-9]{4}-[A-Fa-f0-9]{4}-[A-Fa-f0-9]{4}-[A-Fa-f0-9]{12})/) {
		my $uuid = $1;
		if ($self->topparent()->uuid() eq $uuid) {
			$ref =~ s/$uuid/~/;
			return $ref;
		}
		my $newref = $self->store()->uuid_to_ref($uuid);
		if (!defined($newref)) {
			#Bio::KBase::ObjectAPI::utilities::error("Attempting to save object with references to unsaved object:".$uuid);
			return $uuid;
		}
		$ref =~ s/$uuid/$newref/;
		return $ref;
	} elsif ($ref =~ m/^(\w+\/\w+\/\w+)\//) {
		my $oldref = $1;
		my $newref = $self->store()->updated_reference($oldref);
		if (!defined($newref)) {
			$newref = $oldref;
		}
		if ($self->topparent()->_reference() eq $newref) {
			$ref =~ s/$oldref/~/;
		} elsif ($newref ne $oldref) {
			$ref =~ s/$oldref/$newref/;
		}
		return $ref;
	}
	return $ref;
}

sub fix_references {
	my ($self) = @_;
	my $links = $self->_links();
	foreach my $link (@{$links}) {
		my $att = $link->{attribute};
		if (defined($self->$att())) {
			if (defined($link->{array})) {
				my $refarray = $self->$att();
				for (my $i=0; $i < @{$refarray}; $i++) {
					$self->$att()->[$i] = $self->fix_reference($self->$att()->[$i]);
				}
			} else {
				$self->$att($self->fix_reference($self->$att()));
			}
		}
	}
}

sub serializeToDB {
	my ($self) = @_;
	my $data = {};
	$self->fix_references();
	if ($self->can('translate_to_localrefs')) {
		print("Converting to local references\n");
		$self->translate_to_localrefs();
	}
	$data = { __VERSION__ => $self->__version__() } if defined $self->__version__();
	my $attributes = $self->_attributes();
	foreach my $item (@{$attributes}) {
		my $name = $item->{name};
		if ($name eq "isCofactor") {
			if ($self->$name() != 0 && $self->$name() != 1) {
				$self->$name(0);
