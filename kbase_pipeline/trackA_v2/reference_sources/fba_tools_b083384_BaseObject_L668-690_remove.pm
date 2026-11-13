sub remove {
	my ($self, $attribute, $object) = @_;

	my $attr_info = $self->_subobjects($attribute);
	if (!defined($attr_info)) {
		Bio::KBase::ObjectAPI::utilities::error("Object doesn't have attribute with name: $attribute");
	}

	my $removedCount = 0;
	my $method = "_$attribute";
	my $array = $self->$method;
	for (my $i=0; $i<@$array; $i++) {
		my $obj_info = $array->[$i];
		if ($obj_info->{created}) {
			if ($object eq $obj_info->{object}) {
				splice(@$array, $i, 1);
				$removedCount += 1;
			}
		}
	}

	return $removedCount;
}
