import pytest
from pydantic import BaseModel, ValidationError

from ducque.models.construct_models import ConstructValidator
from ducque.models.library_models import (
    MoleculeValidatorMixin,
)
from ducque.template import Template

# TODO: need to add snapshot testing when *Validators are complete.


@pytest.mark.parametrize(
    "template_type,expected_model",
    [
        ("construct", ConstructValidator),
        ("add-molecule", MoleculeValidatorMixin),
    ],
)
def test_template_factory_works(
    template_type: str, expected_model: type[BaseModel]
) -> None:

    template = Template(template_type)

    assert isinstance(template.template, expected_model)


@pytest.mark.xfail(raises=ValidationError)
def test_template_invalid_enum() -> None:

    Template("not-a-valid-enum")
