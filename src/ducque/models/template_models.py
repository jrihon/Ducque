from enum import StrEnum
from pathlib import Path

from ducque.models.construct_models import ConstructValidator
from ducque.models.library_models import (
    MoietyType,
    MoleculeValidatorMixin,
)

_base_path_test = Path(".")


class TemplateType(StrEnum):
    """List of possible templates to produce.

    We use the `.model_construct()` method to bypass validation, since the source is trusted.
    """

    ADD_MOLECULE = "add-molecule"
    CONSTRUCT = "construct"

    @classmethod
    def _molecule(cls) -> MoleculeValidatorMixin:

        return MoleculeValidatorMixin.model_construct(
            file_path=_base_path_test, moiety_type=MoietyType.SUGAR
        )

    @classmethod
    def _construct(cls) -> ConstructValidator:

        return ConstructValidator.model_construct(
            sequence=["foo"], complement=["bar"], output_filename="sugar"
        )

    def get_model(self) -> MoleculeValidatorMixin | ConstructValidator:

        match self:
            case TemplateType.ADD_MOLECULE:
                return TemplateType._molecule()
            case TemplateType.CONSTRUCT:
                return TemplateType._construct()
