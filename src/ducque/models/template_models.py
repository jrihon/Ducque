from enum import StrEnum
from pathlib import Path

from ducque.models.construct_models import ConstructValidator
from ducque.models.library_models import (
    LinkerRecord,
)

_base_path_test = Path(".")


class TemplateType(StrEnum):
    """List of possible templates to produce.

    We use the `.model_construct()` method to bypass validation, since the source is trusted.
    """

    ADD_MOLECULE = "add-molecule"
    CONSTRUCT = "construct"

    @classmethod
    def _molecule(cls) -> LinkerRecord:

        return LinkerRecord.model_construct(
            atoms_for_op=["foo"], atoms={"bar": [0.0, 0.0, 0.0]}
        )

    @classmethod
    def _construct(cls) -> ConstructValidator:

        return ConstructValidator.model_construct(
            sequence=["foo"], complement=["bar"], output_filename="sugar"
        )

    def get_model(self) -> LinkerRecord | ConstructValidator:

        match self:
            case TemplateType.ADD_MOLECULE:
                return TemplateType._molecule()
            case TemplateType.CONSTRUCT:
                return TemplateType._construct()
