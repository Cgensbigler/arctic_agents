"""Dispatch organism-specific evaluation without cross-organism benchmarks."""
from __future__ import annotations
from .cultured_afumigatus import CulturedAfumigatusValidator
from .candida_validator import CulturedCandidaValidator
from .general_validator import GeneralValidator


class ValidatorRegistry:
    VALIDATORS = {"aspergillus_fumigatus": CulturedAfumigatusValidator, "candida_albicans": CulturedCandidaValidator}

    @classmethod
    def register(cls, organism_name: str, validator_class: type) -> None:
        cls.VALIDATORS[organism_name.lower()] = validator_class

    @classmethod
    def get_validator(cls, target_pathogen: str):
        return cls.VALIDATORS.get(str(target_pathogen).lower(), GeneralValidator)()
