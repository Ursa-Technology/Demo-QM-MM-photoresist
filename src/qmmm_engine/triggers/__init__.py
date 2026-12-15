"""Swappable domain trigger modules (EUV cascade, CMP electrochemistry, etc.)."""

from .base import TriggerEvent, TriggerProtocol
from .euv_cascade import EUVCascadeTrigger
from .cmp_electrochem import CMPElectrochemTrigger

__all__ = [
    "TriggerEvent",
    "TriggerProtocol",
    "EUVCascadeTrigger",
    "CMPElectrochemTrigger",
]
