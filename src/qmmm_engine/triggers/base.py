"""Abstract protocol for swappable physical trigger modules."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Protocol
import numpy as np


@dataclass
class TriggerEvent:
    """A localized reactive trigger event handed to the QM/MM oracle or 3D KMC."""

    event_id: int
    position_nm: np.ndarray
    event_type: str               # e.g. "hole_ionization", "dea_electron_attachment", "asperity_shear"
    energy_ev: float
    charge_delta: int = 0
    local_stress_gpa: float = 0.0
    local_potential_v: float = 0.0
    metadata: dict[str, Any] = field(default_factory=dict)


class TriggerProtocol(Protocol):
    """Contract implemented by every domain pack (EUV, CMP, Battery SEI, PFAS)."""

    name: str

    def sample_events(
        self,
        box_nm: tuple[float, float, float],
        rng: np.random.Generator,
        **kwargs: Any,
    ) -> list[TriggerEvent]:
        """Generate spatial and electronic trigger events inside the simulation box."""
        ...
