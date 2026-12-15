"""Domain Pack 2 (Track 2 Stub): Semiconductor CMP Tribo-Electrochemical Trigger."""

from __future__ import annotations

from typing import Any
import numpy as np

from .base import TriggerEvent


class CMPElectrochemTrigger:
    """Generates asperity-contact stress and electrode-potential trigger events
    for Cu/Co/Ru CMP inhibitor screening (Track 2 extension).
    """

    name = "cmp_electrochem"

    def __init__(
        self,
        applied_potential_v_she: float = 0.25,
        local_asperity_stress_gpa: float = 1.5,
    ) -> None:
        self.applied_potential_v_she = applied_potential_v_she
        self.local_asperity_stress_gpa = local_asperity_stress_gpa

    def sample_events(
        self,
        box_nm: tuple[float, float, float],
        rng: np.random.Generator,
        n_asperity_contacts: int = 25,
        **kwargs: Any,
    ) -> list[TriggerEvent]:
        lx, ly, _ = box_nm
        events: list[TriggerEvent] = []
        for idx in range(n_asperity_contacts):
            pos = np.array([rng.uniform(0.0, lx), rng.uniform(0.0, ly), 0.2], dtype=float)
            stress = float(rng.lognormal(mean=np.log(self.local_asperity_stress_gpa), sigma=0.25))
            events.append(
                TriggerEvent(
                    event_id=idx,
                    position_nm=pos,
                    event_type="asperity_shear",
                    energy_ev=0.0,
                    local_stress_gpa=stress,
                    local_potential_v=self.applied_potential_v_she,
                )
            )
        return events
