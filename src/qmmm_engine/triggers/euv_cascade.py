"""Domain Pack 1: 92 eV EUV Photon Absorption & 1-20 eV Secondary Electron Cascade."""

from __future__ import annotations

import math
import numpy as np

from ..config import EUVTriggerConfig
from .base import TriggerEvent


# 13.5 nm (92 eV) photon energy in Joules
EUV_PHOTON_ENERGY_J = 92.0 * 1.602176634e-19


class EUVCascadeTrigger:
    """Samples EUV photon absorption under an optical aerial image and propagates
    primary + secondary electrons down to thermalization to seed QM/MM and KMC events.
    """

    name = "euv_cascade"

    def __init__(self, cfg: EUVTriggerConfig, absorption_coeff_per_nm: float = 0.015) -> None:
        self.cfg = cfg
        # Typical MOR linear absorption alpha ~ 12-18 um^-1 = 0.012-0.018 nm^-1
        self.alpha_per_nm = absorption_coeff_per_nm

    def aerial_intensity(self, x_nm: np.ndarray) -> np.ndarray:
        """Normalized line/space aerial intensity profile I(x) in [0, 1] controlled by NILS."""
        pitch_nm = 2.0 * self.cfg.half_pitch_nm
        # Contrast factor derived from Normalized Image Log-Slope (NILS)
        contrast = float(np.clip(self.cfg.aerial_image_nils / math.pi, 0.25, 0.98))
        return 0.5 * (1.0 + contrast * np.cos(2.0 * math.pi * x_nm / pitch_nm))

    def inelastic_mfp_nm(self, energy_ev: float) -> float:
        """Universal-curve-like inelastic mean free path (IMFP) for 1-92 eV electrons in MORs."""
        e = max(energy_ev, 0.5)
        # Minimum IMFP (~0.6-0.9 nm) around 25-40 eV; rises at low (<10 eV) and higher energy
        return self.cfg.secondary_electron_imfp_nm * (0.45 + 0.012 * e + 1.8 / (e + 1.5))

    def sample_events(
        self,
        box_nm: tuple[float, float, float],
        rng: np.random.Generator,
        dose_mj_cm2: float | None = None,
    ) -> list[TriggerEvent]:
        """Sample absorbed EUV photons and their secondary-electron ionization/DEA cascades."""
        dose = self.cfg.dose_mj_cm2 if dose_mj_cm2 is None else dose_mj_cm2
        lx, ly, lz = box_nm

        # Convert dose (mJ/cm^2) to incident photon areal density (photons / nm^2)
        dose_j_per_nm2 = (dose * 1e-3) * 1e-14
        incident_photons = dose_j_per_nm2 / EUV_PHOTON_ENERGY_J * (lx * ly)
        # Absorbed fraction across film thickness lz: 1 - exp(-alpha * lz)
        absorbed_mean = incident_photons * (1.0 - math.exp(-self.alpha_per_nm * lz))
        n_photons = int(rng.poisson(max(absorbed_mean, 1.0)))

        events: list[TriggerEvent] = []
        event_id = 0

        for p_idx in range(n_photons):
            # Rejection sampling of x along aerial image
            while True:
                x0 = rng.uniform(0.0, lx)
                if rng.uniform(0.0, 1.0) <= float(self.aerial_intensity(np.array([x0]))[0]):
                    break
            y0 = rng.uniform(0.0, ly)
            # Exponential depth attenuation
            u_z = rng.uniform(0.0, 1.0 - math.exp(-self.alpha_per_nm * lz))
            z0 = -math.log(1.0 - u_z) / self.alpha_per_nm

            origin = np.array([x0, y0, z0], dtype=float)
            # 1. Primary photoionization hole at absorption site (Sn 4d/O 2p)
            events.append(
                TriggerEvent(
                    event_id=event_id,
                    position_nm=origin.copy(),
                    event_type="hole_ionization",
                    energy_ev=self.cfg.photon_energy_ev,
                    charge_delta=+1,
                    metadata={"photon_id": p_idx, "generation": 0},
                )
            )
            event_id += 1

            # 2. Primary photoelectron (~67 eV after Sn 4d ~25 eV binding energy) + Auger (~35 eV)
            stack: list[tuple[np.ndarray, float, int]] = [
                (origin.copy(), max(self.cfg.photon_energy_ev - 25.0, 10.0), 1),
            ]
            if rng.random() < 0.75:
                stack.append((origin.copy(), float(rng.uniform(22.0, 38.0)), 1))

            while stack:
                pos, e_curr, gen = stack.pop()
                if e_curr <= self.cfg.thermalization_cutoff_ev:
                    # Thermalized low-energy electron captures via DEA
                    events.append(
                        TriggerEvent(
                            event_id=event_id,
                            position_nm=pos,
                            event_type="dea_electron_attachment",
                            energy_ev=e_curr,
                            charge_delta=-1,
                            metadata={"photon_id": p_idx, "generation": gen},
                        )
                    )
                    event_id += 1
                    continue

                # Propagate one inelastic step along random isotropic direction
                step = float(rng.exponential(self.inelastic_mfp_nm(e_curr)))
                vec = rng.normal(size=3)
                vec /= max(float(np.linalg.norm(vec)), 1e-12)
                new_pos = pos + step * vec
                # Periodic lateral boundaries (x, y), reflective/absorbing z clip
                new_pos[0] %= lx
                new_pos[1] %= ly
                if new_pos[2] < 0.0 or new_pos[2] > lz:
                    continue  # Electron escaped into vacuum or substrate

                loss_ev = float(rng.uniform(8.5, 16.0))
                remaining_ev = max(e_curr - loss_ev, 0.2)

                # Ionization impact above threshold (~10.5 eV) spawns a secondary electron + hole
                if loss_ev >= 10.5 and gen < 6:
                    events.append(
                        TriggerEvent(
                            event_id=event_id,
                            position_nm=new_pos.copy(),
                            event_type="hole_ionization",
                            energy_ev=loss_ev,
                            charge_delta=+1,
                            metadata={"photon_id": p_idx, "generation": gen},
                        )
                    )
                    event_id += 1
                    sec_e = float(rng.uniform(1.0, max(1.5, loss_ev - 9.0)))
                    stack.append((new_pos.copy(), sec_e, gen + 1))

                stack.append((new_pos, remaining_ev, gen + 1))

        return events
