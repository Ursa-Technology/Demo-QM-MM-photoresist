"""Domain Pack 1: 92 eV EUV Photon Absorption & 1-20 eV Secondary Electron Cascade.

Supports 1D line/space ("lines"), 2D dark-field contact hole arrays ("contact_holes"),
uniform flood exposure ("blanket"), Rayleigh NA/defocus MTF attenuation (0.33 Low-NA &
0.55 High-NA), and direct import of external 2D aerial images (PROLITH / Sentaurus / Brion).
"""

from __future__ import annotations

import math
import numpy as np

from ..config import EUVTriggerConfig
from .base import TriggerEvent


# 13.5 nm (92 eV) photon energy in Joules
EUV_WAVELENGTH_NM = 13.5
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

    @staticmethod
    def rayleigh_dof_nm(numerical_aperture: float = 0.33) -> float:
        """Rayleigh depth of focus DoF_R = lambda / (2 * NA^2) in nm (13.5 nm EUV)."""
        na = max(float(numerical_aperture), 0.05)
        return EUV_WAVELENGTH_NM / (2.0 * na * na)

    def effective_contrast(
        self,
        half_pitch_nm: float | None = None,
        defocus_nm: float = 0.0,
        numerical_aperture: float = 0.33,
    ) -> float:
        """Optical aerial-image contrast attenuated by Rayleigh k1 pitch MTF and defocus."""
        hp = float(self.cfg.half_pitch_nm if half_pitch_nm is None else half_pitch_nm)
        na = max(float(numerical_aperture), 0.05)
        c_nom = float(np.clip(self.cfg.aerial_image_nils / math.pi, 0.25, 0.96))

        # Smooth partially-coherent EUV MTF anchored at nominal 14 nm HP / 0.33 NA (k1 = 0.342)
        k1 = hp * na / EUV_WAVELENGTH_NM
        k1_ref = 14.0 * 0.33 / EUV_WAVELENGTH_NM

        def _mtf(k: float) -> float:
            return 1.0 / (1.0 + math.exp(-(k - 0.275) / 0.032))

        c_pitch = float(np.clip(c_nom * (_mtf(k1) / _mtf(k1_ref)), 0.04, 0.96))
        dof_r = self.rayleigh_dof_nm(na)
        defocus_factor = math.exp(-((float(defocus_nm) / (0.85 * dof_r)) ** 2))
        return float(np.clip(c_pitch * defocus_factor, 0.02, 0.96))

    def aerial_intensity(
        self,
        x_nm: np.ndarray,
        half_pitch_nm: float | None = None,
        defocus_nm: float = 0.0,
        numerical_aperture: float = 0.33,
    ) -> np.ndarray:
        """Normalized 1D line/space aerial intensity I(x) in [0, 1].

        Phase is centered so a full bright exposed line sits at x = half_pitch_nm
        (away from x = 0 boundary clamping), with dark spaces at x = 0 and x = 2*half_pitch_nm.
        """
        hp = float(self.cfg.half_pitch_nm if half_pitch_nm is None else half_pitch_nm)
        pitch_nm = 2.0 * hp
        contrast = self.effective_contrast(
            half_pitch_nm=hp,
            defocus_nm=defocus_nm,
            numerical_aperture=numerical_aperture,
        )
        # -cos(2*pi*x/pitch) == +cos(2*pi*(x - hp)/pitch): bright line centered at x = hp
        return 0.5 * (1.0 - contrast * np.cos(2.0 * math.pi * np.asarray(x_nm, dtype=float) / pitch_nm))

    def aerial_intensity_2d(
        self,
        x_nm: np.ndarray,
        y_nm: np.ndarray,
        box_nm: tuple[float, float, float],
        pattern_mode: str = "lines",
        half_pitch_nm: float | None = None,
        hole_pitch_nm: float = 32.0,
        hole_cd_nm: float | None = None,
        defocus_nm: float = 0.0,
        numerical_aperture: float = 0.33,
        custom_aerial_2d: np.ndarray | None = None,
    ) -> np.ndarray:
        """Evaluate normalized 2D aerial intensity I(x, y) in [0, 1] for lines,
        2D dark contact-hole arrays, blanket flood exposure, or imported PROLITH/Sentaurus maps.
        """
        x_arr = np.asarray(x_nm, dtype=float)
        y_arr = np.asarray(y_nm, dtype=float)
        lx, ly, _ = box_nm

        if custom_aerial_2d is not None:
            grid = np.asarray(custom_aerial_2d, dtype=float)
            if grid.ndim != 2 or grid.shape[0] < 2 or grid.shape[1] < 2:
                raise ValueError("custom_aerial_2d must be a 2D array with shape >= (2, 2).")
            g_max = float(np.max(grid))
            if g_max > 1.0:
                grid = grid / g_max
            grid = np.clip(grid, 0.0, 1.0)
            nx, ny = grid.shape
            fx = np.clip((x_arr % lx) / max(lx, 1e-9) * (nx - 1), 0.0, nx - 1 - 1e-9)
            fy = np.clip((y_arr % ly) / max(ly, 1e-9) * (ny - 1), 0.0, ny - 1 - 1e-9)
            ix = np.floor(fx).astype(int)
            iy = np.floor(fy).astype(int)
            tx = fx - ix
            ty = fy - iy
            v00 = grid[ix, iy]
            v10 = grid[ix + 1, iy]
            v01 = grid[ix, iy + 1]
            v11 = grid[ix + 1, iy + 1]
            return (
                (1.0 - tx) * (1.0 - ty) * v00
                + tx * (1.0 - ty) * v10
                + (1.0 - tx) * ty * v01
                + tx * ty * v11
            )

        mode = pattern_mode.lower()
        if mode == "blanket":
            return np.ones_like(x_arr, dtype=float)

        if mode == "lines":
            return self.aerial_intensity(
                x_arr,
                half_pitch_nm=half_pitch_nm,
                defocus_nm=defocus_nm,
                numerical_aperture=numerical_aperture,
            )

        if mode == "contact_holes":
            p = float(hole_pitch_nm)
            cd = float(0.5 * p if hole_cd_nm is None else hole_cd_nm)
            r_hole = 0.5 * cd
            na = max(float(numerical_aperture), 0.05)
            contrast = self.effective_contrast(
                half_pitch_nm=0.5 * p,
                defocus_nm=defocus_nm,
                numerical_aperture=na,
            )
            dof_r = self.rayleigh_dof_nm(na)
            # Optical edge blur width scales with lambda/(NA) and expands under defocus
            w_edge = max(
                1.5,
                (EUV_WAVELENGTH_NM / (4.4 * na)) * math.sqrt(1.0 + (float(defocus_nm) / max(0.85 * dof_r, 1.0)) ** 2),
            )
            dx = (x_arr % p) - 0.5 * p
            dy = (y_arr % p) - 0.5 * p
            r = np.hypot(dx, dy)
            # Negative-tone MOR: dark circular hole (r < r_hole) stays soluble; bright field cross-links
            s = 0.5 * (1.0 + np.tanh((r - r_hole) / w_edge))
            return np.clip(0.5 * (1.0 - contrast) + contrast * s, 0.01, 1.0)

        raise ValueError(f"Unknown pattern_mode '{pattern_mode}'. Expected 'lines', 'contact_holes', or 'blanket'.")

    def inelastic_mfp_nm(self, energy_ev: float) -> float:
        """Universal-curve-like inelastic mean free path (IMFP) for 1-92 eV electrons in MORs."""
        e = max(energy_ev, 0.5)
        # Minimum IMFP (~0.6-0.9 nm) around 25-40 eV; rises at low (<10 eV) and higher energy
        return self.cfg.secondary_electron_imfp_nm * (0.45 + 0.012 * e + 1.8 / (e + 1.5))

    def _sample_xy_positions(
        self,
        n_photons: int,
        box_nm: tuple[float, float, float],
        rng: np.random.Generator,
        pattern_mode: str,
        half_pitch_nm: float | None,
        hole_pitch_nm: float,
        hole_cd_nm: float | None,
        defocus_nm: float,
        numerical_aperture: float,
        custom_aerial_2d: np.ndarray | None,
    ) -> tuple[np.ndarray, np.ndarray]:
        """Vectorized batch rejection sampling of photon (x, y) coordinates from I(x, y)."""
        lx, ly, _ = box_nm
        if custom_aerial_2d is None and pattern_mode.lower() == "blanket":
            return rng.uniform(0.0, lx, size=n_photons), rng.uniform(0.0, ly, size=n_photons)

        xs_acc: list[np.ndarray] = []
        ys_acc: list[np.ndarray] = []
        collected = 0
        while collected < n_photons:
            batch = max(int((n_photons - collected) * 2.5), 64)
            xc = rng.uniform(0.0, lx, size=batch)
            yc = rng.uniform(0.0, ly, size=batch)
            intensity = self.aerial_intensity_2d(
                xc,
                yc,
                box_nm=box_nm,
                pattern_mode=pattern_mode,
                half_pitch_nm=half_pitch_nm,
                hole_pitch_nm=hole_pitch_nm,
                hole_cd_nm=hole_cd_nm,
                defocus_nm=defocus_nm,
                numerical_aperture=numerical_aperture,
                custom_aerial_2d=custom_aerial_2d,
            )
            keep = rng.uniform(0.0, 1.0, size=batch) <= intensity
            if np.any(keep):
                xs_acc.append(xc[keep])
                ys_acc.append(yc[keep])
                collected += int(np.sum(keep))
        return np.concatenate(xs_acc)[:n_photons], np.concatenate(ys_acc)[:n_photons]

    def sample_events(
        self,
        box_nm: tuple[float, float, float],
        rng: np.random.Generator,
        dose_mj_cm2: float | None = None,
        pattern_mode: str = "lines",
        half_pitch_nm: float | None = None,
        hole_pitch_nm: float = 32.0,
        hole_cd_nm: float | None = None,
        defocus_nm: float = 0.0,
        numerical_aperture: float = 0.33,
        custom_aerial_2d: np.ndarray | None = None,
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

        x0_arr, y0_arr = self._sample_xy_positions(
            n_photons=n_photons,
            box_nm=box_nm,
            rng=rng,
            pattern_mode=pattern_mode,
            half_pitch_nm=half_pitch_nm,
            hole_pitch_nm=hole_pitch_nm,
            hole_cd_nm=hole_cd_nm,
            defocus_nm=defocus_nm,
            numerical_aperture=numerical_aperture,
            custom_aerial_2d=custom_aerial_2d,
        )
        u_z_arr = rng.uniform(0.0, 1.0 - math.exp(-self.alpha_per_nm * lz), size=n_photons)
        z0_arr = -np.log(1.0 - u_z_arr) / self.alpha_per_nm

        events: list[TriggerEvent] = []
        event_id = 0

        for p_idx in range(n_photons):
            origin = np.array([float(x0_arr[p_idx]), float(y0_arr[p_idx]), float(z0_arr[p_idx])], dtype=float)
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
