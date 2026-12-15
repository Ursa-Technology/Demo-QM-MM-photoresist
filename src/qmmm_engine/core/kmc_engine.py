"""3D Kinetic Monte Carlo (KMC) for EUV exposure, outgassing, cross-link percolation,
centered line CD/LER/LWR, 2D contact-hole LCDU, and ASML scanner throughput (WPH).
"""

from __future__ import annotations

from dataclasses import dataclass
import math
import numpy as np
from scipy.ndimage import label as ndimage_label
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

from ..config import KMCConfig
from ..triggers.base import TriggerEvent


def estimate_scanner_wph(dose_mj_cm2: float, na: float = 0.33) -> float:
    """Estimate ASML EUV scanner wafer throughput (Wafers Per Hour, 300 mm wafer) from E_size.

    Calibrated to published ASML NXE:3800E (0.33 NA, ~195-225 WPH at 20-30 mJ/cm^2) and
    EXE:5200 (0.55 High-NA anamorphic half-field, ~160-185 WPH at 20-30 mJ/cm^2) specs.
    """
    dose = max(float(dose_mj_cm2), 1.0)
    if float(na) >= 0.45:
        # 0.55 High-NA (anamorphic 4x/8x half-field stepping overhead)
        t_wafer_s = max(18.5, 13.0 + 0.32 * dose)
    else:
        # 0.33 Low-NA (full-field NXE:3800E class, stage-speed floor ~225 WPH)
        t_wafer_s = max(16.0, 11.2 + 0.24 * dose)
    return round(3600.0 / t_wafer_s, 1)


@dataclass
class ReactionRates:
    """Condensed-phase reaction probabilities/branching derived from QM/MM + MLIP."""

    p_cleave_per_hole: float = 0.30     # Includes ~65-70% geminate hole-electron recombination loss
    p_cleave_per_dea: float = 0.24      # Dissociative electron attachment survival probability
    thermal_radical_chain_gain: float = 1.25   # Secondary thermal Sn-C splits per primary cleavage
    branch_butane: float = 0.56
    branch_butene: float = 0.28
    branch_octane: float = 0.16
    p_crosslink_peb_base: float = 0.65
    ambient_h2o_boost: float = 0.18
    ambient_co2_boost: float = 0.10
    barrier_std_ev: float = 0.0         # Quenched amorphous pocket-to-pocket barrier spread (sigma_Ea)
    kbt_eff_hole_ev: float = 0.90
    kbt_eff_dea_ev: float = 0.45

    @classmethod
    def from_qmmm_barriers(
        cls,
        hole_barrier_ev: float,
        dea_barrier_ev: float,
        vea_qmmm_ev: float = 0.45,
        bde_neutral_ev: float = 2.60,
        kbt_eff_hole_ev: float = 0.90,
        kbt_eff_dea_ev: float = 0.45,
        barrier_std_ev: float = 0.0,
        **overrides: float,
    ) -> "ReactionRates":
        """Map condensed-phase QM/MM activation barriers and VEA into KMC cleavage survival
        probabilities via hot EUV hole / resonant DEA cleavage vs. geminate recombination.
        """
        ea_h = max(float(hole_barrier_ev), 0.0)
        ea_d = max(float(dea_barrier_ev), 0.0)
        p_hole = 1.0 / (1.0 + 0.55 * math.exp(ea_h / kbt_eff_hole_ev))
        vea_capture = 1.0 / (1.0 + math.exp(-(float(vea_qmmm_ev) - 0.15) / 0.35))
        p_dea = vea_capture / (1.0 + 0.70 * math.exp(ea_d / kbt_eff_dea_ev))
        chain_gain = 1.0 + 0.35 * math.exp(-max(float(bde_neutral_ev) - 2.0, 0.0) / 1.4)
        kwargs: dict[str, float] = {
            "p_cleave_per_hole": round(float(np.clip(p_hole, 0.02, 0.95)), 4),
            "p_cleave_per_dea": round(float(np.clip(p_dea, 0.02, 0.95)), 4),
            "thermal_radical_chain_gain": round(float(np.clip(chain_gain, 1.0, 1.6)), 4),
            "barrier_std_ev": max(float(barrier_std_ev), 0.0),
            "kbt_eff_hole_ev": float(kbt_eff_hole_ev),
            "kbt_eff_dea_ev": float(kbt_eff_dea_ev),
        }
        kwargs.update(overrides)
        return cls(**kwargs)


@dataclass
class KMCResult:
    dose_mj_cm2: float
    n_absorbed_photons: int
    total_sn_c_cleaved: int
    quantum_yield_sn_c: float
    butyl_loss_fraction: float
    gel_fraction: float
    outgassing_counts: dict[str, int]
    outgassing_fractions: dict[str, float]
    xps_carbon_retention: float
    line_edge_roughness_3sigma_nm: float
    microbridge_count: int
    broken_line_count: int
    cd_nm: float = 0.0
    lwr_3sigma_nm: float = 0.0


@dataclass
class ContactHoleResult:
    dose_mj_cm2: float
    hole_pitch_nm: float
    nominal_cd_nm: float
    n_holes_nominal: int
    n_holes_open: int
    hole_diameters_nm: list[float]
    hole_cd_nm: float
    lcdu_3sigma_nm: float
    missing_contact_count: int
    merged_contact_count: int
    gel_fraction: float
    quantum_yield_sn_c: float


class StochasticKMC:
    """Simulates stochastic ligand loss, volatile outgassing, and cross-linked
    network percolation over a 3D amorphous resist volume (lines, blanket, or contact holes).
    """

    def __init__(self, cfg: KMCConfig, rates: ReactionRates | None = None) -> None:
        self.cfg = cfg
        self.rates = rates or ReactionRates()
        self._lattice_cache: tuple[np.ndarray, np.ndarray, cKDTree] | None = None

    def _build_cage_lattice(self) -> tuple[np.ndarray, np.ndarray, cKDTree]:
        """Build disordered amorphous 3D cage coordinates and nearest-neighbor cross-link edges."""
        if self._lattice_cache is not None:
            return self._lattice_cache
        lx, ly, lz = self.cfg.box_nm
        s = self.cfg.cage_spacing_nm
        xs = np.arange(0.5 * s, lx, s)
        ys = np.arange(0.5 * s, ly, s)
        zs = np.arange(0.5 * s, lz, s)
        grid = np.meshgrid(xs, ys, zs, indexing="ij")
        centers = np.column_stack([g.ravel() for g in grid])

        # Apply deterministic amorphous positional disorder (+/-16% of cage spacing)
        lat_rng = np.random.default_rng(2026)
        jitter = lat_rng.uniform(-0.16 * s, 0.16 * s, size=centers.shape)
        centers = np.clip(centers + jitter, 0.05, np.array([lx - 0.05, ly - 0.05, lz - 0.05]))

        # Fast spatial neighbor lookup within coordination cutoff via cKDTree
        tree = cKDTree(centers)
        pairs = tree.query_pairs(r=self.cfg.coordination_cutoff_nm, output_type="ndarray")
        self._lattice_cache = (centers, pairs, tree)
        return centers, pairs, tree

    def _simulate_exposure_and_percolation(
        self,
        events: list[TriggerEvent],
        ambient_h2o_fraction: float,
        ambient_co2_fraction: float,
        rng: np.random.Generator,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, int, int, float, float, dict[str, int], dict[str, float]]:
        """Core exposure cleavage (with optional quenched amorphous barrier spread) + PEB percolation."""
        centers, edge_arr, tree = self._build_cage_lattice()
        n_cages = len(centers)
        n_arms_per_cage = 12
        cleaved_arms = np.zeros(n_cages, dtype=int)

        photon_ids = {ev.metadata.get("photon_id", idx) for idx, ev in enumerate(events)}
        n_photons = max(len(photon_ids), 1)

        # Quenched amorphous local cleavage probabilities from QM/MM pocket barrier spread (sigma_Ea)
        p_h_base = float(np.clip(self.rates.p_cleave_per_hole, 1e-4, 1.0 - 1e-4))
        p_d_base = float(np.clip(self.rates.p_cleave_per_dea, 1e-4, 1.0 - 1e-4))
        if self.rates.barrier_std_ev > 0.0:
            sigma = float(self.rates.barrier_std_ev)
            delta_ea = np.clip(rng.normal(0.0, sigma, size=n_cages), -2.5 * sigma, 2.5 * sigma)
            logit_h = math.log(p_h_base / (1.0 - p_h_base)) - delta_ea / max(self.rates.kbt_eff_hole_ev, 0.1)
            logit_d = math.log(p_d_base / (1.0 - p_d_base)) - delta_ea / max(self.rates.kbt_eff_dea_ev, 0.1)
            p_hole_cage = 1.0 / (1.0 + np.exp(-np.clip(logit_h, -10.0, 10.0)))
            p_dea_cage = 1.0 / (1.0 + np.exp(-np.clip(logit_d, -10.0, 10.0)))
        else:
            p_hole_cage = None
            p_dea_cage = None

        # Map each trigger event to its nearest Sn-oxo cage and trigger Sn-C cleavage
        if events:
            ev_coords = np.array([ev.position_nm for ev in events], dtype=float)
            _, nearest_cages = tree.query(ev_coords)
            is_hole = np.array([ev.event_type == "hole_ionization" for ev in events], dtype=bool)
            u_primary = rng.random(len(events))
            u_chain = rng.random(len(events))
            chain_prob = self.rates.thermal_radical_chain_gain - 1.0

            if p_hole_cage is not None and p_dea_cage is not None:
                p_ev = np.where(is_hole, p_hole_cage[nearest_cages], p_dea_cage[nearest_cages])
            else:
                p_ev = np.where(is_hole, p_h_base, p_d_base)

            cleave_hits = u_primary < p_ev
            if np.any(cleave_hits):
                hit_cages = nearest_cages[cleave_hits]
                extra = (u_chain[cleave_hits] < chain_prob).astype(int)
                np.add.at(cleaved_arms, hit_cages, 1 + extra)
                np.minimum(cleaved_arms, n_arms_per_cage, out=cleaved_arms)

        total_cleaved = int(np.sum(cleaved_arms))
        quantum_yield = total_cleaved / float(n_photons)
        butyl_loss_frac = total_cleaved / float(n_cages * n_arms_per_cage)

        # Volatile outgassing branching (butane, butene, octane)
        probs = np.array(
            [self.rates.branch_butane, self.rates.branch_butene, self.rates.branch_octane],
            dtype=float,
        )
        probs /= probs.sum()
        counts_arr = rng.multinomial(total_cleaved, probs)
        outgas_counts = {
            "butane": int(counts_arr[0]),
            "butene": int(counts_arr[1]),
            "octane": int(counts_arr[2]),
        }
        denom = max(total_cleaved, 1)
        outgas_fracs = {k: v / denom for k, v in outgas_counts.items()}

        # Post-Exposure Bake (PEB) cross-linking between adjacent activated cages (vectorized)
        p_link_eff = min(
            0.98,
            self.rates.p_crosslink_peb_base
            + self.rates.ambient_h2o_boost * min(ambient_h2o_fraction / 0.05, 2.0)
            + self.rates.ambient_co2_boost * min(ambient_co2_fraction / 0.02, 2.0),
        )
        if len(edge_arr) > 0:
            ei = edge_arr[:, 0]
            ej = edge_arr[:, 1]
            active_e = (cleaved_arms[ei] >= 2) & (cleaved_arms[ej] >= 2)
            if np.any(active_e):
                ai = ei[active_e]
                aj = ej[active_e]
                p_ij = 1.0 - (1.0 - p_link_eff) ** (0.25 * (cleaved_arms[ai] + cleaved_arms[aj]))
                keep = rng.random(len(ai)) < p_ij
                ki = ai[keep]
                kj = aj[keep]
                row_idx = np.concatenate([ki, kj])
                col_idx = np.concatenate([kj, ki])
            else:
                row_idx = np.empty(0, dtype=int)
                col_idx = np.empty(0, dtype=int)
        else:
            row_idx = np.empty(0, dtype=int)
            col_idx = np.empty(0, dtype=int)

        adj = csr_matrix(
            (np.ones(len(row_idx), dtype=float), (row_idx, col_idx)),
            shape=(n_cages, n_cages),
        )
        _, labels = connected_components(adj, directed=False)
        comp_sizes = np.bincount(labels)
        insoluble_mask = comp_sizes[labels] >= 8
        gel_fraction = float(np.mean(insoluble_mask))

        return (
            centers,
            insoluble_mask,
            cleaved_arms,
            n_photons,
            total_cleaved,
            quantum_yield,
            butyl_loss_frac,
            outgas_counts,
            outgas_fracs,
        )

    def run_exposure_and_peb(
        self,
        events: list[TriggerEvent],
        dose_mj_cm2: float,
        half_pitch_nm: float = 14.0,
        ambient_h2o_fraction: float = 0.05,
        ambient_co2_fraction: float = 0.02,
        seed: int = 42,
    ) -> KMCResult:
        rng = np.random.default_rng(seed)
        (
            centers,
            insoluble_mask,
            _,
            n_photons,
            total_cleaved,
            quantum_yield,
            butyl_loss_frac,
            outgas_counts,
            outgas_fracs,
        ) = self._simulate_exposure_and_percolation(
            events=events,
            ambient_h2o_fraction=ambient_h2o_fraction,
            ambient_co2_fraction=ambient_co2_fraction,
            rng=rng,
        )
        gel_fraction = float(np.mean(insoluble_mask))

        # Centered line/space 2D top-down CD-SEM metrology:
        # Bright line centered at x = half_pitch_nm; dark spaces at x = 0 and x = 2*half_pitch_nm.
        lx, ly, _ = self.cfg.box_nm
        hp = float(half_pitch_nm)
        pitch_nm = 2.0 * hp
        x_span = min(pitch_nm, lx)
        n_x = max(14, int(round(x_span / 1.0)))
        n_y = max(12, int(round(ly / 1.5)))
        x_bins = np.linspace(0.0, x_span, n_x + 1)
        y_bins = np.linspace(0.0, ly, n_y + 1)
        x_mids = 0.5 * (x_bins[:-1] + x_bins[1:])

        # Vectorized 2D z-projected remaining thickness histogram: shape (n_y, n_x)
        ix = np.clip(np.searchsorted(x_bins, centers[:, 0], side="right") - 1, 0, n_x - 1)
        iy = np.clip(np.searchsorted(y_bins, centers[:, 1], side="right") - 1, 0, n_y - 1)
        in_span = centers[:, 0] <= x_span
        tot_grid = np.zeros((n_y, n_x), dtype=float)
        ins_grid = np.zeros((n_y, n_x), dtype=float)
        np.add.at(tot_grid, (iy[in_span], ix[in_span]), 1.0)
        np.add.at(ins_grid, (iy[in_span], ix[in_span]), insoluble_mask[in_span].astype(float))
        thickness = np.divide(ins_grid, np.maximum(tot_grid, 1.0))

        # Light 3-point y-smoothing (~2 nm CD-SEM probe width) only if enough slices; keep raw x crisp
        has_both_edges = lx >= pitch_nm - 1e-6
        mid_idx = int(np.argmin(np.abs(x_mids - hp)))

        left_edges: list[float] = []
        right_edges: list[float] = []
        widths: list[float] = []
        bridged_slices = 0
        broken_slices = 0

        # Dark-space columns (near x=0 and x=pitch_nm) & bright-line center columns (near x=hp)
        dark_cols = (x_mids < 0.20 * hp) | (x_mids > pitch_nm - 0.20 * hp)
        bright_cols = np.abs(x_mids - hp) < 0.25 * hp

        for yb in range(n_y):
            prof = thickness[yb]
            if np.any(dark_cols) and float(np.mean(prof[dark_cols])) >= 0.50:
                bridged_slices += 1
            if np.any(bright_cols) and float(np.mean(prof[bright_cols])) < 0.50:
                broken_slices += 1

            # Search outward from line center (mid_idx) to find left edge x_L < hp and right edge x_R > hp
            if prof[mid_idx] < 0.50:
                continue

            x_l = None
            for k in range(mid_idx, 0, -1):
                if prof[k] >= 0.50 > prof[k - 1]:
                    frac = (prof[k] - 0.50) / max(prof[k] - prof[k - 1], 1e-8)
                    x_l = float(x_mids[k] - frac * (x_mids[k] - x_mids[k - 1]))
                    break

            x_r = None
            if has_both_edges:
                for k in range(mid_idx, n_x - 1):
                    if prof[k] >= 0.50 > prof[k + 1]:
                        frac = (prof[k] - 0.50) / max(prof[k] - prof[k + 1], 1e-8)
                        x_r = float(x_mids[k] + frac * (x_mids[k + 1] - x_mids[k]))
                        break

            if x_l is not None:
                left_edges.append(x_l)
            if x_r is not None:
                right_edges.append(x_r)
            if x_l is not None and x_r is not None:
                widths.append(x_r - x_l)
            elif x_l is not None and not has_both_edges:
                widths.append(2.0 * max(hp - x_l, 0.0))

        # Two-edge RMS 3-sigma LER & 3-sigma LWR
        ler_terms: list[float] = []
        if len(left_edges) >= 3:
            ler_terms.append(float(3.0 * np.std(left_edges, ddof=1)))
        if len(right_edges) >= 3:
            ler_terms.append(float(3.0 * np.std(right_edges, ddof=1)))
        ler_3sigma = float(math.sqrt(sum(v * v for v in ler_terms) / len(ler_terms))) if ler_terms else 0.0
        lwr_3sigma = float(3.0 * np.std(widths, ddof=1)) if len(widths) >= 3 else 0.0

        if widths:
            cd_nm = float(np.mean(widths))
        elif bridged_slices >= n_y // 2:
            cd_nm = pitch_nm
        else:
            cd_nm = 0.0

        return KMCResult(
            dose_mj_cm2=dose_mj_cm2,
            n_absorbed_photons=n_photons,
            total_sn_c_cleaved=total_cleaved,
            quantum_yield_sn_c=round(quantum_yield, 3),
            butyl_loss_fraction=round(butyl_loss_frac, 4),
            gel_fraction=round(gel_fraction, 4),
            outgassing_counts=outgas_counts,
            outgassing_fractions={k: round(v, 3) for k, v in outgas_fracs.items()},
            xps_carbon_retention=round(1.0 - butyl_loss_frac, 4),
            line_edge_roughness_3sigma_nm=round(ler_3sigma, 3),
            microbridge_count=int(bridged_slices),
            broken_line_count=int(broken_slices),
            cd_nm=round(cd_nm, 3),
            lwr_3sigma_nm=round(lwr_3sigma, 3),
        )

    def run_contact_hole_array(
        self,
        events: list[TriggerEvent],
        dose_mj_cm2: float,
        hole_pitch_nm: float = 32.0,
        hole_cd_nm: float | None = None,
        ambient_h2o_fraction: float = 0.05,
        ambient_co2_fraction: float = 0.02,
        seed: int = 42,
    ) -> ContactHoleResult:
        """Simulate a 2D periodic contact-hole array in negative-tone MOR resist and measure
        per-hole equivalent diameter D_i = 2*sqrt(A_i/pi), mean CD, 3-sigma LCDU, missing
        contacts, and merged contacts.
        """
        rng = np.random.default_rng(seed)
        (
            centers,
            insoluble_mask,
            _,
            _,
            _,
            quantum_yield,
            _,
            _,
            _,
        ) = self._simulate_exposure_and_percolation(
            events=events,
            ambient_h2o_fraction=ambient_h2o_fraction,
            ambient_co2_fraction=ambient_co2_fraction,
            rng=rng,
        )
        gel_fraction = float(np.mean(insoluble_mask))

        lx, ly, _ = self.cfg.box_nm
        p = float(hole_pitch_nm)
        nom_cd = float(0.5 * p if hole_cd_nm is None else hole_cd_nm)
        nx_holes = max(1, int(round(lx / p)))
        ny_holes = max(1, int(round(ly / p)))

        # 2D top-down z-projected thickness grid (~1.2 nm pixel spacing, matching cage pitch)
        px = max(1.0, self.cfg.cage_spacing_nm)
        gx = max(nx_holes * 10, int(round(lx / px)))
        gy = max(ny_holes * 10, int(round(ly / px)))
        dx = lx / gx
        dy = ly / gy
        pix_area = dx * dy

        ix = np.clip((centers[:, 0] / dx).astype(int), 0, gx - 1)
        iy = np.clip((centers[:, 1] / dy).astype(int), 0, gy - 1)
        tot_grid = np.zeros((gx, gy), dtype=float)
        ins_grid = np.zeros((gx, gy), dtype=float)
        np.add.at(tot_grid, (ix, iy), 1.0)
        np.add.at(ins_grid, (ix, iy), insoluble_mask.astype(float))
        # Empty pixels default to nearest neighbor average via small fallback: empty -> soluble if field low
        has_cages = tot_grid > 0
        thickness = np.where(has_cages, ins_grid / np.maximum(tot_grid, 1.0), 0.5)
        open_2d = thickness < 0.50

        # 2D connected components of open (soluble) pixels to detect merged adjacent holes
        comp_labels, _ = ndimage_label(open_2d)

        hole_diameters: list[float] = []
        open_diameters: list[float] = []
        missing_count = 0
        comp_to_holes: dict[int, int] = {}

        for hi in range(nx_holes):
            x0 = int(round(hi * p / dx))
            x1 = min(gx, int(round((hi + 1) * p / dx)))
            cx = min(gx - 1, int(round((hi + 0.5) * p / dx)))
            for hj in range(ny_holes):
                y0 = int(round(hj * p / dy))
                y1 = min(gy, int(round((hj + 1) * p / dy)))
                cy = min(gy - 1, int(round((hj + 0.5) * p / dy)))

                cell_open = open_2d[x0:x1, y0:y1]
                # Count open pixels connected to the hole center (or largest open core near center)
                center_patch = comp_labels[max(x0, cx - 1):min(x1, cx + 2), max(y0, cy - 1):min(y1, cy + 2)]
                nonzero_ids = center_patch[center_patch > 0]
                if len(nonzero_ids) == 0:
                    d_eq = 0.0
                    missing_count += 1
                else:
                    # Pick dominant open component at hole center
                    vals, cnts = np.unique(nonzero_ids, return_counts=True)
                    dom_id = int(vals[int(np.argmax(cnts))])
                    cell_comp = comp_labels[x0:x1, y0:y1]
                    area_nm2 = float(np.sum(cell_comp == dom_id)) * pix_area
                    d_eq = 2.0 * math.sqrt(area_nm2 / math.pi)
                    if d_eq < 0.35 * nom_cd:
                        missing_count += 1
                    else:
                        open_diameters.append(d_eq)
                        comp_to_holes[dom_id] = comp_to_holes.get(dom_id, 0) + 1
                hole_diameters.append(round(d_eq, 3))

        # Any single open component touching >= 2 distinct nominal holes indicates merged contacts
        merged_count = int(sum(max(c - 1, 0) for c in comp_to_holes.values()))
        hole_cd = float(np.mean(open_diameters)) if open_diameters else 0.0
        lcdu_3sigma = float(3.0 * np.std(open_diameters, ddof=1)) if len(open_diameters) >= 2 else 0.0

        return ContactHoleResult(
            dose_mj_cm2=dose_mj_cm2,
            hole_pitch_nm=p,
            nominal_cd_nm=nom_cd,
            n_holes_nominal=nx_holes * ny_holes,
            n_holes_open=len(open_diameters),
            hole_diameters_nm=hole_diameters,
            hole_cd_nm=round(hole_cd, 3),
            lcdu_3sigma_nm=round(lcdu_3sigma, 3),
            missing_contact_count=missing_count,
            merged_contact_count=merged_count,
            gel_fraction=round(gel_fraction, 4),
            quantum_yield_sn_c=round(quantum_yield, 3),
        )
