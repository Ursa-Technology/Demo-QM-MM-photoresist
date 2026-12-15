"""3D Kinetic Monte Carlo (KMC) for EUV exposure, outgassing, cross-link percolation, and LER."""

from __future__ import annotations

from dataclasses import dataclass
import math
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

from ..config import KMCConfig
from ..triggers.base import TriggerEvent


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

    @classmethod
    def from_qmmm_barriers(
        cls,
        hole_barrier_ev: float,
        dea_barrier_ev: float,
        vea_qmmm_ev: float = 0.45,
        bde_neutral_ev: float = 2.60,
        kbt_eff_hole_ev: float = 0.90,
        kbt_eff_dea_ev: float = 0.45,
        **overrides: float,
    ) -> "ReactionRates":
        """Map condensed-phase QM/MM activation barriers and VEA into KMC cleavage survival
        probabilities via hot EUV hole / resonant DEA cleavage vs. geminate recombination.
        """
        ea_h = max(float(hole_barrier_ev), 0.0)
        ea_d = max(float(dea_barrier_ev), 0.0)
        # Hot photoionized holes carry ~1-3 eV excess vibronic energy (kBT_eff_hole ~ 0.9 eV);
        # secondary-electron DEA resonances couple around ~0.45 eV effective barrier scale.
        p_hole = 1.0 / (1.0 + 0.55 * math.exp(ea_h / kbt_eff_hole_ev))
        vea_capture = 1.0 / (1.0 + math.exp(-(float(vea_qmmm_ev) - 0.15) / 0.35))
        p_dea = vea_capture / (1.0 + 0.70 * math.exp(ea_d / kbt_eff_dea_ev))
        # Secondary thermal Sn-C split gain scales inversely with neutral radical BDE
        chain_gain = 1.0 + 0.35 * math.exp(-max(float(bde_neutral_ev) - 2.0, 0.0) / 1.4)
        kwargs: dict[str, float] = {
            "p_cleave_per_hole": round(float(np.clip(p_hole, 0.02, 0.95)), 4),
            "p_cleave_per_dea": round(float(np.clip(p_dea, 0.02, 0.95)), 4),
            "thermal_radical_chain_gain": round(float(np.clip(chain_gain, 1.0, 1.6)), 4),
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


class StochasticKMC:
    """Simulates stochastic ligand loss, volatile outgassing, and cross-linked
    network percolation over a 20x20x20 nm^3 resist box (14 nm half-pitch pattern).
    """

    def __init__(self, cfg: KMCConfig, rates: ReactionRates | None = None) -> None:
        self.cfg = cfg
        self.rates = rates or ReactionRates()
        self._lattice_cache: tuple[np.ndarray, list[tuple[int, int]]] | None = None

    def _build_cage_lattice(self) -> tuple[np.ndarray, list[tuple[int, int]]]:
        """Build 3D cage center coordinates and nearest-neighbor cross-link edge list."""
        if self._lattice_cache is not None:
            return self._lattice_cache
        lx, ly, lz = self.cfg.box_nm
        s = self.cfg.cage_spacing_nm
        xs = np.arange(0.5 * s, lx, s)
        ys = np.arange(0.5 * s, ly, s)
        zs = np.arange(0.5 * s, lz, s)
        grid = np.meshgrid(xs, ys, zs, indexing="ij")
        centers = np.column_stack([g.ravel() for g in grid])

        # Fast spatial neighbor lookup within coordination cutoff
        edges: list[tuple[int, int]] = []
        cut2 = self.cfg.coordination_cutoff_nm ** 2
        n = len(centers)
        for i in range(n):
            d2 = np.sum((centers[i + 1 :] - centers[i]) ** 2, axis=1)
            nbrs = np.where(d2 <= cut2)[0] + (i + 1)
            for j in nbrs:
                edges.append((i, int(j)))
        self._lattice_cache = (centers, edges)
        return centers, edges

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
        centers, edges = self._build_cage_lattice()
        n_cages = len(centers)
        n_arms_per_cage = 12
        cleaved_arms = np.zeros(n_cages, dtype=int)

        photon_ids = {ev.metadata.get("photon_id", idx) for idx, ev in enumerate(events)}
        n_photons = max(len(photon_ids), 1)

        # Map each trigger event to its nearest Sn-oxo cage and trigger Sn-C cleavage
        if events:
            tree = cKDTree(centers)
            ev_coords = np.array([ev.position_nm for ev in events], dtype=float)
            _, nearest_cages = tree.query(ev_coords)
            for ev, cage_idx_val in zip(events, nearest_cages):
                cage_idx = int(cage_idx_val)
                p_cleave = (
                    self.rates.p_cleave_per_hole
                    if ev.event_type == "hole_ionization"
                    else self.rates.p_cleave_per_dea
                )
                if cleaved_arms[cage_idx] < n_arms_per_cage and rng.random() < p_cleave:
                    cleaved_arms[cage_idx] += 1
                    # Facile thermal secondary Sn-C cleavage step on activated cage/neighbor
                    if (
                        cleaved_arms[cage_idx] < n_arms_per_cage
                        and rng.random() < (self.rates.thermal_radical_chain_gain - 1.0)
                    ):
                        cleaved_arms[cage_idx] += 1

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

        # Post-Exposure Bake (PEB) cross-linking between adjacent activated cages
        p_link_eff = min(
            0.98,
            self.rates.p_crosslink_peb_base
            + self.rates.ambient_h2o_boost * min(ambient_h2o_fraction / 0.05, 2.0)
            + self.rates.ambient_co2_boost * min(ambient_co2_fraction / 0.02, 2.0),
        )
        row_idx: list[int] = []
        col_idx: list[int] = []
        for i, j in edges:
            if cleaved_arms[i] >= 2 and cleaved_arms[j] >= 2:
                # Reactivity rises with open coordination sites
                p_ij = 1.0 - (1.0 - p_link_eff) ** (0.25 * (cleaved_arms[i] + cleaved_arms[j]))
                if rng.random() < p_ij:
                    row_idx.extend([i, j])
                    col_idx.extend([j, i])

        adj = csr_matrix(
            (np.ones(len(row_idx), dtype=float), (row_idx, col_idx)),
            shape=(n_cages, n_cages),
        )
        n_comp, labels = connected_components(adj, directed=False)
        comp_sizes = np.bincount(labels)
        # Insoluble gel network = clusters spanning >= 8 cages
        insoluble_mask = comp_sizes[labels] >= 8
        gel_fraction = float(np.mean(insoluble_mask))

        # Pattern-scale LER & stochastic defect analysis along x (bright center at x=0, dark gap at x=half_pitch)
        lx, ly, _ = self.cfg.box_nm
        pitch_nm = 2.0 * half_pitch_nm
        # Evaluate line edge across y slices
        y_bins = np.linspace(0.0, ly, 16)
        edge_positions: list[float] = []
        for yb in range(len(y_bins) - 1):
            in_y = (centers[:, 1] >= y_bins[yb]) & (centers[:, 1] < y_bins[yb + 1])
            # Look near nominal right edge x ~ 0.5 * half_pitch
            near_edge = in_y & (centers[:, 0] < half_pitch_nm)
            if np.any(near_edge & insoluble_mask):
                edge_positions.append(float(np.max(centers[near_edge & insoluble_mask, 0])))

        ler_3sigma = float(3.0 * np.std(edge_positions)) if len(edge_positions) >= 3 else 0.0
        # Microbridge = insoluble pockets forming near dark gap center (x mod pitch ~ half_pitch)
        dark_mask = np.abs((centers[:, 0] % pitch_nm) - half_pitch_nm) < (0.22 * half_pitch_nm)
        bright_mask = (centers[:, 0] % pitch_nm) < (0.25 * half_pitch_nm)
        microbridges = int(np.sum(dark_mask & insoluble_mask) // 8)
        broken_lines = int(np.sum(bright_mask & (~insoluble_mask)) // 12)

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
            microbridge_count=microbridges,
            broken_line_count=broken_lines,
        )
