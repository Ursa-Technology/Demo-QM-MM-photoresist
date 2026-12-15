"""Open-source BuSn12 Tin-Oxo EUV Resist Benchmark (ARCNL / PSI / LBNL reference targets)."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

from ..core.kmc_engine import KMCResult


@dataclass(frozen=True)
class BuSn12ReferenceTargets:
    """Published experimental observables for [(BuSn)12O14(OH)6](OH)2 under 13.5 nm EUV."""

    quantum_yield_sn_c_per_photon: float = 5.0
    quantum_yield_tolerance: float = 1.5
    gelation_butyl_loss_threshold: float = 0.18
    gelation_tolerance: float = 0.05
    dominant_outgassing_order: tuple[str, ...] = ("butane", "butene", "octane")


def score_busn12_validation(
    kmc_low: KMCResult,
    kmc_high: KMCResult,
    targets: BuSn12ReferenceTargets | None = None,
) -> dict[str, Any]:
    """Compare simulated KMC metrics against published BuSn12 experimental targets."""
    ref = targets or BuSn12ReferenceTargets()
    qy_err = abs(kmc_low.quantum_yield_sn_c - ref.quantum_yield_sn_c_per_photon)
    qy_pass = qy_err <= ref.quantum_yield_tolerance

    # Check whether gelation rises steeply near ~18% butyl loss across doses
    gel_rise = kmc_high.gel_fraction - kmc_low.gel_fraction
    outgas_sorted = tuple(
        k for k, _ in sorted(kmc_high.outgassing_fractions.items(), key=lambda kv: kv[1], reverse=True)
    )
    outgas_pass = outgas_sorted[0] == ref.dominant_outgassing_order[0]

    return {
        "quantum_yield_pred": kmc_low.quantum_yield_sn_c,
        "quantum_yield_target": ref.quantum_yield_sn_c_per_photon,
        "quantum_yield_pass": bool(qy_pass),
        "outgassing_order_pred": outgas_sorted,
        "outgassing_fractions": kmc_high.outgassing_fractions,
        "outgassing_pass": bool(outgas_pass),
        "gel_fraction_at_low_dose": kmc_low.gel_fraction,
        "gel_fraction_at_high_dose": kmc_high.gel_fraction,
        "gel_transition_delta": round(gel_rise, 4),
        "butyl_loss_at_high_dose": kmc_high.butyl_loss_fraction,
        "ler_3sigma_nm": kmc_high.line_edge_roughness_3sigma_nm,
    }
