"""Typed YAML configuration loader for QM/MM formulation workflows."""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any
import yaml


@dataclass
class SystemConfig:
    cluster_name: str = "[(BuSn)12O14(OH)6](OH)2"
    counterion: str = "OH-"
    target_density_g_cm3: float = 1.85
    n_cages_film: int = 64
    ambient_h2o_fraction: float = 0.05
    ambient_co2_fraction: float = 0.02
    temperature_k: float = 300.0
    peb_temperature_k: float = 373.15


@dataclass
class QMOracleConfig:
    backend: str = "pyscf"
    method: str = "PBE0-D3BJ"
    basis: str = "def2-SVP"
    qm_radius_angstrom: float = 7.5
    mm_cutoff_angstrom: float = 18.0
    mm_charge_blur_angstrom: float = 0.85
    max_scf_cycles: int = 120
    enable_pcm_screening: bool = True
    dielectric_eps: float = 2.25


@dataclass
class MLIPSurrogateConfig:
    backend: str = "auto"
    uncertainty_force_threshold_ev_a: float = 0.12
    committee_size: int = 4


@dataclass
class EUVTriggerConfig:
    photon_energy_ev: float = 92.0
    secondary_electron_imfp_nm: float = 1.4
    thermalization_cutoff_ev: float = 1.5
    dose_mj_cm2: float = 30.0
    half_pitch_nm: float = 14.0
    aerial_image_nils: float = 2.4


@dataclass
class KMCConfig:
    box_nm: tuple[float, float, float] = (20.0, 20.0, 20.0)
    cage_spacing_nm: float = 1.15
    coordination_cutoff_nm: float = 1.55
    peb_time_s: float = 60.0


@dataclass
class EngineConfig:
    experiment_name: str = "busn12_open_benchmark"
    domain_pack: str = "euv_cascade"
    system: SystemConfig = field(default_factory=SystemConfig)
    qm_oracle: QMOracleConfig = field(default_factory=QMOracleConfig)
    mlip_surrogate: MLIPSurrogateConfig = field(default_factory=MLIPSurrogateConfig)
    euv_trigger: EUVTriggerConfig = field(default_factory=EUVTriggerConfig)
    kmc: KMCConfig = field(default_factory=KMCConfig)
    benchmark_targets: dict[str, Any] = field(default_factory=dict)
    raw: dict[str, Any] = field(default_factory=dict)


def load_config(path: str | Path) -> EngineConfig:
    """Load an EngineConfig from a YAML file."""
    data = yaml.safe_load(Path(path).read_text(encoding="utf-8")) or {}
    kmc_raw = dict(data.get("kmc", {}))
    if "box_nm" in kmc_raw:
        kmc_raw["box_nm"] = tuple(float(v) for v in kmc_raw["box_nm"])
    return EngineConfig(
        experiment_name=data.get("experiment_name", "unnamed"),
        domain_pack=data.get("domain_pack", "euv_cascade"),
        system=SystemConfig(**data.get("system", {})),
        qm_oracle=QMOracleConfig(**data.get("qm_oracle", {})),
        mlip_surrogate=MLIPSurrogateConfig(**data.get("mlip_surrogate", {})),
        euv_trigger=EUVTriggerConfig(**data.get("euv_trigger", {})),
        kmc=KMCConfig(**kmc_raw),
        benchmark_targets=data.get("benchmark_targets", {}),
        raw=data,
    )
