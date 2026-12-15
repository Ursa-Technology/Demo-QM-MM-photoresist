"""Unit tests for Run 5 fab qualification features: pattern modes (lines, contact_holes, blanket),
Rayleigh NA/defocus MTF, custom 2D aerial import, centered CD/LER/LWR, quenched heterogeneity,
2D contact-hole LCDU, and ASML scanner WPH estimation.
"""

import numpy as np

from qmmm_engine.config import KMCConfig, load_config
from qmmm_engine.core.kmc_engine import (
    ReactionRates,
    StochasticKMC,
    estimate_scanner_wph,
)
from qmmm_engine.triggers.euv_cascade import EUVCascadeTrigger


def test_rayleigh_na_defocus_and_blanket_modes():
    cfg = load_config("configs/busn12_euv.yaml")
    trig = EUVCascadeTrigger(cfg.euv_trigger)

    # Rayleigh DoF scales as 1/NA^2: High-NA (0.55) has tighter DoF than Low-NA (0.33)
    dof_low = trig.rayleigh_dof_nm(0.33)
    dof_high = trig.rayleigh_dof_nm(0.55)
    assert 55.0 < dof_low < 70.0
    assert 20.0 < dof_high < 25.0
    assert dof_low > 2.5 * dof_high

    # Defocus attenuates aerial contrast smoothly
    c_best = trig.effective_contrast(half_pitch_nm=14.0, defocus_nm=0.0, numerical_aperture=0.33)
    c_defoc = trig.effective_contrast(half_pitch_nm=14.0, defocus_nm=45.0, numerical_aperture=0.33)
    assert c_best > c_defoc > 0.05

    # High-NA resolves 10 nm HP with much higher contrast than Low-NA
    c_10_low = trig.effective_contrast(half_pitch_nm=10.0, defocus_nm=0.0, numerical_aperture=0.33)
    c_10_high = trig.effective_contrast(half_pitch_nm=10.0, defocus_nm=0.0, numerical_aperture=0.55)
    assert c_10_high > c_10_low + 0.30

    # Blanket mode gives uniform intensity 1.0 everywhere
    xs = np.linspace(0.0, 28.0, 50)
    ys = np.linspace(0.0, 28.0, 50)
    ib = trig.aerial_intensity_2d(xs, ys, box_nm=(28.0, 28.0, 20.0), pattern_mode="blanket")
    assert np.allclose(ib, 1.0)

    # Centered line mode peaks at x = half_pitch_nm and is dark at x = 0 and x = 2*half_pitch_nm
    il = trig.aerial_intensity(np.array([0.0, 14.0, 28.0]), half_pitch_nm=14.0)
    assert il[1] > il[0] + 0.5
    assert np.isclose(il[0], il[2], atol=1e-6)


def test_custom_aerial_2d_hook():
    cfg = load_config("configs/busn12_euv.yaml")
    trig = EUVCascadeTrigger(cfg.euv_trigger)
    # Synthetic bright-left / dark-right imported aerial image
    custom = np.zeros((20, 20), dtype=float)
    custom[:10, :] = 1.0
    custom[10:, :] = 0.05

    rng = np.random.default_rng(7)
    events = trig.sample_events((20.0, 20.0, 15.0), rng, dose_mj_cm2=25.0, custom_aerial_2d=custom)
    # Primary hole events (generation==0) must concentrate strongly in x < 10 nm
    prim_x = [e.position_nm[0] for e in events if e.metadata.get("generation") == 0]
    assert len(prim_x) > 10
    assert np.mean(np.array(prim_x) < 10.0) > 0.85


def test_centered_line_cd_ler_lwr_and_quenched_disorder():
    cfg = load_config("configs/busn12_euv.yaml")
    trig = EUVCascadeTrigger(cfg.euv_trigger)
    hp = 14.0
    box = (2.0 * hp, 32.0, 18.0)

    rng = np.random.default_rng(101)
    events = trig.sample_events(
        box, rng, dose_mj_cm2=28.0, pattern_mode="lines", half_pitch_nm=hp, numerical_aperture=0.33
    )

    rates_homog = ReactionRates.from_qmmm_barriers(1.636, 0.524, vea_qmmm_ev=2.22, bde_neutral_ev=2.93, barrier_std_ev=0.0)
    rates_hetero = ReactionRates.from_qmmm_barriers(1.636, 0.524, vea_qmmm_ev=2.22, bde_neutral_ev=2.93, barrier_std_ev=0.45)

    kmc_h = StochasticKMC(KMCConfig(box_nm=box, cage_spacing_nm=1.15, coordination_cutoff_nm=1.55), rates=rates_homog)
    kmc_q = StochasticKMC(KMCConfig(box_nm=box, cage_spacing_nm=1.15, coordination_cutoff_nm=1.55), rates=rates_hetero)

    res_h = kmc_h.run_exposure_and_peb(events, dose_mj_cm2=28.0, half_pitch_nm=hp, seed=42)
    res_q = kmc_q.run_exposure_and_peb(events, dose_mj_cm2=28.0, half_pitch_nm=hp, seed=42)

    assert 7.0 < res_h.cd_nm < 22.0
    assert res_h.line_edge_roughness_3sigma_nm > 0.0
    assert res_h.lwr_3sigma_nm > 0.0
    assert 7.0 < res_q.cd_nm < 22.0
    assert res_q.line_edge_roughness_3sigma_nm > 0.0


def test_contact_hole_array_lcdu_and_defects():
    cfg = load_config("configs/busn12_euv.yaml")
    trig = EUVCascadeTrigger(cfg.euv_trigger)
    pitch = 32.0
    box = (3.0 * pitch, 3.0 * pitch, 14.0)  # 3x3 = 9 contact holes

    # Verify aerial intensity is dark at hole centers and bright between holes
    i_center = trig.aerial_intensity_2d(
        np.array([16.0]), np.array([16.0]), box, pattern_mode="contact_holes", hole_pitch_nm=pitch, hole_cd_nm=16.0
    )[0]
    i_field = trig.aerial_intensity_2d(
        np.array([0.5]), np.array([0.5]), box, pattern_mode="contact_holes", hole_pitch_nm=pitch, hole_cd_nm=16.0
    )[0]
    assert i_field > i_center + 0.5

    rates = ReactionRates.from_qmmm_barriers(1.636, 0.524, vea_qmmm_ev=2.22, bde_neutral_ev=2.93, barrier_std_ev=0.35)
    kmc = StochasticKMC(KMCConfig(box_nm=box, cage_spacing_nm=1.25, coordination_cutoff_nm=1.65), rates=rates)

    rng = np.random.default_rng(202)
    events = trig.sample_events(
        box, rng, dose_mj_cm2=32.0, pattern_mode="contact_holes", hole_pitch_nm=pitch, hole_cd_nm=16.0, numerical_aperture=0.33
    )
    ch = kmc.run_contact_hole_array(events, dose_mj_cm2=32.0, hole_pitch_nm=pitch, hole_cd_nm=16.0, seed=11)

    assert ch.n_holes_nominal == 9
    assert ch.n_holes_open >= 7
    assert 8.0 < ch.hole_cd_nm < 24.0
    assert ch.lcdu_3sigma_nm >= 0.0
    assert ch.missing_contact_count + ch.n_holes_open == ch.n_holes_nominal


def test_estimate_scanner_wph_trends():
    wph_20_low = estimate_scanner_wph(20.0, na=0.33)
    wph_40_low = estimate_scanner_wph(40.0, na=0.33)
    wph_20_high = estimate_scanner_wph(20.0, na=0.55)
    wph_40_high = estimate_scanner_wph(40.0, na=0.55)

    assert 190.0 <= wph_20_low <= 230.0
    assert wph_20_low > wph_40_low > 140.0
    assert 165.0 <= wph_20_high <= 200.0
    assert wph_20_high > wph_40_high > 110.0
    assert wph_20_low > wph_20_high
