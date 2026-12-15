import numpy as np

from qmmm_engine.benchmarks.busn12 import score_busn12_validation
from qmmm_engine.config import load_config
from qmmm_engine.core.active_learner import ActiveLearner, LabeledSnapshot
from qmmm_engine.core.calibration import BayesianProcessCalibrator
from qmmm_engine.core.film_builder import build_molecule_from_smiles
from qmmm_engine.core.kmc_engine import StochasticKMC
from qmmm_engine.triggers.cmp_electrochem import CMPElectrochemTrigger
from qmmm_engine.triggers.euv_cascade import EUVCascadeTrigger


def test_euv_trigger_and_kmc_monotonic_gelation():
    cfg = load_config("configs/busn12_euv.yaml")
    rng = np.random.default_rng(123)
    trigger = EUVCascadeTrigger(cfg.euv_trigger)
    kmc = StochasticKMC(cfg.kmc)

    ev_low = trigger.sample_events(cfg.kmc.box_nm, rng, dose_mj_cm2=12.0)
    ev_high = trigger.sample_events(cfg.kmc.box_nm, rng, dose_mj_cm2=48.0)
    assert len(ev_high) > len(ev_low) > 0

    r_low = kmc.run_exposure_and_peb(ev_low, dose_mj_cm2=12.0, seed=1)
    r_high = kmc.run_exposure_and_peb(ev_high, dose_mj_cm2=48.0, seed=2)

    assert r_high.butyl_loss_fraction > r_low.butyl_loss_fraction
    assert r_high.gel_fraction >= r_low.gel_fraction
    assert 2.0 <= r_low.quantum_yield_sn_c <= 8.5

    score = score_busn12_validation(r_low, r_high)
    assert score["outgassing_pass"] is True


def test_cmp_trigger_stub():
    rng = np.random.default_rng(7)
    cmp_trig = CMPElectrochemTrigger(applied_potential_v_she=0.3, local_asperity_stress_gpa=1.8)
    events = cmp_trig.sample_events((10.0, 10.0, 2.0), rng, n_asperity_contacts=10)
    assert len(events) == 10
    assert events[0].event_type == "asperity_shear"
    assert events[0].local_potential_v == 0.3


def test_active_learner_and_bayesian_calibration(tmp_path):
    learner = ActiveLearner(tmp_path, uncertainty_threshold_ev_a=0.10)
    f1 = np.zeros((3, 3))
    f2 = np.array([[0.25, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]])
    trigger_flag, unc = learner.should_query_qmmm([f1, f2])
    assert trigger_flag is True
    assert unc > 0.10

    mol = build_molecule_from_smiles("O")
    learner.record_snapshot(
        mol,
        LabeledSnapshot(
            snapshot_id="test_001",
            event_type="hole_ionization",
            charge=1,
            spin=1,
            qm_energy_hartree=-75.0,
            qmmm_energy_hartree=-75.02,
            env_shift_ev=-0.54,
            n_qm_atoms=3,
            n_mm_charges=100,
            force_uncertainty_ev_a=unc,
        ),
    )
    assert (tmp_path / "qmmm_training_frames.extxyz").exists()
    assert (tmp_path / "snapshots_metadata.jsonl").exists()

    raw_x = np.array([10.0, 20.0, 30.0, 40.0, 50.0])
    y_lab = 1.1 * raw_x + 2.0
    cal = BayesianProcessCalibrator(noise_variance=0.01).fit(raw_x, y_lab)
    pred = cal.predict(np.array([25.0, 60.0]))
    assert abs(pred.mean[0] - 29.5) < 0.5
    assert pred.std[1] > pred.std[0]
