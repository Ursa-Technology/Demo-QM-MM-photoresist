"""Bayesian / Ridge Delta-Learning experimental calibration for partner process alignment."""

from __future__ import annotations

from dataclasses import dataclass
import numpy as np


@dataclass
class CalibrationPrediction:
    mean: np.ndarray
    std: np.ndarray
    raw_physics: np.ndarray


class BayesianProcessCalibrator:
    """Learns a smooth regularized linear correction (Delta-ML) on top of raw QM/MM + KMC
    predictions using 5-8 partner lab measurements, returning calibrated means and uncertainty.
    """

    def __init__(self, prior_precision: float = 1.0, noise_variance: float = 0.05) -> None:
        self.alpha = prior_precision
        self.beta = 1.0 / max(noise_variance, 1e-6)
        self.w_mean: np.ndarray | None = None
        self.w_cov: np.ndarray | None = None

    @staticmethod
    def _design_matrix(raw_predictions: np.ndarray, features: np.ndarray | None = None) -> np.ndarray:
        raw = np.asarray(raw_predictions, dtype=float).reshape(-1, 1)
        bias = np.ones_like(raw)
        if features is None:
            return np.hstack([bias, raw])
        feat = np.asarray(features, dtype=float)
        if feat.ndim == 1:
            feat = feat.reshape(-1, 1)
        return np.hstack([bias, raw, feat])

    def fit(
        self,
        raw_predictions: np.ndarray,
        lab_observations: np.ndarray,
        features: np.ndarray | None = None,
    ) -> "BayesianProcessCalibrator":
        """Fit Bayesian linear Delta-ML offset y_lab = w0 + w1 * y_qmmm + w_feat * x."""
        phi = self._design_matrix(raw_predictions, features)
        y = np.asarray(lab_observations, dtype=float).ravel()
        d = phi.shape[1]
        # Weakly informative prior centered at identity mapping (w0=0, w1=1, others=0)
        m0 = np.zeros(d, dtype=float)
        if d >= 2:
            m0[1] = 1.0
        s0_inv = self.alpha * np.eye(d, dtype=float)

        sn_inv = s0_inv + self.beta * (phi.T @ phi)
        self.w_cov = np.linalg.inv(sn_inv)
        self.w_mean = self.w_cov @ (s0_inv @ m0 + self.beta * (phi.T @ y))
        return self

    def predict(
        self,
        raw_predictions: np.ndarray,
        features: np.ndarray | None = None,
    ) -> CalibrationPrediction:
        if self.w_mean is None or self.w_cov is None:
            raise RuntimeError("Calibrator must be fitted before calling predict().")
        phi = self._design_matrix(raw_predictions, features)
        mean = phi @ self.w_mean
        epistemic_var = np.sum((phi @ self.w_cov) * phi, axis=1)
        total_std = np.sqrt(epistemic_var + (1.0 / self.beta))
        return CalibrationPrediction(
            mean=mean,
            std=total_std,
            raw_physics=np.asarray(raw_predictions, dtype=float).ravel(),
        )
