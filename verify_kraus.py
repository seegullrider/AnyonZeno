from pathlib import Path
import json

import numpy as np

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"
PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
I = np.eye(2, dtype=complex)
NODES, WEIGHTS = np.polynomial.legendre.leggauss(96)


def kraus_channel(gamma, detuning, t1_prob, theta, halfwidth, t2_prob, phase):
    t1, r1 = np.sqrt(t1_prob), np.sqrt(1 - t1_prob)
    t2, r2 = np.sqrt(t2_prob), np.sqrt(1 - t2_prob)
    Q = np.diag([np.exp(2j * theta), 1])
    phase_Q = np.exp(-1j * (2 * theta + phase)) * Q
    K = np.array([t1 * t2 * I + r1 * r2 * phase_Q, -t1 * r2 * I + r1 * t2 * phase_Q])
    assert np.max(np.abs((K.conj().transpose(0, 2, 1) @ K).sum(axis=0) - I)) < 1e-12
    H = PAULI[0] + detuning * PAULI[2]
    F = np.hypot(1, detuning)
    a = F / gamma * (1 + halfwidth * NODES)
    U = np.cos(a)[:, None, None] * I - 1j * np.sin(a)[:, None, None] * H / F
    KU = K[None, :, :, :] @ U[:, None, :, :]
    images = KU[:, :, None, :, :] @ PAULI[None, None, :, :, :] @ KU[:, :, None, :, :].conj().swapaxes(-1, -2)
    average = np.einsum("n,nskij->kij", WEIGHTS / 2, images)
    return (np.einsum("pij,kji->pk", PAULI, average) / 2).real


def verify():
    max_error = 0.0
    max_basis_error = 0.0
    max_other_pole = 0.0
    min_occupancy_residue = 1.0
    n = 0
    for tag in (1, 3, 5, 7, 9):
        rows = np.loadtxt(RESULTS / f"fig4c_compare_0{tag}.csv", delimiter=",", skiprows=1)
        for x, _, _, _, model, _ in rows:
            gamma = x / 2
            M = kraus_channel(gamma, 50, tag / 10, np.pi / 3, 0.5, 0.5, 0.37)
            alt = kraus_channel(gamma, 50, tag / 10, np.pi / 3, 0.5, 0.82, 1.29)
            max_basis_error = max(max_basis_error, np.max(np.abs(M - alt)))
            poles, vecs = np.linalg.eig(M)
            k = np.argmax(np.abs(poles))
            lam = poles[k]
            assert abs(lam.imag) < 1e-10 and 0 < lam.real < 1
            max_other_pole = max(max_other_pole, np.max(np.abs(np.delete(poles, k))) / lam.real)
            residue = (vecs[2, k] * np.linalg.inv(vecs)[k, 2]).real
            min_occupancy_residue = min(min_occupancy_residue, residue)
            tau = -2 / (gamma * np.log(lam.real)) / (2 * np.pi)
            max_error = max(max_error, abs(tau / model - 1))
            n += 1
    assert max_error < 1e-6 and max_basis_error < 1e-12 and min_occupancy_residue > 0.8
    report = dict(points=n, max_relative_lifetime_error=max_error,
                  max_channel_difference_between_QPC2_bases=max_basis_error,
                  max_subleading_to_leading_pole_ratio=max_other_pole,
                  min_longitudinal_residue=min_occupancy_residue)
    (RESULTS / "kraus_check.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    verify()

