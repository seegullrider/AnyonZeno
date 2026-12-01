from pathlib import Path
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUT = Path(__file__).resolve().parent / "results"
# Basis: L (anyon in the loop), P (external resonance), E (reservoir after escape).
N = np.diag([1, 0, 0]).astype(complex)
TRACE = np.eye(3).ravel()
BASIS = np.eye(9).reshape(9, 3, 3)
G = 0.025
BARE_DETUNING = 3.0
REFILL = 0.025
Q_AB = 0.5 + 0.5 * np.exp(2j * np.pi / 3)


def liouvillian(gamma, kappa, detuning, q, refill):
    h = np.diag([detuning, 0, 0]).astype(complex)
    h[0, 1] = h[1, 0] = G
    rho = BASIS
    drho = -1j * (h @ rho - rho @ h)
    drho[:, 0, 1:] += gamma * (q - 1) * rho[:, 0, 1:]
    drho[:, 1:, 0] += gamma * (q.conjugate() - 1) * rho[:, 1:, 0]
    for dest, source, rate in [(2, 1, kappa), (0, 2, refill)]:
        jump = np.zeros((3, 3))
        jump[dest, source] = 1
        projector = jump.T @ jump
        drho += rate * (jump @ rho @ jump.T - (projector @ rho + rho @ projector) / 2)
    return drho.reshape(9, 9).T


def escape_pole(L):
    # E is absorbing, so retain the L,P sector to obtain its survival pole.
    block = [0, 1, 3, 4]
    return -np.linalg.eigvals(L[np.ix_(block, block)]).real.max()


def weak_escape(gamma, kappa, detuning, q):
    eta = kappa / 2 + gamma * (1 - q.real)
    delta = detuning - gamma * q.imag
    return 2 * G**2 * eta / (eta**2 + delta**2)


def stationary(L):
    matrix = L.copy()
    matrix[-1] = TRACE
    rhs = np.zeros(9)
    rhs[-1] = 1
    rho = np.linalg.solve(matrix, rhs).reshape(3, 3)
    assert np.max(np.abs(L @ rho.ravel())) < 1e-12
    assert np.linalg.eigvalsh(rho).min() > -1e-12
    return rho


def autocovariance(L, times):
    rho = stationary(L)
    p = rho[0, 0].real
    values, vectors = np.linalg.eig(L)
    inserted = ((N @ rho + rho @ N) / 2 - p * rho).ravel()
    weights = vectors[0, :] * np.linalg.solve(vectors, inserted)
    c = (np.exp(np.outer(times, values)) @ weights).real
    assert abs(c[0] - p * (1 - p)) < 1e-10
    return p, c


def cases():
    return [
        ("Broad, resonant edge", 30.0, 0.0, 0.25 + 0j),
        ("Narrow, resonant edge", 0.8, 0.0, 0.25 + 0j),
        ("Detuned edge resonance", 0.8, BARE_DETUNING, 0.25 + 0j),
        ("Detuned + anyonic phase kick", 0.8, BARE_DETUNING, Q_AB),
    ]


def threshold_spectrum():
    # log grid resolves an integrable E**(alpha-1) threshold.
    log_e = np.linspace(np.log(1e-24), np.log(50), 32_001)
    e = np.exp(log_e)
    eta = np.geomspace(1e-5, 1e3, 401)
    fig, ax = plt.subplots(figsize=(6.6, 4.1), layout="constrained")
    rows = [eta]
    report = {}
    for alpha in (1 / 3, 2 / 3, 1.0):
        weight = e**alpha * np.exp(-e)
        spectral_norm = np.trapezoid(weight, log_e)
        rates = np.array([2 * np.trapezoid(weight * w / (w*w + e*e), log_e) for w in eta])
        low = (eta >= 1e-5) & (eta <= 1e-4)
        slope = np.polyfit(np.log(eta[low]), np.log(rates[low]), 1)[0]
        high_coefficient = eta[-1] * rates[-1]
        assert abs(slope - (alpha - 1)) < 0.002
        assert abs(high_coefficient / (2 * spectral_norm) - 1) < 1e-5
        report[f"{alpha:.5g}"] = dict(low_log_slope=float(slope), expected_slope=alpha-1,
                                      high_tail_relative_error=float(high_coefficient/(2*spectral_norm)-1))
        rows.append(rates)
        ax.loglog(eta, rates, label=rf"$\alpha={alpha:.2g}$")
    ax.set(xlabel=r"Probe dephasing width $\eta/E_c$", ylabel="Weak-tunneling rate / spectral prefactor",
           title="Threshold spectrum at zero detuning")
    ax.legend()
    ax.grid(alpha=0.25)
    fig.savefig(OUT / "edge_threshold.png", dpi=180)
    fig.savefig(OUT / "edge_threshold.svg")
    np.savetxt(OUT / "edge_threshold.csv", np.column_stack(rows), delimiter=",",
               header="eta,alpha_1_3,alpha_2_3,alpha_1", comments="")
    return report

def main():
    OUT.mkdir(exist_ok=True)
    gammas = np.geomspace(1e-3, 1e3, 601)
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.1), layout="constrained")
    statistics = {}
    rows = [gammas]
    for label, kappa, detuning, q in cases():
        exact = np.array([escape_pole(liouvillian(g, kappa, detuning, q, 0)) for g in gammas])
        weak = weak_escape(gammas, kappa, detuning, q)
        assert np.max(np.abs(exact / weak - 1)) < 0.01
        L = liouvillian(0.4, kappa, detuning, q, REFILL)
        assert np.max(np.abs(TRACE @ L)) < 1e-13
        assert np.linalg.eigvals(L).real.max() < 1e-12
        i = np.argmax(exact)
        a = 1 - q.real
        b = q.imag
        high_asymptote = 2 * G**2 * a / (a*a + b*b)
        assert abs(exact[-1] * gammas[-1] / high_asymptote - 1) < 0.03
        statistics[label] = dict(max_weak_coupling_relative_error=float(np.max(np.abs(exact / weak - 1))),
                                 peak_probe_rate=float(gammas[i]), peak_rate=float(exact[i]),
                                 low_rate=float(exact[0]), high_rate_times_probe=float(exact[-1] * gammas[-1]))
        axes[0].loglog(gammas, exact, label=label)
        rows.append(exact)
    np.savetxt(OUT / "edge_escape_rates.csv", np.column_stack(rows), delimiter=",",
               header="probe_rate,broad,narrow,detuned,detuned_anyon", comments="")
    axes[0].set(xlabel="Probe arrival rate", ylabel="Escape rate", title="Escape into a drained edge resonance")
    axes[0].legend(fontsize=8)
    # Keep the refill contrast visible on the time scale of the rate.
    gamma, kappa, detuning, q = 1.0, 0.8, BARE_DETUNING, Q_AB
    times = np.r_[0, np.geomspace(1e-3, 1e4, 650)]
    comparisons = [times]
    for refill in [0.00004, 0.0004, 0.004]:
        L = liouvillian(gamma, kappa, detuning, q, refill)
        p, c = autocovariance(L, times)
        out = escape_pole(liouvillian(gamma, kappa, detuning, q, 0))
        telegraph = np.exp(-(out + refill) * times)
        error = np.max(np.abs(c / c[0] - telegraph))
        assert error < 0.014
        axes[1].semilogx(times[1:], c[1:] / c[0], label=f"Refill {refill:g}, occupancy {p:.2f}")
        comparisons += [c / c[0], telegraph]
        statistics[f"refill_{refill}"] = dict(occupancy=float(p), escape_rate=float(out),
                                               telegraph_max_absolute_error=float(error))
    np.savetxt(OUT / "edge_autocovariance.csv", np.column_stack(comparisons), delimiter=",",
               header="time,exact_low,telegraph_low,exact_mid,telegraph_mid,exact_high,telegraph_high", comments="")
    axes[1].set(xlabel="Time", ylabel="Normalized occupancy autocovariance",
                title="Same escape pole, different refill rates")
    axes[1].legend(fontsize=8)
    for ax in axes:
        ax.grid(alpha=0.25)
    fig.savefig(OUT / "edge_continuum.png", dpi=180)
    fig.savefig(OUT / "edge_continuum.svg")
    statistics["threshold_spectrum"] = threshold_spectrum()
    report = json.dumps(statistics, indent=2)
    (OUT / "edge_validation.json").write_text(report + "\n", encoding="utf-8")
    print(report)


if __name__ == "__main__":
    main()

