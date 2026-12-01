import assert from 'node:assert/strict';
import {mkdirSync, writeFileSync} from 'node:fs';
import {fileURLToPath} from 'node:url';
import {lifetime, drains, channel, fitLifetime, exactCovariance, gamma3, theta3, pi, bin,
    grid, loggrid, slowRealPole, abs2} from './model.mjs';
import {runTrajectoryJobs} from './trajectory-jobs.mjs';

const output = fileURLToPath(new URL('./results/', import.meta.url));
mkdirSync(output, {recursive: true});
const save = (name, data) => writeFileSync(output + name, data);
const csv = (name, header, rows) => save(name, [header, ...rows.map(row => row.join(','))].join('\n') + '\n');
const reference = lifetime(gamma3, 0, 0.5, theta3);
const phases = [-7 * pi / 6, -7 * pi / 4];
const lags = grid(51, 0, 2.5 * reference * gamma3 / bin).map(Math.round);
const times = lags.map(lag => lag * bin / gamma3);
const repeats = 8;
const steps = Number(process.argv[2] ?? 64_000_000);
assert(Number.isSafeInteger(steps) && steps > 2 * lags.at(-1) * bin);
const traceJobs = phases.flatMap((phase, j) => Array.from({length: repeats}, (_, i) => ({
    steps, seed: 101 + 100 * j + i, phase, lags, smooth: true, traceLength: i === 0 ? 50_000 : 0,
})));
const histPhases = grid(120, 2 * pi / 120, 2 * pi);
const histJobs = histPhases.map((phase, i) => ({steps: 1_000_000, seed: 700 + i, phase: -phase, smooth: true}));
const samples = await runTrajectoryJobs([...traceJobs, ...histJobs]);
const mean = values => values.reduce((a, b) => a + b, 0) / values.length;
const sem = values => Math.sqrt(mean(values.map(v => (v - mean(values)) ** 2)) / (values.length - 1));
const fits = [];
for (const [j, phase] of phases.entries()) {
    const runs = samples.slice(j * repeats, (j + 1) * repeats);
    const covs = runs.map(run => run.cov);
    const avg = lags.map((_, i) => mean(covs.map(row => row[i])));
    const stderr = lags.map((_, i) => sem(covs.map(row => row[i])));
    const exact = exactCovariance(phase, lags.map(x => x * bin));
    const tau = fitLifetime(times, avg, reference);
    const perRun = covs.map(cov => fitLifetime(times, cov, reference));
    fits.push({phase, tau, perRun, sem: sem(perRun), reference, relativeError: tau / reference - 1});
    csv('fig3_' + j + "_acf.csv", 'lag_Omega,mc_cov,mc_sem,channel_cov',
        times.map((t, i) => [t, avg[i], stderr[i], exact[i]]));
    csv('fig3_' + j + '_trace.csv', 't_Omega,G', Array.from(runs[0].trace, (g, i) => [(i + 20) * bin / gamma3, g]));
}

const hist = histPhases.map((phase, i) => {
    const {counts, length} = samples[traceJobs.length + i];
    const [high, low] = drains(0.5, 0.5, theta3, -phase).map(([, k]) => abs2(...k));
    return [phase, high, low, ...Array.from(counts, x => x / length)];
});
csv('fig3_hist.csv', 'phase,p_in,p_out,' + grid(100,0.005,0.995).map(x => x.toFixed(3)).join(','), hist);

const angles = grid(145, 0.1, pi / 2);
csv('fig4a.csv', 'theta,tau_1000_Omega,tau_500_Omega', angles.map(theta => [theta, lifetime(gamma3, 0, 0.5, theta), lifetime(gamma3 / 2, 0, 0.5, theta)]));
const transmissions = loggrid(301, 0.0025, 0.99);
csv('fig4b.csv', 'T1,tau_0,tau_10pct,tau_50pct,asymptote',
    transmissions.map(T => [T, ...[0, 0.1, 0.5].map(jitter => lifetime(gamma3, 0, T, theta3, jitter / Math.sqrt(3))), gamma3 * (1 - T) / T]));
const current = loggrid(1601, 0.3, 10000);
const curves = [0.1, 0.3, 0.5, 0.7, 0.9];
const fig4c = current.map(gamma => [gamma, ...curves.map(T => lifetime(gamma, 50, T, theta3, 0.5 / Math.sqrt(3)))]);
csv('fig4c.csv', 'gamma_over_Omega,' + curves.map(t => 'tau_T' + t).join(','), fig4c);

for (const phi of grid(30, 0, 2 * pi)) {
    const [inside, outside] = drains(0.31, 0.67, theta3, phi);
    for (const pair of [inside, outside]) {
        assert(Math.abs(pair.reduce((v, k) => v + abs2(...k), 0) - 1) < 1e-14);
    }
    // The off-diagonal density-matrix element must pick up +2 theta.
    let re = 0;
    let im = 0;
    for (const [i, [a, b]] of inside.entries()) {
        const [c, d] = outside[i];
        re += a * c + b * d;
        im += b * c - a * d;
    }
    assert(Math.abs(re - (0.31 + 0.69 * Math.cos(2 * theta3))) < 1e-14);
    assert(Math.abs(im - 0.69 * Math.sin(2 * theta3)) < 1e-14);
}
const projective = drains(0.5, 0.5, pi / 2, 0);
assert(abs2(...projective[0][1]) < 1e-28 && abs2(...projective[1][0]) < 1e-28);
const projectivePole = 1 + slowRealPole(channel(gamma3, 0, 0.5, pi / 2));
assert(Math.abs(projectivePole - Math.cos(2 / gamma3)) < 1e-13);
const zeno = lifetime(1e5, 0, 0.7, theta3);
assert(Math.abs(zeno / (1e5 * 0.3 / 0.7) - 1) < 1e-6);
assert(Math.abs(lifetime(4e4, 50, 0.7, theta3, 0.1) / lifetime(2e4, 50, 0.7, theta3, 0.1) / 2 - 1) < 0.01);
assert(Math.abs(lifetime(0.2, 50, 0.7, theta3, 0.1) / lifetime(0.4, 50, 0.7, theta3, 0.1) / 2 - 1) < 0.02);
const audit = {stepsPerRun: steps, repeats, reference, fits, projectivePole, zeno,
    crossover: curves.map((T, i) => {
        const col = i + 1;
        const row = fig4c.reduce((best, value) => value[col] < best[col] ? value : best);
        return {T, gamma: row[0], tau: row[col]};
    })};
save('validation.json', JSON.stringify(audit, null, 2));
console.log(JSON.stringify(audit, null, 2));






