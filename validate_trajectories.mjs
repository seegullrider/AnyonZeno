import assert from 'node:assert/strict';
import {writeFileSync} from 'node:fs';
import {bin, covariance, fitLifetime, gamma3, grid, lifetime, pi, theta3, trajectory} from './model.mjs';

const scenarios = [
    {panel: '4a', gamma: gamma3 / 2, T1: 0.5, theta: pi / 12},
    {panel: '4a', gamma: gamma3, T1: 0.5, theta: pi / 2},
    {panel: '4b', gamma: gamma3, T1: 0.08, jitter: 0.5 / Math.sqrt(3)},
    {panel: '4b', gamma: gamma3, T1: 0.8},
    {panel: '4c', gamma: 5, T1: 0.5, detuning: 50, jitter: 0.5 / Math.sqrt(3)},
    {panel: '4c', gamma: 50.5, T1: 0.1, detuning: 50, jitter: 0.5 / Math.sqrt(3)},
    {panel: '4c', gamma: 500, T1: 0.9, detuning: 50, jitter: 0.5 / Math.sqrt(3)},
    {panel: '4c', gamma: 800, T1: 0.7, detuning: 50, jitter: 0.5 / Math.sqrt(3)},
];
const mean = values => values.reduce((a, b) => a + b, 0) / values.length;
const result = scenarios.map((scenario, j) => {
    const {gamma, T1, detuning = 0, theta = theta3, jitter = 0} = scenario;
    const expected = lifetime(gamma, detuning, T1, theta, jitter);
    const lags = [...new Set(grid(37, 0.12, 0.9).map(f => Math.round(f * gamma * expected / bin)))];
    const times = lags.map(lag => lag * bin / gamma);
    const steps = Math.max(2_000_000, Math.ceil(expected * gamma * 700 / bin) * bin);
    const samples = Array.from({length: 5}, (_, i) => covariance(trajectory({
        ...scenario, phase: theta + pi / 2, seed: 9000 + 31 * j + i, steps,
    }), lags));
    const fitted = fitLifetime(times, lags.map((_, i) => mean(samples.map(row => row[i]))), expected);
    const perRun = samples.map(values => fitLifetime(times, values, expected));
    const sem = Math.sqrt(mean(perRun.map(value => (value - mean(perRun)) ** 2)) / (perRun.length - 1));
    return {...scenario, expected, fitted, perRun, sem, stepsPerRun: steps, relativeError: fitted / expected - 1};
});
writeFileSync('results/trajectory_checks.json', JSON.stringify(result, null, 2) + '\n');
console.table(result.map(({panel, gamma, T1, expected, fitted, sem, relativeError}) =>
    ({panel, gamma, T1, expected, fitted, sem, relativeError})));
assert(result.every(row => Math.abs(row.relativeError) < 0.15));
