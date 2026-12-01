import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync, writeFileSync} from 'node:fs';
import {lifetime, fitLifetime, gamma3, theta3, pi} from './model.mjs';

const record = JSON.parse(readFileSync('author/record.json', 'utf8'));
for (const file of record.files) {
    const hash = createHash('md5').update(readFileSync('author/' + file.key)).digest('hex');
    assert.equal('md5:' + hash, file.checksum, file.key);
}
const load = name => readFileSync('author/' + name + '.dat', 'utf8').trim().split(/\r?\n/)
    .map(line => line.trim().split(/\s+/).map(Number));
const median = values => {
    const sorted = [...values].sort((a, b) => a - b);
    const n = sorted.length;
    return (sorted[Math.floor((n - 1) / 2)] + sorted[Math.floor(n / 2)]) / 2;
};
const mean = values => values.reduce((a, b) => a + b, 0) / values.length;
const stats = values => {
    const abs = values.map(Math.abs).sort((a,b) => a - b);
    return {n: abs.length, median: median(abs), p90: abs[Math.ceil(0.9 * abs.length) - 1],
        max: abs.at(-1), medianSigned: median(values)};
};
const tau3 = lifetime(gamma3, 0, 0.5, theta3);
const fig3 = ['a', 'b'].map(label => {
    const rows = Array.from({length: 5}, (_, i) => load('fig3d_' + label + (i + 1)));
    const times = rows[0].map(([i]) => i * 0.1 * 2 * pi);
    const fits = rows.map(run => fitLifetime(times, run.map(([, c]) => c), tau3) / (2 * pi));
    return {label, fits, mean: mean(fits), meanFirstBinCovariance: mean(rows.map(run => run[0][1]))};
});
const hist = load('fig3c');
const histErrors = [];
for (let index = 1; index <= 120; index++) {
    const phase = index * 2 * pi / 120;
    const predicted = [phase, phase + 2 * theta3].map(p => (1 - Math.cos(p)) / 2);
    if (Math.abs(predicted[0] - predicted[1]) < 0.15) continue;
    const rows = hist.filter(row => row[0] === index);
    for (const p of predicted) {
        const local = rows.filter(([, g]) => Math.abs(g - p) <= 0.075);
        const [, observed] = local.reduce((a,b) => a[2] >= b[2] ? a : b);
        histErrors.push(observed - p);
    }
}
const fig4a = [500, 1000].map(n => {
    const data = load('fig4a_' + n);
    return {n, ...stats(data.map(([theta, y]) => lifetime(n / (2 * pi), 0, 0.5, theta) / (2 * pi) / y - 1))};
});
const fig4b = [0, 1, 5].map(noise => {
    const data = load('fig4b_noise0' + noise);
    const errors = data.map(([T, y]) => {
        const predict = factor => lifetime(gamma3, 0, T * factor, theta3, noise / (10 * Math.sqrt(3))) / (2 * pi) / y - 1;
        return [predict(1), predict(noise === 0 ? 2 ** 0.2 : 1)];
    });
    return {noise, published: stats(errors.map(row => row[0])),
        aligned: stats(errors.map(row => row[1]))};
});
const fig4c = [1, 3, 5, 7, 9].map(digit => {
    const T = digit / 10;
    const data = load('fig4c_0' + digit);
    const jitter = 0.5 / Math.sqrt(3);
    const predictions = data.map(([x, y, low, high]) => [
        x, y, low, high, lifetime(x / 2, 50, T, theta3, jitter) / (2 * pi),
        lifetime(x / (2 * pi), 50, T, theta3, jitter) / (2 * pi)]);
    writeFileSync('results/fig4c_compare_0' + digit + '.csv',
        'published_x,author_tau,author_low,author_high,aligned_tau,literal_tau\n'
        + predictions.map(row => row.join(',')).join('\n') + '\n');
    const observed = predictions.reduce((a,b) => a[1] < b[1] ? a : b);
    const predicted = predictions.reduce((a,b) => a[4] < b[4] ? a : b);
    return {T, aligned: stats(predictions.map(([, y,,, z]) => z / y - 1)),
        literal: stats(predictions.map(([, y,,,, z]) => z / y - 1)),
        observedMinimum: [observed[0], observed[1]], predictedMinimum: [predicted[0], predicted[4]]};
});
const result = {authorFilesVerified: record.files.length, fig3, fig3HistogramPeakError: stats(histErrors), fig4a, fig4b, fig4c};
writeFileSync('results/author_comparison.json', JSON.stringify(result, null, 2) + '\n');
console.log(JSON.stringify(result, null, 2));
