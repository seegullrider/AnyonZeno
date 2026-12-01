import assert from 'node:assert/strict';

const pi = Math.PI;
const gamma3 = 1000 / (2 * pi);
const theta3 = pi / 3;
const grid = (n, lo, hi) => Array.from({length: n}, (_, i) => lo + (hi - lo) * i / (n - 1));
const loggrid = (n, lo, hi) => grid(n, Math.log(lo), Math.log(hi)).map(Math.exp);
const dot = (a, b) => a.reduce((sum, x, i) => sum + x * b[i], 0);
const apply = (matrix, v) => matrix.map(row => dot(row, v));
const sinc = x => x === 0 ? 1 : Math.sin(x) / x;
const abs2 = (re, im) => re * re + im * im;

function drains(T1, T2, theta, phase) {
    const tt = Math.sqrt(T1 * T2);
    const rr = Math.sqrt((1 - T1) * (1 - T2));
    const rt = Math.sqrt(T1 * (1 - T2));
    const tr = Math.sqrt((1 - T1) * T2);
    // The inside amplitude has a +2 theta phase relative to the outside amplitude.
    return [phase, phase - 2 * theta].map(phi => {
        const c = Math.cos(phi);
        const s = Math.sin(phi);
        return [[tt + rr * c, rr * s], [-rt + tr * c, tr * s]];
    });
}

function channel(gamma, detuning, T, theta, jitter = 0) {
    const frequency = Math.hypot(1, detuning);
    const x = 1 / frequency;
    const z = detuning / frequency;
    const angle = 2 * frequency / gamma;
    const attenuation = sinc(Math.sqrt(3) * jitter * angle);
    const c = Math.cos(angle) * attenuation;
    const s = Math.sin(angle) * attenuation;
    const d = 1 - c;
    const rotation = [
        [c + x * x * d, -z * s, x * z * d],
        [z * s, c, -x * s],
        [x * z * d, x * s, c + z * z * d],
    ];
    const a = T + (1 - T) * Math.cos(2 * theta);
    const b = -(1 - T) * Math.sin(2 * theta);
    const [u, v, w] = rotation;
    return [u.map((p, i) => a * p - b * v[i]), u.map((p, i) => b * p + a * v[i]), w];
}

function slowRealPole(M) {
    // Work with M-I to avoid cancellation in long lifetimes.
    const [[a, b, c], [d, e, f], [g, h, i]] = M.map((row, j) => row.map((v, k) => v - (j === k ? 1 : 0)));
    const A = -(a + e + i);
    const B = a * e + a * i + e * i - b * d - c * g - f * h;
    const C = -(a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g));
    const p = B - A * A / 3;
    const q = 2 * A ** 3 / 27 - A * B / 3 + C;
    const discriminant = (q / 2) ** 2 + (p / 3) ** 3;
    let root;
    if (discriminant >= 0) {
        const u = Math.cbrt(-q / 2 - Math.sign(q || 1) * Math.sqrt(discriminant));
        root = u + (u === 0 ? 0 : -p / (3 * u)) - A / 3;
        if (discriminant === 0) root = Math.max(root, -u - A / 3);
    } else {
        const radius = 2 * Math.sqrt(-p / 3);
        root = radius * Math.cos(Math.acos(Math.max(-1, Math.min(1, -4 * q / radius ** 3))) / 3) - A / 3;
    }
    // Polish the cubic root near zero using the unshifted polynomial coefficients.
    const derivative = (3 * root + 2 * A) * root + B;
    if (derivative !== 0) root -= (((root + A) * root + B) * root + C) / derivative;
    return root;
}

function lifetime(gamma, detuning, T, theta, jitter = 0) {
    const shift = slowRealPole(channel(gamma, detuning, T, theta, jitter));
    return shift < 0 && shift > -1 ? -2 / (gamma * Math.log1p(shift)) : NaN;
}

function random(seed) {
    let state = seed >>> 0;
    return () => {
        state = (state + 0x9e3779b9) >>> 0;
        let value = Math.imul(state ^ (state >>> 16), 0x21f0aaad);
        value = Math.imul(value ^ (value >>> 15), 0x735a2d97);
        return ((value ^ (value >>> 15)) >>> 0) / 2 ** 32;
    };
}

const bin = 20;

function trajectory({steps, seed, phase, gamma = gamma3, detuning = 0, T1 = 0.5, T2 = 0.5, theta = theta3, jitter = 0}) {
    const rng = random(seed);
    const [[inside1, inside2], [outside1, outside2]] = drains(T1, T2, theta, phase);
    const insideProbability = abs2(...inside1);
    const outsideProbability = abs2(...outside1);
    const frequencies = Math.hypot(1, detuning);
    const kx = 1 / frequencies;
    const kz = detuning / frequencies;
    const alpha = frequencies / gamma;
    let cos = Math.cos(alpha);
    let sin = Math.sin(alpha);
    let ar = rng() < 0.5 ? 1 : 0;
    let ai = 0;
    let br = 1 - ar;
    let bi = 0;
    const values = new Float64Array(Math.floor(steps / bin));
    let count = 0;
    for (let n = 0; n < values.length * bin; n++) {
        if (jitter !== 0) {
            const angle = alpha * (1 + Math.sqrt(3) * jitter * (2 * rng() - 1));
            cos = Math.cos(angle);
            sin = Math.sin(angle);
        }
        const pr = cos * ar + sin * (kz * ai + kx * bi);
        const ph = cos * ai - sin * (kz * ar + kx * br);
        const qr = cos * br + sin * (kx * ai - kz * bi);
        const qh = cos * bi - sin * (kx * ar - kz * br);
        const p = abs2(pr, ph) * insideProbability + abs2(qr, qh) * outsideProbability;
        const first = rng() < p;
        const [mr, mi] = first ? inside1 : inside2;
        const [nr, ni] = first ? outside1 : outside2;
        const norm = 1 / Math.sqrt(first ? p : 1 - p);
        ar = (pr * mr - ph * mi) * norm;
        ai = (pr * mi + ph * mr) * norm;
        br = (qr * nr - qh * ni) * norm;
        bi = (qr * ni + qh * nr) * norm;
        count += Number(!first);
        if ((n + 1) % bin === 0) {
            values[Math.floor(n / bin)] = count / bin;
            count = 0;
        }
    }
    return values;
}

const kernel = grid(41, -20, 20).map(x => Math.exp(-0.5 * (x * bin / 100) ** 2));
const weight = kernel.reduce((a, b) => a + b, 0);
function filter(values) {
    return Float64Array.from({length: values.length - kernel.length + 1}, (_, i) => {
        let sum = 0;
        for (let j = 0; j < kernel.length; j++) sum += values[i + j] * kernel[j];
        return sum / weight;
    });
}

function covariance(values, lags) {
    const mean = values.reduce((a, b) => a + b, 0) / values.length;
    return lags.map(lag => {
        let sum = 0;
        for (let i = lag; i < values.length; i++) sum += (values[i] - mean) * (values[i - lag] - mean);
        return sum / (values.length - lag);
    });
}

function fitLifetime(times, cov, reference) {
    const points = times.map((t, i) => [t, Math.log(cov[i])])
        .filter(([t, y]) => t >= 0.1 * reference && t <= reference && Number.isFinite(y));
    assert(points.length > 5);
    const n = points.length;
    const [sx, sy, sxx, sxy] = points.reduce(([a,b,c,d], [x,y]) => [a+x,b+y,c+x*x,d+x*y], [0,0,0,0]);
    return -2 * (n * sxx - sx * sx) / (n * sxy - sx * sy);
}

function exactCovariance(phase, lags) {
    const p = drains(0.5, 0.5, theta3, phase).map(([k]) => abs2(...k));
    const variance = (p[0] - p[1]) ** 2 / 4;
    const M = channel(gamma3, 0, 0.5, theta3);
    let v = [0, 0, 1];
    let step = 0;
    return lags.map(lag => {
        while (step < lag) {
            v = apply(M, v);
            step++;
        }
        return variance * v[2];
    });
}

export {lifetime, drains, channel, trajectory, filter, fitLifetime, exactCovariance, gamma3, theta3, pi, bin, grid, loggrid, slowRealPole, covariance, abs2};







