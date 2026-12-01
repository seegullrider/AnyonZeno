import assert from 'node:assert/strict';

export const bin = 20;

const kernel = Float64Array.from({length: 41}, (_, i) => Math.exp(-0.5 * ((i - 20) * bin / 100) ** 2));
const weight = kernel.reduce((sum, value) => sum + value, 0);

export function filter(values, {inPlace = false} = {}) {
    const length = Math.max(0, values.length - kernel.length + 1);
    const result = inPlace ? values.subarray(0, length) : new Float64Array(length);
    // Accumulate adjacent windows together and write only after all their reads.
    let i = 0;
    for (; i + 4 <= length; i += 4) {
        let first = 0;
        let second = 0;
        let third = 0;
        let fourth = 0;
        for (let j = 0; j < kernel.length; j++) {
            const factor = kernel[j];
            first += values[i + j] * factor;
            second += values[i + j + 1] * factor;
            third += values[i + j + 2] * factor;
            fourth += values[i + j + 3] * factor;
        }
        result[i] = first / weight;
        result[i + 1] = second / weight;
        result[i + 2] = third / weight;
        result[i + 3] = fourth / weight;
    }
    for (; i < length; i++) {
        let sum = 0;
        for (let j = 0; j < kernel.length; j++) sum += values[i + j] * kernel[j];
        result[i] = sum / weight;
    }
    return result;
}

function sum(values) {
    if (!(values instanceof Float64Array)) return values.reduce((total, value) => total + value, 0);
    let total = 0;
    for (let i = 0; i < values.length; i++) total += values[i];
    return total;
}

function covarianceAtLag(values, lag, start = lag, total = 0) {
    for (let i = start; i < values.length; i++) total += values[i] * values[i - lag];
    return total / (values.length - lag);
}

export function covariance(values, lags, {inPlace = false} = {}) {
    const mean = sum(values) / values.length;
    const centered = inPlace ? values : new Float64Array(values.length);
    for (let i = 0; i < values.length; i++) centered[i] = values[i] - mean;
    if (!Array.isArray(lags) || lags.includes(undefined) || !lags.every(lag => Number.isSafeInteger(lag) && lag >= 0)) {
        return lags.map(lag => covarianceAtLag(centered, lag));
    }

    // Share reads across four lags while keeping the sum order for each lag.
    const result = new Array(lags.length);
    let offset = 0;
    for (; offset + 4 <= lags.length; offset += 4) {
        const a = lags[offset];
        const b = lags[offset + 1];
        const c = lags[offset + 2];
        const d = lags[offset + 3];
        const end = Math.max(0, centered.length - Math.max(a, b, c, d));
        let first = 0;
        let second = 0;
        let third = 0;
        let fourth = 0;
        for (let i = 0; i < end; i++) {
            const reference = centered[i];
            first += centered[i + a] * reference;
            second += centered[i + b] * reference;
            third += centered[i + c] * reference;
            fourth += centered[i + d] * reference;
        }
        result[offset] = covarianceAtLag(centered, a, end + a, first);
        result[offset + 1] = covarianceAtLag(centered, b, end + b, second);
        result[offset + 2] = covarianceAtLag(centered, c, end + c, third);
        result[offset + 3] = covarianceAtLag(centered, d, end + d, fourth);
    }
    for (; offset < lags.length; offset++) result[offset] = covarianceAtLag(centered, lags[offset]);
    return result;
}

export function fitLifetime(times, cov, reference) {
    const points = times.map((t, i) => [t, Math.log(cov[i])])
        .filter(([t, y]) => t >= 0.1 * reference && t <= reference && Number.isFinite(y));
    assert(points.length > 5);
    const n = points.length;
    const [sx, sy, sxx, sxy] = points.reduce(([a,b,c,d], [x,y]) => [a+x,b+y,c+x*x,d+x*y], [0,0,0,0]);
    return -2 * (n * sxx - sx * sx) / (n * sxy - sx * sy);
}
