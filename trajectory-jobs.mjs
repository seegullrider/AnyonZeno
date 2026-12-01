import {availableParallelism} from 'node:os';
import {Worker} from 'node:worker_threads';
import {covariance, filter, trajectory} from './model.mjs';

const defaultWorkerLimit = 16;

export function analyzeTrajectory({lags, smooth = false, traceLength = 0, ...options}) {
    const raw = trajectory(options);
    const values = smooth ? filter(raw, {inPlace: true}) : raw;
    if (lags) {
        const trace = traceLength ? values.slice(0, traceLength) : undefined;
        return {cov: covariance(values, lags, {inPlace: true}), trace};
    }

    const counts = new Uint32Array(100);
    for (const g of values) counts[Math.min(99, Math.floor(g * 100))]++;
    return {counts, length: values.length};
}

function runWorker(worker, queue, results) {
    return new Promise((resolve, reject) => {
        let task;
        function dispatch() {
            task = queue.pop();
            if (task) worker.postMessage(task.job);
            else resolve();
        }

        worker.on('message', result => {
            results[task.index] = result;
            dispatch();
        });
        worker.once('error', reject);
        worker.once('exit', code => reject(new Error(`Trajectory worker exited unexpectedly (${code})`)));
        dispatch();
    });
}

export async function runTrajectoryJobs(jobs) {
    const requested = Number(process.env.ANYONZENO_WORKERS ?? defaultWorkerLimit);
    if (!Number.isSafeInteger(requested) || requested < 1) {
        throw new RangeError('ANYONZENO_WORKERS must be a positive integer');
    }
    const count = Math.min(jobs.length, availableParallelism(), requested);
    if (count <= 1) return jobs.map(analyzeTrajectory);

    // Start the longest trajectories first, but return results in seed order.
    const queue = jobs.map((job, index) => ({job, index})).sort((a, b) => a.job.steps - b.job.steps);
    const results = new Array(jobs.length);
    const workers = [];
    try {
        for (let i = 0; i < count; i++) workers.push(new Worker(new URL('./trajectory-worker.mjs', import.meta.url)));
        await Promise.all(workers.map(worker => runWorker(worker, queue, results)));
        return results;
    } finally {
        await Promise.all(workers.map(worker => worker.terminate()));
    }
}
