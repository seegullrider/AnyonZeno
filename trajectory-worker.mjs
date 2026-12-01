import {parentPort} from 'node:worker_threads';
import {analyzeTrajectory} from './trajectory-jobs.mjs';

parentPort.on('message', job => parentPort.postMessage(analyzeTrajectory(job)));
