/** Runs cases for one driver in a worker thread, so a hang or a crash costs only that case. */
import { parentPort, workerData } from 'node:worker_threads';
import type { Driver } from './driver.ts';
import { makeDriver } from './drivers/index.ts';

const driver: Driver = await makeDriver(workerData.driver as string);
await driver.init();
parentPort!.on('message', async (msg) => {
  try {
    const out = await driver.run(msg.case, msg.opts);
    parentPort!.postMessage(out);
  } catch (e) {
    parentPort!.postMessage({ status: 'crash', error: e instanceof Error ? e.message : String(e) });
  }
});
parentPort!.postMessage({ ready: true });
