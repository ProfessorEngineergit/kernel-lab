import { expect, it, vi } from 'vitest';
import { Display } from './display.js';

it('shares display data only across live handles for the same retained geometry', () => {
  const display = new Display();
  const call = vi.fn(
    (_op: number, args: ArrayLike<number>) => new Float64Array([args[0] as number]),
  );
  const mesh = (id: number, accuracy = 1) => display.read(call, 4, [id, accuracy]);
  display.keep(1);
  const first = mesh(1);
  display.dispose(1);
  display.restore(2);
  expect(mesh(2)).toBe(first);
  expect(call).toHaveBeenCalledTimes(1);
  expect(mesh(1)).not.toBe(first);
  const finer = mesh(2, 0.5);
  expect(finer).not.toBe(first);
  display.keep(3);
  expect(mesh(3, 0.5)).not.toBe(finer);
  expect(mesh(2, 0.5)[0]).toBe(2);
  display.dispose();
  expect(mesh(3, 0.5)[0]).toBe(3);
});

it('lets a large mesh use spare capacity and evicts the least recently used operation', () => {
  const display = new Display();
  const mib = 1024 * 1024;
  const call = vi.fn((op: number) => new Float64Array(((op === 4 ? 10 : 4) * mib) / 8));
  const mesh = display.read(call, 4, [1]);
  const edges = display.read(call, 5, [1]);
  expect(display.read(call, 4, [1]) === mesh).toBe(true);
  display.read(call, 37, [1, 0]);
  expect(display.read(call, 4, [1]) === mesh).toBe(true);
  expect(display.read(call, 5, [1]) === edges).toBe(false);
  expect(call).toHaveBeenCalledTimes(4);
});
