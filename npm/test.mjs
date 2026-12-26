#!/usr/bin/env node
/**
 * Test script to validate the zedbar WASM package works correctly.
 * Run with: node test.mjs
 */

import { fileURLToPath } from 'node:url';
import { readFile } from 'node:fs/promises';
import { dirname, join } from 'node:path';
import { test } from 'node:test'
import zedbar from './pkg/zedbar.js';
import assert from 'node:assert';

const __dirname = dirname(fileURLToPath(import.meta.url));
const examplesDir = join(__dirname, '..', 'examples');

// Test cases: [filename, expectedType, expectedData]
// Note: EAN-8 and UPC-A are reported as EAN-13 (with leading zeros) since they're subsets
const testCases = [
  ['test-qr.png', 'QR-Code', 'Hello, simplified zbar!\n'],
  ['test-qr.webp', 'QR-Code', 'Hello, simplified zbar!\n'],
  ['test-ean13.png', 'EAN-13', '5901234123457'],
  ['test-ean8.png', 'EAN-13', '0000963850742'],  // EAN-8 padded to EAN-13
  ['test-upca.png', 'EAN-13', '0012345678905'],  // UPC-A padded to EAN-13
  ['test-code128.png', 'CODE-128', 'HELLO123'],
  ['test-code128-2.png', 'CODE-128', '1234567:C'],
  ['test-code39.png', 'CODE-39', 'TEST123'],
  ['test-code93.png', 'CODE-93', 'CODE93'],
  ['test-codabar.png', 'Codabar', 'A40156B'],
  ['test-i25.png', 'I2/5', '1234567890'],
];

for (const [filename, expectedType, expectedData] of testCases) {
  const imagePath = join(examplesDir, filename);

  test(filename, async () => {
    // Read the image file as raw bytes
    const imageBytes = await readFile(imagePath);

    // Scan the image using the new scanImageBytes function
    const results = zedbar.scanImageBytes(imageBytes);
    assert(results.length > 0, 'No barcodes found');

    const result = results[0];
    const actualType = result.symbolType;
    const actualData = result.text ?? Buffer.from(result.data).toString('utf-8');

    assert.equal(actualType, expectedType);
    assert.equal(actualData, expectedData);
  });

}

test('QR code exposes points and bounds', async () => {
  const imageBytes = await readFile(join(examplesDir, 'test-qr.png'));
  const results = zedbar.scanImageBytes(imageBytes);
  const qr = results.find((r) => r.symbolType === 'QR-Code');
  assert(qr, 'expected a QR-Code result');

  // QR codes record their four corner points.
  assert(Array.isArray(qr.points), 'points should be an array');
  assert.equal(qr.points.length, 4);
  for (const p of qr.points) {
    assert.equal(typeof p.x, 'number');
    assert.equal(typeof p.y, 'number');
  }

  const bounds = qr.bounds;
  assert(bounds, 'QR-Code result should have bounds');

  // Bounds should be the AABB of the points.
  const xs = qr.points.map((p) => p.x);
  const ys = qr.points.map((p) => p.y);
  const minX = Math.min(...xs);
  const maxX = Math.max(...xs);
  const minY = Math.min(...ys);
  const maxY = Math.max(...ys);
  assert.equal(bounds.x, minX);
  assert.equal(bounds.y, minY);
  assert.equal(bounds.width, maxX - minX);
  assert.equal(bounds.height, maxY - minY);
});

test('QR code exposes how it was encoded', async () => {
  const imageBytes = await readFile(join(examplesDir, 'test-qr-eci-multibyte.png'));
  const [{ qrMetadata, components }] = zedbar.scanImageBytes(imageBytes);
  assert.equal(qrMetadata.version, 1);
  assert.equal(qrMetadata.errorCorrection, 'Q');
  assert.deepEqual(
    qrMetadata.segments.map(({ mode, eci, data }) => [mode, eci, data.length]),
    [['byte', 264, 9]],
  );
  assert.deepEqual(components, []);
});

test('structured-append group exposes its codes', async () => {
  const imageBytes = await readFile(join(examplesDir, 'test-qr-structured-append.png'));
  const [{ qrMetadata, components }] = zedbar.scanImageBytes(imageBytes);
  assert.equal(qrMetadata, undefined);
  assert(components.length > 1);
  for (const code of components) {
    assert.equal(code.qrMetadata.segments[0].mode, 'byte');
  }
});

test('other barcodes have no QR metadata', async () => {
  const imageBytes = await readFile(join(examplesDir, 'test-ean13.png'));
  const [result] = zedbar.scanImageBytes(imageBytes);
  assert.equal(result.qrMetadata, undefined);
});
