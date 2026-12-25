import test from "node:test";
import assert from "node:assert/strict";
import {readFileSync} from "node:fs";
import {fileURLToPath} from "node:url";

import {electronWavelength} from "../kit/units.js";
import {chi, chiGradient, spatialEnvelope, temporalEnvelope} from "../kit/optics.js";

// Reference values from abtem's TemporalEnvelope, SpatialEnvelope and Aberrations
// at random angles, with every coefficient to fifth order set; see
// tools/generate-fixtures.py (write_abtem_envelopes).
const f = JSON.parse(
  readFileSync(fileURLToPath(new URL("./fixtures/abtem-envelopes.json", import.meta.url)), "utf8")
);
const alpha = Float64Array.from(f.alpha);
const phi = Float64Array.from(f.phi);
const wavelength = electronWavelength(f.energy);

function maxDiff(a, b) {
  let worst = 0;
  for (let i = 0; i < a.length; i++) worst = Math.max(worst, Math.abs(a[i] - b[i]));
  return worst;
}

test("chi has abtem's sign and size: abtem's phase factor is exp(-i chi)", () => {
  const c = chi(alpha, phi, wavelength, f.coefficients);
  const re = Float64Array.from(c, (v) => Math.cos(v));
  const im = Float64Array.from(c, (v) => -Math.sin(v));
  // chi reaches thousands of radians at 30 mrad; the constants differ by ~1e-7.
  assert.ok(maxDiff(re, f.phase_re) < 2e-3, `re ${maxDiff(re, f.phase_re)}`);
  assert.ok(maxDiff(im, f.phase_im) < 2e-3, `im ${maxDiff(im, f.phase_im)}`);
});

test("temporalEnvelope matches abtem's TemporalEnvelope", () => {
  const e = temporalEnvelope(alpha, wavelength, f.focal_spread);
  assert.ok(maxDiff(e, f.temporal) < 1e-6, `${maxDiff(e, f.temporal)}`);
});

test("spatialEnvelope matches abtem's SpatialEnvelope to fifth order", () => {
  const e = spatialEnvelope(alpha, phi, wavelength, f.angular_spread_mrad, f.coefficients);
  assert.ok(maxDiff(e, f.spatial) < 1e-6, `${maxDiff(e, f.spatial)}`);
});

test("chiGradient is the gradient of chi", () => {
  const h = 1e-7;
  const shift = (array, d) => Float64Array.from(array, (v) => v + d);
  const {dAlpha, dPhi} = chiGradient(alpha, phi, wavelength, f.coefficients);
  const up = chi(shift(alpha, h), phi, wavelength, f.coefficients);
  const down = chi(shift(alpha, -h), phi, wavelength, f.coefficients);
  const left = chi(alpha, shift(phi, -h), wavelength, f.coefficients);
  const right = chi(alpha, shift(phi, h), wavelength, f.coefficients);
  for (let i = 0; i < alpha.length; i++) {
    const radial = (up[i] - down[i]) / (2 * h);
    const azimuthal = (right[i] - left[i]) / (2 * h) / alpha[i];
    assert.ok(Math.abs(radial - dAlpha[i]) < 1e-5 * (1 + Math.abs(radial)), `radial ${i}`);
    assert.ok(Math.abs(azimuthal - dPhi[i]) < 1e-5 * (1 + Math.abs(azimuthal)), `azimuthal ${i}`);
  }
});

test("a Gaussian spread of focus with standard deviation sigma is abtem's focal spread sqrt(2) sigma", () => {
  // Average exp(-i pi d alpha^2 / lambda) over a Gaussian of d by quadrature.
  const sigma = 25;
  const a = Float64Array.from([0.004, 0.008, 0.012]);
  const expected = temporalEnvelope(a, wavelength, Math.SQRT2 * sigma);
  for (let i = 0; i < a.length; i++) {
    let re = 0;
    let norm = 0;
    for (let d = -8 * sigma; d <= 8 * sigma; d += sigma / 200) {
      const w = Math.exp((-0.5 * d * d) / (sigma * sigma));
      re += w * Math.cos((Math.PI * d * a[i] * a[i]) / wavelength);
      norm += w;
    }
    assert.ok(Math.abs(re / norm - expected[i]) < 1e-9, `${a[i]}: ${re / norm} vs ${expected[i]}`);
  }
});
