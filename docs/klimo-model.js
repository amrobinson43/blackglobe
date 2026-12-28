/* Klimo Black Globe (KBG v0.2, profile chap_guarded_20260915), ported to JavaScript from KBG.R, helpers.R and physics.cpp.
   Only change: globe diameter 60 mm instead of 150 mm. Original licence:

MIT License

Copyright (c) 2026 klimo.wbgt authors

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
*/
window.Klimo = (() => {
  const { sin, cos, asin, acos, atan2, sqrt, exp, min, max, floor, PI } = Math, r = PI / 180, sg = 5.6696e-8, DIAM = 0.06;

  function solarParams(ms, lat, lon, ghi) {
    const JD = ms / 864e5 + 2440587.5, T = (JD - 2451545) / 36525, L0 = (280.46646 + T * (36000.76983 + T * 0.0003032)) % 360;
    const g = 357.52911 + T * (35999.05029 - T * 0.0001537), e = 0.016708634 - T * (0.000042037 + 0.0000001267 * T);
    const C = (1.914602 - T * (0.004817 + 0.000014 * T)) * sin(g * r) + (0.019993 - 0.000101 * T) * sin(2 * g * r) + 0.000289 * sin(3 * g * r);
    const om = 125.04 - 1934.136 * T, al = L0 + C - 0.00569 - 0.00478 * sin(om * r);
    const ep = 23.439292 - T * (0.013004167 + T * (0.0000001639 - T * 0.0000005036)) + 0.00256 * cos(om * r);
    const dec = asin(sin(ep * r) * sin(al * r)), ra = atan2(cos(ep * r) * sin(al * r), cos(al * r));
    const ha = ((280.46061837 + 360.98564736629 * (JD - 2451545) + lon) % 360) * r - ra;
    const cz = max(0, sin(lat * r) * sin(dec) + cos(lat * r) * cos(dec) * cos(ha)), dist = 1.000001018 * (1 - e * e) / (1 + e * cos(g * r));
    const toa = cz < 0.00873 ? 0 : 1367 * cz / dist ** 2, n = toa > 0 ? min(ghi / toa, 0.85) : 0;
    return { cz, ghi: n * toa, fdir: n > 0 ? max(0, min(exp(3 - 1.34 * n - 1.65 / n), 0.9)) : 0, toa: 1367 / dist ** 2 };
  }
  // Mean cosine over a 5 degree circumsolar cone partly below the horizon (tabulated and interpolated, as in the original)
  const alpha = 5 * r, sa = sin(alpha);
  function coneNode(i) {
    const m = sa * i / 1000; let area = 0, vert = 0;
    for (let k = 0; k < 400; k++) {
      const th = (k + 0.5) * alpha / 400, a = m * cos(th), b = sqrt(max(0, 1 - m * m)) * sin(th), phi = acos(min(1, max(-1, -a / max(b, 1e-15))));
      area += 2 * phi * sin(th); vert += (2 * a * phi + 2 * b * sin(phi)) * sin(th);
    }
    return vert / area;
  }
  function coneCosine(mu) {
    if (mu >= sa) return mu * (1 + cos(alpha)) / 2;
    const x = max(mu, 0) / sa * 1000, i = min(floor(x), 999), a = coneNode(i); return a + (x - i) * (coneNode(i + 1) - a);
  }
  function angular(s, dni, p, bounded) {
    const mu = s.cz; let d = dni;
    if (bounded) {
      const am = (1.002432 * mu ** 2 + 0.148386 * mu + 0.0096467) / (mu ** 3 + 0.149864 * mu ** 2 + 0.0102963 * mu + 0.000303978);
      d = min(d, mu <= 0 ? 0 : 0.827 * s.toa * exp(-0.09 * am * p / 1013.25 * 2));
    }
    let beam = min(s.toa, max(0, d), s.ghi / max(mu, 1e-9));
    if (mu <= 0 || (!bounded && mu < cos(87 * r))) beam = 0;
    const diffuse = max(0, s.ghi - beam * mu), circ = diffuse * min(1, max(0, beam / s.toa));
    return [beam + circ / (bounded ? coneCosine(mu) : max(mu, 1e-9)), diffuse - circ];
  }
  function predict({ ta, td, ws, sr, ap, lat, lon, time }) {
    const s = solarParams(time + 30000, lat, lon, sr), dew = min(td, ta), T = ta + 273.15;
    const rh = 100 * exp(17.67 * dew / (dew + 243.5) - 17.67 * ta / (ta + 243.5));
    const dni = s.cz > 1e-6 ? s.ghi * s.fdir / s.cz : 0, A = angular(s, dni, ap, true), B = angular(s, dni, ap, false);
    const t = min(1, max(0, (asin(s.cz) / r - 5) / 5)), w = 1 - t * t * (3 - 2 * t), beam = A[0] * w + B[0] * (1 - w), diff = A[1] * w + B[1] * (1 - w);
    const vap = rh / 100 * 6.1121 * 1.004 * exp(17.502 * ta / (ta + 240.97)), down = 0.575 * vap ** 0.143 * sg * T ** 4, up = 0.97 * sg * T ** 4 + 0.03 * down;
    const gas = 8314.34 / 28.97, cp = 1003.5, pr = cp / (cp + 1.25 * gas), sw = 0.98 * (beam / 4 + diff / 2 + 0.225 * s.ghi / 2);
    const net = x => {
      const film = (x + T) / 2, om = (film / 97 - 2.9) / 0.4 * -0.034 + 1.048, mu = 2.6693e-6 * sqrt(28.97 * film) / (3.617 * 3.617 * om);
      const re = max(ws, 0.5) * (ap * 100 / (gas * film)) * DIAM / mu, nu = 2 + 0.6 * pr ** 0.3333 * 1.5 * sqrt(re) * (re / 10000) ** (0.45 - 0.5);
      return sw + 0.95 * ((down + up) / 2 - sg * x ** 4) - (cp + 1.25 * gas) * mu / DIAM * nu * (x - T);
    };
    let lo = 180, hi = 430;
    for (let j = 0; j < 37; j++) { const m = (lo + hi) / 2; if (net(m) > 0) lo = m; else hi = m; }
    return (lo + hi) / 2 - 273.15;
  }
  return { predict };
})();
