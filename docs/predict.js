// Black globe model in the browser: a direct port of scripts/common.py (sun position, features) plus the random forest trees in model.js.
window.Globe = (() => {
  const M = window.MODEL, rad = Math.PI / 180, mod = (a, b) => ((a % b) + b) % b;
  const buf = s => Uint8Array.from(atob(s), c => c.charCodeAt(0)).buffer;
  const F = new Uint8Array(buf(M.f)), T = new Float32Array(buf(M.t)), L = new Int16Array(buf(M.l)), R = new Int16Array(buf(M.r)), V = new Float32Array(buf(M.v));

  function solar(ms, lat, lon) {
    const jd = ms / 864e5 + 2440587.5 - 2451545, g = (357.529 + 0.98560028 * jd) * rad, q = 280.459 + 0.98564736 * jd;
    const l = (q + 1.915 * Math.sin(g) + 0.02 * Math.sin(2 * g)) * rad, e = (23.439 - 3.6e-7 * jd) * rad;
    const ra = Math.atan2(Math.cos(e) * Math.sin(l), Math.cos(l)), dec = Math.asin(Math.sin(e) * Math.sin(l));
    const H = mod(280.46061837 + 360.98564736629 * jd + lon, 360) * rad - ra, la = lat * rad;
    const cz = Math.sin(la) * Math.sin(dec) + Math.cos(la) * Math.cos(dec) * Math.cos(H);
    const az = mod(Math.atan2(-Math.cos(dec) * Math.sin(H), Math.sin(dec) * Math.cos(la) - Math.cos(dec) * Math.sin(la) * Math.cos(H)) / rad, 360);
    return { cz, az, R: 1.00014 - 0.01671 * Math.cos(g) - 0.00014 * Math.cos(2 * g) };
  }
  function directFraction(sr, cz, R) {
    if (!(cz > 0.00873 && sr > 0)) return 0;
    const s = Math.min(sr / (1367 * cz / R ** 2), 0.85);
    return Math.min(Math.max(Math.exp(3 - 1.34 * s - 1.65 / s), 0), 0.9);
  }
  // Conditions are taken as steady for the past 2 hours: every lag term equals the current value.
  function predict({ ta, td, ws, sr, ap, lat, lon, time }) {
    const sun = solar(time + 30000, lat, lon), cz = Math.max(sun.cz, -0.1), up = cz > 0, az = sun.az * rad;
    const now = { ta, td, ws, sr, ap, cosz: cz, sun_east: up ? Math.sin(az) : 0, sun_north: up ? Math.cos(az) : 0, fdir: directFraction(Math.fround(sr), cz, sun.R) };
    const x = Float32Array.from(M.features, n => n in now ? now[n] : n.startsWith('sr_') ? sr : 0);
    let y = 0;
    for (let k = 0; k < M.off.length - 1; k++) {
      let i = 0; const o = M.off[k];
      do i = x[F[o + i]] <= T[o + i] ? L[o + i] : R[o + i]; while (i >= 0);
      y += V[M.loff[k] + ~i];
    }
    return { tg: y, elevation: Math.asin(sun.cz) / rad, azimuth: sun.az, cz: sun.cz };
  }
  return { predict, solar, directFraction };
})();
