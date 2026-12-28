// Liljegren et al. (2008) steady-state globe temperature, ported from liljegren_tg in scripts/common.py: 60 mm globe, ground albedo 0.2.
window.Liljegren = {
  predict({ ta, td, ws, sr, ap, lat, lon, time }) {
    const sun = Globe.solar(time + 30000, lat, lon), f = Globe.directFraction(sr, sun.cz, sun.R), D = 0.06, alb = 0.2;
    const sb = 5.6696e-8, eg = 0.95, ag = 0.05, Ra = 8314.34 / 28.97, Cp = 1003.5, Pr = Cp / (Cp + 1.25 * Ra), T = ta + 273.15;
    const ea = 0.575 * (6.112 * Math.exp(17.62 * td / (243.12 + td))) ** 0.143, u = Math.max(ws, 0.13), c = Math.max(sun.cz, 0.00873);
    const Q = 0.5 * (1 + ea) * T ** 4 + sr / (2 * sb * eg) * (1 - ag) * (f * (1 / (2 * c) - 1) + 1 + alb);
    let lo = T - 25, hi = T + 80;
    for (let i = 0; i < 26; i++) {
      const x = (lo + hi) / 2, tf = (x + T) / 2, mu = 1.458e-6 * tf ** 1.5 / (tf + 110.4);
      const h = (2 + 0.6 * Math.sqrt(u * ap * 100 / (Ra * tf) * D / mu) * Pr ** 0.3333) * (Cp + 1.25 * Ra) * mu / D;
      if (Q - h / (sb * eg) * (x - T) - x ** 4 > 0) lo = x; else hi = x;
    }
    return (lo + hi) / 2 - 273.15;
  }
};
