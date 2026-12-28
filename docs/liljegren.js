/* Liljegren et al. (2008) globe temperature: the equations and constants of the authors' program (WBGT, Version 1.1, James C. Liljegren),
   rewritten in JavaScript. Changes: globe diameter 60 mm instead of 50.8 mm, wind used as entered, and the balance solved by bisection.
   Copyright 2008, UChicago Argonne, LLC. All rights reserved. "This product includes software produced by UChicago Argonne, LLC
   under Contract No. DE-AC02-06CH11357 with the Department of Energy."
   THE SOFTWARE IS SUPPLIED "AS IS" WITHOUT WARRANTY OF ANY KIND. Neither the United States Government, nor the United States Department of
   Energy, nor UChicago Argonne, LLC, nor any of their employees, makes any warranty, express or implied, or assumes any legal liability or
   responsibility for the accuracy, completeness, or usefulness of any information, data, apparatus, product, or process disclosed, or
   represents that its use would not infringe privately owned rights. */
window.Liljegren = {
  predict({ ta, td, ws, sr, ap, lat, lon, time }) {
    const sun = Globe.solar(time + 30000, lat, lon), up = sun.cz >= 0.00873, D = 0.06, reflect = 0.45;
    const f = Globe.directFraction(sr, sun.cz, sun.R), s = up ? Math.min(sr, 0.85 * 1367 * sun.cz / sun.R ** 2) : sr, c = up ? sun.cz : 1;
    const sb = 5.6696e-8, eg = 0.95, ag = 0.05, Ra = 8314.34 / 28.97, Cp = 1003.5, Pr = Cp / (Cp + 1.25 * Ra), T = ta + 273.15;
    const ea = 0.575 * (1.004 * 6.1121 * Math.exp(17.502 * td / (240.97 + td))) ** 0.143, u = Math.max(ws, 0.13);
    const Q = 0.5 * (ea + 0.999) * T ** 4 + s / (2 * sb * eg) * (1 - ag) * (f * (1 / (2 * c) - 1) + 1 + reflect);
    let lo = T - 40, hi = T + 120;
    for (let i = 0; i < 40; i++) {
      const x = (lo + hi) / 2, tf = (x + T) / 2, mu = 2.6693e-6 * Math.sqrt(28.97 * tf) / (3.617 ** 2 * ((tf / 97 - 2.9) / 0.4 * -0.034 + 1.048));
      const h = (2 + 0.6 * Math.sqrt(u * ap * 100 / (Ra * tf) * D / mu) * Pr ** 0.3333) * (Cp + 1.25 * Ra) * mu / D;
      if (Q - h / (sb * eg) * (x - T) - x ** 4 > 0) lo = x; else hi = x;
    }
    return (lo + hi) / 2 - 273.15;
  }
};
