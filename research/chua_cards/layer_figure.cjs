// Run from the repository root with Node.js. Uses only published samples.
const { readFileSync, writeFileSync } = require('node:fs');
const read = file => readFileSync('results/' + file, 'utf8');
const data = file => JSON.parse(read(file));
const forecast = read('chua-layer-forecast/forecast.csv');
const marker = Number(forecast.match(/^A04,.*?,\[(\d+\.\d+) /m)[1]);

function patch(name) {
  const mesh = data('chua-layer-atlas/readme-layer-view/' + name + '.json');
  const points = new Map();
  for (const { index: [i, j], representative: r } of mesh.nodes) {
    if (i < 8 || i > 10 || j < 7 || j > 10) continue;
    const { alpha: a, beta: b } = r;
    const h0 = a * (1 + r.m0), h1 = a * (1 + r.m1);
    if (!(Math.abs(r.m1 + 5/7) < 1e-14 && 9 <= a && a <= 9.015 && 14 <= b && b <= 14.7 &&
          -1.30 <= h0 && h0 <= -1.27 && 2.57 <= h1 && h1 <= 2.58)) {
      throw new Error('Sample outside the atlas box');
    }
    if (name === 'A04' && i === 8 && j === 8 &&
        !(a === 9 && Math.abs(r.m0 + 8/7) < 1e-14 && Math.abs(marker - b) < 1e-10)) {
      throw new Error('The marked point must agree with the forecast');
    }
    // Same affine projection of alpha, m0 and beta for all three sheets.
    const u = (a - 9) / .0075, v = (r.m0 + 8/7) / .00075 + 1;
    points.set(i + ',' + j, [180 - 70*u + 54*v, 213 + 7*u - 26*v - 1490*(b - 14.30769)]);
  }
  if (points.size !== 12) throw new Error('Incomplete patch for ' + name);
  return points;
}

const orange = '#bd471d';
const svg = [
  '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 760 298" role="img" aria-labelledby="title description">',
  '<title id="title">From circuit settings to a periodic orbit</title>',
  '<desc id="description">Three sampled sheets in α, m₀ and β with m₁ = −5/7 and γ = 0. At the marked A04 setting the right panel plots y against x for one period.</desc>',
  '<rect width="760" height="298" rx="14" fill="#f3f7f6"/>',
  '<g font-family="Arial, sans-serif" font-size="26" text-anchor="middle" fill="#153744">',
  '<text x="192" y="39" font-weight="700">Settings (α, m₀, β)</text>',
  '<text x="576" y="39" font-weight="700">One orbit (x, y)</text>', '</g>',
];

function path(points, color, width, fill = 'none', closed = false) {
  const d = points.map(([x, y]) => x.toFixed(1) + ',' + y.toFixed(1)).join(' ');
  svg.push(`<path d="M${d}${closed ? 'Z' : ''}" fill="${fill}" stroke="${color}" stroke-width="${width}" stroke-linejoin="round"/>`);
}

let x0, y0;
for (const name of ['S01', 'A04', 'S09']) {
  const points = patch(name);
  const at = (i, j) => points.get(i + ',' + j);
  const [color, fill] = name === 'A04' ? ['#086862', '#85d4c1'] : ['#839ca3', '#dde7e7'];
  for (const i of [8, 9]) {
    for (const j of [7, 8, 9]) {
      path([at(i, j), at(i+1, j), at(i+1, j+1), at(i, j+1)], color, 1.6, fill, true);
    }
  }
  for (const [x, y] of points.values()) {
    svg.push(`<circle cx="${x.toFixed(1)}" cy="${y.toFixed(1)}" r="3.1" fill="${color}"/>`);
  }
  if (name === 'A04') [x0, y0] = at(8, 8);
}

path([[x0, y0], [411, y0]], orange, 3);
path([[399, y0 - 8], [412, y0], [399, y0 + 8]], orange, 3);
svg.push(`<circle cx="${x0.toFixed(1)}" cy="${y0.toFixed(1)}" r="10" fill="${orange}" stroke="white" stroke-width="3"/>`);
svg.push(`<text x="257" y="${(y0 + 28).toFixed(1)}" fill="${orange}" font-family="Arial, sans-serif" font-weight="700" font-size="23">A04</text>`);

// The illustrated member, with independently scaled voltage axes.
const {scale, orbits} = data('chua-layer-forecast/orbits.json');
path(orbits.A04.map(([x, y]) => [578 + 64*x/scale, 164 - 253*y/scale]), orange, 1.8, 'none', true);
svg.push('</svg>');
writeFileSync('docs/assets/chua-layer.svg', svg.join('\n') + '\n');
