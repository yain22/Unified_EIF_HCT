"use strict";

// The six hypothetical records used throughout the examples (X is X1).
const participants = [
  ["P01", 1, 1, .20, 8.4], ["P02", 1, 1, .70, 10.1],
  ["P03", 1, 0, .30, 7.2], ["P04", 1, 0, .80, 8.5],
  ["P05", 0, 0, .25, 6.9], ["P06", 0, 0, .65, 8.0]
].map(([id, R, A, x, y]) => ({id, R, A, x, y}));

const total = values => values.reduce((sum, value) => sum + value, 0);
const average = values => total(values) / values.length;
const participation = x => .55 + .15 * x;
const externalMean = x => 6.5 + 1.5 * x;
const allocation = .5;

function fitLine(rows, field) {
  const xbar = average(rows.map(row => row.x));
  const ybar = average(rows.map(row => row[field]));
  const slope = total(rows.map(row => (row.x - xbar) * (row[field] - ybar))) /
    total(rows.map(row => (row.x - xbar) ** 2));
  return x => ybar + slope * (x - xbar);
}

function randomized(adjustment, firstX) {
  const rows = participants.filter(row => row.R).map(row =>
    ({...row, x: row.id === "P01" ? firstX : row.x}));
  const predicted = adjustment === "ancova" ? fitLine(rows, "A") : () => .5;
  const residual = rows.map(row => row.A - predicted(row.x));
  const ss = total(residual.map(value => value ** 2));
  rows.forEach((row, i) => {
    row.weight = residual[i] / ss;
    row.value = row.weight * row.y;
  });
  return {rows, estimate: total(rows.map(row => row.value))};
}

function externallyControlled(shift) {
  const rows = participants.filter(row => row.A || !row.R).map(row => {
    const y = row.y + (1 - row.R) * shift;
    const p = participation(row.x);
    const odds = allocation * p / (1 - p);
    const predicted = externalMean(row.x);
    const value = (row.R ? 1 : -odds) * (y - predicted);
    return {...row, y, predicted, odds, value, pE: odds / (1 + odds)};
  });
  const n = rows.filter(row => row.R).length;
  const standardization = total(rows.filter(row => row.R).map(row => row.value)) / n;
  const correction = total(rows.filter(row => !row.R).map(row => row.value)) / n;
  return {rows, standardization, correction, estimate: standardization + correction};
}

function hybrid(model, shift, externalVariance) {
  const rows = participants.map(row => ({...row, y: row.y + (1 - row.R) * shift}));
  const pooledMean = fitLine(rows.filter(row => !row.A), "y");
  const unrestricted = model === "hct-u";
  const labels = unrestricted ? ["Standardization", "Trial treatment residual", "Internal control residual",
    "External control residual", "Trial participation", "Internal control variance", "External control variance"] :
    ["Standardization", "Trial treatment residual", "Pooled control residual"];
  for (const row of rows) {
    const {x, y, R, A} = row;
    const it = R * A, ic = R * (1 - A), ec = 1 - R;
    const p = participation(x), odds = p / (1 - p);
    const r = 1 / externalVariance;
    const d = p * (1 - allocation) + (1 - p) * r;
    const lambda = p * (1 - allocation) / d;
    const m1 = 8 + 2 * x, m10 = 7 + 1.5 * x, m0 = externalMean(x);
    const zetaStar = (m10 - m0) * lambda * (1 - lambda);
    const mp = pooledMean(x);
    row.lambda = lambda;
    row.control = unrestricted ? lambda * m10 + (1 - lambda) * m0 : mp;
    row.parts = [R * (m1 - row.control), it * (y - m1) / allocation];
    if (unrestricted) {
      row.parts.push(-ic * lambda / (1 - allocation) * (y - m10),
        -ec * odds * (1 - lambda) * (y - m0), -zetaStar * (R - p) / (1 - p),
        zetaStar * ic / (1 - allocation) * ((y - m10) ** 2 - 1),
        -zetaStar * ec * odds * ((y - m0) ** 2 / externalVariance - 1));
    } else {
      row.parts.push(-p * (ic + ec * r) / d * (y - mp));
    }
    row.value = total(row.parts);
  }
  const n = rows.filter(row => row.R).length;
  const terms = labels.map((label, k) => [label, total(rows.map(row => row.parts[k])) / n]);
  return {rows, terms, estimate: total(rows.map(row => row.value)) / n};
}
