const $ = (id) => document.getElementById(id),
  W = "#00766d",
  R = "#7855bb",
  S = "#c45019",
  K = "#123343",
  M = "#a7bcbf",
  C = [W, R, S],
  names = ["Wake", "REM", "SWS"],
  T = 2 * Math.PI,
  { sin, cos, abs, max, min, exp, PI } = Math,
  seq = (n, f) => Array.from({ length: n }, (_, i) => f(i)).join(""),
  arr = (n, f) => Array.from({ length: n }, (_, i) => f(i)),
  txt = (x, y, t, a = "middle", c = K) =>
    '<text x="' +
    x +
    '" y="' +
    y +
    '" text-anchor="' +
    a +
    '" fill="' +
    c +
    '">' +
    t +
    "</text>",
  line = (x, y, u, v, c = M, w = 1) =>
    '<line x1="' +
    x +
    '" y1="' +
    y +
    '" x2="' +
    u +
    '" y2="' +
    v +
    '" stroke="' +
    c +
    '" stroke-width="' +
    w +
    '"/>',
  dot = (x, y, r, c) =>
    '<circle cx="' + x + '" cy="' + y + '" r="' + r + '" fill="' + c + '"/>',
  ring = (x, y, r, c) =>
    '<circle cx="' +
    x +
    '" cy="' +
    y +
    '" r="' +
    r +
    '" fill="none" stroke="' +
    c +
    '" stroke-width="2"/>',
  rect = (x, y, w, h, c) =>
    '<rect x="' +
    x +
    '" y="' +
    y +
    '" width="' +
    w +
    '" height="' +
    h +
    '" fill="' +
    c +
    '"/>',
  poly = (p, c, w = 2) =>
    '<polyline fill="none" stroke="' +
    c +
    '" stroke-width="' +
    w +
    '" points="' +
    p.join(" ") +
    '"/>',
  svg = (id, h, s, w = 460) =>
    ($(id).innerHTML =
      '<svg viewBox="0 0 ' + w + " " + h + '">' + s + "</svg>"),
  each = (a, f) => a.map(f).join(""),
  val = (id) => +$(id).value;
function bars(id, labels, vs, cap, units = "", colors = C) {
  const caps = Array.isArray(cap) ? cap : labels.map(() => cap);
  svg(
    id,
    labels.length * 47,
    each(
      labels,
      (label, i) =>
        txt(2, 15 + 47 * i, label, "start") +
        txt(
          457,
          15 + 47 * i,
          Array.isArray(cap) ? vs[i] + "/" + caps[i] : vs[i] + units,
          "end",
        ) +
        rect(2, 22 + i * 47, 455, 14, "#eaf0ef") +
        rect(
          2,
          22 + i * 47,
          (455 * vs[i]) / caps[i],
          14,
          colors[i % colors.length],
        ),
    ),
  );
}
function plot(id, series, colors, limit, xlab, ylab, cyclic = false) {
  const X = (i, n) => 46 + (400 * i) / (n - 1),
    Y = (v) => 170 - (149 * v) / limit;
  svg(
    id,
    209,
    seq(
      3,
      (i) =>
        line(46, Y((i * limit) / 2), 446, Y((i * limit) / 2), "#dce6e6") +
        txt(39, Y((i * limit) / 2) + 4, +((limit * i) / 2).toFixed(2), "end"),
    ) +
      txt(46, 13, ylab, "start") +
      txt(246, 198, xlab) +
      each(series, (a, k) =>
        each(a, (v, i) =>
          !i || (cyclic && abs(v - a[i - 1]) > PI)
            ? ""
            : line(
                X(i - 1, a.length),
                Y(a[i - 1]),
                X(i, a.length),
                Y(v),
                colors[k],
                2,
              ),
        ),
      ),
  );
}
function cloud(id, pts, scale) {
  svg(
    id,
    258,
    each(pts, ([x, y]) =>
      dot(230 + x * scale, 128 - y * scale, 1.6, "#087d7770"),
    ) + txt(230, 254, "PC1 × PC2"),
  );
}
const extrema = (pts) => max(...pts.flat().map(Math.abs));
const angleColor = (a) => "hsl(" + (a / T) * 360 + ",79%,63%)";
function scatter(id, points, selected = -1) {
  let el = $(id),
    ct = el.getContext("2d"),
    hero = id === "hero",
    three = id === "three",
    r = el.height * 0.42,
    scale = (r / extrema(points)) * 1.05;
  ct.setTransform(1, 0, 0, 1, 0, 0);
  ct.clearRect(0, 0, el.width, el.height);
  ct.translate(el.width / 2, el.height / 2);
  if (hero) {
    for (let i = 0; i < 120; i++) {
      const a = (T * i) / 120;
      ct.strokeStyle = i % 10 ? "#486674" : "#b9d6d8";
      ct.beginPath();
      ct.moveTo(r * cos(a), r * sin(a));
      ct.lineTo(
        (r + (i % 10 ? 6 : 16)) * cos(a),
        (r + (i % 10 ? 6 : 16)) * sin(a),
      );
      ct.stroke();
    }
    ct.fillStyle = "#c6e2de";
    ct.textAlign = "center";
    ct.font = "20px system-ui";
    ct.fillText("ISOMAP", 0, -4);
    ct.fillText("WAKE", 0, 23);
  }
  points.forEach(([x, y], i) => {
    ct.globalAlpha = three ? 0.45 : 0.8;
    ct.fillStyle = three ? W : angleColor(D.colors[i]);
    ct.beginPath();
    ct.arc(x * scale, -y * scale, hero ? 5 : 3, 0, T);
    ct.fill();
  });
  ct.globalAlpha = 1;
  if (selected >= 0) {
    let [x, y] = points[selected];
    ct.strokeStyle = K;
    ct.lineWidth = 3;
    ct.beginPath();
    ct.arc(0, 0, D.radius * scale, 0, T);
    ct.moveTo(0, 0);
    ct.lineTo(x * scale, -y * scale);
    ct.stroke();
    ct.beginPath();
    ct.arc(x * scale, -y * scale, 8, 0, T);
    ct.fillStyle = K;
    ct.fill();
    $("deg").textContent =
      "Angle " + Math.round((((Math.atan2(y, x) + T) % T) * 360) / T) + "°";
  }
}
scatter("hero", D.xy);
function bind(id, f) {
  $(id).oninput = f;
  f();
}
bind("point", () => scatter("circle", D.xy, val("point")));
bind("rotate", () => {
  let a = (val("rotate") * PI) / 180;
  scatter(
    "three",
    D.pca.map(([x, y, z]) => [
      x * cos(a) - z * sin(a),
      y * 0.89 + 0.45 * (x * sin(a) + z * cos(a)),
    ]),
  );
});
const shade = (t) => "hsl(" + (207 - 43 * t) + ",60%," + (96 - 70 * t) + "%)";
function heat(id, a, w = 460) {
  const big = w > 500,
    scale = max(...a.flat()),
    dx = (w - 53) / a[0].length,
    dy = big ? 18 : 16,
    tune = a === D.tc;
  svg(
    id,
    19 * dy + 58,
    each(
      a,
      (row, j) =>
        txt(32, 15 + j * dy, D.ids[j], "end") +
        each(row, (v, i) =>
          rect(
            38 + dx * i,
            3 + dy * j,
            dx + 0.1,
            dy - 0.4,
            shade(Math.sqrt(v / scale)),
          ),
        ),
    ) +
      seq(5, (i) =>
        txt(
          38 + (i * (w - 53)) / 4,
          19 * dy + 20,
          tune ? i * 90 + "°" : i + "s",
        ),
      ) +
      txt(
        38,
        19 * dy + 45,
        "ID ↓   " + (tune ? "60 angle bins →" : "Time →"),
        "start",
      ) +
      seq(60, (i) =>
        rect(w - 209 + i * 2, 19 * dy + 34, 2.1, 11, shade(i / 59)),
      ) +
      txt(w - 215, 19 * dy + 45, 0, "end") +
      txt(
        w - 84,
        19 * dy + 45,
        Math.ceil(scale) + (tune ? " Hz" : " spikes"),
        "start",
      ),
    w,
  );
}
heat("counts", D.counts);
heat("mini", D.tc);
heat("tuning", D.tc, innerWidth < 700 ? 460 : 890);
svg(
  "raster",
  362,
  each(
    D.raster,
    (a, j) =>
      txt(32, 15 + j * 16, D.ids[j], "end") +
      each(a, (t) =>
        line(38 + t * 101, 3 + 16 * j, 38 + t * 101, 11 + 16 * j, W, 1.4),
      ),
  ) +
    seq(5, (i) => txt(38 + i * 101, 327, i + "s")) +
    txt(228, 349, "Neuron ID ↓    Time →"),
);
let scale = 110 / max(extrema(D.pca), extrema(D.dense));
cloud("before", D.pca, scale);
cloud("after", D.dense, scale);
let vmax = max(...D.variance);
svg(
  "var",
  258,
  each(
    D.variance,
    (v, i) =>
      rect(25 + i * 42, 222 - (190 * v) / vmax, 30, (190 * v) / vmax, W) +
      txt(40 + 42 * i, 215 - (190 * v) / vmax, (v * 100).toFixed(1) + "%") +
      txt(40 + 42 * i, 244, "PC" + (i + 1)),
  ),
);
let lo = min(...D.diagram.flat()),
  hi = max(...D.diagram.flat()),
  X = (x) => 36 + ((x - lo) * 387) / (hi - lo);
svg(
  "barcode",
  231,
  each(D.diagram.slice(0, 20), ([a, b], i) =>
    line(X(a), 10 + 10 * i, X(b), 10 + 10 * i, i ? W : S, 5),
  ) +
    txt(
      230,
      225,
      "Distance cutoff · " + lo.toFixed(2) + " to " + hi.toFixed(2),
    ),
);
svg(
  "diagram",
  231,
  line(36, 200, 423, 10) +
    each(D.diagram, ([a, b], i) =>
      dot(X(a), 200 - ((X(b) - 36) * 190) / 387, i ? 3 : 7, i ? W : S),
    ) +
    txt(220, 224, "Birth →   /   Death ↑   ·   orange = dominant H₁"),
);
svg(
  "nulls",
  140,
  each(D.null, (x, i) => dot(15 + x * 84, 48 + (i % 5) * 8, 4, W)) +
    dot(15 + 4.92 * 84, 60, 8, S) +
    seq(6, (i) => txt(15 + i * 84, 110, i)) +
    txt(105, 20, "Shifted cells") +
    txt(456, 20, "Observed", "end"),
);
bars(
  "loops",
  ["Synthetic · original", "Synthetic · filtered", "External recordings"],
  [33, 36, 12],
  [36, 36, 22],
  "",
  [M, W, K],
);
let arc = arr(13, (i) => [
  230 + 160 * cos(PI + (i * PI) / 12),
  210 + 160 * sin(PI + (i * PI) / 12),
]);
svg(
  "geo",
  290,
  line(70, 210, 390, 210, S, 3) +
    '<g class="dash">' +
    poly(arc, W, 4) +
    "</g>" +
    each(arc, ([x, y]) => dot(x, y, 5, K)) +
    txt(230, 244, "Straight distance", "middle", S) +
    txt(230, 26, "Shortest route through neighbours", "middle", W),
);
$("cell").innerHTML = each(
  D.ids,
  (v, i) => '<option value="' + i + '">' + v + "</option>",
);
bind("cell", () => {
  const a = D.tc[val("cell")];
  $("peak").textContent =
    "Peak " +
    max(...a).toFixed(1) +
    " Hz at " +
    (a.indexOf(max(...a)) * 6 + 3) +
    "°";
  plot(
    "curve",
    [a],
    [W],
    Math.ceil(max(...a)),
    "Recovered angle · 0° to 360°",
    "Spikes per second",
  );
});
const aligned = (a) => a.map((v) => (D.tf.sign * v + D.tf.offset + T) % T);
plot(
  "track",
  [D.reference, aligned(D.ind), aligned(D.states.wake.path)],
  [K, S, W],
  T,
  "Time · 0 to 6 s",
  "Heading · rad",
  true,
);
plot(
  "hist",
  D.errors,
  [W, S],
  max(...D.errors.flat()),
  "10° bins · 0° to 180°",
  "Windows",
);
const labs = [
  "Ring angle",
  "Independent windows",
  "Time-informed HMM",
  "Camera-trained HMM",
];
bars("mae", labs, [24, 33, 23, 12], 36, "°", [M, S, W, K]);
bars("external", labs, [23, 33, 21, 11], 36, "°", [M, S, W, K]);
function pixels(id, a, i) {
  const e = $(id),
    c = e.getContext("2d"),
    m = max(...a.flat()),
    w = e.width / a[0].length,
    h = e.height / a.length;
  a.forEach((row, j) =>
    row.forEach((v, k) => {
      c.fillStyle =
        "hsl(" +
        (207 - (40 * v) / m) +
        ",65%," +
        (15 + 75 * Math.sqrt(v / m)) +
        "%)";
      c.fillRect(k * w, j * h, w + 1, h + 1);
    }),
  );
  c.fillStyle = "#ff875e";
  c.fillRect(i * w, 0, 2, e.height);
}
const wake = D.states.wake;
bind("bin", () => {
  const i = val("bin"),
    counts = wake.counts.map((r) => r[i]),
    ll = arr(60, (k) =>
      D.tc.reduce(
        (a, row, j) => a + counts[j] * Math.log(row[k] * 0.02) - row[k] * 0.02,
        0,
      ),
    ),
    weights = ll.map((v) => exp(v - max(...ll))),
    prob = weights.map((v) => v / weights.reduce((a, b) => a + b));
  $("at").textContent =
    (i * 0.02).toFixed(2) +
    " s · " +
    counts.reduce((a, b) => a + b) +
    " spikes";
  plot(
    "like",
    [prob, wake.post[i]],
    [S, W],
    max(...prob, ...wake.post[i]),
    "Candidate angle · 0° to 360°",
    "Probability",
  );
  pixels("observed", wake.counts, i);
  pixels(
    "posterior",
    arr(60, (j) => wake.post.map((row) => row[59 - j])),
    i,
  );
});
function paired(id, key, cap) {
  let s = seq(
    4,
    (i) =>
      line(55, 185 - i * 50, 423, 185 - i * 50, "#ddd") +
      txt(48, 190 - i * 50, +((i * cap) / 3).toFixed(1), "end"),
  );
  D.sessions.forEach((r) => {
    let a = r[key].map((v, i) =>
      v === null ? null : [85 + i * 150, 185 - (150 * v) / cap],
    );
    s +=
      poly(a.filter(Boolean), "#9eb3b799", 1.5) +
      each(a, (p, i) => (p ? dot(...p, 3, C[i]) : ""));
  });
  svg(
    id,
    225,
    s + each(names, (v, i) => txt(85 + i * 150, 211, v, "middle", C[i])),
  );
}
for (const [id, key] of [
  ["paired", "sigma"],
  ["rates", "rate"],
])
  paired(id, key, Math.ceil(max(...D.sessions.flatMap((r) => r[key]))));
bars(
  "compare",
  ["Original HMM", "Refitted HMM", "Direct displacement"],
  [21, 20, 9],
  22,
  " / 22",
  [K, W, S],
);
bars(
  "slopes",
  [
    "Wake · 20–200 ms",
    "SWS · 20–200 ms",
    "Wake · 200–1,000 ms",
    "SWS · 200–1,000 ms",
  ],
  [0.74, 3.23, 0.5, 0.11],
  3.3,
  "",
  [W, S],
);
bars("tau", names, [462, 615, 68], 650, " ms");
let play = false,
  frame = 0;
$("play").onclick = () => {
  play = !play;
  $("play").textContent = play ? "Pause" : "Resume";
};
function clocks() {
  svg(
    "clocks",
    191,
    each(Object.values(D.states), (s, i) => {
      let x = 77 + 153 * i,
        a = s.path[frame];
      return (
        ring(x, 80, 58, M) +
        poly(
          s.path
            .slice(max(0, frame - 30), frame + 1)
            .map((t) => [x + 50 * cos(t), 80 - 50 * sin(t)]),
          C[i],
          5,
        ) +
        line(x, 80, x + 50 * cos(a), 80 - 50 * sin(a), C[i], 3) +
        txt(x, 164, names[i], "middle", C[i])
      );
    }) + txt(230, 188, (frame * 0.02).toFixed(2) + " s"),
  );
}
clocks();
bind("obs", () => {
  const i = val("obs"),
    f = 105 / max(extrema(D.cloud), extrema(D.line)),
    p = ([x, y]) => [230 + x * f, 120 - y * f];
  svg(
    "normal",
    255,
    each(D.cloud, (q) => dot(...p(q), 2, "#becfce")) +
      poly(D.line.map(p), W, 3) +
      tangent(i, p) +
      line(...p(D.cloud[i]), ...p(D.nearest[i]), S, 3) +
      dot(...p(D.cloud[i]), 6, S) +
      dot(...p(D.nearest[i]), 5, W) +
      txt(230, 250, "Orange · deviation   /   dark line · projected tangent"),
  );
  $("dist").textContent = "19D distance " + D.distance[i].toFixed(2);
});
const traces = Object.values(D.events).map((a) => a.map((y) => y / a[20]));
plot(
  "events",
  traces,
  C,
  max(...traces.flat()),
  "−2 s           crossing at 0           +2 s",
  "Relative distance",
);
bars(
  "trade",
  [
    "False positives · first",
    "False positives · refined",
    "True detections · first",
    "True detections · refined",
  ],
  [17, 1, 19, 14],
  [36, 36, 24, 24],
  "",
  [S, W, K, W],
);
bars(
  "windows",
  ["20 ms", "50 ms", "100 ms", "200 ms"],
  [19, 19, 18, 13],
  22,
  " / 22",
  [W],
);
for (let id of ["global", "diff"])
  svg(
    id,
    175,
    each(
      [1, 2, 3, 4],
      (v, i) =>
        rect(38 + i * 46, 127 - v * 20, 32, v * 20, M) +
        rect(
          268 + i * 46,
          127 -
            [2, 3, 2, 3].map((b, j) => (id === "global" ? (j + 1) * 1.4 : b))[
              i
            ] *
              20,
          32,
          [2, 3, 2, 3].map((b, j) => (id === "global" ? (j + 1) * 1.4 : b))[i] *
            20,
          W,
        ),
    ) +
      txt(120, 151, "Before") +
      txt(345, 151, "After") +
      txt(230, 86, "→"),
  );
const labels = {
  external: "Outside direction",
  quiet: "Spike noise",
  gain: "Overall gain",
  global: "Overall gain",
  walk: "Free wandering",
  retune: "Changed preferences",
  pin: "Preferred angles",
  bursts: "Shared bursts",
  differential: "Opposing changes",
  switch: "Switching input",
};
const cases = [...new Set(D.checks.map((r) => labels[r.case] || r.case))].sort(
  (a, b) => Number(a.startsWith("ou")) - Number(b.startsWith("ou")),
);
$("matrix").innerHTML =
  "<table><thead><tr><th>Forecast passes</th><th>Original generator</th><th>New generator</th></tr></thead><tbody>" +
  each(
    cases,
    (k) =>
      "<tr><td>" +
      k.replace(/^ou(.*)/, "Recovery · $1 ms") +
      "</td>" +
      each(["old", "new"], (g) => {
        let r = D.checks.find(
          (q) => q.family === g && (labels[q.case] || q.case) === k,
        );
        if (!r) return "<td>—</td>";
        let ok = k.startsWith("ou") ? r.wins >= 16 : r.wins <= 2;
        return (
          '<td style="background:' +
          (ok ? "#d7eee5" : "#ffdac7") +
          '">' +
          r.wins +
          "/20 " +
          (ok ? "✓" : "×") +
          "</td>"
        );
      }) +
      "</tr>",
  ) +
  "</tbody></table><small>✓ Meets target　× Misses target　— Untested　·　Target ≥16/20 for recovery ≥150 ms. Faster cases shown against the same reference for context.</small>";
let released = false;
$("release").onclick = () => {
  released = !released;
  $("release").textContent = released
    ? "Restore outside drive"
    : "Illustrate removing the outside drive";
  $("explain").textContent = released
    ? "Hypothetical prediction under these assumptions only. The driven circuit loses its signal while feedback sustains the other. No such intervention was performed."
    : "With drive restored, both circuits produce the same observed trace.";
  animate(2);
};
let reduced = matchMedia("(prefers-reduced-motion: reduce)").matches;
function animate(t, force = false) {
  const u = (t % 5) / 5,
    v = min(1, u * 3),
    z = exp(-max(0, u - 0.32) * 8);
  function visible(id) {
    if (force) return true;
    const b = $(id).getBoundingClientRect();
    return b.bottom >= 0 && b.top < innerHeight;
  }
  if (visible("along") || visible("away"))
    for (let id of ["along", "away"]) {
      let a = id === "along" ? v * 1.8 : 0,
        r = id === "along" ? 68 : 68 + 47 * v * z;
      svg(
        id,
        243,
        ring(230, 120, 68, M) +
          ring(298, 120, 10, K) +
          line(230, 120, 230 + r * cos(a), 120 - r * sin(a), W, 2) +
          dot(230 + r * cos(a), 120 - r * sin(a), 8, S) +
          txt(230, 237, "○ starting pattern      ● current pattern"),
      );
    }
  if (visible("real") || visible("noise"))
    for (let id of ["real", "noise"]) {
      let series =
          id === "real"
            ? [0, 0, 0, 0, 3, 1.8, 0.9, 0.4, 0.2, 0.1, 0]
            : [0.2, -0.25, 0.3, -0.1, 3, 0.2, -0.2, 0.4, -0.1, 0.1, -0.2],
        i = Math.floor(u * 11);
      const p = series.map((v, j) => [25 + j * 41, 146 - v * 38]);
      svg(
        id,
        203,
        line(25, 146, 435, 146, K, 2) +
          poly(p, S, 2) +
          dot(...p[i], 7, S) +
          dot(p[i][0], id === "real" ? p[i][1] : 146, 4, W) +
          txt(230, 191, "Teal · underlying state    Orange · measurement"),
      );
    }
  if (visible("kernel")) {
    const mu = u * 1.6 - 0.8,
      s = val("sigma") * Math.sqrt(0.02),
      a = arr(60, (i) =>
        exp(
          -0.5 *
            (Math.atan2(sin((i * T) / 60 - mu), cos((i * T) / 60 - mu)) / s) **
              2,
        ),
      ),
      sum = a.reduce((x, y) => x + y);
    plot(
      "kernel",
      [a.map((v) => v / sum)],
      [C[$("sigma").selectedIndex]],
      0.6,
      "0°                 Candidate heading                 360°",
      "Probability",
    );
  }
  if (visible("circuits"))
    svg(
      "circuits",
      225,
      seq(2, (j) => {
        const x = 115 + 230 * j,
          f = j && released ? 0 : 1;
        return (
          txt(x, 20, j ? "B · outside drive" : "A · recurrent feedback") +
          seq(6, (i) => {
            const a = (i * T) / 6,
              b = a + T / 6;
            return (
              line(
                j ? x : x + 47 * cos(b),
                j ? 90 : 90 + 47 * sin(b),
                x + 47 * cos(a),
                90 + 47 * sin(a),
                M,
                2,
              ) +
              dot(
                x + 47 * cos(a),
                90 + 47 * sin(a),
                9,
                f && cos(a - t * 2) > 0.2 ? W : M,
              )
            );
          }) +
          (j ? dot(x, 90, 12, f ? S : M) : txt(x, 96, "↻")) +
          poly(
            arr(100, (i) => [
              x - 99 + i * 2,
              187 - 20 * f * cos(i * 0.1 - t * 2),
            ]),
            W,
          )
        );
      }),
    );
}
function motion() {
  $("motion").textContent = reduced
    ? "Play illustrations"
    : "Pause illustrations";
  document.body.classList.toggle("paused", reduced);
}
$("motion").onclick = () => {
  reduced = !reduced;
  motion();
  animate(2);
};
motion();
animate(2, true);
$("sigma").onchange = () => animate(2);
let last = 0,
  prev = 0;
function tick(t) {
  if (t - last > 65) {
    if (!reduced) animate(t / 1000);
    last = t;
  }
  if (play && t - prev > 35) {
    frame = (frame + 2) % 300;
    clocks();
    prev = t;
  }
  requestAnimationFrame(tick);
}
requestAnimationFrame(tick);
document.querySelectorAll(".flow").forEach((el) => {
  if (el.closest("article")) return;
  el.innerHTML = el.textContent
    .split(" → ")
    .map((x) => "<span>" + x + "</span>")
    .join(" → ");
});

function tangent(i, p) {
  let q = p(D.nearest[i]),
    pts = D.line.map(p);
  let near =
    pts
      .map(([x, y], j) => [Math.hypot(x - q[0], y - q[1]), j])
      .sort((a, b) => a[0] - b[0])[0][1] % 180;
  let a = pts[(near + 179) % 180],
    b = pts[near + 1],
    ang = Math.atan2(b[1] - a[1], b[0] - a[0]);
  return line(
    q[0] - 34 * cos(ang),
    q[1] - 34 * sin(ang),
    q[0] + 34 * cos(ang),
    q[1] + 34 * sin(ang),
    K,
    2,
  );
}
