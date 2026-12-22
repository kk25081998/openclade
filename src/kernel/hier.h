/* Hierarchical characters (Hopkins & St John 2021). Part of kernel.c, which includes this file.
 *
 * One block per controlling character. For each node: hAbs = least cost below it with the structure
 * absent; and with the structure present a short list of possibilities: cost hC if every dependent
 * character has a state in its set hS, plus its weight for each that does not. More than one is needed
 * where going through a stretch without the structure is cheaper for some states and not for others.
 * The same method as blockCost() in engine.js, which is checked against brute force.
 *
 * Nothing here depends on where the tree is rooted, so any branch can be summed up by the two parts of
 * the tree on its sides. A rearrangement joins two such summaries: the clipped subtree seen from the
 * branch it is turned to, and the rest of the tree seen from the branch it is joined to. They are
 * worked out when first needed and kept for all rearrangements of the same clip. */
#define HM 8  /* possibilities kept per node and block */
#define HG 6  /* groups of dependent characters with equal weight */
static int hb, hRow, *hO, *hP, *hCol, *hNg;     /* blocks; rows, planes, column of the controlling character, weight groups */
static double *hCh, *hTot, *hW, *hMul, *hGw;    /* cost of a gain or loss, sum of weights, weights, multiplier, weights of groups */
static V *hAll, *hGm;                           /* dependent characters of a block, and of a weight group */
typedef struct { double *a, *c; int *k; V *s; } HR; /* a, c, k, s for every node and block */
static HR hT, hX, hU, hG;                       /* below each node of T; at each branch; above it; below it once a subtree is clipped */
static int *hUat, *hXat, *hGat, hClip;          /* the clip for which a row of hU, hX, hG was made */
static double hOver;                            /* possibilities dropped for lack of room: the score may then be too high */

static inline HR hRowOf(const HR *r, int v) { size_t i = (size_t)v * (size_t)hb; HR x = { r->a + i, r->c + i * HM, r->k + i, r->s + (size_t)v * (size_t)hRow * HM }; return x; }

static inline double hCost(int b, V miss) {
  double c = 0; const V *g = hGm + b * HG; const double *w = hGw + b * HG;
  for (int i = 0; i < hNg[b]; i++) { c += w[i] * pc(miss & g[i]); miss &= ~g[i]; }
  if (any(miss)) for (int h = 0; h < 2; h++) { u64 x = miss[h]; while (x) { c += hW[b * 128 + h * 64 + __builtin_ctzll(x)]; x &= x - 1; } }
  return c;
}
/* possibility 1 is at least as good as 2 whatever the states of the node above */
static inline int hCovers(int b, double c1x, const V *s1, double c2x, const V *s2) {
  if (c1x > c2x) return 0;
  V x = ZERO; for (int p = 0; p < hP[b]; p++) x |= s2[p] & ~s1[p];
  return any(x) ? c1x + hCost(b, x) <= c2x : 1;
}
static inline int hLess(double ca, const V *a, double cb, const V *b, int np) { /* a fixed order, so that equal lists are stored alike */
  if (ca != cb) return ca < cb;
  for (int p = 0; p < np; p++) for (int h = 0; h < 2; h++) if (a[p][h] != b[p][h]) return a[p][h] < b[p][h];
  return 0;
}
/* adds a possibility to a list of k; covered ones are left out. Returns the new length. */
static int hAdd(int b, double *c, V *s, int k, double cx, const V *sx) {
  int np = hP[b], z = 0;
  for (int i = 0; i < k; i++) if (hCovers(b, c[i], s + i * np, cx, sx)) return k;
  for (int i = 0; i < k; i++) if (!hCovers(b, cx, sx, c[i], s + i * np)) {
    if (z != i) { c[z] = c[i]; for (int p = 0; p < np; p++) s[z * np + p] = s[i * np + p]; }
    z++;
  }
  k = z;
  if (k == HM) { hOver++; if (!hLess(cx, sx, c[k - 1], s + (k - 1) * np, np)) return k; k--; }
  int i = k;
  for (; i > 0 && hLess(cx, sx, c[i - 1], s + (i - 1) * np, np); i--) { c[i] = c[i - 1]; for (int p = 0; p < np; p++) s[i * np + p] = s[(i - 1) * np + p]; }
  c[i] = cx; for (int p = 0; p < np; p++) s[i * np + p] = sx[p];
  return k + 1;
}
/* block b of a node from the two parts of the tree that its branches lead to */
static void hNode(HR o, int b, HR x, HR y) {
  double *oa = o.a, *oc = o.c; int *ok = o.k; V *os = o.s;
  int kx = x.k[b], ky = y.k[b], k = 0; double ch = hCh[b], xa = x.a[b], ya = y.a[b];
  if (!kx && !ky) { oa[b] = xa + ya; ok[b] = 0; return; } /* no taxon below has the structure */
  int np = hP[b], off = hO[b] * HM;
  const double *cx = x.c + b * HM, *cy = y.c + b * HM; const V *sx = x.s + off, *sy = y.s + off, all = hAll[b];
  double gx = xa + ch, gy = ya + ch, px = (kx ? cx[0] : 1e300) + ch, py = (ky ? cy[0] : 1e300) + ch, *c = oc + b * HM; V *so = os + off;
  double a = (xa < px ? xa : px) + (ya < py ? ya : py), top = a + ch;
  int tx = kx && cx[0] + hTot[b] <= gx, ty = ky && cy[0] + hTot[b] <= gy; /* leading to a node without the structure is never better */
  if (kx + !tx == 1 && ky + !ty == 1) { /* one possibility on each side, the usual case */
    double cc = kx ? cx[0] : gx; cc += ky ? cy[0] : gy;
    if (!kx) for (int p = 0; p < np; p++) so[p] = sy[p];
    else if (!ky) for (int p = 0; p < np; p++) so[p] = sx[p];
    else {
      V an = ZERO; for (int p = 0; p < np; p++) an |= sx[p] & sy[p];
      V no = all & ~an; if (any(no)) cc += hCost(b, no);
      for (int p = 0; p < np; p++) so[p] = (sx[p] & sy[p]) | (no & (sx[p] | sy[p]));
    }
    c[0] = cc; k = cc < top;
  } else {
    V tmp[33];
    /* index kx (or ky): the branch leads to a node without the structure, at cost gx (gy), with no constraint on the states */
    for (int i = 0; i <= kx; i++) {
      double c1x = i < kx ? cx[i] : gx;
      if (i < kx ? c1x >= gx : tx) continue; /* covered */
      if (c1x >= top) continue;
      const V *s1 = i < kx ? sx + i * np : 0;
      for (int j = 0; j <= ky; j++) {
        double c2x = j < ky ? cy[j] : gy;
        if (j < ky ? c2x >= gy : ty) continue;
        c2x += c1x; if (c2x >= top) continue; /* covered by the node itself being without the structure */
        const V *s2 = j < ky ? sy + j * np : 0;
        if (s1 && s2) {
          V an = ZERO; for (int p = 0; p < np; p++) an |= s1[p] & s2[p];
          V no = all & ~an;
          if (any(no)) { c2x += hCost(b, no); if (c2x >= top) continue; }
          for (int p = 0; p < np; p++) tmp[p] = (s1[p] & s2[p]) | (no & (s1[p] | s2[p]));
        } else for (int p = 0; p < np; p++) tmp[p] = s1 ? s1[p] : s2 ? s2[p] : all;
        k = hAdd(b, c, so, k, c2x, tmp);
      }
    }
  }
  if (k && c[0] + ch < a) a = c[0] + ch;
  oa[b] = a; ok[b] = k;
}
static void hAll4(HR o, HR x, HR y) { for (int b = 0; b < hb; b++) hNode(o, b, x, y); }
/* least cost of block b on the whole tree, from the two parts on the sides of a branch */
static double hJoin(int b, HR x, HR y) {
  int kx = x.k[b], ky = y.k[b]; double ch = hCh[b], xa = x.a[b], ya = y.a[b];
  if (!kx && !ky) return xa + ya;
  int np = hP[b], off = hO[b] * HM; const double *cx = x.c + b * HM, *cy = y.c + b * HM; const V *sx = x.s + off, *sy = y.s + off;
  double low = xa + ya, px = kx ? cx[0] : 1e300, py = ky ? cy[0] : 1e300;
  if (px + ya + ch < low) low = px + ya + ch;
  if (py + xa + ch < low) low = py + xa + ch;
  for (int i = 0; i < kx; i++) for (int j = 0; j < ky; j++) {
    double c = cx[i] + cy[j]; if (c >= low) break; /* in order of cost */
    const V *s1 = sx + i * np, *s2 = sy + j * np; V an = ZERO; for (int p = 0; p < np; p++) an |= s1[p] & s2[p];
    V no = hAll[b] & ~an; if (any(no)) c += hCost(b, no);
    if (c < low) low = c;
  }
  return low;
}
static double hsBase(const int *t) { /* every node of T, seen from above */
  int c = order(t, ROOT(t), preA), r = ROOT(t);
  for (int i = c - 1; i >= 1; i--) { int v = preA[i]; if (v >= n) hAll4(hRowOf(&hT, v), hRowOf(&hT, L(t, v)), hRowOf(&hT, R(t, v))); }
  double s = 0; HR x = hRowOf(&hT, L(t, r)), y = hRowOf(&hT, R(t, r)); for (int b = 0; b < hb; b++) s += hMul[b] * hJoin(b, x, y);
  hClip++; return s;
}
/* ---- summaries for one clip: t = the tree without the clipped subtree s, joined up at sib (g above it) ---- */
static HR hBelow(int v) { return hGat[v] == hClip ? hRowOf(&hG, v) : hRowOf(&hT, v); }
static void hBegin(const int *t, int sib, int g) { /* the nodes above the clip have lost s */
  int prev = sib, root = ROOT(t); hClip++;
  for (int v = g; v >= 0 && v != root; v = P(t, v)) {
    int o = L(t, v) == prev ? R(t, v) : L(t, v); HR w = hRowOf(&hG, v);
    hAll4(w, hBelow(prev), hRowOf(&hT, o)); hGat[v] = hClip; prev = v;
  }
}
static HR hAbove(const int *t, int v, int top) { /* the tree (or subtree hanging from top) seen from below v; top has no state of its own */
  int p = P(t, v), sb = L(t, p) == v ? R(t, p) : L(t, p);
  if (p == top) return hBelow(sb);
  HR w = hRowOf(&hU, v);
  if (hUat[v] != hClip) { HR y = hAbove(t, p, top); hAll4(w, hBelow(sb), y); hUat[v] = hClip; }
  return w;
}
static HR hBranch(const int *t, int v, int top) { /* the branch above v, as a node joining its two sides */
  HR w = hRowOf(&hX, v);
  if (hXat[v] != hClip) { hAll4(w, hBelow(v), hAbove(t, v, top)); hXat[v] = hClip; }
  return w;
}
/* cost with subtree s turned to the branch above q and joined to the branch above e; stops above lim */
static double hsMove(const int *t0, const int *t, int s, int q, int e, int whole, double lim) {
  HR x = q == s ? hRowOf(&hT, s) : hBranch(t0, q, s), y = whole ? hRowOf(&hT, 0) : hBranch(t, e, ROOT(t));
  double c = 0; for (int b = 0; b < hb && c <= lim; b++) c += hMul[b] * hJoin(b, x, y);
  return c;
}
static void setWeights(const double *mult);
/* After init. hdr: per block its planes, the column of the controlling character, the number of dependent
 * characters. cost: per block the cost of a gain or loss, then 128 weights. tip: per block and taxon 1
 * (absent), 2 (present) or 3 (either), then the states of each dependent character (0 = no information). */
EXPORT(setBlocks) void setBlocks(const int *hdr, const double *cost, const int *tip) {
  hRow = 0; for (int b = 0; b < hb; b++) { hP[b] = hdr[3 * b]; hCol[b] = hdr[3 * b + 1]; hO[b] = hRow; hRow += hP[b]; }
  size_t k = (size_t)m * (size_t)hb, r = (size_t)m * (size_t)hRow * HM;
  HR *all[4] = { &hT, &hX, &hU, &hG };
  for (int i = 0; i < 4; i++) { all[i]->a = NEWD(k); all[i]->c = NEWD(k * HM); all[i]->k = NEWI(k); all[i]->s = NEWV(r); }
  hUat = NEWI(m); hXat = NEWI(m); hGat = NEWI(m);
  for (int b = 0; b < hb; b++) {
    int nd = hdr[3 * b + 2]; hCh[b] = cost[b * 129];
    for (int j = 0; j < nd; j++) {
      double w = cost[b * 129 + 1 + j]; u64 bit = 1ULL << (j & 63); int h = j >> 6, g = 0;
      hW[b * 128 + j] = w; hTot[b] += w; hAll[b][h] |= bit;
      while (g < hNg[b] && hGw[b * HG + g] != w) g++;
      if (g < HG) { if (g == hNg[b]) { hNg[b]++; hGw[b * HG + g] = w; } hGm[b * HG + g][h] |= bit; }
    }
    for (int t = 0; t < n; t++) {
      int f = *tip++; size_t at = (size_t)t * (size_t)hb + (size_t)b;
      hT.a[at] = f & 1 ? 0 : 1e300; hT.k[at] = f & 2 ? 1 : 0;
      V *o = hT.s + (size_t)t * (size_t)hRow * HM + hO[b] * HM;
      for (int j = 0; j < nd; j++) { int x = *tip++; for (int p = 0; p < hP[b]; p++) if (!x || x >> p & 1) o[p][j >> 6] |= 1ULL << (j & 63); }
    }
  }
  setWeights(0);
}
EXPORT(blockOverflow) double blockOverflow(void) { return hOver; }
