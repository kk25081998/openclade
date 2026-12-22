/* Hierarchical characters (Hopkins & St John 2021). Part of kernel.c, which includes this file.
 *
 * One block per controlling character. For each node: hAbs = least cost below it with the structure
 * absent; and with the structure present a short list of possibilities: cost hC if every dependent
 * character has a state in its set hS, plus its weight for each that does not. More than one is needed
 * where going through a stretch without the structure is cheaper for some states and not for others.
 * The same method as blockCost() in engine.js, which is checked against brute force. A block needs
 * only one pass towards the root, so a rearranged tree is scored by redoing the nodes on the paths
 * from the changed places to the root. */
#define HM 8  /* possibilities kept per node and block */
#define HG 6  /* groups of dependent characters with equal weight */
static int hb, hRow, *hO, *hP, *hCol, *hNg;     /* blocks; rows, planes, column of the controlling character, weight groups */
static double *hCh, *hTot, *hW, *hMul, *hGw;    /* cost of a gain or loss, sum of weights, weights, multiplier, weights of groups */
static V *hAll, *hGm;                           /* dependent characters of a block, and of a weight group */
static double *hAbs, *hC, *hAn, *hCn;             /* per node and block, of T and of a rearranged tree (n) */
static int *hN, *hNn; static V *hS, *hSn;
static unsigned char *hD;                       /* per node and block: the new rows differ from the old */
static double hOver;                            /* possibilities dropped for lack of room: the score may then be too high */

typedef struct { const double *a, *c; const int *k; const V *s; } HB;
static inline HB hOld(int v) { size_t i = (size_t)v * (size_t)hb; HB r = { hAbs + i, hC + i * HM, hN + i, hS + (size_t)v * (size_t)hRow * HM }; return r; }
static inline HB hNew(int v) { size_t i = (size_t)v * (size_t)hb; HB r = { hAn + i, hCn + i * HM, hNn + i, hSn + (size_t)v * (size_t)hRow * HM }; return r; }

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
/* block b of node v from its two branches; written to the "new" rows */
static void hNode(int v, int b, HB x, HB y) {
  size_t at = (size_t)v * (size_t)hb; double *oa = hAn + at, *oc = hCn + at * HM; int *ok = hNn + at; V *os = hSn + (size_t)v * (size_t)hRow * HM;
  {
    int np = hP[b], off = hO[b] * HM, kx = x.k[b], ky = y.k[b], k = 0; double ch = hCh[b];
    const double *cx = x.c + b * HM, *cy = y.c + b * HM; const V *sx = x.s + off, *sy = y.s + off, all = hAll[b];
    double gx = x.a[b] + ch, gy = y.a[b] + ch, px = (kx ? cx[0] : 1e300) + ch, py = (ky ? cy[0] : 1e300) + ch, *c = oc + b * HM; V *so = os + off, tmp[33];
    double a = (x.a[b] < px ? x.a[b] : px) + (y.a[b] < py ? y.a[b] : py), top = a + ch;
    /* index kx (or ky): the branch leads to a node without the structure, at cost gx (gy), with no constraint on the states */
    for (int i = 0; i <= kx; i++) {
      double c1x = i < kx ? cx[i] : gx;
      if (i < kx ? c1x >= gx : (kx && cx[0] + hTot[b] <= gx)) continue; /* covered */
      if (c1x >= top) continue;
      const V *s1 = i < kx ? sx + i * np : 0;
      for (int j = 0; j <= ky; j++) {
        double c2x = j < ky ? cy[j] : gy;
        if (j < ky ? c2x >= gy : (ky && cy[0] + hTot[b] <= gy)) continue;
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
    if (k && c[0] + ch < a) a = c[0] + ch;
    oa[b] = a; ok[b] = k;
  }
}
static inline int hDiffer(int v, int b) { /* the new rows of block b at node v differ from the old */
  HB x = hOld(v), y = hNew(v); int k = x.k[b];
  if (x.a[b] != y.a[b] || k != y.k[b]) return 1;
  for (int i = 0; i < k; i++) if (x.c[b * HM + i] != y.c[b * HM + i]) return 1;
  return k ? differ(x.s + hO[b] * HM, y.s + hO[b] * HM, k * hP[b]) : 0;
}
static inline double hLow(HB r, int b) { double x = r.a[b]; if (r.k[b] && r.c[b * HM] < x) x = r.c[b * HM]; return x * hMul[b]; }
static double hSum; /* of the base tree */
static double hsBase(const int *t) { /* every node of T; kept as the base for hsDelta */
  int c = order(t, ROOT(t), preA); copyTree(bT, t);
  for (int i = c - 1; i >= 0; i--) {
    int v = preA[i]; if (v < n) continue;
    for (int b = 0; b < hb; b++) hNode(v, b, hOld(L(t, v)), hOld(R(t, v)));
    size_t at = (size_t)v * (size_t)hb, rw = (size_t)v * (size_t)hRow * HM;
    memcpy(hAbs + at, hAn + at, sizeof(double) * (size_t)hb); memcpy(hC + at * HM, hCn + at * HM, sizeof(double) * (size_t)(hb * HM));
    memcpy(hN + at, hNn + at, sizeof(int) * (size_t)hb); memcpy(hS + rw, hSn + rw, sizeof(V) * (size_t)(hRow * HM));
  }
  HB r = hOld(ROOT(t)); hSum = 0; for (int b = 0; b < hb; b++) hSum += hLow(r, b);
  return hSum;
}
static double hsDelta(const int *t, int s, int p, int g, int q) { /* arguments as for naDelta */
  int root = ROOT(t), k = chain(t, s, p, g, q);
  for (int i = 0; i < k; i++) {
    int v = chn[i], l = L(t, v), r = R(t, v), all = sd[v], some = 0;
    unsigned char *dv = hD + (size_t)v * (size_t)hb; const unsigned char *dl = hD + (size_t)l * (size_t)hb, *dr = hD + (size_t)r * (size_t)hb;
    if (!(all | c1[l] | c1[r])) continue;
    HB lo = hOld(l), ln = hNew(l), ro = hOld(r), rn = hNew(r);
    for (int b = 0; b < hb; b++) {
      int x = c1[l] && dl[b], y = c1[r] && dr[b];
      if (all | x | y) { hNode(v, b, x ? ln : lo, y ? rn : ro); x = hDiffer(v, b); dv[b] = (unsigned char)x; some |= x; } else dv[b] = 0;
    }
    c1[v] = (unsigned char)some;
  }
  double tot = hSum;
  if (c1[root]) { HB o = hOld(root), w = hNew(root); const unsigned char *d = hD + (size_t)root * (size_t)hb; for (int b = 0; b < hb; b++) if (d[b]) tot += hLow(w, b) - hLow(o, b); }
  for (int i = 0; i < k; i++) c1[chn[i]] = sd[chn[i]] = 0;
  return tot;
}
static void setWeights(const double *mult);
/* After init. hdr: per block its planes, the column of the controlling character, the number of dependent
 * characters. cost: per block the cost of a gain or loss, then 128 weights. tip: per block and taxon 1
 * (absent), 2 (present) or 3 (either), then the states of each dependent character (0 = no information). */
EXPORT(setBlocks) void setBlocks(const int *hdr, const double *cost, const int *tip) {
  hRow = 0; for (int b = 0; b < hb; b++) { hP[b] = hdr[3 * b]; hCol[b] = hdr[3 * b + 1]; hO[b] = hRow; hRow += hP[b]; }
  size_t k = (size_t)m * (size_t)hb, r = (size_t)m * (size_t)hRow * HM;
  hAbs = NEWD(k); hAn = NEWD(k); hC = NEWD(k * HM); hCn = NEWD(k * HM); hN = NEWI(k); hNn = NEWI(k); hS = NEWV(r); hSn = NEWV(r); hD = (unsigned char *)NEWI(k / 4 + 1);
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
      hAbs[at] = f & 1 ? 0 : 1e300; hN[at] = f & 2 ? 1 : 0;
      V *o = hS + (size_t)t * (size_t)hRow * HM + hO[b] * HM;
      for (int j = 0; j < nd; j++) { int x = *tip++; for (int p = 0; p < hP[b]; p++) if (!x || x >> p & 1) o[p][j >> 6] |= 1ULL << (j & 63); }
    }
  }
  setWeights(0);
}
EXPORT(blockOverflow) double blockOverflow(void) { return hOver; }
