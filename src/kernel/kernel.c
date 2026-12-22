/* OpenClade search kernel.
 *
 * Bit-parallel parsimony: every column of the matrix is one bit, every state is
 * one bit plane, and 128 columns are processed per instruction. Fitch (1971)
 * parsimony and all passes of the algorithm of Brazeau, Guillerme & Smith (2019)
 * are set operations, so both can be written this way. Scores are identical to
 * those of src/engine.js, which is kept as an independent check (test/kernel.js).
 *
 * Compiled to WebAssembly twice from this one source, with and without SIMD; both
 * give the same results. Only integers and exactly represented doubles are used,
 * so a result does not depend on the machine.
 *
 * License: GPL-3.0-or-later (the inapplicable algorithm follows MorphyLib, GPL-3). */
#ifdef NATIVE
#include <stdlib.h>
#include <string.h>
static int tick(int phase, double best) { (void)phase; (void)best; return 0; }
#define EXPORT(name)
#else
typedef __SIZE_TYPE__ size_t;
extern unsigned char __heap_base;
__attribute__((import_module("env"), import_name("tick"))) int tick(int phase, double best);
#define EXPORT(name) __attribute__((export_name(#name)))
void *memcpy(void *d, const void *s, size_t k) { return __builtin_memcpy(d, s, k); }
void *memset(void *d, int c, size_t k) { return __builtin_memset(d, c, k); }
static size_t heap = 0;
static void *malloc(size_t k) {
  if (!heap) heap = ((size_t)&__heap_base + 15) & ~(size_t)15;
  void *p = (void *)heap;
  heap += (k + 15) & ~(size_t)15;
  size_t have = __builtin_wasm_memory_size(0) * 65536UL;
  if (heap > have && __builtin_wasm_memory_grow(0, (heap - have + 65535) / 65536 + 64) == (size_t)-1) __builtin_trap();
  return p;
}
static void free(void *p) { (void)p; } /* everything is released by kreset() */
#endif

typedef unsigned long long u64;
typedef unsigned int u32;
typedef u64 V __attribute__((vector_size(16)));
static const V ZERO = {0, 0};
#define NWP 5 /* integer weights below 32 are summed with bit planes */

static inline int pc(V x) { return __builtin_popcountll(x[0]) + __builtin_popcountll(x[1]); }
static inline int any(V x) { return (x[0] | x[1]) != 0; }

/* ---- data ---- */
static int n, m, nc, treeInts;
/* rows used by Fitch parsimony and by the screen: standard blocks first, then the
 * inapplicable-type columns with gaps read as missing data */
static int nb, nbStd, rowLen, *bp, *bo;
static V *valid, *multiS, *tipS;
/* inapplicable-type rows: plane 0 = the inapplicable token, then the states */
static int kb, kRow, *kp, *ko;
static V *kvalid, *krf, *tipK;
/* columns -> bits, and weights */
static int *cNA, *cGrp, *cB, *cQ, *kB, *kQ;
static double *baseW;              /* per column */
static double *sw, *kwt;           /* per bit: weight now in force */
static int *sg, *kg;               /* per bit: character (group) */
static int planes, nwp; static V *wp, *kwp;   /* weights as bit planes when they are small integers */
/* implied weights */
static int iw, ng, *gMin, *gStd, *gLen; static double *F, *gW, tieTol;
static int fsz;

/* ---- trees: L, R, P and the root in one block of ints; rooted on tip 0 ---- */
typedef int *Tree;
#define L(t, v) (t)[v]
#define R(t, v) (t)[m + (v)]
#define P(t, v) (t)[2 * m + (v)]
#define ROOT(t) (t)[3 * m]
static inline void copyTree(Tree a, const int *b) { memcpy(a, b, sizeof(int) * (size_t)treeInts); }

/* ---- work space ---- */
static V *D, *U, *X, *ND, *XS;
static V *bD1, *bU1, *bD2, *bAC, *bSt, *nD1, *nU1, *nD2, *nAC, *nSt, *FN, *FK;
static V *dMask, *qp; /* step mask of each node; rounded costs of the columns for one clip */
static int *stk, *preA, *preB, *preC, *eM, *eS, *perm;
static int *gCnt, *gBase, *gTmp, *gTouch, *gBaseNA, *gDelta, *gMark;
static double *jw, *gE0;
static Tree T, bT, wT, cT, bestT, saveT;
static int nTouch;
static int abortFlag; static u32 tickN;
static int stale = 1, naStale = 1; /* rows of D, and the base of naDelta, no longer belong to T */
static double *multNow;
static double nCand, nEval;

/* ---- random numbers ---- */
static u64 rs;
static u64 mix64(u64 x) { x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ULL; x ^= x >> 27; x *= 0x94d049bb133111ebULL; return x ^ (x >> 31); }
static inline u64 rnd(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; }
static inline int ri(int k) { return (int)(((rnd() >> 32) * (u64)k) >> 32); }
static inline double rf01(void) { return (double)(rnd() >> 11) / 9007199254740992.0; }
EXPORT(seed) void seedRng(int s, int a, int b) { rs = mix64(mix64(mix64((u64)(u32)s + 0x9E3779B97F4A7C15ULL) + (u32)a + 0x632BE59BD9B4E019ULL) + (u32)b + 0x2545F4914F6CDD1DULL); if (!rs) rs = 88172645463325252ULL; }
static void shuffle(int *a, int k) { for (int i = k - 1; i > 0; i--) { int j = ri(i + 1), x = a[i]; a[i] = a[j]; a[j] = x; } }

static inline int stopNow(int phase, double best) { if ((++tickN & 63) == 0 && !abortFlag) abortFlag = tick(phase, best); return abortFlag; }

/* preorder list of the nodes below and including `top` */
static int order(const int *t, int top, int *pre) {
  int k = 0, c = 0; stk[k++] = top;
  while (k) { int v = stk[--k]; pre[c++] = v; if (v >= n) { stk[k++] = L(t, v); stk[k++] = R(t, v); } }
  return c;
}

/* ---- costs of step masks ---- */
static inline double maskCost(V s, const double *w) {
  double c = 0;
  for (int h = 0; h < 2; h++) { u64 x = s[h]; while (x) { c += w[h * 64 + __builtin_ctzll(x)]; x &= x - 1; } }
  return c;
}
static inline int planeCost(V s, const V *w) { int r = pc(s & w[0]); for (int q = 1; q < nwp; q++) r += pc(s & w[q]) << q; return r; }
static inline double Fv(int e) { return e > 0 ? F[e] : 0; }
static inline void countBits(int *cnt, V s, const int *grp, int by) {
  for (int h = 0; h < 2; h++) { u64 x = s[h]; while (x) { cnt[grp[h * 64 + __builtin_ctzll(x)]] += by; x &= x - 1; } }
}

/* Fitch step: o = combination of a and b; returns the mask of columns that take a step, per block */
static inline V fitB(V *o, const V *a, const V *b, int q) {
  int f = bo[q], np = bp[q]; V an = ZERO;
  for (int p = 0; p < np; p++) an |= a[f + p] & b[f + p];
  V no = ~an;
  for (int p = 0; p < np; p++) o[f + p] = (a[f + p] & b[f + p]) | (no & (a[f + p] | b[f + p]));
  return no & valid[q];
}
static inline void fitQ(V *o, const V *a, const V *b) { for (int q = 0; q < nb; q++) (void)fitB(o, a, b, q); }

/* ---- the Brazeau-Guillerme-Smith passes, one node at a time ---- */
static inline void pass1(V *o, const V *a, const V *b, int isRoot) {
  for (int q = 0; q < kb; q++) {
    int f = ko[q], np = kp[q]; V aa = ZERO, ab = ZERO, xa = ZERO;
    for (int p = 1; p < np; p++) { aa |= a[f + p]; ab |= b[f + p]; xa |= a[f + p] & b[f + p]; }
    V x0 = a[f] & b[f], both = aa & ab, xany = xa | x0, un = ~xany | (x0 & ~xa & both), ap = ZERO;
    for (int p = 1; p < np; p++) { V r = (un & (a[f + p] | b[f + p])) | (~un & a[f + p] & b[f + p]); o[f + p] = r; ap |= r; }
    V r0 = (un & (a[f] | b[f]) & ~(~xany & both)) | (~un & x0);
    o[f] = isRoot ? ~ap : r0;
  }
}
static inline void passUp(V *o, const V *d, const V *l, const V *r, const V *an) {
  for (int q = 0; q < kb; q++) {
    int f = ko[q], np = kp[q]; V ap = ZERO, aa = ZERO, ua = ZERO;
    for (int p = 1; p < np; p++) { ap |= d[f + p]; aa |= an[f + p]; ua |= l[f + p] | r[f + p]; }
    V anNA = an[f] & ~aa, toNA = d[f] & anNA, fk = d[f] & ~ap & ~anNA;
    for (int p = 1; p < np; p++) o[f + p] = (d[f + p] & ~toNA) | (fk & (l[f + p] | r[f + p]));
    o[f] = toNA | (fk & ~ua);
  }
}
static inline void passTip(V *o, V *ac, const V *tp, const V *an) {
  for (int q = 0; q < kb; q++) {
    int f = ko[q], np = kp[q]; V ia = ZERO, ta = ZERO, aa = ZERO;
    for (int p = 1; p < np; p++) { ia |= tp[f + p] & an[f + p]; ta |= tp[f + p]; aa |= an[f + p]; o[f + p] = tp[f + p]; }
    V iany = ia | (tp[f] & an[f]), clr = iany & aa;
    ac[q] = (iany & ia) | (~iany & ta);
    o[f] = tp[f] & ~clr;
  }
}
static inline void pass2(V *o, V *ac, V *st, const V *u, const V *a, const V *b, const V *la, const V *ra) {
  for (int q = 0; q < kb; q++) {
    int f = ko[q], np = kp[q]; V ua = ZERO, aa = ZERO, ab = ZERO, ta = ZERO;
    for (int p = 1; p < np; p++) { ua |= u[f + p]; aa |= a[f + p]; ab |= b[f + p]; ta |= a[f + p] & b[f + p]; }
    V tany = ta | (a[f] & b[f]);
    for (int p = 1; p < np; p++) o[f + p] = ua & ((tany & a[f + p] & b[f + p]) | (~tany & (a[f + p] | b[f + p])));
    o[f] = (ua & tany & ~ta) | (~ua & u[f]);
    V reg = la[q] & ra[q] & ~krf[q];
    st[q] = ((reg & (~ua | ~tany)) | (ua & ~tany & aa & ab)) & kvalid[q];
    ac[q] = la[q] | ra[q];
  }
}
static inline int differ(const V *a, const V *b, int k) { V x = ZERO; for (int i = 0; i < k; i++) x |= a[i] ^ b[i]; return any(x); }

#define ROW(A, v) ((A) + (size_t)(v) * rowLen)
#define KROW(A, v) ((A) + (size_t)(v) * kRow)
#define BROW(A, v) ((A) + (size_t)(v) * kb)

/* cost of the inapplicable-type columns; keeps every pass of the tree as the base for naDelta */
static double bTot;
static double naBase(const int *t) {
  int c = order(t, ROOT(t), preA), root = ROOT(t);
  copyTree(bT, t);
  for (int i = c - 1; i >= 0; i--) { int v = preA[i]; if (v >= n) pass1(KROW(bD1, v), KROW(bD1, L(t, v)), KROW(bD1, R(t, v)), v == root); }
  memcpy(KROW(bU1, root), KROW(bD1, root), sizeof(V) * (size_t)kRow);
  for (int i = 1; i < c; i++) {
    int v = preA[i];
    if (v >= n) passUp(KROW(bU1, v), KROW(bD1, v), KROW(bD1, L(t, v)), KROW(bD1, R(t, v)), KROW(bU1, P(t, v)));
    else passTip(KROW(bD2, v), BROW(bAC, v), KROW(bD1, v), KROW(bU1, P(t, v)));
  }
  bTot = 0;
  if (iw) memset(gBaseNA, 0, sizeof(int) * (size_t)ng);
  long tot = 0;
  for (int i = c - 1; i >= 0; i--) {
    int v = preA[i]; if (v < n) continue;
    V *st = BROW(bSt, v);
    pass2(KROW(bD2, v), BROW(bAC, v), st, KROW(bU1, v), KROW(bD2, L(t, v)), KROW(bD2, R(t, v)), BROW(bAC, L(t, v)), BROW(bAC, R(t, v)));
    for (int q = 0; q < kb; q++) {
      if (iw) countBits(gBaseNA, st[q], kg + q * 128, 1);
      else if (planes) tot += planeCost(st[q], kwp + q * NWP);
      else bTot += maskCost(st[q], kwt + q * 128);
    }
  }
  if (iw) { for (int g = 0; g < ng; g++) if (!gStd[g]) bTot += gW[g] * Fv(gBaseNA[g] - gMin[g]); }
  else if (planes) bTot = (double)tot;
  return bTot;
}
/* The same for a rearranged tree: subtree s of bT cut below g, rerooted on the edge above q and joined again
 * through node p (p is the root when s was all of the tree but tip 0; then g < 0). Visits only the nodes
 * on the paths from the changed places to the root, and below them only as far as something changes.
 * p1, pu, p2, pa point at each node's rows, which are those of bT except during a call. */
static unsigned char *sd, *c1, *cu, *c2, *onC, *onP; static const V **p1, **pu, **p2, **pa;
static int *chn, *ordV;
static void naRows(void) { for (int v = 0; v < m; v++) { p1[v] = KROW(bD1, v); pu[v] = KROW(bU1, v); p2[v] = KROW(bD2, v); pa[v] = BROW(bAC, v); } }
static inline void upNode(const int *t, int v, int pch) {
  int p = P(t, v);
  if (v >= n) {
    int l = L(t, v), r = R(t, v);
    if (sd[v] | pch | c1[v] | c1[l] | c1[r] | cu[p]) { V *o = KROW(nU1, v); passUp(o, p1[v], p1[l], p1[r], pu[p]); if (differ(o, pu[v], kRow)) { cu[v] = 1; pu[v] = o; } }
  } else if (pch | cu[p]) {
    V *o = KROW(nD2, v), *ac = BROW(nAC, v); passTip(o, ac, p1[v], pu[p]);
    if (differ(o, p2[v], kRow) | differ(ac, pa[v], kb)) { c2[v] = 1; p2[v] = o; pa[v] = ac; }
  }
}
static int chain(const int *t, int s, int p, int g, int q) {
  int root = ROOT(t), k = 0;
  /* chn: every node with a changed place below it (or at it), children before parents */
  if (q != s) { /* the nodes between q and s, turned round by the rerooting */
    int i = 0; for (int v = P(bT, q); v != s; v = P(bT, v)) { chn[k++] = v; sd[v] = 1; }
    for (int j = k - 1; i < j; i++, j--) { int x = chn[i]; chn[i] = chn[j]; chn[j] = x; }
    chn[k++] = s; sd[s] = 1;
  }
  if (g < 0) chn[k++] = root;
  else {
    sd[p] = 1; sd[g] = 1; sd[P(t, p)] = 1;
    for (int v = g; v >= 0; v = P(t, v)) onC[v] = 2;
    int v = p; for (; onC[v] != 2; v = P(t, v)) chn[k++] = v;
    for (int w = g; w != v; w = P(t, w)) { chn[k++] = w; onC[w] = 0; }
    for (; v >= 0; v = P(t, v)) { chn[k++] = v; onC[v] = 0; }
  }
  return k;
}
static double naDelta(const int *t, int s, int p, int g, int q) {
  int root = ROOT(t), k = chain(t, s, p, g, q), z = 0;
  for (int i = 0; i < k; i++) onC[chn[i]] = 1;
  for (int i = 0; i < k; i++) {
    int v = chn[i], l = L(t, v), r = R(t, v);
    if (sd[v] | c1[l] | c1[r]) { V *o = KROW(nD1, v); pass1(o, p1[l], p1[r], v == root); if (differ(o, p1[v], kRow)) { c1[v] = 1; p1[v] = o; } }
  }
  for (int i = k - 1; i >= 0; i--) {
    int v = chn[i]; ordV[z++] = v;
    if (v == root) { if (c1[root]) { cu[root] = 1; pu[root] = p1[root]; } } else upNode(t, v, P(t, v) != P(bT, v));
    for (int h = 0; h < 2; h++) { /* branches off the path */
      int c = h ? R(t, v) : L(t, v), pch = P(bT, c) != v, d = 0;
      if (onC[c] || !(pch | cu[v])) continue;
      stk[d++] = c;
      while (d) {
        int x = stk[--d]; ordV[z++] = x; upNode(t, x, pch); pch = 0;
        if (x >= n && cu[x]) { stk[d++] = L(t, x); stk[d++] = R(t, x); }
      }
    }
  }
  double tot = bTot; long dl = 0; nTouch = 0;
  for (int i = z - 1; i >= 0; i--) {
    int v = ordV[i]; if (v < n) continue;
    int l = L(t, v), r = R(t, v);
    if (!(sd[v] | cu[v] | c2[l] | c2[r])) continue;
    V *o = KROW(nD2, v), *ac = BROW(nAC, v), *st = BROW(nSt, v); const V *os = BROW(bSt, v);
    pass2(o, ac, st, pu[v], p2[l], p2[r], pa[l], pa[r]);
    for (int b = 0; b < kb; b++) {
      V add = st[b] & ~os[b], sub = os[b] & ~st[b];
      if (iw) {
        for (int h = 0; h < 2; h++) {
          u64 x = add[h]; while (x) { int w = kg[b * 128 + h * 64 + __builtin_ctzll(x)]; if (!gMark[w]) { gMark[w] = 1; gTouch[nTouch++] = w; } gDelta[w]++; x &= x - 1; }
          x = sub[h]; while (x) { int w = kg[b * 128 + h * 64 + __builtin_ctzll(x)]; if (!gMark[w]) { gMark[w] = 1; gTouch[nTouch++] = w; } gDelta[w]--; x &= x - 1; }
        }
      } else if (planes) dl += planeCost(add, kwp + b * NWP) - planeCost(sub, kwp + b * NWP);
      else tot += maskCost(add, kwt + b * 128) - maskCost(sub, kwt + b * 128);
    }
    if (differ(o, p2[v], kRow) | differ(ac, pa[v], kb)) { c2[v] = 1; p2[v] = o; pa[v] = ac; }
  }
  if (iw) for (int i = 0; i < nTouch; i++) { int w = gTouch[i]; gMark[w] = 0; if (gDelta[w]) { int e = gBaseNA[w] - gMin[w]; tot += gW[w] * (Fv(e + gDelta[w]) - Fv(e)); gDelta[w] = 0; } }
  else if (planes) tot += (double)dl;
  for (int i = 0; i < z; i++) { int v = ordV[i]; sd[v] = c1[v] = cu[v] = c2[v] = onC[v] = 0; p1[v] = KROW(bD1, v); pu[v] = KROW(bU1, v); p2[v] = KROW(bD2, v); pa[v] = BROW(bAC, v); }
  return tot;
}

#define NEWV(k) ((V *)memset(malloc(sizeof(V) * (size_t)(k) + 16), 0, sizeof(V) * (size_t)(k)))
#define NEWI(k) ((int *)memset(malloc(sizeof(int) * (size_t)(k) + 16), 0, sizeof(int) * (size_t)(k)))
#define NEWD(k) ((double *)memset(malloc(sizeof(double) * (size_t)(k) + 16), 0, sizeof(double) * (size_t)(k)))
#include "hier.h"
#define EX (kb || hb) /* part of the score cannot be read off the screen */
static double exBase(const int *t) { return hb ? hsBase(t) : naBase(t); }

/* ---- full score of a tree; *screen gets the lower bound ---- */
static double fitchCost(const int *t, double *screen) {
  int c = order(t, ROOT(t), preA); long a = 0, b = 0; double da = 0, db = 0;
  if (iw) memset(gCnt, 0, sizeof(int) * (size_t)ng);
  for (int i = c - 1; i >= 0; i--) {
    int v = preA[i]; if (v < n) continue;
    for (int q = 0; q < nb; q++) {
      int l = L(t, v), r = R(t, v);
      V s = fitB(ROW(ND, v), l < n ? ROW(D, l) : ROW(ND, l), r < n ? ROW(D, r) : ROW(ND, r), q);
      if (iw) countBits(gCnt, s, sg + q * 128, 1);
      else if (planes) { int k = planeCost(s, wp + q * NWP); if (q < nbStd) a += k; else b += k; }
      else { double k = maskCost(s, sw + q * 128); if (q < nbStd) da += k; else db += k; }
    }
  }
  if (iw) for (int g = 0; g < ng; g++) { double k = gW[g] * Fv(gCnt[g] - gMin[g]); if (gStd[g]) da += k; else db += k; }
  else if (planes) { da = (double)a; db = (double)b; }
  if (screen) *screen = da + db;
  return da;
}
static double scoreTree(const int *t) { double s = fitchCost(t, 0); if (EX) { s += exBase(t); naStale = 1; } return s; }

/* ---- topological constraints ---- */
static int nPos, nNeg; static unsigned char *cMask; static int *cntA, *sizA; static unsigned char *present;
static int isClade(const int *t, int k, int partial) {
  const unsigned char *mk = cMask + (size_t)k * n; int need = 0, in = 0;
  for (int i = 0; i < n; i++) { if (partial && !present[i]) { cntA[i] = sizA[i] = 0; continue; } in++; sizA[i] = 1; cntA[i] = mk[i]; need += mk[i]; }
  if (need <= 1 || need >= in - 1) return 1;
  int c = order(t, ROOT(t), preC);
  for (int i = c - 1; i >= 0; i--) { int v = preC[i]; if (v < n) continue; int l = L(t, v), r = R(t, v); cntA[v] = cntA[l] + cntA[r]; sizA[v] = sizA[l] + sizA[r]; if (cntA[v] == need) return sizA[v] == need; }
  return 0;
}
static int allowed(const int *t, int partial) {
  for (int k = 0; k < nPos; k++) if (!isClade(t, k, partial)) return 0;
  if (!partial) for (int k = nPos; k < nPos + nNeg; k++) if (isClade(t, k, 0)) return 0;
  return 1;
}

/* ---- rearrangement ---- */
static void reroot(Tree t, int s, int e) { /* put the root of subtree s on the edge above e */
  if (e == s || P(t, e) == s) return;
  int f = P(t, e), prev = s, cur = f, from = e;
  for (;;) {
    int par = P(t, cur), o = par == s ? (L(t, s) == cur ? R(t, s) : L(t, s)) : par;
    if (L(t, cur) == from) L(t, cur) = o; else R(t, cur) = o;
    P(t, cur) = prev;
    if (par == s) { P(t, o) = cur; break; }
    prev = cur; from = cur; cur = par;
  }
  L(t, s) = e; R(t, s) = f; P(t, e) = s;
}
static inline void regraft(Tree t, int p, int s, int e) {
  int g = P(t, e); if (L(t, g) == e) L(t, g) = p; else R(t, g) = p;
  P(t, p) = g; L(t, p) = s; R(t, p) = e; P(t, s) = p; P(t, e) = p;
}
/* Regions. With regOn, rearrangements are confined to a connected set of branches: only its nodes are
 * clipped, rerooted on or joined to (reg = 1); reg = 2 marks their other ancestors. Everything
 * hanging off the region moves as a unit, and scores are those of the whole tree. */
static unsigned char *reg; static int regOn, regN, *regV;
#define IN(v) (!regOn || reg[v])
#define HIT(v) (!regOn || reg[v] == 1)
static void regAnc(const int *t) { /* the ancestors have to be marked again after every change of the tree */
  for (int v = 0; v < m; v++) if (reg[v] == 2) reg[v] = 0;
  for (int i = 0; i < regN; i++) for (int v = P(t, regV[i]); v >= 0 && !reg[v]; v = P(t, v)) reg[v] = 2;
}
static void regGrow(const int *t, int size) { /* grows from a random branch, one random neighbour at a time */
  int root = ROOT(t), f = 0, v; memset(reg, 0, (size_t)m); regN = 0;
  do v = ri(m); while (v == root || v == 0);
  stk[f++] = v; reg[v] = 1;
  while (f && regN < size) {
    int i = ri(f), x = stk[i]; stk[i] = stk[--f]; regV[regN++] = x;
    int nb3[3] = { P(t, x), x >= n ? L(t, x) : -1, x >= n ? R(t, x) : -1 };
    if (nb3[0] == root) nb3[0] = -1;
    for (int h = 0; h < 3; h++) if (nb3[h] > 0 && !reg[nb3[h]]) { reg[nb3[h]] = 1; stk[f++] = nb3[h]; }
  }
  while (f) reg[stk[--f]] = 0; /* seen but not taken in */
  regOn = 1; regAnc(t);
}
typedef struct { double lb; int q, e; } Cand;
static Cand *cand, *candTmp; static int candCap;
static void sortCand(int k) {
  Cand *a = cand, *b = candTmp;
  for (int w = 1; w < k; w *= 2) {
    for (int i = 0; i < k; i += 2 * w) {
      int l = i, mid = i + w < k ? i + w : k, r = mid, h = i + 2 * w < k ? i + 2 * w : k, z = i;
      while (l < mid || r < h) b[z++] = (r >= h || (l < mid && a[l].lb <= a[r].lb)) ? a[l++] : a[r++];
    }
    Cand *x = a; a = b; b = x;
  }
  if (a != cand) memcpy(cand, a, sizeof(Cand) * (size_t)k);
}
static void growCand(void) {
  int c2x = candCap ? candCap * 2 : 8192; Cand *a = (Cand *)malloc(sizeof(Cand) * (size_t)c2x), *b = (Cand *)malloc(sizeof(Cand) * (size_t)c2x);
  if (candCap) memcpy(a, cand, sizeof(Cand) * (size_t)candCap);
  cand = a; candTmp = b; candCap = c2x;
}

/* The current tree is T. Its down rows (D), step masks and cost totals are rebuilt when it changes. */
static double totStd, totScr, curScreen;
static void changed(void) { stale = 1; naStale = 1; }
static void downAll(void) {
  int c = order(T, ROOT(T), preA); long a = 0, b = 0; double da = 0, db = 0;
  if (iw) memset(gBase, 0, sizeof(int) * (size_t)ng);
  for (int i = c - 1; i >= 0; i--) {
    int v = preA[i]; if (v < n) continue;
    for (int q = 0; q < nb; q++) {
      V s = fitB(ROW(D, v), ROW(D, L(T, v)), ROW(D, R(T, v)), q); dMask[(size_t)v * nb + q] = s;
      if (iw) countBits(gBase, s, sg + q * 128, 1);
      else if (planes) { int k = planeCost(s, wp + q * NWP); if (q < nbStd) a += k; else b += k; }
      else { double k = maskCost(s, sw + q * 128); if (q < nbStd) da += k; else db += k; }
    }
  }
  if (iw) for (int g = 0; g < ng; g++) { double k = gW[g] * Fv(gBase[g] - gMin[g]); if (gStd[g]) da += k; else db += k; }
  else if (planes) { da = (double)a; db = (double)b; }
  totStd = da; totScr = db; curScreen = da + db; stale = 0;
}

static int fastMode;         /* score by the screen only (ratchet perturbation) */
static double keepSlack = -1; /* the same for KEEP: equally good trees whose screen differs by more than this are not looked for */
static double slack;         /* < 0: exact. Otherwise candidates whose screen is more than this above the current tree's are not scored */
#define KEEP 1
#define DRIFT 2
#define SCAN 3
static void emitEqual(const int *t);
static double unitCost, wSlack = -1; /* wSlack: the slack to use inside a replicate */

/* All rearrangements of one clipped subtree s of tree t (SPR, or TBR with every rerooting of s).
 * mode 0: finds the best tree with a score below cur; copies it to bestT and returns its score.
 * KEEP: also reports every tree scoring cur (within tieTol). DRIFT: takes the first acceptable tree.
 * SCAN: like 0 with cur = best so far. Returns cur if nothing was taken. */
static double clip(int s, double cur, int tbr, int mode, int *moved) {
  const int *t = T;
  int root = ROOT(t), p = P(t, s), whole = p == root;
  *moved = 0;
  if (s == 0 || (whole && (s < n || !tbr))) return cur;
  if (stale) downAll();
  double tol = mode == KEEP ? tieTol : 0;
  /* KEEP and DRIFT: candidates up to and including lim; otherwise strictly below */
  double lim = mode == KEEP ? cur + tol : mode == DRIFT ? cur + 3 * unitCost : cur;
  int incl = mode == KEEP || mode == DRIFT;
  int sib = -1, ne = 0, nq = 0, nk = 0;
  long iStd = 0, iScr = 0; double std = 0, scr = 0;
  copyTree(cT, t);
  if (iw) memcpy(gCnt, gBase, sizeof(int) * (size_t)ng);
  /* Cost of the two parts: only the nodes on the path from the clip to the root change.
   * Their rows go to ND; every other row of D still holds. */
  if (!whole) {
    int g = P(t, p); sib = L(t, p) == s ? R(t, p) : L(t, p);
    if (L(cT, g) == p) L(cT, g) = sib; else R(cT, g) = sib;
    P(cT, sib) = g;
    int prev = sib; const V *prow = ROW(D, sib);
    for (int v = g; v >= 0; v = P(cT, v)) {
      int o = L(cT, v) == prev ? R(cT, v) : L(cT, v);
      V *out = ROW(ND, v);
      for (int q = 0; q < nb; q++) {
        V nw = fitB(out, prow, ROW(D, o), q), od = dMask[(size_t)v * nb + q];
        if (iw) { countBits(gCnt, nw & ~od, sg + q * 128, 1); countBits(gCnt, od & ~nw, sg + q * 128, -1); }
        else if (planes) { long x = planeCost(nw, wp + q * NWP) - planeCost(od, wp + q * NWP); if (q < nbStd) iStd += x; else iScr += x; }
        else { double x = maskCost(nw, sw + q * 128) - maskCost(od, sw + q * 128); if (q < nbStd) std += x; else scr += x; }
      }
      prev = v; prow = out;
    }
  }
  for (int q = 0; q < nb; q++) { /* the steps at p itself go away with the clip */
    V od = dMask[(size_t)p * nb + q];
    if (iw) countBits(gCnt, od, sg + q * 128, -1);
    else if (planes) { long x = planeCost(od, wp + q * NWP); if (q < nbStd) iStd -= x; else iScr -= x; }
    else { double x = maskCost(od, sw + q * 128); if (q < nbStd) std -= x; else scr -= x; }
  }
  if (iw) for (int g = 0; g < ng; g++) { double k = gW[g] * Fv(gCnt[g] - gMin[g]); gE0[g] = k; if (gStd[g]) std += k; else scr += k; }
  else { if (planes) { std = (double)iStd; scr = (double)iScr; } std += totStd; scr += totScr; }
  double base = std + scr;
  if (incl ? base > lim : base >= lim) return cur;
  if (iw) for (int g = 0; g < ng; g++) jw[g] = gW[g] * Fv(gCnt[g] + 1 - gMin[g]) - gE0[g];

  /* edge sets of the main tree */
  if (!whole) {
    /* mark path rows: a node is on the path if it is an ancestor of sib */
    for (int v = P(cT, sib); v >= 0; v = P(cT, v)) onP[v] = 1;
    int z = 0; stk[z++] = root;
    while (z) {
      int v = stk[--z];
      if (v >= n) { int l = L(cT, v), r = R(cT, v); if (IN(l)) stk[z++] = l; if (IN(r)) stk[z++] = r; }
      if (v == root) continue;
      int pp = P(cT, v), sb = L(cT, pp) == v ? R(cT, pp) : L(cT, pp);
      const V *ds = onP[sb] ? ROW(ND, sb) : ROW(D, sb), *dv = onP[v] ? ROW(ND, v) : ROW(D, v);
      if (pp == root) memcpy(ROW(U, v), ds, sizeof(V) * (size_t)rowLen); else fitQ(ROW(U, v), ds, ROW(U, pp));
      if (v == 0 || !HIT(v)) continue;
      fitQ(ROW(X, v), dv, ROW(U, v)); eM[ne++] = v;
    }
    for (int v = P(cT, sib); v >= 0; v = P(cT, v)) onP[v] = 0;
  } else { memcpy(ROW(X, 0), ROW(D, 0), sizeof(V) * (size_t)rowLen); eM[ne++] = 0; }
  /* and of the clipped subtree */
  memcpy(XS, ROW(D, s), sizeof(V) * (size_t)rowLen); eS[nq++] = s;
  if (tbr && s >= n) {
    int z = 0; stk[z++] = s;
    while (z) {
      int v = stk[--z];
      if (v >= n) { int l = L(t, v), r = R(t, v); if (IN(l)) stk[z++] = l; if (IN(r)) stk[z++] = r; }
      if (v == s) continue;
      int pp = P(t, v), sb = L(t, pp) == v ? R(t, pp) : L(t, pp);
      if (pp == s) { memcpy(ROW(U, v), ROW(D, sb), sizeof(V) * (size_t)rowLen); continue; }
      fitQ(ROW(U, v), ROW(D, sb), ROW(U, pp));
      if (HIT(v)) { fitQ(ROW(X, v), ROW(D, v), ROW(U, v)); eS[nq++] = v; }
    }
  }
  double lbMax = lim;
  if (slack >= 0 && EX && !fastMode && mode == 0) { double c = curScreen + slack; if (c < lbMax) lbMax = c; }
  if (slack >= 0 && EX && !fastMode && mode == DRIFT) { double c = curScreen + slack + 3 * unitCost; if (c < lbMax) lbMax = c; }
  if (keepSlack >= 0 && EX && mode == KEEP) { double c = curScreen + keepSlack; if (c < lbMax) lbMax = c; }
  const int cut = slack >= 0 && EX && !fastMode && mode == 0 && lbMax < lim;
  long ilim = 0, ibase = 0; if (planes && !iw) { ibase = (long)base; ilim = (long)lbMax; }
  else { /* costs rounded down to 8-bit integers, as bit planes: a quick lower bound of the screen */
    double top = 0;
    for (int b = 0; b < nb * 128; b++) if (valid[b >> 7][b >> 6 & 1] >> (b & 63) & 1) { double w = iw ? jw[sg[b]] : sw[b]; if (w > top) top = w; }
    double qu = top > 0 ? top / 255.5 : 1; ilim = (long)((lbMax - base) / qu + 1e-6);
    memset(qp, 0, sizeof(V) * (size_t)nb * 8);
    for (int b = 0; b < nb * 128; b++) {
      int q = b >> 7, h = b >> 6 & 1; u64 bit = 1ULL << (b & 63);
      if (!(valid[q][h] & bit) || (iw && (multiS[q][h] & bit))) continue; /* columns of ordered characters share one cost: left out here */
      for (int z = 0, w = (int)((iw ? jw[sg[b]] : sw[b]) / qu); w; z++, w >>= 1) if (w & 1) qp[q * 8 + z][h] |= bit;
    }
  }
  for (int iq = 0; iq < nq; iq++) {
    const V *a = iq ? ROW(X, eS[iq]) : XS;
    for (int i = 0; i < ne; i++) {
      int e = eM[i]; if (iq == 0 && (whole || e == sib)) continue;
      const V *b = ROW(X, e); nCand++;
      double lb;
      if (planes && !iw) {
        long x = ibase;
        for (int q = 0; q < nb; q++) { int f = bo[q], np = bp[q]; V an = ZERO; for (int z = 0; z < np; z++) an |= a[f + z] & b[f + z]; x += planeCost(~an & valid[q], wp + q * NWP); if (x > ilim) break; }
        if (x > ilim || (x == ilim && !incl && !cut)) continue;
        lb = (double)x;
      } else {
        long x = 0;
        for (int q = 0; q < nb; q++) {
          int f = bo[q], np = bp[q]; V an = ZERO; for (int z = 0; z < np; z++) an |= a[f + z] & b[f + z];
          V st = ~an & valid[q]; const V *w = qp + q * 8;
          for (int z = 0; z < 8; z++) x += (long)pc(st & w[z]) << z;
          if (x > ilim) break;
        }
        if (x > ilim) continue;
        lb = base; int nt = 0;
        for (int q = 0; q < nb; q++) {
          int f = bo[q], np = bp[q]; V an = ZERO; for (int z = 0; z < np; z++) an |= a[f + z] & b[f + z];
          V st = ~an & valid[q];
          if (!iw) lb += maskCost(st, sw + q * 128);
          else for (int h = 0; h < 2; h++) {
            u64 y = st[h] & ~multiS[q][h]; while (y) { lb += jw[sg[q * 128 + h * 64 + __builtin_ctzll(y)]]; y &= y - 1; }
            y = st[h] & multiS[q][h]; while (y) { int g = sg[q * 128 + h * 64 + __builtin_ctzll(y)]; if (!gTmp[g]) gTouch[nt++] = g; gTmp[g]++; y &= y - 1; }
          }
          if (lb > lbMax) break;
        }
        for (int z = 0; z < nt; z++) { int g = gTouch[z]; lb += gW[g] * Fv(gCnt[g] + gTmp[g] - gMin[g]) - gE0[g]; gTmp[g] = 0; }
        if (lb > lbMax || (lb == lbMax && !incl && !cut)) continue;
      }
      if (nk == candCap) growCand();
      cand[nk].lb = lb; cand[nk].q = eS[iq]; cand[nk].e = e; nk++;
    }
  }
  if (!nk) return cur;
  if (mode == 0 || mode == SCAN) { if (nk > 1) sortCand(nk); }
  else if (mode == DRIFT) for (int i = nk - 1; i > 0; i--) { int j = ri(i + 1); Cand x = cand[i]; cand[i] = cand[j]; cand[j] = x; }
  if (EX && !fastMode && naStale) { exBase(t); naStale = 0; }
  double best = lim; int got = 0, hReady = 0;
  for (int i = 0; i < nk; i++) {
    if ((mode == 0 || mode == SCAN) && cand[i].lb >= best) break;
    copyTree(wT, cT); reroot(wT, s, cand[i].q); if (!whole) regraft(wT, p, s, cand[i].e);
    if (nPos + nNeg && !allowed(wT, 0)) continue;
    double sc = cand[i].lb;
    if (EX && !fastMode) {
      nEval++;
      /* exact cost of the standard columns alone */
      const V *a = cand[i].q == s ? XS : ROW(X, cand[i].q), *b = ROW(X, cand[i].e);
      sc = std;
      int nt = 0;
      for (int q = 0; q < nbStd; q++) {
        int f = bo[q], np = bp[q]; V an = ZERO; for (int z = 0; z < np; z++) an |= a[f + z] & b[f + z];
        V st = ~an & valid[q];
        if (iw) for (int h = 0; h < 2; h++) { u64 y = st[h]; while (y) { int g = sg[q * 128 + h * 64 + __builtin_ctzll(y)]; if (!gTmp[g]) gTouch[nt++] = g; gTmp[g]++; y &= y - 1; } }
        else if (planes) sc += planeCost(st, wp + q * NWP); else sc += maskCost(st, sw + q * 128);
      }
      for (int z = 0; z < nt; z++) { int g = gTouch[z]; sc += gW[g] * Fv(gCnt[g] + gTmp[g] - gMin[g]) - gE0[g]; gTmp[g] = 0; }
      if (hb) {
        if (!hReady) { if (whole) hClip++; else hBegin(cT, sib, P(cT, sib)); hReady = 1; }
        sc += hsMove(t, cT, s, cand[i].q, cand[i].e, whole, (mode == 0 || mode == SCAN ? best : lim) - sc);
      } else sc += naDelta(wT, s, p, whole ? -1 : P(t, p), cand[i].q);
    }
    if (mode == KEEP) {
      if (sc < cur - tol) { copyTree(bestT, wT); *moved = 1; return sc; }
      if (sc <= cur + tol) emitEqual(wT);
    } else if (mode == DRIFT) {
      double worse = (sc - cur) / unitCost;
      if (worse <= 0 || (worse <= 3 && rf01() < 1 / (2 + 3 * worse))) { copyTree(bestT, wT); *moved = 1; return sc; }
    } else if (sc < best) { best = sc; copyTree(bestT, wT); got = 1; }
  }
  if (got) { *moved = 1; return best; }
  return cur;
}

/* ---- searches ---- */
static void take(void) { copyTree(T, bestT); changed(); if (regOn) regAnc(T); }
static int nodeList(int *a) {
  if (regOn) { memcpy(a, regV, sizeof(int) * (size_t)regN); return regN; }
  int k = 0, root = ROOT(T); for (int v = 1; v < m; v++) if (v != root) a[k++] = v;
  return k;
}
/* hill-climb of T to a local optimum: the best rearrangement of each clip, clips in random order */
static double climbT(double cur, int tbr) {
  int k = nodeList(perm), since = 0, mv;
  while (since < k) {
    shuffle(perm, k);
    for (int i = 0; i < k && since < k; i++) {
      if (stopNow(0, cur)) return cur;
      double s = clip(perm[i], cur, tbr, 0, &mv);
      if (mv) { cur = s; take(); since = 0; } else since++;
    }
  }
  return cur;
}
/* With slack >= 0 the climb first skips rearrangements whose screen is clearly worse, then finishes exactly. */
static double climbS(double cur, int tbr) { /* the skipping climb alone */
  if (!EX || wSlack < 0) return climbT(cur, tbr);
  slack = wSlack; cur = climbT(cur, tbr); slack = -1; return cur;
}
EXPORT(climb) double climb(int tbr) {
  double cur = scoreTree(T); changed();
  if (EX && wSlack >= 0) cur = climbS(cur, tbr);
  return climbT(cur, tbr);
}
static void setWeights(const double *mult) { /* mult: one factor per column, or 0 for the base weights */
  planes = !iw; nwp = 1;
  memset(wp, 0, sizeof(V) * (size_t)nb * NWP); if (kb) memset(kwp, 0, sizeof(V) * (size_t)kb * NWP);
  for (int b = 0; b < hb; b++) hMul[b] = mult ? mult[hCol[b]] : 1;
  for (int j = 0; j < nc; j++) { double w = baseW[j] * (mult ? mult[j] : 1); if (w >= 32 || w != (double)(int)w) planes = 0; }
  for (int j = 0; j < nc; j++) {
    double w = baseW[j] * (mult ? mult[j] : 1); int b = cB[j], q = cQ[j];
    sw[b * 128 + q] = w; gW[cGrp[j]] = w; if (kb && cNA[j]) kwt[kB[j] * 128 + kQ[j]] = w;
    if (planes) for (int z = 0; z < NWP; z++) if ((int)w >> z & 1) {
      if (z + 1 > nwp) nwp = z + 1;
      wp[b * NWP + z][q >> 6] |= 1ULL << (q & 63);
      if (kb && cNA[j]) kwp[kB[j] * NWP + z][kQ[j] >> 6] |= 1ULL << (kQ[j] & 63);
    }
  }
  changed();
}
EXPORT(setMult) void setMult(const double *mult) { setWeights(mult); }
static int nChar, *cChar; /* columns of one character of the matrix share their ratchet weight */
static double *chMult;
/* one round of the parsimony ratchet (Nixon 1999): climb with a quarter of the characters doubled.
 * The perturbed climb uses the screen alone, which is enough to leave the local optimum. */
static void perturbT(int tbr) {
  for (int c = 0; c < nChar; c++) chMult[c] = (rnd() >> 40) % 4 == 0 ? 2 : 1;
  for (int j = 0; j < nc; j++) multNow[j] = chMult[cChar[j]];
  setWeights(multNow);
  fastMode = 1; downAll(); climbT(curScreen, tbr); fastMode = 0;
  setWeights(0);
}
/* tree drifting (Goloboff 1999, simplified): equal trees always taken, slightly worse ones sometimes */
static double driftT(double cur, int moves) {
  int k = nodeList(perm), mv, done = 0; slack = wSlack;
  for (int rounds = 0; rounds < 4 * moves && done < moves; rounds++) {
    shuffle(perm, k); int any1 = 0;
    for (int i = 0; i < k && done < moves; i++) {
      if (stopNow(1, cur)) { slack = -1; return cur; }
      double s = clip(perm[i], cur, 0, DRIFT, &mv);
      if (mv) { cur = s; take(); done++; any1 = 1; }
    }
    if (!any1) break;
  }
  slack = -1; return cur;
}
EXPORT(drift) double drift(int moves) { double cur = scoreTree(T); changed(); return driftT(cur, moves); }

/* ---- random addition sequence ---- */
static int *ordA; static double *edgeC; static int breakNeg(void); static Tree repT; static int *idStk, idN;
/* joins a tip to the best branch of T through the free node w; 0 if the constraints allow none */
static int place(int tip, int w) {
  {
    int r = ROOT(T), c = order(T, r, preB);
    for (int k = c - 1; k >= 0; k--) { int v = preB[k]; if (v >= n) fitQ(ROW(D, v), ROW(D, L(T, v)), ROW(D, R(T, v))); }
    if (iw) { /* homoplasy so far decides what another step costs */
      memset(gCnt, 0, sizeof(int) * (size_t)ng);
      for (int k = c - 1; k >= 0; k--) { int v = preB[k]; if (v >= n) for (int q = 0; q < nb; q++) countBits(gCnt, fitB(ROW(ND, v), ROW(D, L(T, v)), ROW(D, R(T, v)), q), sg + q * 128, 1); }
      for (int g = 0; g < ng; g++) jw[g] = gW[g] * (Fv(gCnt[g] + 1 - gMin[g]) - Fv(gCnt[g] - gMin[g]) + 1e-3 * F[1]);
    }
    int ne = 0;
    for (int k = 1; k < c; k++) {
      int e = preB[k], pp = P(T, e), sb = L(T, pp) == e ? R(T, pp) : L(T, pp);
      if (pp == r) memcpy(ROW(U, e), ROW(D, sb), sizeof(V) * (size_t)rowLen); else fitQ(ROW(U, e), ROW(D, sb), ROW(U, pp));
      if (e == 0) continue;
      double s = 0;
      for (int q = 0; q < nb; q++) {
        (void)fitB(XS, ROW(D, e), ROW(U, e), q);
        int f = bo[q], np = bp[q]; V an = ZERO; for (int z = 0; z < np; z++) an |= XS[f + z] & ROW(D, tip)[f + z];
        V st = ~an & valid[q];
        if (iw) { for (int h = 0; h < 2; h++) { u64 y = st[h]; while (y) { s += jw[sg[q * 128 + h * 64 + __builtin_ctzll(y)]]; y &= y - 1; } } }
        else if (planes) s += planeCost(st, wp + q * NWP); else s += maskCost(st, sw + q * 128);
      }
      eM[ne] = e; edgeC[ne++] = s;
    }
    present[tip] = 1;
    for (;;) {
      int be = -1, tie = 0; double best = 0;
      for (int k = 0; k < ne; k++) { if (edgeC[k] < 0) continue; if (be < 0 || edgeC[k] < best) { best = edgeC[k]; be = k; tie = 1; } else if (edgeC[k] == best && ri(++tie) == 0) be = k; }
      if (be < 0) return 0; /* the constraints cannot all be satisfied together */
      copyTree(saveT, T); regraft(T, w, tip, eM[be]);
      if (!nPos || allowed(T, 1)) break;
      copyTree(T, saveT); edgeC[be] = -1;
    }
  }
  return 1;
}
EXPORT(wagner) int wagner(void) {
  for (int i = 0; i < n - 1; i++) ordA[i] = i + 1;
  shuffle(ordA, n - 1);
  memset(T, 255, sizeof(int) * (size_t)treeInts); memset(present, 0, (size_t)n);
  int nx = n, r = nx++, u = nx++;
  ROOT(T) = r; L(T, r) = 0; R(T, r) = u; P(T, 0) = r; P(T, u) = r; L(T, u) = ordA[0]; R(T, u) = ordA[1]; P(T, ordA[0]) = u; P(T, ordA[1]) = u;
  present[0] = present[ordA[0]] = present[ordA[1]] = 1;
  for (int i = 2; i < n - 1; i++) if (!place(ordA[i], nx++)) return -1;
  changed();
  if (nNeg && !breakNeg()) return -2;
  return 0;
}
/* takes a random share of the tips off the tree and puts them back one by one, each in its best place */
EXPORT(reinsert) int reinsert(double share) {
  int k = 0, z = 0; memset(present, 1, (size_t)n);
  for (int i = 1; i < n; i++) if (rf01() < share && P(T, i) != ROOT(T)) ordA[k++] = i;
  if (k > n - 5) k = n - 5;
  shuffle(ordA, k); copyTree(repT, T);
  for (int i = 0; i < k; i++) {
    int x = ordA[i], p = P(T, x), g = P(T, p), sib = L(T, p) == x ? R(T, p) : L(T, p);
    if (g < 0) { present[x] = 1; ordA[i--] = ordA[--k]; continue; } /* now joined at the root: stays */
    if (L(T, g) == p) L(T, g) = sib; else R(T, g) = sib;
    P(T, sib) = g; idStk[z++] = p; present[x] = 0;
  }
  for (int i = 0; i < k; i++) if (!place(ordA[i], idStk[--z])) { copyTree(T, repT); break; }
  changed();
  if (nPos + nNeg && !allowed(T, 0)) { copyTree(T, repT); changed(); }
  return k;
}
/* move single tips until none of the forbidden groups is a clade */
static int breakNeg(void) {
  for (int k = 0; k < nNeg; k++) {
    const unsigned char *mk = cMask + (size_t)(nPos + k) * n;
    for (int tries = 0; tries < 200 && isClade(T, nPos + k, 0); tries++) {
      int c = 0; for (int i = 1; i < n; i++) if (mk[i] && P(T, i) != ROOT(T)) perm[c++] = i;
      if (!c) break;
      int x = perm[ri(c)], p = P(T, x), g = P(T, p), sib = L(T, p) == x ? R(T, p) : L(T, p);
      copyTree(saveT, T); copyTree(cT, T);
      if (g < 0) continue;
      if (L(cT, g) == p) L(cT, g) = sib; else R(cT, g) = sib;
      P(cT, sib) = g;
      c = order(cT, ROOT(cT), preB); int z = 0; for (int i = 1; i < c; i++) if (preB[i] != 0 && preB[i] != sib) eS[z++] = preB[i];
      shuffle(eS, z);
      int ok = 0;
      for (int i = 0; i < z && !ok; i++) {
        copyTree(T, cT); regraft(T, p, x, eS[i]); ok = 1;
        for (int q = 0; q < nPos && ok; q++) if (!isClade(T, q, 0)) ok = 0;
        for (int q = 0; q <= k && ok; q++) if (isClade(T, nPos + q, 0)) ok = 0;
      }
      if (!ok) copyTree(T, saveT);
    }
    if (isClade(T, nPos + k, 0)) return 0;
  }
  changed();
  return allowed(T, 0);
}

/* ---- identity of trees ---- */
static u64 *zob, *hA; static int *szA; static unsigned char *supA;
static u64 *setA; static size_t setCap, setN;
static int setHas(u64 k, int add) {
  if (!k) k = 1;
  if (add && setN * 2 >= setCap) {
    size_t oc = setCap; u64 *o = setA; setCap = oc ? oc * 2 : 1 << 15; setA = (u64 *)malloc(sizeof(u64) * setCap); memset(setA, 0, sizeof(u64) * setCap);
    for (size_t i = 0; i < oc; i++) if (o[i]) { size_t j = o[i] & (setCap - 1); while (setA[j]) j = (j + 1) & (setCap - 1); setA[j] = o[i]; }
    free(o);
  }
  if (!setCap) return 0;
  size_t j = k & (setCap - 1); while (setA[j]) { if (setA[j] == k) return 1; j = (j + 1) & (setCap - 1); }
  if (add) { setA[j] = k; setN++; }
  return 0;
}
static u64 topo(const int *t) {
  int c = order(t, ROOT(t), preC); u64 k = 0;
  for (int i = c - 1; i >= 0; i--) { int v = preC[i]; if (v < n) { hA[v] = zob[v]; szA[v] = 1; } else { hA[v] = hA[L(t, v)] ^ hA[R(t, v)]; szA[v] = szA[L(t, v)] + szA[R(t, v)]; if (szA[v] < n - 1) k += mix64(hA[v]); } }
  return k;
}
/* Key of the tree with unsupported branches collapsed: a branch is supported when, for some column,
 * the final state sets at its two ends are disjoint (TNT's rule 1). Same test as collapseTree in engine.js. */
static u64 collapsed(const int *t) {
  int root = ROOT(t), c = order(t, root, preC); u64 k = 0;
  for (int i = c - 1; i >= 0; i--) { int v = preC[i]; if (v >= n) { int l = L(t, v), r = R(t, v); fitQ(ROW(ND, v), l < n ? ROW(D, l) : ROW(ND, l), r < n ? ROW(D, r) : ROW(ND, r)); } }
  if (kb) {
    for (int i = c - 1; i >= 0; i--) { int v = preC[i]; if (v < n) memcpy(KROW(nD1, v), KROW(tipK, v), sizeof(V) * (size_t)kRow); else pass1(KROW(nD1, v), KROW(nD1, L(t, v)), KROW(nD1, R(t, v)), v == root); }
    memcpy(KROW(nU1, root), KROW(nD1, root), sizeof(V) * (size_t)kRow);
    for (int i = 1; i < c; i++) { int v = preC[i]; if (v >= n) passUp(KROW(nU1, v), KROW(nD1, v), KROW(nD1, L(t, v)), KROW(nD1, R(t, v)), KROW(nU1, P(t, v))); else passTip(KROW(nD2, v), BROW(nAC, v), KROW(nD1, v), KROW(nU1, P(t, v))); }
    for (int i = c - 1; i >= 0; i--) { int v = preC[i]; if (v >= n) pass2(KROW(nD2, v), BROW(nAC, v), BROW(nSt, v), KROW(nU1, v), KROW(nD2, L(t, v)), KROW(nD2, R(t, v)), BROW(nAC, L(t, v)), BROW(nAC, R(t, v))); }
    memcpy(KROW(FK, root), KROW(nD2, root), sizeof(V) * (size_t)kRow);
  }
  memcpy(ROW(FN, root), ROW(ND, root), sizeof(V) * (size_t)rowLen);
  for (int i = 1; i < c; i++) {
    int v = preC[i]; if (v < n) continue;
    int l = L(t, v), r = R(t, v), sup = P(t, v) == root; const V *an = ROW(FN, P(t, v)), *d = ROW(ND, v), *a = l < n ? ROW(D, l) : ROW(ND, l), *b = r < n ? ROW(D, r) : ROW(ND, r); V *o = ROW(FN, v);
    for (int q = 0; q < (hb ? nb : nbStd); q++) {
      int f = bo[q], np = bp[q]; V ns = ZERO, lr = ZERO, is = ZERO;
      for (int p = 0; p < np; p++) { ns |= an[f + p] & ~d[f + p]; lr |= a[f + p] & b[f + p]; }
      for (int p = 0; p < np; p++) { V A = an[f + p], e = d[f + p], x = (~ns & A) | (ns & lr & (e | (A & (a[f + p] | b[f + p])))) | (ns & ~lr & (e | A)); o[f + p] = x; is |= x & A; }
      if (any(~is & valid[q])) sup = 1;
    }
    if (kb) {
      const V *kan = KROW(FK, P(t, v)), *kd = KROW(nD2, v), *ka = KROW(nD2, l), *kbb = KROW(nD2, r); V *ko2 = KROW(FK, v);
      for (int q = 0; q < kb; q++) {
        int f = ko[q], np = kp[q]; V da = ZERO, aa = ZERO, ns = ZERO, lr = ZERO, ulr = ZERO;
        for (int p = 1; p < np; p++) { da |= kd[f + p]; aa |= kan[f + p]; ulr |= (ka[f + p] | kbb[f + p]) & kan[f + p]; }
        for (int p = 0; p < np; p++) { ns |= kan[f + p] & ~kd[f + p]; lr |= ka[f + p] & kbb[f + p]; }
        ulr |= (ka[f] | kbb[f]) & kan[f];
        V lrNA = ka[f] | kbb[f], both = da & aa;
        V c1a = both & ~ns, c2a = both & ns & lr, c3 = both & ns & ~lr & lrNA, c4 = both & ns & ~lr & ~lrNA, c3a = c3 & ulr, c3b = c3 & ~ulr;
        V is = ZERO, xa = ZERO;
        for (int p = 0; p < np; p++) {
          V A = kan[f + p], e = kd[f + p], w = ka[f + p] | kbb[f + p];
          V x = (~both & e) | (c1a & A & e) | (c2a & (e | (A & w))) | (c3a & A) | (c3b & (p ? (w | A) : ZERO)) | (c4 & (e | A));
          ko2[f + p] = x; if (p) { is |= x & A; xa |= x; }
        }
        if (any(xa & aa & ~is & kvalid[q])) sup = 1;
      }
    }
    supA[v] = (unsigned char)sup;
    if (sup && szA[v] < n - 1) k += mix64(hA[v]);
  }
  return k;
}

/* ---- equally good trees ---- */
static int *out; static int outN, outCap, outRec, useCollapse;
static u64 seenSalt = 0x5851F42D4C957F2DULL;
static void emitEqual(const int *t) {
  u64 k = topo(t);
  if (setHas(k, 1)) return;
  if (useCollapse) { k = collapsed(t); if (setHas(mix64(k ^ seenSalt), 1)) return; }
  if (outN == outCap) { int nc2 = outCap ? outCap * 2 : 256; int *o = (int *)malloc(sizeof(int) * (size_t)outRec * (size_t)nc2); if (outN) memcpy(o, out, sizeof(int) * (size_t)outRec * (size_t)outN); free(out); out = o; outCap = nc2; }
  int *r = out + (size_t)outN * outRec; outN++;
  r[0] = (int)(u32)k; r[1] = (int)(u32)(k >> 32); r[2] = ROOT(t);
  for (int v = n; v < m; v++) { r[3 + 2 * (v - n)] = L(t, v); r[4 + 2 * (v - n)] = R(t, v); }
}
EXPORT(outReset) void outReset(int forget) { outN = 0; if (forget && setCap) { memset(setA, 0, sizeof(u64) * setCap); setN = 0; } }
EXPORT(outCount) int outCount(void) { return outN; }
EXPORT(outPtr) int *outPtr(void) { return out; }
EXPORT(setCollapse) void setCollapse(int c) { useCollapse = c; }
/* the current tree itself */
EXPORT(emitCurrent) void emitCurrent(void) { emitEqual(T); }
/* every tree one TBR rearrangement away from T that is as good. Returns `cur`, or the score of a better tree (then in T). */
EXPORT(expand) double expand(double cur) {
  int k = nodeList(perm), mv; changed();
  for (int i = 0; i < k; i++) { if (stopNow(2, cur)) return cur; double s = clip(perm[i], cur, 1, KEEP, &mv); if (mv) { take(); return s; } }
  return cur;
}
/* the best tree one TBR rearrangement away that satisfies the constraints (T itself does not count) */
EXPORT(scan) double scan(void) {
  int k = nodeList(perm), mv, got = 0; double best = 1e300; changed();
  shuffle(perm, k);
  for (int i = 0; i < k; i++) { if (stopNow(3, best)) break; double s = clip(perm[i], best, 1, SCAN, &mv); if (mv) { best = s; copyTree(saveT, bestT); got = 1; } }
  if (!got) return -1;
  copyTree(T, saveT); changed(); return best;
}

/* ---- tree fusing (Goloboff 1999): exchange clades with the same taxa ---- */
static int *don, donN, donCap;
EXPORT(fuseClear) void fuseClear(void) { donN = 0; }
EXPORT(fuseAdd) void fuseAdd(void) {
  if (donN == donCap) { int c = donCap ? donCap * 2 : 64; int *o = (int *)malloc(sizeof(int) * (size_t)treeInts * (size_t)c); if (donN) memcpy(o, don, sizeof(int) * (size_t)treeInts * (size_t)donN); free(don); don = o; donCap = c; }
  copyTree(don + (size_t)treeInts * donN++, T);
}
static u64 *hB, *shA, *shB; static int *szB;
static void shapes(const int *t, u64 *h, int *z, u64 *sh) {
  int c = order(t, ROOT(t), preC);
  for (int i = c - 1; i >= 0; i--) { int v = preC[i]; if (v < n) { h[v] = zob[v]; z[v] = 1; sh[v] = 0; } else { int l = L(t, v), r = R(t, v); h[v] = h[l] ^ h[r]; z[v] = z[l] + z[r]; sh[v] = sh[l] + sh[r] + mix64(h[v]); } }
}
static int graft(const int *d, int v, Tree t) { /* copy clade v of tree d, using freed node numbers */
  if (v < n) return v;
  int a = graft(d, L(d, v), t), b = graft(d, R(d, v), t), id = idStk[--idN];
  L(t, id) = a; R(t, id) = b; P(t, a) = id; P(t, b) = id; return id;
}
/* improves T with clades of the stored trees; returns its score */
EXPORT(fuse) double fuseRun(void) {
  double cur = scoreTree(T); changed();
  for (int round = 0, again = 1; again && round < 30; round++) {
    again = 0;
    for (int d = 0; d < donN && !abortFlag; d++) {
      const int *dn = don + (size_t)treeInts * d; shapes(dn, hB, szB, shB);
    next:
      shapes(T, hA, szA, shA);
      for (int v = n; v < m; v++) {
        if (szA[v] < 4 || szA[v] >= n - 1) continue;
        for (int x = n; x < m; x++) if (szB[x] == szA[v] && hB[x] == hA[v]) {
          if (shA[v] == shB[x]) break;
          copyTree(wT, T); int c = order(T, v, preB); idN = 0; for (int i = 0; i < c; i++) if (preB[i] >= n) idStk[idN++] = preB[i];
          int g = P(T, v), isL = L(T, g) == v, id = graft(dn, x, wT);
          if (isL) L(wT, g) = id; else R(wT, g) = id; P(wT, id) = g;
          if (stopNow(4, cur)) return cur;
          double s = scoreTree(wT);
          if (s < cur && (!(nPos + nNeg) || allowed(wT, 0))) { cur = s; copyTree(T, wT); changed(); again = 1; goto next; }
          break;
        }
      }
    }
  }
  return cur;
}

/* ---- one independent replicate ---- */
static Tree repT;
/* Ratchet and drift, in turn, from the current tree. Stops early once a tree of cost `target` or less is found. */
/* Above 60 taxa each round works on several random regions in turn instead of the whole tree, like the
 * sectorial searches of Goloboff (1999), but with exact scores of the whole tree. A round of the
 * whole tree costs about n^2 to n^3, a region of fixed size nearly the same whatever the tree. */
static int regSize = 0, regRounds = 0; /* 0 = whole tree */
EXPORT(setRegion) void setRegion(int size, int rounds) { regSize = size; regRounds = rounds; }
static double regional(double cur, int rounds, double target) {
  for (int i = 0; i < rounds && !abortFlag && cur > target; i++) {
    copyTree(repT, T); regGrow(T, regSize);
    if (i & 1) driftT(cur, regSize / 8 > 4 ? regSize / 8 : 4); else perturbT(0);
    if (abortFlag) { regOn = 0; copyTree(T, repT); changed(); break; }
    double s = scoreTree(T); changed(); regAnc(T); s = climbS(s, 1); regOn = 0;
    if (s <= cur) cur = s; else { copyTree(T, repT); changed(); }
  }
  return cur;
}
static double improveT(double cur, int iters, int driftOn, int tbrPert, double target) {
  if (regSize && n > regSize) {
    for (int i = 0; i < iters && !abortFlag && cur > target; i++) { cur = regional(cur, regRounds, target); if (!abortFlag && i % 5 == 4) cur = climbS(cur, 1); }
    return cur;
  }
  int moves = n / 4 > 8 ? n / 4 : 8;
  for (int i = 0; i < iters && !abortFlag && cur > target; i++) {
    copyTree(repT, T);
    if (driftOn && (i & 1)) { double c0 = cur; driftT(c0, moves); } else perturbT(tbrPert);
    if (abortFlag) { copyTree(T, repT); changed(); break; }
    double s = scoreTree(T); changed(); s = climbS(s, 1);
    if (s <= cur) cur = s; else { copyTree(T, repT); changed(); }
  }
  return cur;
}
EXPORT(replicate) double replicate(int iters, int driftOn, int tbrPert) {
  if (wagner() < 0) return -1;
  if (EX) { fastMode = 1; downAll(); climbT(curScreen, 1); fastMode = 0; changed(); }
  double cur = scoreTree(T); changed(); cur = improveT(climbS(cur, 1), iters, driftOn, tbrPert, -1);
  if (EX && wSlack >= 0) { slack = keepSlack; cur = climbT(cur, 1); slack = -1; } /* skips only what is very unlikely to be better */
  return cur;
}
/* The same from the current tree, which must be allowed by the constraints, until `target` is reached. */
EXPORT(improve) double improve(int iters, double target) {
  double cur = scoreTree(T); changed(); return improveT(climbS(cur, 1), iters, 1, 0, target);
}
/* one bootstrap or jackknife tree: weights must have been set with setMult */
EXPORT(quick) double quick(int tbr) { if (wagner() < 0) return -1; return climb(tbr); }
EXPORT(ratchet) double ratchet(void) { perturbT(0); return climb(1); }

EXPORT(tree) int *treePtr(void) { return T; }
EXPORT(touch) void touch(void) { changed(); }
EXPORT(score) double score(void) { double s = scoreTree(T); changed(); return s; }
EXPORT(screen) double screenOf(void) { double s; fitchCost(T, &s); return s; }
static u64 lastKey;
EXPORT(key) int keyOf(int coll) { lastKey = topo(T); if (coll) lastKey = collapsed(T); return (int)(u32)lastKey; }
/* after key(1): which nodes of T have a supported branch above them */
EXPORT(supported) unsigned char *supportedPtr(void) { return supA; }
EXPORT(keyHi) int keyHi(void) { return (int)(u32)(lastKey >> 32); }
EXPORT(isAllowed) int isAllowed(void) { return allowed(T, 0); }
EXPORT(clearAbort) void clearAbort(void) { abortFlag = 0; }
EXPORT(aborted) int aborted(void) { return abortFlag; }
EXPORT(setSlack) void setSlack(double s, double k) { wSlack = s; keepSlack = k; }
EXPORT(candidates) double candidates(void) { return nCand; }
EXPORT(evaluations) double evaluations(void) { return nEval; }
EXPORT(alloc) void *allocMem(int k) { return malloc((size_t)k); }

EXPORT(setConstraint) void setConstraint(int np, int nn, const unsigned char *mask) {
  nPos = np; nNeg = nn; cMask = (unsigned char *)malloc((size_t)(np + nn) * n + 1); memcpy(cMask, mask, (size_t)(np + nn) * n);
}

/* ---- loading ----
 * hdr:  n, nc, iw, ng, fsz, nChar
 * cols: per column isNA, regionFree, group, character
 * tips: nc rows of n state sets (bit 0 = inapplicable token in inapplicable-type columns; -1 = unknown)
 * w:    weight per column; f: table of implied-weights costs; gm: minimum steps per group */
EXPORT(init) void init(const int *hdr, const int *cols, const int *tips, const double *w, const double *f, const int *gm, double tol, double unit) {
  n = hdr[0]; nc = hdr[1]; iw = hdr[2]; ng = hdr[3]; fsz = hdr[4]; nChar = hdr[5]; hb = hdr[6]; m = 2 * n - 1; treeInts = 3 * m + 1;
  tieTol = tol; unitCost = unit; slack = -1;
  cNA = NEWI(nc); cGrp = NEWI(nc); cB = NEWI(nc); cQ = NEWI(nc); kB = NEWI(nc); kQ = NEWI(nc); cChar = NEWI(nc); baseW = NEWD(nc);
  int *ks = NEWI(nc), *mp = NEWI(nc * 32), *ord = NEWI(nc), *rfc = NEWI(nc);
  for (int j = 0; j < nc; j++) {
    cNA[j] = cols[4 * j]; rfc[j] = cols[4 * j + 1]; cGrp[j] = cols[4 * j + 2]; cChar[j] = cols[4 * j + 3]; baseW[j] = w[j];
    u32 used = 0; for (int t = 0; t < n; t++) { int x = tips[j * n + t]; if (x != -1) used |= cNA[j] && !hb ? (u32)x & ~1u : (u32)x; }
    int k = 0; for (int b = 0; b < 32; b++) mp[j * 32 + b] = used >> b & 1 ? k++ : -1;
    ks[j] = k ? k : 1;
  }
  /* columns with the same number of states share blocks, so no block has more planes than it needs */
  int z = 0; for (int ps = 0; ps < 2; ps++) for (int k = 1; k <= 32; k++) for (int j = 0; j < nc; j++) if (cNA[j] == ps && ks[j] == k) ord[z++] = j;
  int mb = nc / 128 + 4; bp = NEWI(mb); bo = NEWI(mb); kp = NEWI(mb); ko = NEWI(mb);
  nb = nbStd = rowLen = kb = kRow = 0; int pos = 128, inNA = 0;
  for (int i = 0; i < nc; i++) {
    int j = ord[i];
    if (cNA[j] && !inNA) { nbStd = nb; pos = 128; inNA = 1; }
    if (pos == 128) { nb++; pos = 0; }
    cB[j] = nb - 1; cQ[j] = pos++; if (ks[j] > bp[nb - 1]) bp[nb - 1] = ks[j];
  }
  if (!inNA) nbStd = nb;
  for (int q = 0; q < nb; q++) { bo[q] = rowLen; rowLen += bp[q]; }
  pos = 128;
  for (int i = 0; i < nc; i++) { int j = ord[i]; if (!cNA[j] || hb) continue; if (pos == 128) { kb++; pos = 0; } kB[j] = kb - 1; kQ[j] = pos++; if (ks[j] + 1 > kp[kb - 1]) kp[kb - 1] = ks[j] + 1; }
  for (int q = 0; q < kb; q++) { ko[q] = kRow; kRow += kp[q]; }
  int rl = rowLen ? rowLen : 1, kr = kRow ? kRow : 1, k1 = kb ? kb : 1, n1 = nb ? nb : 1;
  valid = NEWV(n1); multiS = NEWV(n1); tipS = NEWV(n * rl); kvalid = NEWV(k1); krf = NEWV(k1); tipK = NEWV(n * kr);
  sw = NEWD(n1 * 128); kwt = NEWD(k1 * 128); sg = NEWI(n1 * 128); kg = NEWI(k1 * 128); wp = NEWV(n1 * NWP); kwp = NEWV(k1 * NWP);
  gMin = NEWI(ng + 1); gStd = NEWI(ng + 1); gLen = NEWI(ng + 1); gW = NEWD(ng + 1); F = NEWD(fsz + 2);
  for (int i = 0; i < fsz; i++) F[i] = f[i];
  for (int j = 0; j < nc; j++) { gLen[cGrp[j]]++; gStd[cGrp[j]] = !cNA[j]; }
  if (iw) for (int g = 0; g < ng; g++) gMin[g] = gm[g];
  for (int j = 0; j < nc; j++) {
    int b = cB[j], q = cQ[j]; u64 bit = 1ULL << (q & 63); int h = q >> 6;
    valid[b][h] |= bit; sg[b * 128 + q] = cGrp[j]; if (gLen[cGrp[j]] > 1) multiS[b][h] |= bit;
    for (int t = 0; t < n; t++) {
      int x = tips[j * n + t], all = x == -1 || (cNA[j] && !hb && (rfc[j] || (x & 1)));
      for (int s = 0; s < 32; s++) if (mp[j * 32 + s] >= 0 && (all || ((u32)x >> s & 1))) tipS[t * rl + bo[b] + mp[j * 32 + s]][h] |= bit;
      if (all) for (int p = 0; p < bp[b]; p++) tipS[t * rl + bo[b] + p][h] |= bit;
    }
    if (cNA[j] && !hb) {
      b = kB[j]; q = kQ[j]; bit = 1ULL << (q & 63); h = q >> 6; kvalid[b][h] |= bit; kg[b * 128 + q] = cGrp[j]; if (rfc[j]) krf[b][h] |= bit;
      for (int t = 0; t < n; t++) {
        int x = tips[j * n + t];
        if (x == -1) { for (int p = 0; p < kp[b]; p++) tipK[t * kr + ko[b] + p][h] |= bit; continue; }
        if (x & 1) tipK[t * kr + ko[b]][h] |= bit;
        for (int s = 1; s < 32; s++) if (mp[j * 32 + s] >= 0 && ((u32)x >> s & 1)) tipK[t * kr + ko[b] + 1 + mp[j * 32 + s]][h] |= bit;
      }
    }
  }
  if (!rowLen) rowLen = 1; if (!kRow) kRow = 1;
  D = NEWV(m * rl); U = NEWV(m * rl); X = NEWV(m * rl); ND = NEWV(m * rl); FN = NEWV(m * rl); XS = NEWV(rl); dMask = NEWV(m * n1); qp = NEWV(n1 * 8);
  bD1 = NEWV(m * kr); bU1 = NEWV(m * kr); bD2 = NEWV(m * kr); nD1 = NEWV(m * kr); nU1 = NEWV(m * kr); nD2 = NEWV(m * kr); FK = NEWV(m * kr);
  bAC = NEWV(m * k1); nAC = NEWV(m * k1); bSt = NEWV(m * k1); nSt = NEWV(m * k1);
  for (int t = 0; t < n; t++) { memcpy(ROW(D, t), tipS + (size_t)t * rl, sizeof(V) * (size_t)rl); memcpy(KROW(bD1, t), tipK + (size_t)t * kr, sizeof(V) * (size_t)kr); }
  stk = NEWI(4 * m); preA = NEWI(m); preB = NEWI(m); preC = NEWI(m); eM = NEWI(m); eS = NEWI(m); perm = NEWI(m); ordA = NEWI(n); edgeC = NEWD(m); idStk = NEWI(m);
  cntA = NEWI(m); sizA = NEWI(m); szA = NEWI(m); szB = NEWI(m); present = (unsigned char *)NEWI(n); supA = (unsigned char *)NEWI(m);
  sd = (unsigned char *)NEWI(m); c1 = (unsigned char *)NEWI(m); cu = (unsigned char *)NEWI(m); c2 = (unsigned char *)NEWI(m); onC = (unsigned char *)NEWI(m); onP = (unsigned char *)NEWI(m); reg = (unsigned char *)NEWI(m); regV = NEWI(m);
  chn = NEWI(m); ordV = NEWI(m);
  p1 = (const V **)NEWD(m); pu = (const V **)NEWD(m); p2 = (const V **)NEWD(m); pa = (const V **)NEWD(m); naRows();
  gCnt = NEWI(ng + 1); gBase = NEWI(ng + 1); gBaseNA = NEWI(ng + 1); gTmp = NEWI(ng + 1); gDelta = NEWI(ng + 1); gMark = NEWI(ng + 1); gTouch = NEWI(4 * ng + 4); jw = NEWD(ng + 1); gE0 = NEWD(ng + 1);
  T = NEWI(treeInts); bT = NEWI(treeInts); wT = NEWI(treeInts); cT = NEWI(treeInts); bestT = NEWI(treeInts); saveT = NEWI(treeInts); repT = NEWI(treeInts);
  zob = (u64 *)NEWD(n); hA = (u64 *)NEWD(m); hB = (u64 *)NEWD(m); shA = (u64 *)NEWD(m); shB = (u64 *)NEWD(m);
  for (int t = 0; t < n; t++) zob[t] = mix64(0x9E3779B97F4A7C15ULL * (u64)(t + 1));
  chMult = NEWD(nChar + 1); multNow = NEWD(nc + 1);
  outRec = 3 + 2 * (n - 1);
  if (hb) { hO = NEWI(hb); hP = NEWI(hb); hCol = NEWI(hb); hNg = NEWI(hb); hCh = NEWD(hb); hTot = NEWD(hb); hW = NEWD(hb * 128); hMul = NEWD(hb); hGw = NEWD(hb * HG); hAll = NEWV(hb); hGm = NEWV(hb * HG); }
  if (n > 100) { regSize = 100; regRounds = n / 8; } else if (n > 60) { regSize = 60; regRounds = 5; } else regSize = 0;
  setWeights(0);
}
