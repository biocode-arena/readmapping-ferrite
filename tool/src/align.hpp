// Ferrite: banded affine-gap alignment, global in the read, free ends on the
// reference.  Produces a CIGAR that consumes every read base, so the reference
// span of the record matches the read's true footprint.
#pragma once
#include "common.hpp"

static const int SC_MATCH = 1;
static const int SC_MISM = -4;
static const int SC_GO = 6;  // gap of length l costs GO + l*GE
static const int SC_GE = 1;
static const int NEG = -1000000;

struct BandBuf {
  std::vector<int> m, x, y, m2, x2, y2;
  std::vector<u8> tb;
  std::vector<u8> ops;    // op codes per step
  void ensure(int L, int nb) {
    size_t need = (size_t)nb + 2;
    if (m.size() < need) {
      m.assign(need, NEG); x.assign(need, NEG); y.assign(need, NEG);
      m2.assign(need, NEG); x2.assign(need, NEG); y2.assign(need, NEG);
    }
    size_t tn = (size_t)(L + 1) * (size_t)nb;
    if (tb.size() < tn) tb.resize(tn);
  }
};

// Accumulates CIGAR operations, merging equal neighbours.
struct CigBuf {
  std::vector<std::pair<int, char>> ops;
  void clear() { ops.clear(); }
  void push(int len, char op) {
    if (len <= 0) return;
    if (!ops.empty() && ops.back().second == op) ops.back().first += len;
    else ops.push_back({len, op});
  }
};

// Appends "<len><op>" to s.
static inline void cig_push(std::string& s, int len, char op) {
  char tmp[16];
  int n = 0;
  if (len == 0) return;
  while (len > 0) { tmp[n++] = (char)('0' + len % 10); len /= 10; }
  while (n > 0) s.push_back(tmp[--n]);
  s.push_back(op);
}

struct AlnOut {
  int score;
  int dstart;   // reference offset (relative to the window origin) of the first aligned base
  int rspan;
  std::string cigar;
};

// q: read base codes, length L.  r: reference base codes; read base i may align
// to r[i + d] for d in [-W, W]; the caller guarantees r[-W .. L+W) is readable.
// Returns false if no alignment was found.
static bool band_align(const unsigned char* q, int L, const unsigned char* r, int W,
                       BandBuf& buf, AlnOut& out) {
  int nb = 2 * W + 1;
  buf.ensure(L, nb);
  int* M = buf.m.data();
  int* X = buf.x.data();
  int* Y = buf.y.data();
  int* M2 = buf.m2.data();
  int* X2 = buf.x2.data();
  int* Y2 = buf.y2.data();
  u8* tb = buf.tb.data();
  for (int i = 0; i < nb; i++) { M[i] = 0; X[i] = NEG; Y[i] = NEG; }
  const int goe = SC_GO + SC_GE;
  for (int i = 1; i <= L; i++) {
    u8* tbr = tb + (size_t)i * nb;
    unsigned char qb = q[i - 1];
    for (int di = 0; di < nb; di++) {
      int d = di - W;
      // M
      int best = M[di]; int st = 0;
      if (X[di] > best) { best = X[di]; st = 1; }
      if (Y[di] > best) { best = Y[di]; st = 2; }
      int rb = r[i - 1 + d];
      int sc = (rb == qb) ? SC_MATCH : SC_MISM;
      int mv = (best <= NEG / 2) ? NEG : best + sc;
      // X (insertion: read base consumed)
      int xv = NEG, xst = 0;
      if (di + 1 < nb) {
        int a = (M[di + 1] <= NEG / 2) ? NEG : M[di + 1] - goe;
        int b = (X[di + 1] <= NEG / 2) ? NEG : X[di + 1] - SC_GE;
        if (b > a) { xv = b; xst = 1; } else { xv = a; xst = 0; }
      }
      M2[di] = mv; X2[di] = xv;
      u8 flags = (u8)(st | (xst << 2));
      tbr[di] = flags;
    }
    // Y within the row (left to right)
    for (int di = 0; di < nb; di++) {
      int yv = NEG, yst = 0;
      if (di > 0) {
        int a = (M2[di - 1] <= NEG / 2) ? NEG : M2[di - 1] - goe;
        int b = (Y2[di - 1] <= NEG / 2) ? NEG : Y2[di - 1] - SC_GE;
        if (b > a) { yv = b; yst = 1; } else { yv = a; yst = 0; }
      }
      Y2[di] = yv;
      tbr[di] |= (u8)(yst << 3);
    }
    std::swap(M, M2); std::swap(X, X2); std::swap(Y, Y2);
  }
  int bestsc = NEG, bdi = -1, bst = 0;
  for (int di = 0; di < nb; di++) {
    if (M[di] > bestsc) { bestsc = M[di]; bdi = di; bst = 0; }
    if (X[di] > bestsc) { bestsc = X[di]; bdi = di; bst = 1; }
  }
  if (bdi < 0 || bestsc <= NEG / 2) return false;
  // traceback
  buf.ops.clear();
  int i = L, di = bdi, st = bst;
  while (i > 0) {
    u8 f = tb[(size_t)i * nb + di];
    if (st == 0) {
      buf.ops.push_back(0);  // M
      int prev = f & 3;
      i -= 1;
      st = prev;
    } else if (st == 1) {
      buf.ops.push_back(1);  // I
      int prev = (f >> 2) & 1;
      i -= 1;
      di += 1;
      st = prev ? 1 : 0;
    } else {
      buf.ops.push_back(2);  // D
      int prev = (f >> 3) & 1;
      di -= 1;
      st = prev ? 2 : 0;
    }
    if (di < 0 || di >= nb) return false;
  }
  int dstart = di - W;
  // ops are reversed; build the CIGAR forward
  out.cigar.clear();
  int n = (int)buf.ops.size();
  // drop leading/trailing D ops (they cannot happen at the front because row 0
  // only has M, but trailing D may)
  int a = 0, b = n;  // ops[n-1-..] order: forward order is reverse of ops
  // forward order index j -> ops[n-1-j]
  std::vector<u8>& o = buf.ops;
  while (a < b && o[n - 1 - a] == 2) { a++; dstart++; }
  while (b > a && o[n - 1 - (b - 1)] == 2) b--;
  // leading / trailing insertions become soft clips
  int lead_s = 0, trail_s = 0;
  while (a < b && o[n - 1 - a] == 1) { a++; lead_s++; }
  while (b > a && o[n - 1 - (b - 1)] == 1) { b--; trail_s++; }
  if (lead_s) cig_push(out.cigar, lead_s, 'S');
  int span = 0;
  int run = 0; u8 cur = 255;
  for (int j = a; j < b; j++) {
    u8 op = o[n - 1 - j];
    if (op != cur) {
      if (run) {
        cig_push(out.cigar, run, cur == 0 ? 'M' : (cur == 1 ? 'I' : 'D'));
        if (cur != 1) span += run;
      }
      cur = op; run = 1;
    } else run++;
  }
  if (run) {
    cig_push(out.cigar, run, cur == 0 ? 'M' : (cur == 1 ? 'I' : 'D'));
    if (cur != 1) span += run;
  }
  if (trail_s) cig_push(out.cigar, trail_s, 'S');
  out.score = bestsc;
  out.dstart = dstart;
  out.rspan = span;
  return span > 0;
}
