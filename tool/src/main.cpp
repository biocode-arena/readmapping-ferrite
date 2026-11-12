// Ferrite -- a seed-chain-extend read mapper for short and long reads.
#include <cctype>
#include <cmath>
#include <condition_variable>
#include <deque>
#include <mutex>

#include "align.hpp"
#include "common.hpp"

// ---------------------------------------------------------------- FASTQ input
struct Fq {
  FILE* f = nullptr;
  std::vector<char> buf;
  size_t pos = 0, end = 0;
  bool eof = false;
  void open_cmd(const std::string& cmd) {
    f = popen(cmd.c_str(), "r");
    if (!f) {
      fprintf(stderr, "ferrite: cannot run %s\n", cmd.c_str());
      exit(1);
    }
    buf.resize(1 << 24);
  }
  void close() {
    if (f) pclose(f);
    f = nullptr;
  }
  bool capped = false;
  bool refill() {
    if (eof) {
      if (!capped && end > pos && buf[end - 1] != '\n') {
        capped = true;
        if (end == buf.size()) buf.resize(buf.size() + 1);
        buf[end++] = '\n';
        return true;
      }
      return false;
    }
    if (pos > 0) {
      memmove(buf.data(), buf.data() + pos, end - pos);
      end -= pos;
      pos = 0;
    }
    if (end == buf.size()) buf.resize(buf.size() * 2);
    size_t got = fread(buf.data() + end, 1, buf.size() - end, f);
    end += got;
    if (got == 0) eof = true;
    return got > 0;
  }
  // Reads one four-line record; all pointers stay valid until the next call.
  bool record(char*& nm, int& nl, char*& sq, int& sl) {
    for (;;) {
      char* s = buf.data() + pos;
      size_t rem = end - pos;
      char* cur = s;
      char* nlp[4];
      bool ok = true;
      for (int i = 0; i < 4; i++) {
        char* p = (char*)memchr(cur, '\n', rem);
        if (!p) { ok = false; break; }
        nlp[i] = p;
        rem -= (size_t)(p - cur) + 1;
        cur = p + 1;
      }
      if (ok) {
        char* l0 = s;
        int len0 = (int)(nlp[0] - l0);
        if (len0 && l0[len0 - 1] == '\r') len0--;
        char* l1 = nlp[0] + 1;
        int len1 = (int)(nlp[1] - l1);
        if (len1 && l1[len1 - 1] == '\r') len1--;
        pos = (size_t)(cur - buf.data());
        if (len0 < 1) return false;
        nm = l0 + 1;
        nl = len0 - 1;
        for (int i = 0; i < nl; i++)
          if (nm[i] == ' ' || nm[i] == '\t') { nl = i; break; }
        sq = l1;
        sl = len1;
        return true;
      }
      if (!refill()) return false;
    }
  }
};

struct Batch {
  std::vector<char> nbuf;
  std::vector<u32> noff, nlen;
  std::vector<unsigned char> sbuf;
  std::vector<u32> soff, slen;
  int n = 0;
  void clear() {
    nbuf.clear(); noff.clear(); nlen.clear();
    sbuf.clear(); soff.clear(); slen.clear();
    n = 0;
  }
  void add(const char* nm, int nl, const char* sq, int sl) {
    noff.push_back((u32)nbuf.size());
    nlen.push_back((u32)nl);
    nbuf.insert(nbuf.end(), nm, nm + nl);
    soff.push_back((u32)sbuf.size());
    slen.push_back((u32)sl);
    size_t b = sbuf.size();
    sbuf.resize(b + sl);
    for (int i = 0; i < sl; i++) sbuf[b + i] = base_code(sq[i]);
    n++;
  }
};

// ------------------------------------------------------------------ parameters
struct Params {
  int k = 16, w = 7;
  int max_occ = 1500;         // hard cap on hits per seed
  int hit_budget = 2000;      // total hits per read
  int max_cand = 80;          // diagonal clusters scored
  int max_dp = 40;            // banded alignments per read
  int band = 10;
  int diag_tol = 24;
  int rare_occ = 5;    // a seed this rare enumerates its whole repeat family
  int cap_rep = 20;    // MAPQ ceiling when seeds had to be skipped
  int cap_rep2 = 8;    // MAPQ ceiling when only over-cap seeds were available
  int tech = 0;               // 0 illumina, 1 ont, 2 hifi
  double ug_ok = 0.030;       // ungapped accepted below this mismatch rate
  double dense_at = 0.80;     // dense re-seed when the best score falls below this
  int threads = 8;
};

// ------------------------------------------------------------------- workspace
struct Cand {
  i64 rs = 0;
  i32 rspan = 0;
  i32 score = NEG;
  i32 vote = 0;
  u8 rc = 0;
  std::string cigar;
};

struct Clu {
  i64 diag;
  i32 vote;
  u8 rc;
};

struct Work {
  int trunc = 0;
  u32 min_occ = 1;  // occurrence of the rarest seed that was used  // 0 all seeds used, 1 some skipped (repeat), 2 emergency
  std::vector<Clu> clus;
  std::vector<u64> hits;
  std::vector<Minim> mins;
  std::vector<std::pair<u32, u32>> occ;  // (count, index into mins)
  std::vector<u64> rpk, rcpk;
  std::vector<unsigned char> rcc;
  std::vector<Cand> c1, c2;
  BandBuf bb;
  CigBuf cb;
  AlnOut ao;
  std::string out;
  // long reads
  std::vector<u64> anc;       // (rc<<63)|(rpos<<24)|qt  -- for grouping
  std::vector<i32> fsc, fpre;
  std::vector<u32> grp;
  std::vector<i64> isizes;
};

static Reference REF;
static Index IDX;
static Params PAR;

static inline int pack_read(const unsigned char* c, int L, std::vector<u64>& pk) {
  size_t nw = (size_t)(L / 32) + 3;
  pk.assign(nw, 0);
  for (int i = 0; i < L; i++) pk[i >> 5] |= ((u64)(c[i] & 3)) << ((i & 31) * 2);
  return L;
}

// Collect diagonal clusters for one read.
// Fills w.mins with every canonical k-mer of the read (dense seeding).
static void all_kmers(Work& w, const unsigned char* codes, int L, int k) {
  w.mins.clear();
  u64 kmask = (k >= 32) ? ~0ULL : ((1ULL << (2 * k)) - 1);
  u64 fk = 0, rk = 0;
  int len = 0;
  for (int i = 0; i < L; i++) {
    unsigned char c = codes[i];
    if (c > 3) { len = 0; fk = rk = 0; continue; }
    fk = ((fk << 2) | c) & kmask;
    rk = (rk >> 2) | ((u64)(3 - c) << (2 * (k - 1)));
    if (++len < k) continue;
    u64 key;
    u8 strand;
    if (fk < rk) { key = fk; strand = 0; }
    else if (rk < fk) { key = rk; strand = 1; }
    else continue;
    w.mins.push_back(Minim{hash64(key), (u32)(i - k + 1), strand});
  }
}

static void seed_clusters(Work& w, const unsigned char* codes, int L,
                          std::vector<Clu>& out, int diag_tol, bool dense) {
  out.clear();
  if (dense) {
    all_kmers(w, codes, L, PAR.k);
  } else {
    w.mins.clear();
    minimizers_codes(codes, L, PAR.k, PAR.w, [&](u64 h, u32 p, u8 s) {
      w.mins.push_back(Minim{h, p, s});
    });
  }
  if (w.mins.empty()) return;
  w.occ.clear();
  for (size_t i = 0; i < w.mins.size(); i++) {
    const Ent *b, *e;
    IDX.lookup(w.mins[i].h, &b, &e);
    u32 c = (u32)(e - b);
    if (c == 0) continue;
    w.occ.push_back({c, (u32)i});
  }
  std::sort(w.occ.begin(), w.occ.end());
  w.hits.clear();
  auto add_seed = [&](const Minim& m) {
    const Ent *b, *e;
    IDX.lookup(m.h, &b, &e);
    for (const Ent* p = b; p < e; p++) {
      i64 rp = (i64)(p->v >> 1);
      u8 rs = (u8)(p->v & 1);
      u8 rc = (rs != m.strand);
      i64 diag = rc ? (rp + (i64)m.pos + PAR.k - L) : (rp - (i64)m.pos);
      if (diag < -64) continue;
      if (diag + L > REF.total + 64) continue;
      u64 key = ((u64)rc << 63) | (((u64)(diag + 64) & 0xffffffffffULL) << 23) |
                (u64)(m.pos & 0x7fffff);
      w.hits.push_back(key);
    }
  };
  int budget = PAR.hit_budget;
  size_t used = 0;
  u32 min_occ = 0xffffffffu;
  for (auto& oc : w.occ) {
    if ((int)oc.first > PAR.max_occ) break;
    if ((int)oc.first > budget && !w.hits.empty()) break;
    budget -= (int)oc.first;
    add_seed(w.mins[oc.second]);
    if (oc.first < min_occ) min_occ = oc.first;
    used++;
    if (budget <= 0) break;
  }
  // A rare seed means every locus that carries it was enumerated, so a rival
  // placement would be visible.  Only when all usable seeds were repetitive
  // can the candidate list be missing the true locus.
  w.min_occ = (min_occ == 0xffffffffu) ? 1u : min_occ;
  if (used < w.occ.size() && min_occ > (u32)PAR.rare_occ) w.trunc = 1;
  if (w.hits.empty()) {
    // every seed sits in a repeat: take the least frequent ones anyway so the
    // read gets a placement (with a low MAPQ) instead of being dropped
    int lim = PAR.hit_budget * 8;
    w.trunc = 2;
    for (auto& oc : w.occ) {
      if ((int)w.hits.size() >= lim) break;
      if ((int)oc.first > lim) break;
      add_seed(w.mins[oc.second]);
    }
  }
  if (w.hits.empty()) return;
  std::sort(w.hits.begin(), w.hits.end());
  // group by (rc, diag) with tolerance
  size_t i = 0;
  while (i < w.hits.size()) {
    u8 rc = (u8)(w.hits[i] >> 63);
    i64 d0 = (i64)((w.hits[i] >> 23) & 0xffffffffffULL) - 64;
    size_t j = i + 1;
    i64 dprev = d0;
    i32 vote = 1;
    // mode of the diagonal inside the group
    i64 modal = d0, cur = d0;
    i32 curc = 1, modc = 1;
    while (j < w.hits.size()) {
      u8 rc2 = (u8)(w.hits[j] >> 63);
      i64 d = (i64)((w.hits[j] >> 23) & 0xffffffffffULL) - 64;
      if (rc2 != rc || d - dprev > diag_tol) break;
      if (d == cur) {
        curc++;
      } else {
        cur = d;
        curc = 1;
      }
      if (curc > modc) {
        modc = curc;
        modal = cur;
      }
      dprev = d;
      vote++;
      j++;
    }
    out.push_back(Clu{modal, vote, rc});
    i = j;
  }
  std::sort(out.begin(), out.end(), [](const Clu& a, const Clu& b) {
    return a.vote > b.vote;
  });
  if ((int)out.size() > PAR.max_cand) out.resize(PAR.max_cand);
}

// Evaluate one diagonal: ungapped first, banded DP if needed.
static bool eval_diag(Work& w, const unsigned char* fw, const unsigned char* rv,
                      const u64* fpk, const u64* rpk, int L, i64 diag, u8 rc,
                      bool allow_dp, Cand& out) {
  i64 cpos = diag;
  if (cpos < 0) cpos = 0;
  if (cpos >= REF.total) cpos = REF.total - 1;
  int ctg = REF.contig_of(cpos);
  i64 cs = REF.cstart[ctg], ce = REF.cstart[ctg + 1];
  const u64* qpk = rc ? rpk : fpk;
  const unsigned char* q = rc ? rv : fw;
  int ug_cap = (int)(0.30 * L) + 1;
  int nmm = 1 << 20;
  if (diag >= cs && diag + L <= ce) {
    nmm = count_mismatch(REF.pk.data(), (size_t)diag, qpk, 0, L, ug_cap);
  }
  int ok_mm = (int)(PAR.ug_ok * L) + 1;
  if (nmm <= ok_mm) {
    out.rs = diag;
    out.rspan = L;
    out.score = L * SC_MATCH + nmm * (SC_MISM - SC_MATCH);
    out.rc = rc;
    out.cigar.clear();
    cig_push(out.cigar, L, 'M');
    return true;
  }
  int best_ug = (nmm <= ug_cap) ? (L * SC_MATCH + nmm * (SC_MISM - SC_MATCH)) : NEG;
  if (allow_dp) {
    int W = PAR.band;
    i64 lo = diag - W, hi = diag + L + W;
    if (lo < cs) W = (int)(diag - cs);
    if (hi > ce) W = std::min(W, (int)(ce - diag - L));
    if (W > PAR.band) W = PAR.band;
    if (W >= 1 && diag - W >= 0 && diag + L + W <= REF.total) {
      if (band_align(q, L, REF.codes.data() + diag, W, w.bb, w.ao)) {
        if (w.ao.score > best_ug) {
          out.rs = diag + w.ao.dstart;
          out.rspan = w.ao.rspan;
          out.score = w.ao.score;
          out.rc = rc;
          out.cigar = w.ao.cigar;
          // keep inside the contig
          if (out.rs < cs || out.rs + out.rspan > ce) return false;
          return true;
        }
      }
    }
  }
  if (best_ug > NEG) {
    out.rs = diag;
    out.rspan = L;
    out.score = best_ug;
    out.rc = rc;
    out.cigar.clear();
    cig_push(out.cigar, L, 'M');
    return true;
  }
  return false;
}

static void map_single_pass(Work& w, const unsigned char* codes, int L,
                            std::vector<Cand>& cands, std::vector<Clu>& clus,
                            bool dense) {
  cands.clear();
  if (L < PAR.k + 2) return;
  w.trunc = 0;
  seed_clusters(w, codes, L, clus, PAR.diag_tol, dense);
  if (clus.empty()) return;
  w.rcc.resize(L);
  for (int i = 0; i < L; i++) {
    unsigned char c = codes[L - 1 - i];
    w.rcc[i] = (c > 3) ? 4 : (unsigned char)(3 - c);
  }
  pack_read(codes, L, w.rpk);
  pack_read(w.rcc.data(), L, w.rcpk);
  int ndp = 0;
  Cand tmp;
  int best = NEG;
  for (size_t i = 0; i < clus.size(); i++) {
    bool allow = false;
    if (ndp < PAR.max_dp) allow = true;
    if (allow) ndp++;
    tmp.score = NEG;
    tmp.vote = clus[i].vote;
    if (eval_diag(w, codes, w.rcc.data(), w.rpk.data(), w.rcpk.data(), L,
                  clus[i].diag, clus[i].rc, allow, tmp)) {
      tmp.vote = clus[i].vote;
      cands.push_back(tmp);
      if (tmp.score > best) best = tmp.score;
    }
  }
  std::sort(cands.begin(), cands.end(),
            [](const Cand& a, const Cand& b) { return a.score > b.score; });
  // drop near-duplicates
  size_t keep = 0;
  for (size_t i = 0; i < cands.size(); i++) {
    bool dup = false;
    for (size_t j = 0; j < keep; j++) {
      if (cands[j].rc == cands[i].rc &&
          std::llabs(cands[j].rs - cands[i].rs) < 32) {
        dup = true;
        break;
      }
    }
    if (!dup) {
      if (keep != i) cands[keep] = cands[i];
      keep++;
    }
    if (keep >= 16) break;
  }
  cands.resize(keep);
}

static void map_single(Work& w, const unsigned char* codes, int L,
                       std::vector<Cand>& cands, std::vector<Clu>& clus,
                       int& trunc, u32& mocc) {
  map_single_pass(w, codes, L, cands, clus, false);
  trunc = w.trunc;
  mocc = w.min_occ;
  int perfect = L * SC_MATCH;
  bool good = !cands.empty() && cands[0].score >= (int)(PAR.dense_at * perfect);
  if (!good) {
    // dense pass: every read k-mer, not just the read's minimizers
    std::vector<Cand> saved;
    saved.swap(cands);
    map_single_pass(w, codes, L, cands, clus, true);
    trunc = std::min(trunc, w.trunc);
    mocc = std::min(mocc, w.min_occ);
    if (cands.empty()) {
      cands.swap(saved);
    } else if (!saved.empty()) {
      for (auto& s : saved) {
        bool dup = false;
        for (auto& c : cands)
          if (c.rc == s.rc && std::llabs(c.rs - s.rs) < 32) { dup = true; break; }
        if (!dup) cands.push_back(s);
      }
      std::sort(cands.begin(), cands.end(),
                [](const Cand& a, const Cand& b) { return a.score > b.score; });
      if (cands.size() > 16) cands.resize(16);
    }
  }
}

// ------------------------------------------------------------- insert size
struct InsStat {
  double mu = 300, sd = 120;
  i64 lo = 50, hi = 800;
  bool ready = false;
  void set(double m, double s) {
    mu = m;
    sd = std::max(20.0, s);
    lo = (i64)std::max(1.0, mu - 5 * sd);
    hi = (i64)(mu + 5 * sd);
    ready = true;
  }
};
static InsStat INS;

static inline int mapq_calc(int s1, int s2, int L, int nnear) {
  int perfect = L * SC_MATCH;
  if (s1 <= 0) return 0;
  if (s2 < 0) s2 = 0;
  double f = (double)(s1 - s2) / (double)perfect;
  if (f < 0) f = 0;
  double q = 120.0 * f;
  if (q > 60) q = 60;
  double ident = (double)s1 / (double)perfect;
  if (ident < 0.55) q *= 0.4;
  else if (ident < 0.72) q *= 0.8;
  if (nnear > 1) q /= (double)nnear;
  int r = (int)(q + 0.5);
  if (r > 60) r = 60;
  if (r < 0) r = 0;
  return r;
}

// Scan a reference window for the best ungapped placement of a mate.
static bool rescue_scan(Work& w, int L, const u64* qpk, i64 from, i64 to, u8 rc,
                        const unsigned char* q, Cand& out) {
  if (from < 0) from = 0;
  if (to + L > REF.total) to = REF.total - L;
  if (to < from) return false;
  int bestmm = 1 << 20;
  i64 bestd = -1;
  int cap = (int)(0.22 * L) + 1;
  for (i64 d = from; d <= to; d++) {
    int mm = count_mismatch(REF.pk.data(), (size_t)d, qpk, 0, L, bestmm);
    if (mm < bestmm) {
      bestmm = mm;
      bestd = d;
      if (mm == 0) break;
    }
  }
  if (bestd < 0 || bestmm > cap) return false;
  int ctg = REF.contig_of(bestd);
  if (bestd < REF.cstart[ctg] || bestd + L > REF.cstart[ctg + 1]) return false;
  Cand c;
  if (!eval_diag(w, q, q, qpk, qpk, L, bestd, rc, true, c)) return false;
  c.rc = rc;
  c.vote = 0;
  out = c;
  return true;
}

struct PairOut {
  bool mapped[2] = {false, false};
  i64 rs[2] = {0, 0};
  int span[2] = {0, 0};
  int mapq[2] = {0, 0};
  u8 rc[2] = {0, 0};
  std::string cig[2];
  bool proper = false;
};

static inline i64 pair_tlen(const Cand& a, const Cand& b) {
  // a and b have opposite rc; the forward one is the left end
  if (a.rc == 0) return (b.rs + b.rspan) - a.rs;
  return (a.rs + a.rspan) - b.rs;
}

static void map_pair(Work& w, const unsigned char* s1, int L1,
                     const unsigned char* s2, int L2, PairOut& po,
                     bool collect_is) {
  int trunc1 = 0, trunc2 = 0;
  u32 mocc1 = 1, mocc2 = 1;
  map_single(w, s1, L1, w.c1, w.clus, trunc1, mocc1);
  map_single(w, s2, L2, w.c2, w.clus, trunc2, mocc2);
  // mate rescue when no decent proper pair is possible
  bool need_rescue = false;
  if (w.c1.empty() || w.c2.empty()) need_rescue = true;
  else {
    bool anyprop = false;
    for (size_t i = 0; i < w.c1.size() && !anyprop; i++)
      for (size_t j = 0; j < w.c2.size(); j++) {
        if (w.c1[i].rc == w.c2[j].rc) continue;
        i64 t = pair_tlen(w.c1[i], w.c2[j]);
        if (t >= INS.lo && t <= INS.hi) { anyprop = true; break; }
      }
    if (!anyprop) need_rescue = true;
  }
  if (need_rescue && !(w.c1.empty() && w.c2.empty())) {
    // rescue mate 2 from mate 1 anchors and vice versa
    for (int side = 0; side < 2; side++) {
      std::vector<Cand>& src = side == 0 ? w.c1 : w.c2;
      std::vector<Cand>& dst = side == 0 ? w.c2 : w.c1;
      const unsigned char* oth = side == 0 ? s2 : s1;
      int Lo = side == 0 ? L2 : L1;
      if (src.empty()) continue;
      if ((int)dst.size() > 6) continue;
      int ntry = std::min<size_t>(src.size(), 2);
      for (int t = 0; t < ntry; t++) {
        const Cand& a = src[t];
        u8 orc = a.rc ? 0 : 1;
        // build the other mate's sequence in the needed orientation
        w.rcc.resize(Lo);
        if (orc) {
          for (int i = 0; i < Lo; i++) {
            unsigned char c = oth[Lo - 1 - i];
            w.rcc[i] = (c > 3) ? 4 : (unsigned char)(3 - c);
          }
        } else {
          memcpy(w.rcc.data(), oth, Lo);
        }
        pack_read(w.rcc.data(), Lo, w.rpk);
        i64 from, to;
        if (a.rc == 0) {
          from = a.rs;
          to = a.rs + INS.hi - Lo;
        } else {
          from = a.rs + a.rspan - INS.hi;
          to = a.rs + a.rspan - Lo;
        }
        Cand got;
        if (rescue_scan(w, Lo, w.rpk.data(), from, to, orc, w.rcc.data(), got)) {
          bool dup = false;
          for (auto& c : dst)
            if (c.rc == got.rc && std::llabs(c.rs - got.rs) < 32) dup = true;
          if (!dup) dst.push_back(got);
        }
      }
    }
    std::sort(w.c1.begin(), w.c1.end(),
              [](const Cand& a, const Cand& b) { return a.score > b.score; });
    std::sort(w.c2.begin(), w.c2.end(),
              [](const Cand& a, const Cand& b) { return a.score > b.score; });
  }
  // best pair combination
  const int PAIR_BONUS = (int)(0.15 * (L1 + L2)) + 8;
  int bp = NEG, bi = -1, bj = -1;
  int bp2 = NEG;
  bool bprop = false;
  for (size_t i = 0; i < w.c1.size(); i++) {
    for (size_t j = 0; j < w.c2.size(); j++) {
      if (w.c1[i].rc == w.c2[j].rc) continue;
      int ct1 = REF.contig_of(w.c1[i].rs);
      int ct2 = REF.contig_of(w.c2[j].rs);
      if (ct1 != ct2) continue;
      i64 t = pair_tlen(w.c1[i], w.c2[j]);
      if (t < INS.lo || t > INS.hi) continue;
      double z = ((double)t - INS.mu) / INS.sd;
      int sc = w.c1[i].score + w.c2[j].score + PAIR_BONUS - (int)(0.5 * z * z);
      if (sc > bp) {
        bp2 = bp;
        bp = sc;
        bi = (int)i;
        bj = (int)j;
        bprop = true;
      } else if (sc > bp2) bp2 = sc;
    }
  }
  int s1best = w.c1.empty() ? NEG : w.c1[0].score;
  int s2best = w.c2.empty() ? NEG : w.c2[0].score;
  int indep = ((s1best > NEG) ? s1best : 0) + ((s2best > NEG) ? s2best : 0);
  if (!bprop || bp < indep) {
    // keep independent placements
    bi = w.c1.empty() ? -1 : 0;
    bj = w.c2.empty() ? -1 : 0;
    bprop = false;
  }
  // second-best score per mate at another locus
  auto second_of = [&](std::vector<Cand>& cs, int chosen, int& nnear) -> int {
    int s2 = NEG;
    nnear = 0;
    if (chosen < 0) return NEG;
    for (size_t i = 0; i < cs.size(); i++) {
      if ((int)i == chosen) continue;
      if (cs[i].rc == cs[chosen].rc &&
          std::llabs(cs[i].rs - cs[chosen].rs) < 100)
        continue;
      if (cs[i].score > s2) s2 = cs[i].score;
      if (cs[i].score >= cs[chosen].score - 2) nnear++;
    }
    return s2;
  };
  int nn1 = 0, nn2 = 0;
  int sec1 = second_of(w.c1, bi, nn1);
  int sec2 = second_of(w.c2, bj, nn2);
  po.proper = bprop;
  for (int m = 0; m < 2; m++) {
    int idx = m == 0 ? bi : bj;
    std::vector<Cand>& cs = m == 0 ? w.c1 : w.c2;
    int L = m == 0 ? L1 : L2;
    if (idx < 0 || cs.empty()) {
      po.mapped[m] = false;
      po.mapq[m] = 0;
      continue;
    }
    po.mapped[m] = true;
    po.rs[m] = cs[idx].rs;
    po.span[m] = cs[idx].rspan;
    po.rc[m] = cs[idx].rc;
    po.cig[m] = cs[idx].cigar;
    int sec = m == 0 ? sec1 : sec2;
    int nn = m == 0 ? nn1 : nn2;
    int q = mapq_calc(cs[idx].score, sec, L, nn + 1);
    if (bprop) {
      // the pair as a whole may be unique even if one mate is not
      int pq = mapq_calc(bp - PAIR_BONUS, bp2 > NEG ? bp2 - PAIR_BONUS : 0,
                         L1 + L2, 1);
      if (pq > q) q = (q + pq * 2) / 3;
      if (q > 60) q = 60;
    }
    int tr = m == 0 ? trunc1 : trunc2;
    u32 mo = m == 0 ? mocc1 : mocc2;
    if (tr == 1) {
      // the read sits in a repeat family of about mo copies and the list of
      // rivals is incomplete: the larger the family, the lower the ceiling
      int cap = (int)(PAR.cap_rep * 3.0 / (1.0 + log2((double)std::max(2u, mo))));
      if (cap < 1) cap = 1;
      if (cap > PAR.cap_rep) cap = PAR.cap_rep;
      if (q > cap) q = cap;
    }
    if (tr == 2 && q > PAR.cap_rep2) q = PAR.cap_rep2;
    po.mapq[m] = q;
  }
  if (collect_is && po.mapped[0] && po.mapped[1] && bprop && po.mapq[0] >= 30 &&
      po.mapq[1] >= 30) {
    i64 t = pair_tlen(w.c1[bi], w.c2[bj]);
    if (t > 0 && t < 5000) w.isizes.push_back(t);
  }
}

// ------------------------------------------------------------------ long reads
struct LChain {
  int score = 0;
  i64 rs = 0, re = 0;
  int qs = 0, qe = 0;
  u8 rc = 0;
  std::string cigar;
};

struct Anchor {
  i32 q;   // transformed query position (increases with ref)
  i64 r;
  u8 rc;
};

static void map_long(Work& w, const unsigned char* codes, int L, LChain& best,
                     int& mapq) {
  best.score = 0;
  mapq = 0;
  if (L < PAR.k + PAR.w) return;
  w.mins.clear();
  minimizers_codes(codes, L, PAR.k, PAR.w, [&](u64 h, u32 p, u8 s) {
    w.mins.push_back(Minim{h, p, s});
  });
  if (w.mins.size() < 3) return;
  w.occ.clear();
  for (size_t i = 0; i < w.mins.size(); i++) {
    const Ent *b, *e;
    IDX.lookup(w.mins[i].h, &b, &e);
    u32 c = (u32)(e - b);
    if (c == 0 || (int)c > PAR.max_occ) continue;
    w.occ.push_back({c, (u32)i});
  }
  if (w.occ.empty()) return;
  std::sort(w.occ.begin(), w.occ.end());
  std::vector<Anchor> anchors;
  anchors.reserve(4096);
  size_t budget = (size_t)PAR.hit_budget;
  for (auto& oc : w.occ) {
    if (anchors.size() >= budget) break;
    const Minim& m = w.mins[oc.second];
    const Ent *b, *e;
    IDX.lookup(m.h, &b, &e);
    for (const Ent* p = b; p < e; p++) {
      i64 rp = (i64)(p->v >> 1);
      u8 rs = (u8)(p->v & 1);
      u8 rc = (rs != m.strand);
      i32 qt = rc ? (i32)(L - (i32)m.pos - PAR.k) : (i32)m.pos;
      anchors.push_back(Anchor{qt, rp, rc});
    }
  }
  if (anchors.size() < 2) return;
  // group by (rc, diagonal) to limit chaining work
  std::vector<u64> keys(anchors.size());
  i64 tol = std::max<i64>(200, L / 8);
  for (size_t i = 0; i < anchors.size(); i++) {
    i64 d = anchors[i].r - anchors[i].q;
    keys[i] = ((u64)anchors[i].rc << 63) | (((u64)(d + (1 << 20)) & 0xffffffffffULL) << 23) |
              (u64)i;
  }
  std::sort(keys.begin(), keys.end());
  struct Grp { size_t b, e; i32 vote; };
  std::vector<Grp> grps;
  {
    size_t i = 0;
    while (i < keys.size()) {
      i64 dprev = (i64)((keys[i] >> 23) & 0xffffffffffULL);
      u8 rc = (u8)(keys[i] >> 63);
      size_t j = i + 1;
      while (j < keys.size()) {
        u8 rc2 = (u8)(keys[j] >> 63);
        i64 d = (i64)((keys[j] >> 23) & 0xffffffffffULL);
        if (rc2 != rc || d - dprev > tol) break;
        dprev = d;
        j++;
      }
      grps.push_back(Grp{i, j, (i32)(j - i)});
      i = j;
    }
  }
  std::sort(grps.begin(), grps.end(),
            [](const Grp& a, const Grp& b) { return a.vote > b.vote; });
  if (grps.size() > 10) grps.resize(10);
  std::vector<Anchor> ga;
  std::vector<i32> f, pre;
  int bestsc = 0, secondsc = 0;
  LChain cur;
  for (size_t gi = 0; gi < grps.size(); gi++) {
    if (grps[gi].vote < 2) continue;
    if (grps[gi].vote * PAR.k < bestsc / 4) break;
    ga.clear();
    for (size_t t = grps[gi].b; t < grps[gi].e; t++)
      ga.push_back(anchors[keys[t] & 0x7fffff]);
    std::sort(ga.begin(), ga.end(), [](const Anchor& a, const Anchor& b) {
      return a.r < b.r || (a.r == b.r && a.q < b.q);
    });
    int n = (int)ga.size();
    f.assign(n, PAR.k);
    pre.assign(n, -1);
    int lb = n > 4000 ? 16 : 40;
    int bi = 0;
    for (int i = 0; i < n; i++) {
      for (int j = i - 1; j >= 0 && j >= i - lb; j--) {
        i64 dr = ga[i].r - ga[j].r;
        i32 dq = ga[i].q - ga[j].q;
        if (dr > 20000) break;
        if (dq <= 0 || dq > 20000) continue;
        i64 gap = std::llabs(dr - (i64)dq);
        if (gap > 5000) continue;
        int ml = (int)std::min<i64>(std::min<i64>(dr, dq), PAR.k);
        int cost = 0;
        if (gap) cost = (int)(0.08 * gap + 0.5) + (int)(2.0 * log2((double)gap + 1.0));
        int sc = f[j] + ml - cost;
        if (sc > f[i]) {
          f[i] = sc;
          pre[i] = j;
        }
      }
      if (f[i] > f[bi]) bi = i;
    }
    if (n == 0) continue;
    if (f[bi] <= bestsc) {
      if (f[bi] > secondsc) secondsc = f[bi];
      continue;
    }
    // backtrack
    std::vector<int> path;
    for (int i = bi; i >= 0; i = pre[i]) path.push_back(i);
    std::reverse(path.begin(), path.end());
    secondsc = std::max(secondsc, bestsc);
    bestsc = f[bi];
    cur.score = f[bi];
    cur.rc = ga[path[0]].rc;
    cur.qs = ga[path[0]].q;
    cur.qe = ga[path.back()].q + PAR.k;
    cur.rs = ga[path[0]].r;
    cur.re = ga[path.back()].r + PAR.k;
    // build the CIGAR from the anchor path
    cur.cigar.clear();
    {
      int ctg = REF.contig_of(cur.rs);
      i64 cs = REF.cstart[ctg], ce = REF.cstart[ctg + 1];
      // merge anchors into monotone blocks
      struct Blk { int q; i64 r; int len; };
      std::vector<Blk> blk;
      for (size_t t = 0; t < path.size(); t++) {
        const Anchor& a = ga[path[t]];
        if (a.r < cs || a.r + PAR.k > ce) continue;  // stay inside one contig
        if (blk.empty()) {
          blk.push_back(Blk{a.q, a.r, PAR.k});
          continue;
        }
        Blk& lb2 = blk.back();
        i64 qend = lb2.q + lb2.len, rend = lb2.r + lb2.len;
        if (a.r - lb2.r == (i64)(a.q - lb2.q) && a.q <= qend && a.q + PAR.k > qend) {
          int ext = (int)(a.q + PAR.k - qend);
          lb2.len += ext;
        } else if (a.q >= qend && a.r >= rend) {
          blk.push_back(Blk{a.q, a.r, PAR.k});
        }
      }
      if (blk.empty()) continue;
      i64 rstart = blk[0].r;
      int qstart = blk[0].q;
      int lead = qstart;
      i64 room = rstart - cs;
      int lead_m = (int)std::min<i64>(lead, room);
      int lead_s = lead - lead_m;
      rstart -= lead_m;
      CigBuf& cb = w.cb;
      cb.clear();
      cb.push(lead_s, 'S');
      i64 span = 0;
      int qcov = 0;
      cb.push(lead_m, 'M');
      span += lead_m;
      qcov += lead_m;
      for (size_t t = 0; t < blk.size(); t++) {
        if (t > 0) {
          int dq = blk[t].q - (blk[t - 1].q + blk[t - 1].len);
          i64 dr = blk[t].r - (blk[t - 1].r + blk[t - 1].len);
          int common = (int)std::min<i64>(dq, dr);
          if (common > 0) {
            cb.push(common, 'M');
            span += common;
            qcov += common;
          }
          if (dq > common) {
            cb.push(dq - common, 'I');
            qcov += dq - common;
          }
          if (dr > common) {
            cb.push((int)(dr - common), 'D');
            span += dr - common;
          }
        }
        cb.push(blk[t].len, 'M');
        span += blk[t].len;
        qcov += blk[t].len;
      }
      int tail = L - (blk.back().q + blk.back().len);
      i64 rend2 = rstart + span;
      int tail_m = (int)std::min<i64>(tail, ce - rend2);
      int tail_s = tail - tail_m;
      cb.push(tail_m, 'M');
      span += tail_m;
      qcov += tail_m;
      cb.push(tail_s, 'S');
      if (qcov + lead_s + tail_s != L) {
        cur.cigar.clear();
        continue;
      }
      for (auto& op : cb.ops) cig_push(cur.cigar, op.first, op.second);
      cur.rs = rstart;
      cur.re = rstart + span;
    }
    best = cur;
  }
  if (best.cigar.empty()) {
    best.score = 0;
    return;
  }
  int perfect = L;
  double f1 = (double)(bestsc - secondsc) / (double)std::max(bestsc, 1);
  double q = 60.0 * f1;
  double cov = (double)bestsc / (double)perfect;
  if (cov < 0.10) q *= 0.5;
  if (q > 60) q = 60;
  if (q < 0) q = 0;
  mapq = (int)(q + 0.5);
}

// ---------------------------------------------------------------------- output
static std::mutex OUTMU;
static FILE* OUTF = nullptr;

static void flush_out(std::string& s) {
  if (s.empty()) return;
  std::lock_guard<std::mutex> g(OUTMU);
  fwrite(s.data(), 1, s.size(), OUTF);
  s.clear();
}

static void emit_unmapped(std::string& o, const char* nm, int nl, int flag) {
  o.append(nm, nl);
  o.append("\t");
  char tmp[32];
  int n = snprintf(tmp, sizeof tmp, "%d", flag);
  o.append(tmp, n);
  o.append("\t*\t0\t0\t*\t*\t0\t0\t*\t*\n");
}

static void emit_mapped(std::string& o, const char* nm, int nl, int flag, i64 rs,
                        int mapq, const std::string& cigar, const char* rnext,
                        i64 pnext) {
  int ctg = REF.contig_of(rs);
  i64 off = rs - REF.cstart[ctg] + 1;
  o.append(nm, nl);
  char tmp[64];
  int n = snprintf(tmp, sizeof tmp, "\t%d\t", flag);
  o.append(tmp, n);
  o.append(REF.cname[ctg]);
  n = snprintf(tmp, sizeof tmp, "\t%lld\t%d\t", (long long)off, mapq);
  o.append(tmp, n);
  o.append(cigar);
  o.append("\t");
  o.append(rnext);
  n = snprintf(tmp, sizeof tmp, "\t%lld\t0\t*\t*\n", (long long)pnext);
  o.append(tmp, n);
}

// ------------------------------------------------------------------------ main
static std::string gzcat_cmd(const std::string& dir, const std::string& path) {
  const char* py = getenv("FERRITE_PYTHON");
  if (!py || !*py) py = "python3";
  return std::string(py) + " -I -u \"" + dir + "/gzcat.py\" \"" + path + "\"";
}

struct Job {
  Batch* b;
};

int main(int argc, char** argv) {
  if (argc < 5) {
    fprintf(stderr, "usage: ferrite <ref.fa> <manifest.tsv> <out.sam> <threads> [srcdir]\n");
    return 2;
  }
  const char* refp = argv[1];
  const char* manp = argv[2];
  const char* outp = argv[3];
  int nthreads = atoi(argv[4]);
  if (nthreads < 1) nthreads = 1;
  std::string srcdir = (argc > 5) ? argv[5] : ".";
  PAR.threads = nthreads;

  // manifest
  std::string tech;
  std::vector<std::string> files;
  std::string mandir = ".";
  {
    std::string mp(manp);
    size_t sl = mp.find_last_of('/');
    if (sl != std::string::npos) mandir = mp.substr(0, sl);
    FILE* f = fopen(manp, "r");
    if (!f) { fprintf(stderr, "ferrite: cannot open %s\n", manp); return 1; }
    char line[65536];
    bool first = true;
    while (fgets(line, sizeof line, f)) {
      std::string s(line);
      while (!s.empty() && (s.back() == '\n' || s.back() == '\r')) s.pop_back();
      if (s.empty()) continue;
      if (first) { first = false; if (s.substr(0, 6) == "sample") continue; }
      std::vector<std::string> col;
      size_t p = 0;
      while (true) {
        size_t t = s.find('\t', p);
        if (t == std::string::npos) { col.push_back(s.substr(p)); break; }
        col.push_back(s.substr(p, t - p));
        p = t + 1;
      }
      if (col.size() < 3) continue;
      tech = col[1];
      std::string fl = col[2];
      size_t q = 0;
      while (true) {
        size_t t = fl.find(',', q);
        std::string one = (t == std::string::npos) ? fl.substr(q) : fl.substr(q, t - q);
        if (!one.empty()) {
          if (one[0] != '/') one = mandir + "/" + one;
          files.push_back(one);
        }
        if (t == std::string::npos) break;
        q = t + 1;
      }
      break;
    }
    fclose(f);
  }
  if (files.empty()) { fprintf(stderr, "ferrite: no read files in manifest\n"); return 1; }
  for (auto& ch : tech) ch = (char)tolower((unsigned char)ch);
  // two read files means paired mates; the technology picks the seed shape
  bool paired = (files.size() >= 2);
  if (tech == "ont" || tech == "nanopore") PAR.tech = 1;
  else if (tech == "hifi" || tech == "pacbio" || tech == "pb" || tech == "clr")
    PAR.tech = 2;
  else PAR.tech = 0;
  if (paired) PAR.tech = 0;
  if (PAR.tech == 1) {
    PAR.k = 15; PAR.w = 10; PAR.max_occ = 1000; PAR.hit_budget = 20000;
  } else if (PAR.tech == 2) {
    PAR.k = 19; PAR.w = 10; PAR.max_occ = 1000; PAR.hit_budget = 20000;
  }

  // development overrides
  auto envi = [](const char* n, int& v) {
    const char* s = getenv(n);
    if (s && *s) v = atoi(s);
  };
  auto envd = [](const char* n, double& v) {
    const char* s = getenv(n);
    if (s && *s) v = atof(s);
  };
  envi("FER_K", PAR.k);
  envi("FER_W", PAR.w);
  envi("FER_MAXDP", PAR.max_dp);
  envi("FER_BAND", PAR.band);
  envi("FER_MAXOCC", PAR.max_occ);
  envi("FER_BUDGET", PAR.hit_budget);
  envi("FER_MAXCAND", PAR.max_cand);
  envi("FER_CAPREP", PAR.cap_rep);
  envi("FER_RARE", PAR.rare_occ);
  envi("FER_CAPREP2", PAR.cap_rep2);
  envd("FER_UGOK", PAR.ug_ok);
  envd("FER_DENSE", PAR.dense_at);

  fprintf(stderr,"[ferrite] k=%d w=%d dense=%.2f maxdp=%d band=%d occ=%d budget=%d ugok=%.3f\n",PAR.k,PAR.w,PAR.dense_at,PAR.max_dp,PAR.band,PAR.max_occ,PAR.hit_budget,PAR.ug_ok);
  double t0 = (double)clock();
  if (!load_reference(refp, REF)) {
    fprintf(stderr, "ferrite: cannot read reference %s\n", refp);
    return 1;
  }
  fprintf(stderr, "[ferrite] reference %lld bp in %zu contigs\n", (long long)REF.total,
          REF.cname.size());
  build_index(REF, IDX, PAR.k, PAR.w, nthreads);
  fprintf(stderr, "[ferrite] index: %zu minimizers (k=%d w=%d)\n", IDX.ents.size(),
          PAR.k, PAR.w);
  (void)t0;

  OUTF = fopen(outp, "wb");
  if (!OUTF) { fprintf(stderr, "ferrite: cannot write %s\n", outp); return 1; }
  {
    std::string hdr = "@HD\tVN:1.6\tSO:unsorted\n";
    for (size_t i = 0; i < REF.cname.size(); i++) {
      char tmp[64];
      hdr += "@SQ\tSN:" + REF.cname[i] + "\tLN:";
      snprintf(tmp, sizeof tmp, "%lld\n", (long long)(REF.cstart[i + 1] - REF.cstart[i]));
      hdr += tmp;
    }
    hdr += "@PG\tID:ferrite\tPN:ferrite\tVN:0.1.0\n";
    fwrite(hdr.data(), 1, hdr.size(), OUTF);
  }

  std::vector<Work> works(nthreads);
  const int BATCH = 20000;

  if (paired) {
    if (files.size() < 2) { fprintf(stderr, "ferrite: illumina needs two files\n"); return 1; }
    Fq f1, f2;
    f1.open_cmd(gzcat_cmd(srcdir, files[0]));
    f2.open_cmd(gzcat_cmd(srcdir, files[1]));
    // ---- insert size estimation on the first chunk
    Batch probe;
    {
      char *n1, *s1, *n2, *s2;
      int nl1, sl1, nl2, sl2;
      int cnt = 0;
      while (cnt < 30000 && f1.record(n1, nl1, s1, sl1) && f2.record(n2, nl2, s2, sl2)) {
        probe.add(n1, nl1, s1, sl1);
        probe.add(n2, nl2, s2, sl2);
        cnt++;
      }
      INS.set(300, 150);
      INS.lo = 1; INS.hi = 3000;
      std::vector<std::vector<i64>> coll(nthreads);
      parallel_for((size_t)(probe.n / 2), nthreads, [&](size_t i, int t) {
        Work& w = works[t];
        PairOut po;
        w.isizes.clear();
        map_pair(w, probe.sbuf.data() + probe.soff[2 * i], (int)probe.slen[2 * i],
                 probe.sbuf.data() + probe.soff[2 * i + 1], (int)probe.slen[2 * i + 1],
                 po, true);
        if (!w.isizes.empty()) {
          coll[t].insert(coll[t].end(), w.isizes.begin(), w.isizes.end());
          w.isizes.clear();
        }
      });
      std::vector<i64> all;
      for (auto& c : coll) all.insert(all.end(), c.begin(), c.end());
      if (all.size() > 200) {
        std::sort(all.begin(), all.end());
        size_t lo = all.size() / 20, hi = all.size() - all.size() / 20;
        double s = 0, s2v = 0;
        size_t n = 0;
        for (size_t i = lo; i < hi; i++) { s += (double)all[i]; n++; }
        double mu = s / (double)n;
        for (size_t i = lo; i < hi; i++) {
          double d = (double)all[i] - mu;
          s2v += d * d;
        }
        double sd = sqrt(s2v / (double)n);
        INS.set(mu, sd);
        fprintf(stderr, "[ferrite] insert size %.0f +- %.0f (n=%zu)\n", mu, sd, all.size());
      } else {
        INS.set(350, 150);
      }
    }
    // ---- main loop: a reader thread feeds worker threads
    std::mutex mu;
    std::condition_variable cv_full, cv_empty;
    std::deque<Batch*> queue;
    bool done = false;
    const size_t QMAX = (size_t)nthreads * 2 + 2;
    std::vector<std::thread> workers;
    for (int t = 0; t < nthreads; t++) {
      workers.emplace_back([&, t]() {
        Work& w = works[t];
        PairOut po;
        for (;;) {
          Batch* b = nullptr;
          {
            std::unique_lock<std::mutex> lk(mu);
            cv_empty.wait(lk, [&] { return !queue.empty() || done; });
            if (queue.empty()) {
              if (done) break;
              continue;
            }
            b = queue.front();
            queue.pop_front();
            cv_full.notify_one();
          }
          w.out.clear();
          int np = b->n / 2;
          for (int i = 0; i < np; i++) {
            const unsigned char* a = b->sbuf.data() + b->soff[2 * i];
            const unsigned char* c = b->sbuf.data() + b->soff[2 * i + 1];
            int La = (int)b->slen[2 * i], Lc = (int)b->slen[2 * i + 1];
            map_pair(w, a, La, c, Lc, po, false);
            for (int m = 0; m < 2; m++) {
              const char* nm = b->nbuf.data() + b->noff[2 * i + m];
              int nl = (int)b->nlen[2 * i + m];
              int om = 1 - m;
              int flag = 0x1 | (m == 0 ? 0x40 : 0x80);
              if (!po.mapped[m]) {
                flag |= 0x4;
                if (po.mapped[om] && po.rc[om]) flag |= 0x20;
                if (!po.mapped[om]) flag |= 0x8;
                emit_unmapped(w.out, nm, nl, flag);
                continue;
              }
              if (po.rc[m]) flag |= 0x10;
              if (po.mapped[om]) {
                if (po.rc[om]) flag |= 0x20;
              } else flag |= 0x8;
              if (po.proper) flag |= 0x2;
              i64 pn = 0;
              const char* rnext = "*";
              if (po.mapped[om]) {
                int ctg = REF.contig_of(po.rs[om]);
                pn = po.rs[om] - REF.cstart[ctg] + 1;
                rnext = "=";
              }
              emit_mapped(w.out, nm, nl, flag, po.rs[m], po.mapq[m], po.cig[m], rnext, pn);
            }
          }
          flush_out(w.out);
          {
            std::unique_lock<std::mutex> lk(mu);
            b->clear();
            delete b;
          }
        }
      });
    }
    // reader: first replay the probe batch, then the rest
    auto push = [&](Batch* b) {
      std::unique_lock<std::mutex> lk(mu);
      cv_full.wait(lk, [&] { return queue.size() < QMAX; });
      queue.push_back(b);
      cv_empty.notify_one();
    };
    {
      Batch* b = new Batch();
      *b = probe;
      probe.clear();
      push(b);
    }
    for (;;) {
      Batch* b = new Batch();
      char *n1, *s1, *n2, *s2;
      int nl1, sl1, nl2, sl2;
      int cnt = 0;
      while (cnt < BATCH && f1.record(n1, nl1, s1, sl1) && f2.record(n2, nl2, s2, sl2)) {
        b->add(n1, nl1, s1, sl1);
        b->add(n2, nl2, s2, sl2);
        cnt++;
      }
      if (cnt == 0) { delete b; break; }
      push(b);
    }
    {
      std::unique_lock<std::mutex> lk(mu);
      done = true;
      cv_empty.notify_all();
    }
    for (auto& t : workers) t.join();
    f1.close();
    f2.close();
  } else {
    // ------------------------------------------------------------ long reads
    std::mutex mu;
    std::condition_variable cv_full, cv_empty;
    std::deque<Batch*> queue;
    bool done = false;
    const size_t QMAX = (size_t)nthreads * 2 + 2;
    std::vector<std::thread> workers;
    for (int t = 0; t < nthreads; t++) {
      workers.emplace_back([&, t]() {
        Work& w = works[t];
        for (;;) {
          Batch* b = nullptr;
          {
            std::unique_lock<std::mutex> lk(mu);
            cv_empty.wait(lk, [&] { return !queue.empty() || done; });
            if (queue.empty()) {
              if (done) break;
              continue;
            }
            b = queue.front();
            queue.pop_front();
            cv_full.notify_one();
          }
          w.out.clear();
          for (int i = 0; i < b->n; i++) {
            const unsigned char* s = b->sbuf.data() + b->soff[i];
            int L = (int)b->slen[i];
            const char* nm = b->nbuf.data() + b->noff[i];
            int nl = (int)b->nlen[i];
            LChain best;
            int mapq = 0;
            map_long(w, s, L, best, mapq);
            if (best.cigar.empty()) {
              emit_unmapped(w.out, nm, nl, 0x4);
            } else {
              int flag = best.rc ? 0x10 : 0;
              emit_mapped(w.out, nm, nl, flag, best.rs, mapq, best.cigar, "*", 0);
            }
          }
          flush_out(w.out);
          delete b;
        }
      });
    }
    Fq fr;
    fr.open_cmd(gzcat_cmd(srcdir, files[0]));
    auto push = [&](Batch* b) {
      std::unique_lock<std::mutex> lk(mu);
      cv_full.wait(lk, [&] { return queue.size() < QMAX; });
      queue.push_back(b);
      cv_empty.notify_one();
    };
    for (;;) {
      Batch* b = new Batch();
      char *nm, *sq;
      int nl, sl;
      size_t bases = 0;
      int cnt = 0;
      while (bases < (size_t)4 << 20 && cnt < 4096 && fr.record(nm, nl, sq, sl)) {
        b->add(nm, nl, sq, sl);
        bases += (size_t)sl;
        cnt++;
      }
      if (cnt == 0) { delete b; break; }
      push(b);
    }
    {
      std::unique_lock<std::mutex> lk(mu);
      done = true;
      cv_empty.notify_all();
    }
    for (auto& t : workers) t.join();
    fr.close();
  }
  fclose(OUTF);
  fprintf(stderr, "[ferrite] done\n");
  return 0;
}
