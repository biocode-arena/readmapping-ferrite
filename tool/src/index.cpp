// Ferrite: reference loading and minimizer index construction.
#include "common.hpp"

bool load_reference(const char* path, Reference& ref) {
  FILE* f = fopen(path, "rb");
  if (!f) return false;
  const size_t CH = 1 << 22;
  std::vector<char> buf(CH);
  std::string name;
  bool in_header = false;
  ref.codes.reserve(1 << 22);
  size_t got;
  bool started = false;
  while ((got = fread(buf.data(), 1, CH, f)) > 0) {
    for (size_t i = 0; i < got; i++) {
      char c = buf[i];
      if (in_header) {
        if (c == '\n') {
          in_header = false;
          // trim at whitespace
          size_t sp = name.find_first_of(" \t\r");
          if (sp != std::string::npos) name.resize(sp);
          ref.cname.push_back(name);
          ref.cstart.push_back((i64)ref.codes.size());
          name.clear();
        } else {
          name.push_back(c);
        }
        continue;
      }
      if (c == '>') {
        in_header = true;
        started = true;
        continue;
      }
      if (c == '\n' || c == '\r' || c == ' ' || c == '\t') continue;
      if (!started) continue;
      ref.codes.push_back(base_code(c));
    }
  }
  fclose(f);
  if (ref.cname.empty()) return false;
  ref.total = (i64)ref.codes.size();
  ref.cstart.push_back(ref.total);
  size_t nw = (size_t)(ref.total / 32) + 4;
  ref.pk.assign(nw, 0);
  for (i64 i = 0; i < ref.total; i++) {
    unsigned char c = ref.codes[i];
    pack_put(ref.pk.data(), (size_t)i, c & 3);
  }
  return true;
}

void build_index(const Reference& ref, Index& idx, int k, int w, int nthreads) {
  idx.k = k;
  idx.w = w;
  // Split the genome into chunks aligned to contig borders where possible.
  const i64 CHUNK = 1 << 22;
  struct Job { i64 ps, pe, lo, hi; };
  std::vector<Job> jobs;
  for (size_t c = 0; c + 1 < ref.cstart.size(); c++) {
    i64 s = ref.cstart[c], e = ref.cstart[c + 1];
    if (e - s <= 0) continue;
    for (i64 p = s; p < e; p += CHUNK) {
      i64 q = std::min(e, p + CHUNK);
      i64 ps = std::max(s, p - (i64)(k + w) * 2);
      i64 pe = std::min(e, q + (i64)(k + w) * 2);
      jobs.push_back({ps, pe, p, q});
    }
  }
  int nt = nthreads;
  std::vector<std::vector<Ent>> parts(jobs.size());
  parallel_for(jobs.size(), nt, [&](size_t ji, int) {
    i64 b = jobs[ji].ps, e = jobs[ji].pe;
    i64 lo = jobs[ji].lo, hi = jobs[ji].hi;
    std::vector<Ent>& out = parts[ji];
    out.reserve((size_t)((hi - lo) / w + 16));
    const unsigned char* seq = ref.codes.data() + b;
    int n = (int)(e - b);
    minimizers_codes(seq, n, k, w, [&](u64 h, u32 p, u8 s) {
      i64 abs = b + (i64)p;
      if (abs < lo || abs >= hi) return;
      out.push_back(Ent{h, (u32)((abs << 1) | s)});
    });
  });
  size_t total = 0;
  for (auto& p : parts) total += p.size();
  // bucket by top 8 bits, then sort each bucket
  const int PB = 8, NPB = 1 << PB;
  std::vector<std::vector<size_t>> cnt(parts.size());
  parallel_for(parts.size(), nt, [&](size_t ji, int) {
    cnt[ji].assign(NPB, 0);
    for (auto& e : parts[ji]) cnt[ji][e.k >> (64 - PB)]++;
  });
  std::vector<size_t> pstart(NPB + 1, 0);
  for (int b = 0; b < NPB; b++) {
    size_t s = 0;
    for (size_t j = 0; j < parts.size(); j++) s += cnt[j][b];
    pstart[b + 1] = pstart[b] + s;
  }
  // per-(part,bucket) write offsets
  std::vector<std::vector<size_t>> off(parts.size());
  {
    std::vector<size_t> cur(NPB);
    for (int b = 0; b < NPB; b++) cur[b] = pstart[b];
    for (size_t j = 0; j < parts.size(); j++) {
      off[j].assign(NPB, 0);
      for (int b = 0; b < NPB; b++) {
        off[j][b] = cur[b];
        cur[b] += cnt[j][b];
      }
    }
  }
  idx.ents.resize(total);
  parallel_for(parts.size(), nt, [&](size_t ji, int) {
    std::vector<size_t> cur = off[ji];
    for (auto& e : parts[ji]) idx.ents[cur[e.k >> (64 - PB)]++] = e;
    parts[ji].clear();
    parts[ji].shrink_to_fit();
  });
  parallel_for(NPB, nt, [&](size_t b, int) {
    std::sort(idx.ents.begin() + pstart[b], idx.ents.begin() + pstart[b + 1],
              [](const Ent& a, const Ent& c) { return a.k < c.k; });
  });
  // bucket table
  int bb = 10;
  while ((1u << bb) < total / 2 && bb < 25) bb++;
  if (bb < PB) bb = PB;
  idx.bbits = bb;
  size_t nb = ((size_t)1 << bb);
  idx.bstart.assign(nb + 1, 0);
  for (size_t i = 0; i < total; i++) idx.bstart[(size_t)(idx.ents[i].k >> (64 - bb))]++;
  u32 acc = 0;
  for (size_t b = 0; b < nb; b++) {
    u32 c = idx.bstart[b];
    idx.bstart[b] = acc;
    acc += c;
  }
  idx.bstart[nb] = acc;
}
