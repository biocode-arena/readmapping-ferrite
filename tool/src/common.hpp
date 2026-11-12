// Ferrite: shared pieces -- 2-bit packing, hashing, minimizers, reference index.
#pragma once
#include <algorithm>
#include <atomic>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <thread>
#include <vector>

typedef uint64_t u64;
typedef uint32_t u32;
typedef uint16_t u16;
typedef int64_t i64;
typedef int32_t i32;
typedef uint8_t u8;

static inline u64 hash64(u64 x) {
  x = (~x + (x << 21));
  x = x ^ (x >> 24);
  x = (x + (x << 3)) + (x << 8);
  x = x ^ (x >> 14);
  x = (x + (x << 2)) + (x << 4);
  x = x ^ (x >> 28);
  x = x + (x << 31);
  return x;
}

// ---------------------------------------------------------------- parallel for
template <class F>
void parallel_for(size_t n, int nthreads, F fn) {
  if (nthreads <= 1 || n <= 1) {
    for (size_t i = 0; i < n; i++) fn(i, 0);
    return;
  }
  std::atomic<size_t> next(0);
  std::vector<std::thread> th;
  for (int t = 0; t < nthreads; t++) {
    th.emplace_back([&, t]() {
      for (;;) {
        size_t i = next.fetch_add(1);
        if (i >= n) break;
        fn(i, t);
      }
    });
  }
  for (auto& x : th) x.join();
}

// ------------------------------------------------------------- 2-bit sequences
// Packed 2 bits per base, little-endian within 64-bit words.
static inline void pack_put(u64* w, size_t i, u64 base) {
  w[i >> 5] |= (base & 3ULL) << ((i & 31) * 2);
}
// Load up to 32 bases starting at base index i (array must be padded).
static inline u64 pack_load(const u64* w, size_t i) {
  size_t word = i >> 5;
  unsigned off = (unsigned)(i & 31) * 2;
  u64 lo = w[word] >> off;
  if (off) lo |= w[word + 1] << (64 - off);
  return lo;
}

static inline unsigned char base_code(char c) {
  switch (c) {
    case 'A': case 'a': return 0;
    case 'C': case 'c': return 1;
    case 'G': case 'g': return 2;
    case 'T': case 't': return 3;
    default: return 4;
  }
}

// Count mismatching bases over len positions between two packed sequences.
static inline int count_mismatch(const u64* a, size_t ai, const u64* b, size_t bi,
                                 int len, int cap) {
  int mm = 0;
  int i = 0;
  while (i < len) {
    int n = len - i;
    if (n > 32) n = 32;
    u64 x = pack_load(a, ai + i) ^ pack_load(b, bi + i);
    if (n < 32) x &= (1ULL << (2 * n)) - 1;
    x = (x | (x >> 1)) & 0x5555555555555555ULL;
    mm += __builtin_popcountll(x);
    if (mm > cap) return mm;
    i += n;
  }
  return mm;
}

// ------------------------------------------------------------------ minimizers
struct Minim {
  u64 h;
  u32 pos;  // start of the k-mer
  u8 strand;
};

// Emit minimizers of seq[0..n) given as base codes (4 = ambiguous).
// Appends (hash, position, strand) to out.
template <class Sink>
void minimizers_codes(const unsigned char* seq, int n, int k, int w, Sink sink) {
  if (n < k) return;
  u64 kmask = (k >= 32) ? ~0ULL : ((1ULL << (2 * k)) - 1);
  u64 fk = 0, rk = 0;
  int len = 0;
  // circular buffer of the last w candidates
  u64 bh[64];
  u32 bp[64];
  u8 bs[64];
  for (int i = 0; i < w; i++) bh[i] = ~0ULL;
  int nfill = 0, minidx = 0, slot = 0;
  u32 last_emitted = 0xffffffffu;
  for (int i = 0; i < n; i++) {
    unsigned char c = seq[i];
    if (c > 3) {
      len = 0;
      fk = rk = 0;
      nfill = 0;
      slot = 0;
      for (int j = 0; j < w; j++) bh[j] = ~0ULL;
      minidx = 0;
      continue;
    }
    fk = ((fk << 2) | c) & kmask;
    rk = (rk >> 2) | ((u64)(3 - c) << (2 * (k - 1)));
    if (++len < k) continue;
    u64 key;
    u8 strand;
    if (fk < rk) {
      key = fk;
      strand = 0;
    } else if (rk < fk) {
      key = rk;
      strand = 1;
    } else {
      continue;  // palindrome: ambiguous strand
    }
    u64 h = hash64(key);
    u32 p = (u32)(i - k + 1);
    bool overwrote_min = (slot == minidx && nfill >= w);
    bh[slot] = h;
    bp[slot] = p;
    bs[slot] = strand;
    if (nfill < w) nfill++;
    if (overwrote_min) {
      minidx = 0;
      for (int j = 1; j < w; j++)
        if (bh[j] < bh[minidx]) minidx = j;
    } else if (h <= bh[minidx]) {
      minidx = slot;
    }
    slot = (slot + 1 == w) ? 0 : slot + 1;
    if (nfill >= w) {
      if (bp[minidx] != last_emitted) {
        last_emitted = bp[minidx];
        sink(bh[minidx], bp[minidx], bs[minidx]);
      }
    }
  }
}

// -------------------------------------------------------------------- the index
struct Ent {
  u64 k;
  u32 v;  // (pos << 1) | strand
} __attribute__((packed));

struct Reference {
  std::vector<u64> pk;              // packed 2-bit bases
  std::vector<unsigned char> codes; // base codes, 4 for N (kept: needed for build)
  std::vector<i64> cstart;          // contig start offsets, size nctg+1
  std::vector<std::string> cname;
  i64 total = 0;

  int contig_of(i64 pos) const {
    int lo = 0, hi = (int)cname.size() - 1;
    while (lo < hi) {
      int mid = (lo + hi + 1) >> 1;
      if (cstart[mid] <= pos) lo = mid; else hi = mid - 1;
    }
    return lo;
  }
};

struct Index {
  int k = 20, w = 11;
  int bbits = 0;
  std::vector<Ent> ents;
  std::vector<u32> bstart;  // size (1<<bbits)+1

  inline u32 bucket(u64 h) const { return (u32)(h >> (64 - bbits)); }

  // Returns the range of entries with key == h.
  inline void lookup(u64 h, const Ent** beg, const Ent** end) const {
    u32 b = bucket(h);
    const Ent* lo = ents.data() + bstart[b];
    const Ent* hi = ents.data() + bstart[b + 1];
    // binary search
    while (lo < hi) {
      const Ent* mid = lo + (hi - lo) / 2;
      if (mid->k < h) lo = mid + 1; else hi = mid;
    }
    const Ent* s = lo;
    const Ent* e2 = ents.data() + bstart[b + 1];
    const Ent* e = s;
    while (e < e2 && e->k == h) e++;
    *beg = s;
    *end = e;
  }
};

bool load_reference(const char* path, Reference& ref);
void build_index(const Reference& ref, Index& idx, int k, int w, int nthreads);
