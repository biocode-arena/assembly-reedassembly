// nbb metagenome assembler: canonical de Bruijn graph over solid k-mers,
// substitution-based read correction, singleton bridging and unitig output.
//
// usage: asm <manifest.tsv> <out.fa> <threads>
// env:   NBB_K (k-mer size, default 31), NBB_T (solid threshold, default 2),
//        NBB_CORR (correction rounds, default 1), NBB_BRIDGE (max bridge
//        length in k-mers), NBB_MINLEN (minimum contig length, default 500)

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <string>
#include <thread>
#include <vector>

typedef uint64_t u64;
typedef uint32_t u32;
typedef uint8_t u8;

static double now_s() {
  using namespace std::chrono;
  static auto t0 = steady_clock::now();
  return duration<double>(steady_clock::now() - t0).count();
}

#define LOG(...)                                   \
  do {                                             \
    fprintf(stderr, "[%7.1fs] ", now_s());         \
    fprintf(stderr, __VA_ARGS__);                  \
    fprintf(stderr, "\n");                         \
  } while (0)

// ---------------------------------------------------------------- reads

struct ReadSet {
  std::string seq;       // one byte per base: 0..3 = ACGT, 4 = other
  std::vector<u64> off;  // read i = seq[off[i], off[i+1])
  ReadSet() { off.push_back(0); }
};

static bool ends_with(const std::string& s, const std::string& suf) {
  return s.size() >= suf.size() && s.compare(s.size() - suf.size(), suf.size(), suf) == 0;
}

static bool has_command(const char* name) {
  std::string c = std::string("command -v ") + name + " >/dev/null 2>&1";
  return system(c.c_str()) == 0;
}

// Reads a FASTQ (optionally gzipped) through the system decompressor.
static void load_fastq(const std::string& path, ReadSet& rs) {
  static const bool have_pigz = has_command("pigz");
  std::string cmd;
  if (ends_with(path, ".gz"))
    cmd = std::string(have_pigz ? "pigz -dc '" : "gzip -dc '") + path + "'";
  else
    cmd = "cat '" + path + "'";
  FILE* fp = popen(cmd.c_str(), "r");
  if (!fp) {
    fprintf(stderr, "cannot run: %s\n", cmd.c_str());
    exit(2);
  }
  static uint8_t code[256];
  static bool init = false;
  if (!init) {
    memset(code, 4, sizeof(code));
    code['A'] = code['a'] = 0;
    code['C'] = code['c'] = 1;
    code['G'] = code['g'] = 2;
    code['T'] = code['t'] = 3;
    init = true;
  }
  char* line = nullptr;
  size_t cap = 0;
  ssize_t n;
  u64 li = 0;
  while ((n = getline(&line, &cap, fp)) > 0) {
    if (li % 4 == 1) {
      for (ssize_t i = 0; i < n; i++) {
        unsigned char ch = (unsigned char)line[i];
        if (ch == '\n' || ch == '\r') break;
        rs.seq.push_back((char)code[ch]);
      }
      rs.off.push_back(rs.seq.size());
    }
    li++;
  }
  free(line);
  pclose(fp);
}

// ---------------------------------------------------------------- k-mers

static inline u64 mix64(u64 x) {
  x ^= x >> 33;
  x *= 0xff51afd7ed558ccdULL;
  x ^= x >> 33;
  x *= 0xc4ceb9fe1a85ec53ULL;
  x ^= x >> 33;
  return x;
}

// reverse complement of a 32-mer packed 2 bits per base
static inline u64 rc32(u64 x) {
  x = ~x;
  x = ((x >> 2) & 0x3333333333333333ULL) | ((x & 0x3333333333333333ULL) << 2);
  x = ((x >> 4) & 0x0F0F0F0F0F0F0F0FULL) | ((x & 0x0F0F0F0F0F0F0F0FULL) << 4);
  x = ((x >> 8) & 0x00FF00FF00FF00FFULL) | ((x & 0x00FF00FF00FF00FFULL) << 8);
  x = ((x >> 16) & 0x0000FFFF0000FFFFULL) | ((x & 0x0000FFFF0000FFFFULL) << 16);
  x = (x >> 32) | (x << 32);
  return x;
}

static inline u64 rc_kmer(u64 x, int k) { return rc32(x) >> (64 - 2 * k); }

static void run_parallel(int T, u64 n, const std::function<void(u64, u64, int)>& fn) {
  std::vector<std::thread> th;
  for (int t = 0; t < T; t++) {
    u64 lo = n * t / T, hi = n * (t + 1) / T;
    th.emplace_back(fn, lo, hi, t);
  }
  for (auto& x : th) x.join();
}

// Canonical k-mer hash table with atomic insert.
struct KTable {
  static constexpr u64 EMPTY = ~0ULL;
  int bits = 0;
  u64 mask = 0;
  int shift = 0;
  u64* keys = nullptr;
  u32* cnt = nullptr;

  void init(int b) {
    bits = b;
    mask = (1ULL << b) - 1;
    shift = 64 - b;
    keys = (u64*)malloc(sizeof(u64) << b);
    cnt = (u32*)calloc((size_t)1 << b, sizeof(u32));
    for (u64 i = 0; i <= mask; i++) keys[i] = EMPTY;
  }
  void add(u64 c, u64 h) {
    u64 i = h >> shift;
    for (;;) {
      u64 kk = __atomic_load_n(&keys[i], __ATOMIC_RELAXED);
      if (kk == c) {
        __atomic_fetch_add(&cnt[i], 1, __ATOMIC_RELAXED);
        return;
      }
      if (kk == EMPTY) {
        u64 e = EMPTY;
        if (__atomic_compare_exchange_n(&keys[i], &e, c, false, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {
          __atomic_fetch_add(&cnt[i], 1, __ATOMIC_RELAXED);
          return;
        }
        continue;  // re-read this slot
      }
      i = (i + 1) & mask;
    }
  }
  // returns slot or -1
  long long find(u64 c) const {
    u64 i = mix64(c) >> shift;
    for (;;) {
      u64 kk = keys[i];
      if (kk == c) return (long long)i;
      if (kk == EMPTY) return -1;
      i = (i + 1) & mask;
    }
  }
  void release() {
    free(keys);
    free(cnt);
    keys = nullptr;
    cnt = nullptr;
  }
};

// ---------------------------------------------------------------- assembly

struct Assembler {
  int k = 31;
  u64 kmask = 0;
  int threads = 8;
  u32 T = 2;  // solid threshold: count >= T
  KTable tbl;
  std::vector<uint8_t> visited;
  // Bloom bit set of canonical k-mers seen at least once (singletons included)
  u64* seen = nullptr;
  u64 bmask = 0;
  // singleton k-mers already consumed by a bridge
  std::vector<u64> used;
  int max_bridge = 300;  // max singleton k-mers bridged across one gap

  inline bool solid_slot(u64 canon, long long& slot) const {
    slot = tbl.find(canon);
    return slot >= 0 && tbl.cnt[slot] >= T;
  }
  inline u64 bidx(u64 canon) const { return mix64(canon) & bmask; }
  inline bool in_seen(u64 canon) const {
    u64 i = bidx(canon);
    return (seen[i >> 6] >> (i & 63)) & 1;
  }
  inline bool is_used(u64 canon) const {
    u64 i = bidx(canon);
    return (used[i >> 6] >> (i & 63)) & 1;
  }
  inline void set_used(u64 canon) {
    u64 i = bidx(canon);
    used[i >> 6] |= 1ULL << (i & 63);
  }

  // Try to bridge a gap from forward k-mer f through singleton k-mers that
  // form a unique path (unique successor and predecessor in the seen graph)
  // until a solid k-mer is reached. Commits only on success.
  bool bridge(u64& f, std::string& out, u64& covsum, u64& nk) {
    std::string chain;
    std::vector<u64> chainc;
    u64 cur = f;
    for (int step = 0; step < max_bridge; step++) {
      int nu = 0, nb = -1;
      u64 n = 0;
      for (int b = 0; b < 4; b++) {
        u64 nn = ((cur << 2) | (u64)b) & kmask;
        if (in_seen(std::min(nn, rc_kmer(nn, k)))) {
          nu++;
          n = nn;
          nb = b;
        }
      }
      if (nu != 1) return false;
      int np = 0;
      for (int x = 0; x < 4; x++) {
        u64 p = (n >> 2) | ((u64)x << (2 * (k - 1)));
        if (in_seen(std::min(p, rc_kmer(p, k)))) np++;
      }
      if (np != 1) return false;
      u64 cn = std::min(n, rc_kmer(n, k));
      chain.push_back("ACGT"[nb]);
      long long s;
      if (solid_slot(cn, s)) {
        if (visited[s]) return false;
        for (u64 c : chainc) set_used(c);
        set_used(cn);
        out += chain;
        covsum += tbl.cnt[s] + (chain.size() - 1);
        nk += chain.size();
        visited[s] = 1;
        f = n;
        return true;
      }
      if (is_used(cn)) return false;
      chainc.push_back(cn);
      cur = n;
    }
    return false;
  }

  // Walk right from forward k-mer f (already visited). Appends bases to out,
  // accumulates coverage of the walked k-mers.
  void walk_right(u64 f, std::string& out, u64& covsum, u64& nk) {
    for (;;) {
      int ns = 0, nb = -1;
      u64 nxt = 0;
      long long nslot = -1;
      for (int b = 0; b < 4; b++) {
        u64 n = ((f << 2) | (u64)b) & kmask;
        u64 c = std::min(n, rc_kmer(n, k));
        long long s;
        if (solid_slot(c, s)) {
          ns++;
          nxt = n;
          nb = b;
          nslot = s;
        }
      }
      if (ns == 0) {
        if (!bridge(f, out, covsum, nk)) break;
        continue;
      }
      if (ns != 1) break;
      int np = 0;
      for (int x = 0; x < 4; x++) {
        u64 p = (nxt >> 2) | ((u64)x << (2 * (k - 1)));
        u64 c = std::min(p, rc_kmer(p, k));
        long long s;
        if (solid_slot(c, s)) np++;
      }
      if (np != 1) break;
      if (visited[nslot]) break;
      visited[nslot] = 1;
      out.push_back("ACGT"[nb]);
      covsum += tbl.cnt[nslot];
      nk++;
      f = nxt;
    }
  }

  static std::string decode(u64 f, int k) {
    std::string s(k, 'A');
    for (int i = k - 1; i >= 0; i--) {
      s[i] = "ACGT"[f & 3];
      f >>= 2;
    }
    return s;
  }

  static std::string revcomp(const std::string& s) {
    std::string r(s.rbegin(), s.rend());
    for (char& c : r) {
      switch (c) {
        case 'A': c = 'T'; break;
        case 'C': c = 'G'; break;
        case 'G': c = 'C'; break;
        case 'T': c = 'A'; break;
      }
    }
    return r;
  }

  struct Unitig {
    std::string seq;
    double cov;
  };

  void build_unitigs(std::vector<Unitig>& out, u64 minlen) {
    visited.assign((size_t)tbl.mask + 1, 0);
    u64 nseeds = 0, nsolid = 0;
    for (u64 i = 0; i <= tbl.mask; i++) {
      if (tbl.keys[i] == KTable::EMPTY || tbl.cnt[i] < T) continue;
      nsolid++;
      if (visited[i]) continue;
      visited[i] = 1;
      nseeds++;
      u64 seed = tbl.keys[i];
      u64 covsum = tbl.cnt[i], nk = 1;
      std::string right, left;
      walk_right(seed, right, covsum, nk);
      u64 rseed = rc_kmer(seed, k);
      walk_right(rseed, left, covsum, nk);
      std::string full = revcomp(decode(rseed, k) + left);
      // full ends with decode(seed); append the right walk
      full += right;
      if (full.size() >= minlen) {
        out.push_back({full, (double)covsum / (double)nk});
      }
    }
    LOG("solid k-mers %llu, unitig seeds %llu, unitigs kept %zu",
        (unsigned long long)nsolid, (unsigned long long)nseeds, out.size());
  }
};

// ---------------------------------------------------------------- index

// Two Bloom bit sets give "seen >= 1" (b1) and "seen >= 2" (b2) membership;
// the exact table counts k-mers of b2 only (so counts are exact for
// k-mers with multiplicity >= 2).
static void build_index(const ReadSet& rs, Assembler& A, int threads) {
  const int k = A.k;
  const u64 nreads = rs.off.size() - 1;
  const u64 nbases = rs.seq.size();
  u64 total_kmers = nbases > (u64)k * nreads ? nbases - (u64)(k - 1) * nreads : 1;
  int bbits = 20;
  while ((1ULL << bbits) < 4 * total_kmers && bbits < 36) bbits++;
  const u64 bmask = (1ULL << bbits) - 1;
  const size_t nwords = (size_t)((1ULL << bbits) / 64);
  u64* b1 = (u64*)calloc(nwords, sizeof(u64));
  u64* b2 = (u64*)calloc(nwords, sizeof(u64));
  LOG("bloom bits 2^%d (%.2f GB each)", bbits, nwords * 8 / 1e9);

  auto scan_kmers = [&](u64 lo, u64 hi, const std::function<void(u64, u64)>& cb) {
    for (u64 r = lo; r < hi; r++) {
      u64 b0 = rs.off[r], b1e = rs.off[r + 1];
      u64 f = 0, rc = 0;
      int valid = 0;
      for (u64 i = b0; i < b1e; i++) {
        u8 b = (u8)rs.seq[i];
        if (b > 3) {
          valid = 0;
          continue;
        }
        f = ((f << 2) | b) & A.kmask;
        rc = (rc >> 2) | ((u64)(3 - b) << (2 * (k - 1)));
        if (++valid >= k) {
          u64 c = std::min(f, rc);
          cb(c, mix64(c));
        }
      }
    }
  };

  run_parallel(threads, nreads, [&](u64 lo, u64 hi, int) {
    scan_kmers(lo, hi, [&](u64 c, u64 h) {
      u64 idx = h & bmask;
      u64 w = idx >> 6, m = 1ULL << (idx & 63);
      u64 old = __atomic_fetch_or(&b1[w], m, __ATOMIC_RELAXED);
      if (old & m) __atomic_fetch_or(&b2[w], m, __ATOMIC_RELAXED);
    });
  });

  u64 setbits = 0;
  for (size_t w = 0; w < nwords; w++) setbits += __builtin_popcountll(b2[w]);
  double m = (double)(1ULL << bbits);
  double est = -m * log(1.0 - (double)setbits / m);
  int tbits = 20;
  while ((double)(1ULL << tbits) < 2.5 * est) tbits++;
  if (A.tbl.keys) A.tbl.release();
  A.tbl.init(tbits);
  LOG("est. k-mers seen >=2: %.0f, table 2^%d", est, tbits);

  run_parallel(threads, nreads, [&](u64 lo, u64 hi, int) {
    scan_kmers(lo, hi, [&](u64 c, u64 h) {
      u64 idx = h & bmask;
      u64 w = idx >> 6, m2 = 1ULL << (idx & 63);
      if (__atomic_load_n(&b2[w], __ATOMIC_RELAXED) & m2) A.tbl.add(c, h);
    });
  });
  free(b2);
  if (A.seen) free(A.seen);
  A.seen = b1;
  A.bmask = bmask;
  A.used.assign(nwords, 0);
  LOG("index built");
}

// ---------------------------------------------------------------- correction

// True if the k-mer at s[j..j+k) has no N and is solid.
static inline bool window_solid(const char* s, int j, int k, const Assembler& A) {
  u64 f = 0;
  for (int i = 0; i < k; i++) {
    u8 b = (u8)s[j + i];
    if (b > 3) return false;
    f = (f << 2) | b;
  }
  u64 c = std::min(f, rc_kmer(f, k));
  long long slot;
  return A.solid_slot(c, slot);
}

// Substitution correction: for each non-solid window, find a single base
// change inside it after which every window covering that base is solid.
static u64 correct_read(char* s, int L, int k, const Assembler& A) {
  int nw = L - k + 1;
  if (nw <= 0) return 0;
  u64 fixes = 0;
  for (int j = 0; j < nw; j++) {
    if (window_solid(s, j, k, A)) continue;
    bool fixed = false;
    for (int p = j + k - 1; p >= j && !fixed; p--) {
      char orig = s[p];
      for (int b = 0; b < 4 && !fixed; b++) {
        if (b == orig) continue;
        s[p] = (char)b;
        int w0 = std::max(0, p - k + 1), w1 = std::min(p, nw - 1);
        bool ok = true;
        for (int w = w0; w <= w1 && ok; w++) ok = window_solid(s, w, k, A);
        if (ok) {
          fixed = true;
          fixes++;
        }
      }
      if (!fixed) s[p] = orig;
    }
  }
  return fixes;
}

static u64 correct_reads(ReadSet& rs, const Assembler& A, int threads) {
  std::atomic<u64> total{0};
  const u64 nreads = rs.off.size() - 1;
  char* base = &rs.seq[0];
  run_parallel(threads, nreads, [&](u64 lo, u64 hi, int) {
    u64 local = 0;
    for (u64 r = lo; r < hi; r++) {
      int L = (int)(rs.off[r + 1] - rs.off[r]);
      local += correct_read(base + rs.off[r], L, A.k, A);
    }
    total += local;
  });
  return total.load();
}

// ---------------------------------------------------------------- driver

static void usage() {
  fprintf(stderr, "usage: asm <manifest.tsv> <out.fa> <threads>\n");
  exit(1);
}

int main(int argc, char** argv) {
  if (argc < 4) usage();
  std::string manifest = argv[1];
  std::string outpath = argv[2];
  int threads = atoi(argv[3]);
  if (threads < 1) threads = 1;

  int k = getenv("NBB_K") ? atoi(getenv("NBB_K")) : 31;
  u64 minlen = getenv("NBB_MINLEN") ? strtoull(getenv("NBB_MINLEN"), nullptr, 10) : 500;

  std::string mdir = ".";
  size_t slash = manifest.rfind('/');
  if (slash != std::string::npos) mdir = manifest.substr(0, slash);

  // read manifest
  std::vector<std::string> files;
  bool longmode = false;  // any non-illumina dataset
  {
    std::ifstream in(manifest);
    std::string line;
    bool header = true;
    while (std::getline(in, line)) {
      if (line.empty()) continue;
      if (header) { header = false; continue; }
      std::vector<std::string> f;
      size_t p = 0;
      while (true) {
        size_t q = line.find('\t', p);
        f.push_back(line.substr(p, q == std::string::npos ? std::string::npos : q - p));
        if (q == std::string::npos) break;
        p = q + 1;
      }
      if (f.size() < 3) continue;
      if (f[1] != "illumina") longmode = true;
      std::string rest = f[2];
      size_t s = 0;
      while (s <= rest.size()) {
        size_t e = rest.find(',', s);
        std::string fn = rest.substr(s, e == std::string::npos ? std::string::npos : e - s);
        if (!fn.empty()) {
          if (fn[0] != '/') fn = mdir + "/" + fn;
          files.push_back(fn);
        }
        if (e == std::string::npos) break;
        s = e + 1;
      }
    }
  }

  ReadSet rs;
  for (auto& fn : files) load_fastq(fn, rs);
  LOG("loaded %llu reads, %llu bases from %zu files", (unsigned long long)(rs.off.size() - 1),
      (unsigned long long)rs.seq.size(), files.size());

  Assembler A;
  A.k = k;
  A.kmask = (k == 32) ? ~0ULL : ((1ULL << (2 * k)) - 1);
  A.threads = threads;
  A.T = (u32)(getenv("NBB_T") ? atoi(getenv("NBB_T")) : 2);
  if (getenv("NBB_BRIDGE")) A.max_bridge = atoi(getenv("NBB_BRIDGE"));
  // substitution correction is cheap on short reads; long reads have too many
  // non-solid windows per read to make it worthwhile at this stage
  int rounds = getenv("NBB_CORR") ? atoi(getenv("NBB_CORR")) : (longmode ? 0 : 1);

  build_index(rs, A, threads);
  for (int r = 0; r < rounds; r++) {
    u64 nfix = correct_reads(rs, A, threads);
    LOG("correction round %d: %llu substitutions", r + 1, (unsigned long long)nfix);
    build_index(rs, A, threads);
  }
  LOG("solid threshold T=%u", A.T);

  // ---- unitigs
  std::vector<Assembler::Unitig> unitigs;
  A.build_unitigs(unitigs, minlen);
  std::sort(unitigs.begin(), unitigs.end(),
            [](const Assembler::Unitig& a, const Assembler::Unitig& b) { return a.seq.size() > b.seq.size(); });

  FILE* out = fopen(outpath.c_str(), "w");
  if (!out) {
    fprintf(stderr, "cannot write %s\n", outpath.c_str());
    return 3;
  }
  u64 tot = 0;
  for (size_t i = 0; i < unitigs.size(); i++) {
    fprintf(out, ">contig_%zu length=%zu cov=%.1f\n", i + 1, unitigs[i].seq.size(), unitigs[i].cov);
    const std::string& s = unitigs[i].seq;
    for (size_t p = 0; p < s.size(); p += 80) {
      fwrite(s.data() + p, 1, std::min<size_t>(80, s.size() - p), out);
      fputc('\n', out);
    }
    tot += s.size();
  }
  fclose(out);
  LOG("wrote %zu contigs, %llu bp", unitigs.size(), (unsigned long long)tot);
  A.tbl.release();
  return 0;
}
