// Tamarin - a minimizer based read mapper for paired-end short reads and
// single-end long reads. Single translation unit, C++17, pthreads only.
#include <algorithm>
#include <atomic>
#include <chrono>
#include <climits>
#include <cmath>
#include <condition_variable>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <mutex>
#include <string>
#include <thread>
#include <vector>
#include <fcntl.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>

typedef uint64_t u64;
typedef int64_t i64;
typedef uint32_t u32;
typedef uint16_t u16;
typedef uint8_t u8;

static const int PAD = 6144;  // padding between contigs (code 4)
static int g_verbose = 0;
static std::string g_dbg_name;
static std::atomic<long> g_ndp_multi(0), g_ndp_shift(0), g_ndp_final(0), g_nshift_test(0), g_nsplit(0);
static double now_s() {
    using namespace std::chrono;
    return duration<double>(steady_clock::now().time_since_epoch()).count();
}
static double g_t0;
static void logmsg(const char* s) {
    if (g_verbose) fprintf(stderr, "[%8.2fs] %s\n", now_s() - g_t0, s);
}
static void die(const char* s) {
    fprintf(stderr, "error: %s\n", s);
    exit(1);
}

template <class F>
static void parallel_for(i64 n, int nt, F f) {
    std::atomic<i64> next(0);
    std::vector<std::thread> th;
    for (int t = 0; t < nt; t++)
        th.emplace_back([&, t] {
            for (;;) {
                i64 i = next.fetch_add(1);
                if (i >= n) break;
                f(i, t);
            }
        });
    for (auto& x : th) x.join();
}

// ------------------------------------------------------------------ reference
struct Ref {
    std::vector<std::string> names;
    std::vector<i64> off, len;
    std::vector<u8> seq;  // 0..3, 4 = N / padding
    std::vector<u64> pk;  // 2-bit packed, 32 bases per word
    i64 total = 0;
    int contig_of(i64 pos) const {
        int i = int(std::upper_bound(off.begin(), off.end(), pos) - off.begin()) - 1;
        return i < 0 ? 0 : i;
    }
} G;

static u8 g_code[256];

static void load_ref(const char* path) {
    FILE* f = fopen(path, "rb");
    if (!f) die("cannot open reference");
    fseek(f, 0, SEEK_END);
    i64 sz = ftell(f);
    fseek(f, 0, SEEK_SET);
    std::vector<char> buf(sz + 1);
    if (sz && fread(buf.data(), 1, sz, f) != (size_t)sz) die("cannot read reference");
    fclose(f);
    buf[sz] = '\n';
    i64 nctg = 0;
    for (i64 i = 0; i < sz; i++)
        if (buf[i] == '>') nctg++;
    G.seq.assign(sz + (nctg + 2) * (i64)PAD + 64, 4);
    u8* o = G.seq.data() + PAD;
    const char* p = buf.data();
    const char* e = p + sz;
    i64 cur_start = -1;
    auto finish = [&]() {
        if (cur_start >= 0) {
            i64 pos = o - G.seq.data();
            G.len.push_back(pos - cur_start);
            o += PAD;
        }
    };
    while (p < e) {
        const char* nl = (const char*)memchr(p, '\n', e - p + 1);
        if (*p == '>') {
            finish();
            const char* q = p + 1;
            while (q < nl && *q != ' ' && *q != '\t' && *q != '\r') q++;
            G.names.emplace_back(p + 1, q - (p + 1));
            cur_start = o - G.seq.data();
            G.off.push_back(cur_start);
        } else if (cur_start >= 0) {
            for (const char* q = p; q < nl; q++) {
                unsigned char c = (unsigned char)*q;
                if (c == '\r' || c == ' ') continue;
                *o++ = g_code[c];
            }
        }
        p = nl + 1;
    }
    finish();
    G.total = (o - G.seq.data());
    G.seq.resize(G.total + 64, 4);
    G.pk.assign(G.total / 32 + 4, 0);
    const u8* s = G.seq.data();
    i64 nw = G.total / 32 + 1;
    for (i64 w = 0; w < nw; w++) {
        u64 x = 0;
        i64 b = w * 32;
        for (int j = 0; j < 32; j++) {
            i64 i = b + j;
            u8 c = i < G.total ? s[i] : 4;
            x |= (u64)(c & 3) << (2 * j);
        }
        // N packs as 0 (c&3 of 4 == 0)
        G.pk[w] = x;
    }
}

static inline u64 ref_word(i64 pos) {
    size_t w = pos >> 5;
    int sh = (pos & 31) * 2;
    u64 x = G.pk[w] >> sh;
    if (sh) x |= G.pk[w + 1] << (64 - sh);
    return x;
}

// ------------------------------------------------------------------ index
static inline u64 mixbits(u64 x, u64 mask) {
    x = (x * 0x9E3779B97F4A7C15ULL) & mask;
    x ^= x >> 17;
    x = (x * 0xBF58476D1CE4E5B9ULL) & mask;
    x ^= x >> 13;
    x = (x * 0x94D049BB133111EBULL) & mask;
    x ^= x >> 15;
    return x;
}

struct Index {
    int k = 17, w = 7;
    int posbits = 0, keybits = 0, bbits = 0, bshift = 0, hshift = 0;
    u64 kmask = 0, posmask = 0;
    std::vector<u64> ent;
    std::vector<u32> boff;
    inline u64 khash(u64 x) const { return mixbits(x, kmask) >> hshift; }
    inline void lookup(u64 h, const u64*& p, u32& n) const {
        u64 b = h >> bshift;
        const u64* lo = ent.data() + boff[b];
        const u64* hi = ent.data() + boff[b + 1];
        if (hi - lo > 16) {
            lo = std::lower_bound(lo, hi, h << posbits);
            const u64* q = lo;
            if (q < hi && (*q >> posbits) == h) {
                // gallop to the end of the run
                size_t step = 1;
                const u64* a = q;
                while (a + step < hi && (a[step] >> posbits) == h) {
                    a += step;
                    step <<= 1;
                }
                const u64* b2 = std::min(hi, a + step);
                // first element in (a, b2) with key != h
                const u64* r = std::partition_point(a, b2, [&](u64 v) { return (v >> posbits) == h; });
                p = lo;
                n = (u32)(r - lo);
                return;
            }
            p = lo;
            n = 0;
            return;
        }
        while (lo < hi && (*lo >> posbits) < h) lo++;
        const u64* q = lo;
        while (q < hi && (*q >> posbits) == h) q++;
        p = lo;
        n = (u32)(q - lo);
    }
} IDX;

template <class F>
static inline void sketch(const u8* s, i64 n, const Index& ix, F&& emit) {
    const int k = ix.k, w = ix.w;
    u64 fw = 0, rv = 0;
    const u64 mask = ix.kmask;
    const int sh = 2 * (k - 1);
    u64 bh[64];
    i64 bp[64];
    u8 bs[64];
    int l = 0;
    i64 cnt = 0;
    int mins = -1;
    i64 last = -1;
    for (i64 i = 0; i < n; i++) {
        u8 c = s[i];
        if (c > 3) {
            l = 0;
            cnt = 0;
            mins = -1;
            continue;
        }
        fw = ((fw << 2) | c) & mask;
        rv = (rv >> 2) | ((u64)(3 - c) << sh);
        if (++l < k) continue;
        u64 h;
        u8 st;
        if (fw < rv) {
            h = ix.khash(fw);
            st = 0;
        } else if (rv < fw) {
            h = ix.khash(rv);
            st = 1;
        } else {
            h = ~0ULL;
            st = 0;
        }
        int slot = int(cnt % w);
        bool evict = (cnt >= w && mins == slot);
        bh[slot] = h;
        bp[slot] = i - k + 1;
        bs[slot] = st;
        cnt++;
        if (evict) {
            int m = -1;
            u64 mh = ~0ULL;
            for (int t = 1; t <= w; t++) {
                int x = (slot + t) % w;
                if (bh[x] <= mh) {
                    mh = bh[x];
                    m = x;
                }
            }
            mins = m;
        } else if (mins < 0 || h <= bh[mins])
            mins = slot;
        if (cnt >= w && bh[mins] != ~0ULL && bp[mins] != last) {
            last = bp[mins];
            emit(bh[mins], bp[mins], bs[mins]);
        }
    }
}

static void build_index(int k, int w, int nt) {
    Index& ix = IDX;
    ix.k = k;
    ix.w = w;
    ix.posbits = 1;
    while ((1ULL << ix.posbits) <= (u64)G.total * 2 + 1) ix.posbits++;
    ix.keybits = std::min(64 - ix.posbits, 2 * k);
    ix.hshift = 2 * k - ix.keybits;
    ix.kmask = (2 * k >= 64) ? ~0ULL : ((1ULL << (2 * k)) - 1);
    ix.posmask = (1ULL << (ix.posbits - 1)) - 1;
    struct Chunk {
        i64 a, b, cs, ce;
    };
    std::vector<Chunk> chunks;
    const i64 CH = 1 << 20;
    for (size_t c = 0; c < G.off.size(); c++) {
        i64 s = G.off[c], e = s + G.len[c];
        for (i64 cs = s; cs < e; cs += CH) {
            i64 ce = std::min(cs + CH, e);
            Chunk x;
            x.cs = cs;
            x.ce = ce;
            x.a = std::max(s, cs - (w - 1));
            x.b = std::min(e, ce + w + k - 2);
            chunks.push_back(x);
        }
    }
    std::vector<std::vector<u64>> loc(nt);
    const int pb = ix.posbits;
    parallel_for((i64)chunks.size(), nt, [&](i64 ci, int t) {
        const Chunk& x = chunks[ci];
        std::vector<u64>& v = loc[t];
        sketch(G.seq.data() + x.a, x.b - x.a, ix, [&](u64 h, i64 pos, u8 st) {
            i64 p = pos + x.a;
            if (p >= x.cs && p < x.ce) v.push_back((h << pb) | ((u64)p << 1) | st);
        });
    });
    u64 n = 0;
    for (auto& v : loc) n += v.size();
    logmsg("  minimizers computed");
    int bb = 8;
    while (bb < 27 && (1ULL << bb) < n / 2) bb++;
    if (bb > ix.keybits) bb = ix.keybits;
    ix.bbits = bb;
    ix.bshift = ix.keybits - bb;
    const int es = ix.bshift + pb;
    size_t nb = (size_t)1 << bb;
    // partition by the top bits of the hash, then sort every partition and derive bucket offsets
    const int PB = std::min(10, bb);
    const size_t np = (size_t)1 << PB;
    const int psh = ix.keybits + pb - PB;
    std::vector<std::vector<u64>> ph(nt, std::vector<u64>(np, 0));
    parallel_for(nt, nt, [&](i64 t, int) {
        u64* h = ph[t].data();
        for (u64 e : loc[t]) h[e >> psh]++;
    });
    std::vector<u64> pstart(np + 1);
    {
        u64 acc = 0;
        for (size_t p = 0; p < np; p++) {
            pstart[p] = acc;
            for (int t = 0; t < nt; t++) {
                u64 c = ph[t][p];
                ph[t][p] = acc;
                acc += c;
            }
        }
        pstart[np] = acc;
    }
    ix.ent.resize(n);
    u64* ent = ix.ent.data();
    parallel_for(nt, nt, [&](i64 t, int) {
        u64* h = ph[t].data();
        for (u64 e : loc[t]) ent[h[e >> psh]++] = e;
        std::vector<u64>().swap(loc[t]);
    });
    logmsg("  scatter done");
    ix.boff.assign(nb + 1, 0);
    parallel_for((i64)np, nt, [&](i64 p, int) {
        u64 lo = pstart[p], hi = pstart[p + 1];
        if (hi - lo > 1) std::sort(ent + lo, ent + hi);
        size_t b0 = (size_t)p << (bb - PB), b1 = (size_t)(p + 1) << (bb - PB);
        u64 i = lo;
        for (size_t b = b0; b < b1; b++) {
            ix.boff[b] = (u32)i;
            while (i < hi && (ent[i] >> es) == b) i++;
        }
    });
    ix.boff[nb] = (u32)n;
    if (g_verbose)
        fprintf(stderr, "[%8.2fs] index: k=%d w=%d entries=%llu buckets=2^%d keybits=%d\n", now_s() - g_t0, k, w,
                (unsigned long long)n, bb, ix.keybits);
}

// ------------------------------------------------------------------ fastq input
static const char* PY_GZ =
    "import sys, zlib\n"
    "f = open(sys.argv[1], 'rb'); o = sys.stdout.buffer\n"
    "d = zlib.decompressobj(47)\n"
    "while True:\n"
    "    b = f.read(1 << 20)\n"
    "    if not b: break\n"
    "    while b:\n"
    "        o.write(d.decompress(b))\n"
    "        if d.eof:\n"
    "            b = d.unused_data; d = zlib.decompressobj(47)\n"
    "        else:\n"
    "            b = b''\n"
    "o.flush()\n";

struct FqReader {
    int fd = -1;
    pid_t pid = 0;
    std::vector<char> buf;
    size_t beg = 0, end = 0;
    bool eof = false;
    void open(const std::string& path) {
        buf.resize(4 << 20);
        int f = ::open(path.c_str(), O_RDONLY);
        if (f < 0) die("cannot open reads file");
        unsigned char mg[2] = {0, 0};
        ssize_t r = ::read(f, mg, 2);
        ::lseek(f, 0, SEEK_SET);
        if (r == 2 && mg[0] == 0x1f && mg[1] == 0x8b) {
            ::close(f);
            int pfd[2];
            if (pipe(pfd) != 0) die("pipe failed");
            pid = fork();
            if (pid < 0) die("fork failed");
            if (pid == 0) {
                dup2(pfd[1], 1);
                ::close(pfd[0]);
                ::close(pfd[1]);
                execlp("python3", "python3", "-I", "-c", PY_GZ, path.c_str(), (char*)0);
                execlp("python", "python", "-I", "-c", PY_GZ, path.c_str(), (char*)0);
                execlp("gzip", "gzip", "-dc", path.c_str(), (char*)0);
                _exit(127);
            }
            ::close(pfd[1]);
            fd = pfd[0];
#ifdef F_SETPIPE_SZ
            fcntl(fd, F_SETPIPE_SZ, 1 << 20);
#endif
        } else
            fd = f;
    }
    void close() {
        if (fd >= 0) ::close(fd);
        fd = -1;
        if (pid > 0) {
            int st;
            waitpid(pid, &st, 0);
            pid = 0;
        }
    }
    // append up to n records (4 lines each) of raw text to out
    int read_records(int n, std::string& out) {
        int need = 4 * n, lines = 0;
        while (lines < need) {
            if (beg == end) {
                if (eof) break;
                ssize_t r;
                do {
                    r = ::read(fd, buf.data(), buf.size());
                } while (r < 0 && errno == EINTR);
                if (r <= 0) {
                    eof = true;
                    break;
                }
                beg = 0;
                end = (size_t)r;
            }
            char* p = buf.data() + beg;
            char* e = buf.data() + end;
            char* s = p;
            while (lines < need && p < e) {
                char* q = (char*)memchr(p, '\n', e - p);
                if (!q) {
                    p = e;
                    break;
                }
                p = q + 1;
                lines++;
            }
            out.append(s, p - s);
            beg = p - buf.data();
        }
        if (eof && !out.empty() && out.back() != '\n') {
            out.push_back('\n');
            lines++;
        }
        return lines / 4;
    }
};

struct BQ {
    std::mutex m;
    std::condition_variable cv_put, cv_get;
    std::deque<std::string> q;
    bool done = false;
    size_t cap = 8;
    void put(std::string&& s) {
        std::unique_lock<std::mutex> lk(m);
        cv_put.wait(lk, [&] { return q.size() < cap; });
        q.push_back(std::move(s));
        cv_get.notify_one();
    }
    void finish() {
        std::unique_lock<std::mutex> lk(m);
        done = true;
        cv_get.notify_all();
    }
    bool get(std::string& s) {
        std::unique_lock<std::mutex> lk(m);
        cv_get.wait(lk, [&] { return !q.empty() || done; });
        if (q.empty()) return false;
        s = std::move(q.front());
        q.pop_front();
        cv_put.notify_one();
        return true;
    }
};

static void reader_thread(FqReader* r, int nrec, BQ* q) {
    for (;;) {
        std::string s;
        s.reserve(1 << 20);
        int n = r->read_records(nrec, s);
        if (n == 0) break;
        q->put(std::move(s));
    }
    q->finish();
    r->close();
}

struct Rec {
    const char* name;
    int nlen;
    const char* seq;
    int L;
    const char* qual;
};

static void parse_fastq(const std::string& t, std::vector<Rec>& recs) {
    recs.clear();
    const char* p = t.data();
    const char* e = p + t.size();
    while (p < e) {
        const char* l1 = (const char*)memchr(p, '\n', e - p);
        if (!l1) break;
        const char* l2 = (const char*)memchr(l1 + 1, '\n', e - l1 - 1);
        if (!l2) break;
        const char* l3 = (const char*)memchr(l2 + 1, '\n', e - l2 - 1);
        if (!l3) break;
        const char* l4 = (const char*)memchr(l3 + 1, '\n', e - l3 - 1);
        if (!l4) break;
        Rec r;
        const char* nm = p + (*p == '@' ? 1 : 0);
        const char* q = nm;
        while (q < l1 && *q != ' ' && *q != '\t' && *q != '\r') q++;
        int nl = int(q - nm);
        if (nl > 2 && nm[nl - 2] == '/' && (nm[nl - 1] == '1' || nm[nl - 1] == '2')) nl -= 2;
        r.name = nm;
        r.nlen = nl;
        r.seq = l1 + 1;
        int L = int(l2 - (l1 + 1));
        while (L > 0 && (r.seq[L - 1] == '\r' || r.seq[L - 1] == ' ')) L--;
        r.L = L;
        r.qual = l3 + 1;
        int ql = int(l4 - (l3 + 1));
        if (ql < L) r.qual = nullptr;
        recs.push_back(r);
        p = l4 + 1;
    }
}

// ------------------------------------------------------------------ parameters
static int P_MA = 1, P_GO = 6, P_GE = 1, P_UNPAIRED = 17;
static int P_OCC_LOW = 16, P_MINSEL = 8, P_OCC_MAX = 5000, P_BUDGET = 10000, P_MAXEVAL = 600, P_MAXC = 200;
static int P_MAXDP = 10, P_NRESC = 8, P_MAXUNP = 160;
static int P_QUAL = 1, P_CHEAP = 3000, P_MAXSHIFT = 10, P_DPMARGIN = 20, P_DPORDER = 0, P_CLIPMIN = 8, P_BANDPAD = 2, P_NOSPLIT = 0, P_SPLITWIN = 12, P_SPLITMM = 3, P_SPLITFB = 0, P_SPLITGATE = 25, P_TAILWIN = 24;
static double P_LAMBDA = 1.2, P_TRUNCMUL = 1.0, P_TRUNCADD = 0.0;
static double g_mean = 400, g_sd = 80;
static int g_minins = 0, g_maxins = 1200;
static const int KR = 11;  // rescue k-mer
static const int RH = 1024;  // rescue hash slots

// ------------------------------------------------------------------ short reads
struct RD {
    const Rec* rec;
    int L;
    std::vector<u8> c[2];
    std::vector<u8> pen[2];
    std::vector<u64> pk[2];
    std::vector<u32> rk[2];
    std::vector<u16> rv[2];
    bool rbuilt[2];
};

static void prep_read(const Rec& r, RD& rd) {
    int L = r.L;
    rd.rec = &r;
    rd.L = L;
    rd.rbuilt[0] = rd.rbuilt[1] = false;
    int nw = (L + 31) / 32 + 1;
    for (int s = 0; s < 2; s++) {
        rd.c[s].resize(L + 1);
        rd.pen[s].resize(L + 1);
        rd.pk[s].assign(nw, 0);
    }
    for (int i = 0; i < L; i++) {
        u8 c = g_code[(unsigned char)r.seq[i]];
        int pn = 4;
        if (c > 3)
            pn = 1;
        else if (P_QUAL && r.qual) {
            int q = r.qual[i] - 33;
            pn = q >= 25 ? 4 : q >= 17 ? 3 : q >= 10 ? 2 : 1;
        }
        rd.c[0][i] = c;
        rd.c[1][L - 1 - i] = c > 3 ? 4 : 3 - c;
        rd.pen[0][i] = (u8)pn;
        rd.pen[1][L - 1 - i] = (u8)pn;
    }
    for (int s = 0; s < 2; s++) {
        const u8* c = rd.c[s].data();
        u64* w = rd.pk[s].data();
        for (int i = 0; i < L; i++) w[i >> 5] |= (u64)(c[i] & 3) << (2 * (i & 31));
    }
}

struct Cand {
    i64 diag;
    i64 dlo, dhi;
    i64 es, ee;
    i64 rs, re;
    int qs, qe;
    int score;
    int nseed;
    u8 rev, gapped, multi, paired, split;
    int sp, st;  // split alignment: read position of the gap, diagonal shift
};

struct Seed {
    u64 h;
    int qpos;
    u8 st;
    const u64* p;
    u32 n;
};

struct TBuf {
    std::vector<Seed> seeds;
    std::vector<u64> hits, hits2, ckey;
    bool split_crowded = false;
    std::vector<Cand> A, B, tmp, tmp2;
    std::vector<int> H0, H1, E0, E1;
    std::vector<u8> tb;
    std::vector<u16> votes;
    std::vector<u32> cig;
    std::vector<int> bp1, bp2, bm1, bm2;
    std::vector<std::pair<i64, int>> pf, pr;
    // long reads
    std::vector<u8> lc;
    std::vector<int> f, pred, order;
    std::vector<u8> used;
    std::vector<u64> anchors;
};

static inline void eval_ungapped(const RD& rd, Cand& c) {
    const int L = rd.L;
    const u64* q = rd.pk[c.rev].data();
    const u8* pen = rd.pen[c.rev].data();
    i64 p = c.diag;
    int cur = 0, best = 0, cs = 0, bs = 0, be = 0, last = 0;
    int nw = (L + 31) >> 5;
    for (int t = 0; t < nw; t++) {
        u64 x = ref_word(p + 32 * t) ^ q[t];
        u64 m = (x | (x >> 1)) & 0x5555555555555555ULL;
        if (t == nw - 1 && (L & 31)) m &= (1ULL << (2 * (L & 31))) - 1;
        while (m) {
            int pos = t * 32 + (__builtin_ctzll(m) >> 1);
            m &= m - 1;
            cur += (pos - last) * P_MA;
            if (cur > best) {
                best = cur;
                bs = cs;
                be = pos;
            }
            cur -= pen[pos];
            if (cur <= 0) {
                cur = 0;
                cs = pos + 1;
            }
            last = pos + 1;
        }
    }
    cur += (L - last) * P_MA;
    if (cur > best) {
        best = cur;
        bs = cs;
        be = L;
    }
    c.score = best;
    c.qs = bs;
    c.qe = be;
    c.rs = p + bs;
    c.re = p + be;
    c.es = p;
    c.ee = p + L;
    c.gapped = 0;
}

// banded local alignment with affine gaps over diagonals [dlo, dhi]
static void band_align(const RD& rd, Cand& c, i64 dlo, i64 dhi, TBuf& tb, std::vector<u32>* cigar) {
    const int L = rd.L;
    const u8* q = rd.c[c.rev].data();
    const u8* pen = rd.pen[c.rev].data();
    if (dlo < 64) dlo = 64;
    if (dhi > G.total - L - 64) dhi = G.total - L - 64;
    if (dhi < dlo) return;
    const int W = int(dhi - dlo + 1);
    const int NEG = -1000000;
    tb.H0.assign(W + 2, 0);
    tb.H1.assign(W + 2, 0);
    tb.E0.assign(W + 2, NEG);
    tb.E1.assign(W + 2, NEG);
    tb.tb.resize((size_t)(L + 1) * W);
    int* Hp = tb.H0.data();
    int* Hc = tb.H1.data();
    int* Ep = tb.E0.data();
    int* Ec = tb.E1.data();
    u8* T = tb.tb.data();
    const int goe = P_GO + P_GE, ge = P_GE;
    int best = 0, bi = 0, bb = 0;
    const u8* ref = G.seq.data();
    for (int i = 1; i <= L; i++) {
        const u8 qi = q[i - 1];
        const int pi = pen[i - 1];
        const u8* rrow = ref + dlo + i - 1;
        u8* trow = T + (size_t)i * W;
        int F = NEG;
        u8 fext = 0;
        Hp[W] = NEG;
        Ep[W] = NEG;
        for (int b = 0; b < W; b++) {
            u8 t = fext;
            int e1 = Hp[b + 1] - goe, e2 = Ep[b + 1] - ge;
            int e = e1;
            if (e2 > e1) {
                e = e2;
                t |= 4;
            }
            int h = Hp[b] + ((rrow[b] == qi && qi < 4) ? P_MA : -pi);
            u8 o = 1;
            if (e > h) {
                h = e;
                o = 2;
            }
            if (F > h) {
                h = F;
                o = 3;
            }
            if (h <= 0) {
                h = 0;
                o = 0;
            }
            Hc[b] = h;
            Ec[b] = e;
            trow[b] = t | o;
            if (h > best) {
                best = h;
                bi = i;
                bb = b;
            }
            int f1 = h - goe, f2 = F - ge;
            if (f2 > f1) {
                F = f2;
                fext = 8;
            } else {
                F = f1;
                fext = 0;
            }
        }
        std::swap(Hp, Hc);
        std::swap(Ep, Ec);
    }
    if (best < c.score || (best == c.score && !cigar)) return;
    std::vector<u32>& ops = tb.cig;
    ops.clear();
    auto push = [&](u32 op) {
        if (!ops.empty() && (ops.back() & 15) == op)
            ops.back() += 16;
        else
            ops.push_back(16 | op);
    };
    int i = bi, b = bb, state = 0;
    bool anygap = false;
    while (i > 0) {
        u8 t = T[(size_t)i * W + b];
        if (state == 0) {
            u8 o = t & 3;
            if (o == 0) break;
            if (o == 1) {
                push(0);
                i--;
            } else if (o == 2)
                state = 1;
            else
                state = 2;
        } else if (state == 1) {
            push(1);
            anygap = true;
            state = (t & 4) ? 1 : 0;
            i--;
            b++;
        } else {
            push(2);
            anygap = true;
            state = (t & 8) ? 2 : 0;
            b--;
            if (b < 0) {
                b = 0;
                break;
            }
        }
    }
    c.score = best;
    c.qs = i;
    c.qe = bi;
    c.rs = dlo + b + i;
    c.re = dlo + bb + bi;
    c.es = c.rs - c.qs;
    c.ee = c.re + (L - c.qe);
    c.diag = c.es;
    c.gapped = anygap ? 1 : 0;
    c.split = 0;
    if (cigar) {
        cigar->assign(ops.rbegin(), ops.rend());
    }
}

static inline int min_score(int L) { return L >= 60 ? 30 : std::max(15, L / 2); }

// mismatches of read region [a, b) against the reference on diagonal d
static inline int region_mm(const RD& rd, int rev, i64 d, int a, int b) {
    const u64* q = rd.pk[rev].data();
    int mm = 0;
    int w0 = a >> 5, w1 = (b - 1) >> 5;
    for (int t = w0; t <= w1; t++) {
        u64 x = ref_word(d + 32 * t) ^ q[t];
        u64 m = (x | (x >> 1)) & 0x5555555555555555ULL;
        int lo = t == w0 ? (a & 31) : 0;
        int hi = t == w1 ? ((b - 1) & 31) + 1 : 32;
        if (lo) m &= ~((1ULL << (2 * lo)) - 1);
        if (hi < 32) m &= (1ULL << (2 * hi)) - 1;
        mm += __builtin_popcountll(m);
    }
    return mm;
}

// Is a clipped end explained by a nearby diagonal (i.e. an indel)? Returns the best shift or 0.
// right tail: read [qe, L) relative to diagonal `diag`
static int tail_shift_right(const RD& rd, int rev, i64 diag, int qe) {
    const int L = rd.L, MAXS = P_MAXSHIFT;
    int bs = 0, bm = 1 << 30;
    for (int s = -MAXS; s <= MAXS; s++) {
        if (!s) continue;
        int a = qe + (s < 0 ? -s : 0);
        if (L - a < 6) continue;
        int e = std::min(L, a + P_TAILWIN);  // only the part next to the aligned region: further indels may follow
        int mm = region_mm(rd, rev, diag + s, a, e);
        if (mm * 4 <= e - a && mm * 64 / (e - a) < bm) {
            bm = mm * 64 / (e - a);
            bs = s;
        }
    }
    return bs;
}
// left tail: read [0, qs) relative to diagonal `diag`
static int tail_shift_left(const RD& rd, int rev, i64 diag, int qs) {
    const int MAXS = P_MAXSHIFT;
    int bs = 0, bm = 1 << 30;
    for (int s = -MAXS; s <= MAXS; s++) {
        if (!s) continue;
        int b = qs - (s > 0 ? s : 0);
        if (b < 6) continue;
        int a = std::max(0, b - P_TAILWIN);
        int mm = region_mm(rd, rev, diag + s, a, b);
        if (mm * 4 <= b - a && mm * 64 / (b - a) < bm) {
            bm = mm * 64 / (b - a);
            bs = s;
        }
    }
    return bs;
}

// Best alignment with exactly one gap: read prefix on diagonal D1, suffix on diagonal D2.
// Same scoring as the DP (local at both ends). Updates c and returns true if it beats c.score.
static bool split_align(const RD& rd, Cand& c, i64 D1, i64 D2, TBuf& tb) {
    const int L = rd.L;
    const int nw = (L + 31) >> 5;
    if (nw > 24 || D1 < 64 || D2 < 64 || D1 + L + 64 > G.total || D2 + L + 64 > G.total) return false;
    const u8* pen = rd.pen[c.rev].data();
    const u64* q = rd.pk[c.rev].data();
    const int t = (int)(D2 - D1);
    const int m = t < 0 ? -t : 0;
    const int gpen = P_GO + P_GE * (t < 0 ? -t : t);
    u64 m1[24], m2[24];
    for (int w = 0; w < nw; w++) {
        u64 x = ref_word(D1 + 32 * w) ^ q[w];
        m1[w] = (x | (x >> 1)) & 0x5555555555555555ULL;
        x = ref_word(D2 + 32 * w) ^ q[w];
        m2[w] = (x | (x >> 1)) & 0x5555555555555555ULL;
    }
    tb.H0.resize(L + 2);
    tb.H1.resize(L + 2);
    int* suf = tb.H0.data();
    int* en = tb.H1.data();
    suf[L] = 0;
    en[L] = L;
    for (int p = L - 1; p >= 0; p--) {
        bool mm = (m2[p >> 5] >> (2 * (p & 31))) & 1;
        int v = suf[p + 1] + (mm ? -(int)pen[p] : P_MA);
        if (v <= 0) {
            suf[p] = 0;
            en[p] = p;
        } else {
            suf[p] = v;
            en[p] = en[p + 1];
        }
    }
    int cur = 0, cst = 0, best = c.score, bp = -1, bqs = 0;
    for (int p = 1; p + m < L; p++) {
        bool mm = (m1[(p - 1) >> 5] >> (2 * ((p - 1) & 31))) & 1;
        cur += mm ? -(int)pen[p - 1] : P_MA;
        if (cur <= 0) {
            cur = 0;
            cst = p;
            continue;
        }
        int sv = suf[p + m];
        if (sv > 0) {
            int tot = cur + sv - gpen;
            if (tot > best) {
                best = tot;
                bp = p;
                bqs = cst;
            }
        }
    }
    if (bp < 0) return false;
    {
        // mismatches crowding around the gap hint at a second indel nearby
        int nm = 0;
        for (int p = std::max(bqs, bp - P_SPLITWIN); p < bp; p++) nm += (int)((m1[p >> 5] >> (2 * (p & 31))) & 1);
        int e2 = std::min(en[bp + m], bp + m + P_SPLITWIN);
        for (int p = bp + m; p < e2; p++) nm += (int)((m2[p >> 5] >> (2 * (p & 31))) & 1);
        tb.split_crowded = nm >= P_SPLITMM;
    }
    c.score = best;
    c.qs = bqs;
    c.qe = en[bp + m];
    c.rs = D1 + c.qs;
    c.re = D2 + c.qe;
    c.es = D1;
    c.ee = D2 + L;
    c.diag = D1;
    c.gapped = 1;
    c.split = 1;
    c.sp = bp;
    c.st = t;
    return true;
}

// gapped refinement of a candidate whose ungapped alignment is clipped
// returns a cost: 0 = nothing done, 1 = split only, 4 = banded DP
static inline int run_dp(const RD& rd, Cand& c, TBuf& tb, int best = 0) {
    const int L = rd.L, pad = P_BANDPAD;
    const i64 A = c.diag;
    if (g_verbose) g_nshift_test++;
    int sR = (L - c.qe >= P_CLIPMIN) ? tail_shift_right(rd, c.rev, A, c.qe) : 0;
    int sL = (c.qs >= P_CLIPMIN) ? tail_shift_left(rd, c.rev, A, c.qs) : 0;
    i64 lo, hi;
    if (!sR && !sL) {
        if (!c.multi) return 0;
        // seeds on several diagonals that no single shift explains: DP over the cluster band
        lo = c.dlo - pad - 1;
        hi = c.dhi + pad + 1;
        if (g_verbose) g_ndp_multi++;
    } else if (sR && sL && !P_NOSPLIT) {
        lo = A + std::min(0, std::min(sL, sR)) - pad;
        hi = A + std::max(0, std::max(sL, sR)) + pad;
        if (g_verbose) g_ndp_shift++;
    } else if (!P_NOSPLIT) {
        i64 D1 = sR ? A : A + sL, D2 = sR ? A + sR : A;
        if (g_verbose) g_nsplit++;
        if (!split_align(rd, c, D1, D2, tb)) {
            if (!c.multi && P_SPLITFB == 0) return 1;
            // one gap does not explain it: full DP over the band
            lo = std::min(D1, D2) - pad;
            hi = std::max(D1, D2) + pad;
            if (c.multi) {
                lo = std::min(lo, c.dlo - pad - 1);
                hi = std::max(hi, c.dhi + pad + 1);
            }
            Cand t = c;
            t.dlo = lo;
            t.dhi = hi;
            int before = t.score;
            if (g_verbose) g_ndp_shift++;
            band_align(rd, t, lo, hi, tb, nullptr);
            if (t.score > before) c = t;
            return 4;
        }
        // a second indel further out?
        int s2R = (L - c.qe >= P_CLIPMIN) ? tail_shift_right(rd, c.rev, D2, c.qe) : 0;
        int s2L = (c.qs >= P_CLIPMIN) ? tail_shift_left(rd, c.rev, D1, c.qs) : 0;
        bool clipped = c.qs >= P_CLIPMIN || L - c.qe >= P_CLIPMIN;
        if (!s2R && !s2L && !tb.split_crowded && !(c.multi && clipped)) return 1;
        if (c.score < best - P_SPLITGATE && !(c.multi && clipped)) return 1;  // cannot catch up with the best candidate
        lo = std::min(D1, D2);
        hi = std::max(D1, D2);
        if (s2R) {
            lo = std::min(lo, D2 + s2R);
            hi = std::max(hi, D2 + s2R);
        }
        if (s2L) {
            lo = std::min(lo, D1 + s2L);
            hi = std::max(hi, D1 + s2L);
        }
        lo -= pad;
        hi += pad;
        if (c.multi) {
            lo = std::min(lo, c.dlo - pad - 1);
            hi = std::max(hi, c.dhi + pad + 1);
        }
        if (g_verbose) g_ndp_shift++;
    } else {
        lo = A + std::min(0, std::min(sL, sR)) - pad;
        hi = A + std::max(0, std::max(sL, sR)) + pad;
        if (c.multi) {
            lo = std::min(lo, c.dlo - pad - 1);
            hi = std::max(hi, c.dhi + pad + 1);
        }
        if (g_verbose) g_ndp_shift++;
    }
    Cand t = c;
    t.dlo = lo;
    t.dhi = hi;
    int before = t.score;
    band_align(rd, t, lo, hi, tb, nullptr);
    if (t.score > before || !c.gapped) {
        // keep the DP result (or, without improvement, the unchanged candidate with its band)
        if (t.score > before) c = t;
    }
    return 4;
}

// sort 64-bit keys; LSD radix on the significant bits for larger inputs
static void sort_keys(std::vector<u64>& v, std::vector<u64>& tmp, int bits) {
    size_t n = v.size();
    if (n < 2) return;
    if (n < 200) {
        std::sort(v.begin(), v.end());
        return;
    }
    tmp.resize(n);
    u64* a = v.data();
    u64* b = tmp.data();
    const int RB = 11;
    u32 cnt[1 << RB];
    int passes = 0;
    for (int sh = 0; sh < bits; sh += RB) {
        memset(cnt, 0, sizeof(cnt));
        for (size_t i = 0; i < n; i++) cnt[(a[i] >> sh) & ((1 << RB) - 1)]++;
        if (cnt[(a[0] >> sh) & ((1 << RB) - 1)] == n) continue;  // all keys share this digit
        u32 acc = 0;
        for (int x = 0; x < (1 << RB); x++) {
            u32 c = cnt[x];
            cnt[x] = acc;
            acc += c;
        }
        for (size_t i = 0; i < n; i++) b[cnt[(a[i] >> sh) & ((1 << RB) - 1)]++] = a[i];
        std::swap(a, b);
        passes++;
    }
    if (a != v.data()) memcpy(v.data(), a, n * sizeof(u64));
}

// Phase 1: seeds -> diagonal clusters (sorted by strand, diagonal).
// returns flags: 1 = many repetitive seeds unused, 2 = candidate list truncated
static int collect_clusters(RD& rd, std::vector<Cand>& cs, TBuf& tb) {
    cs.clear();
    const int L = rd.L, k = IDX.k;
    auto& seeds = tb.seeds;
    seeds.clear();
    sketch(rd.c[0].data(), L, IDX, [&](u64 h, i64 pos, u8 st) {
        Seed s;
        s.h = h;
        s.qpos = (int)pos;
        s.st = st;
        s.p = nullptr;
        s.n = 0;
        __builtin_prefetch(&IDX.boff[h >> IDX.bshift]);
        seeds.push_back(s);
    });
    if (seeds.empty()) return 0;
    for (auto& s : seeds) __builtin_prefetch(IDX.ent.data() + IDX.boff[s.h >> IDX.bshift]);
    {
        size_t w = 0;
        for (auto& s : seeds) {
            IDX.lookup(s.h, s.p, s.n);
            if (s.n) seeds[w++] = s;
        }
        seeds.resize(w);
    }
    if (seeds.empty()) return 0;
    std::sort(seeds.begin(), seeds.end(), [](const Seed& a, const Seed& b) { return a.n < b.n; });
    auto& hits = tb.hits;
    hits.clear();
    int nsel = 0;
    u64 tot = 0;
    const int SB = IDX.posbits;  // strand bit sits right above the diagonal bits
    for (const Seed& s : seeds) {
        if (!(s.n <= (u32)P_OCC_LOW || tot + s.n <= (u64)P_CHEAP || (nsel < P_MINSEL && s.n <= (u32)P_OCC_MAX && tot + s.n <= (u64)P_BUDGET))) break;
        nsel++;
        tot += s.n;
        for (u32 j = 0; j < s.n; j++) {
            u64 e = s.p[j];
            i64 rpos = (i64)((e >> 1) & IDX.posmask);
            u8 rev = (u8)((e & 1) ^ s.st);
            i64 diag = rev ? rpos - (L - k - s.qpos) : rpos - s.qpos;
            hits.push_back(((u64)rev << SB) | (u64)diag);
        }
    }
    int flags = (nsel * 2 < (int)seeds.size()) ? 1 : 0;
    if (!g_dbg_name.empty() && g_dbg_name == std::string(rd.rec->name, rd.rec->nlen)) {
        fprintf(stderr, "DBG seeds nsel=%d:", nsel);
        for (auto& s : seeds) fprintf(stderr, " %d@%d", (int)s.n, s.qpos);
        fprintf(stderr, "\n");
    }
    if (hits.empty()) return flags;
    sort_keys(hits, tb.hits2, SB + 1);
    size_t i = 0, n = hits.size();
    const u64 DM = (1ULL << SB) - 1;
    while (i < n) {
        u64 h0 = hits[i];
        u8 rev = (u8)(h0 >> SB);
        i64 d0 = (i64)(h0 & DM);
        size_t j = i;
        i64 prev = d0, mode = d0, rund = d0;
        int modec = 0, runc = 0;
        while (j < n) {
            u64 hj = hits[j];
            if ((u8)(hj >> SB) != rev) break;
            i64 d = (i64)(hj & DM);
            if (d - prev > 8 || d - d0 > 40) break;
            if (d == rund)
                runc++;
            else {
                rund = d;
                runc = 1;
            }
            if (runc > modec) {
                modec = runc;
                mode = d;
            }
            prev = d;
            j++;
        }
        Cand c;
        c.rev = rev;
        c.diag = mode;
        c.dlo = d0;
        c.dhi = prev;
        c.nseed = (int)(j - i);
        c.multi = (prev != d0);
        c.gapped = 0;
        c.paired = 0;
        c.split = 0;
        c.sp = c.st = 0;
        c.score = 0;
        cs.push_back(c);
        i = j;
    }
    return flags;
}

// mark clusters of X that have a cluster of Y (the mate) inside the insert-size window
static void mark_pairs(std::vector<Cand>& X, int Lx, const std::vector<Cand>& Y, int Ly) {
    if (X.empty() || Y.empty()) return;
    size_t xs = 0, ys = 0;
    while (xs < X.size() && !X[xs].rev) xs++;
    while (ys < Y.size() && !Y[ys].rev) ys++;
    // forward X with reverse Y
    {
        size_t p = ys;
        for (size_t a = 0; a < xs; a++) {
            i64 lo = X[a].diag + g_minins - Ly - 40, hi = X[a].diag + g_maxins - Ly + 40;
            while (p < Y.size() && Y[p].diag < lo) p++;
            if (p < Y.size() && Y[p].diag <= hi) X[a].paired = 1;
        }
    }
    // reverse X with forward Y
    {
        size_t p = 0;
        for (size_t a = xs; a < X.size(); a++) {
            i64 lo = X[a].diag + Lx - g_maxins - 40, hi = X[a].diag + Lx - g_minins + 40;
            while (p < ys && Y[p].diag < lo) p++;
            if (p < ys && Y[p].diag <= hi) X[a].paired = 1;
        }
    }
}

// Phase 2: verify clusters (ungapped, then banded DP where needed), dedupe, sort by score.
static int eval_clusters(RD& rd, std::vector<Cand>& cs, std::vector<Cand>& out, TBuf& tb, int flags) {
    out.clear();
    if (cs.empty()) return flags;
    const int L = rd.L;
    // order: clusters with a mate cluster in range first, then by seed count
    auto& ck = tb.ckey;
    ck.clear();
    for (size_t i = 0; i < cs.size(); i++) {
        u64 key = ((u64)(cs[i].paired ? 0 : 1) << 60) | ((u64)(0xFFFFFF - std::min(cs[i].nseed, 0xFFFFFF)) << 32) | (u64)i;
        ck.push_back(key);
    }
    if (ck.size() > (size_t)P_MAXEVAL) {
        std::nth_element(ck.begin(), ck.begin() + P_MAXEVAL, ck.end());
        ck.resize(P_MAXEVAL);
        flags |= 2;
    }
    if (ck.size() > 1) std::sort(ck.begin(), ck.end());
    int nunp = 0;
    for (size_t x = 0; x < ck.size(); x++) {
        Cand& c = cs[(u32)ck[x]];
        if (!c.paired) {
            if (nunp >= P_MAXUNP) {
                flags |= 2;
                break;
            }
        }
        if (c.diag < 64 || c.diag + L + 64 > G.total) continue;
        if (x + 3 < ck.size()) __builtin_prefetch(&G.pk[(size_t)(cs[(u32)ck[x + 3]].diag >> 5)]);
        eval_ungapped(rd, c);
        if (!c.paired) nunp++;
        out.push_back(c);
    }
    int best = 0;
    for (auto& c : out) best = std::max(best, c.score);
    // gapped alignment for candidates that may profit, most promising first
    {
        auto& dk = tb.ckey;
        dk.clear();
        for (size_t i = 0; i < out.size(); i++) {
            const Cand& c = out[i];
            bool need = c.qs >= P_CLIPMIN || L - c.qe >= P_CLIPMIN;
            if (!need) continue;
            int pot = (c.multi && (P_DPORDER == 0 || P_DPORDER == 2)) ? L : std::min(L, c.score + c.qs + (L - c.qe) - 7);
            if (pot < best - P_DPMARGIN) continue;
            if (P_DPORDER == 0 || P_DPORDER == 3) pot = 0xFFFF - (int)i;
            dk.push_back(((u64)(0xFFFF - pot) << 32) | (u64)i);
        }
        if (dk.size() > 1) std::sort(dk.begin(), dk.end());
        int ndp = 0;
        const int dpbudget = 4 * P_MAXDP;
        for (u64 key : dk) {
            if (ndp >= dpbudget) break;
            Cand& c = out[(u32)key];
            int pot = 0xFFFF - (int)(key >> 32);
            if ((P_DPORDER == 1 || P_DPORDER == 2) && pot < best - P_DPMARGIN) break;
            ndp += run_dp(rd, c, tb, best);
            best = std::max(best, c.score);
        }
    }
    // filter, dedupe, sort
    const int ms = min_score(L);
    size_t w = 0;
    for (size_t x = 0; x < out.size(); x++)
        if (out[x].score >= ms) out[w++] = out[x];
    out.resize(w);
    if (out.size() > 1) {
        std::sort(out.begin(), out.end(), [](const Cand& a, const Cand& b) { return a.rev != b.rev ? a.rev < b.rev : a.es < b.es; });
        w = 0;
        const int tol = L / 3;
        for (size_t x = 1; x < out.size(); x++) {
            if (out[x].rev == out[w].rev && out[x].es - out[w].es <= tol) {
                if (out[x].score > out[w].score) out[w] = out[x];
            } else
                out[++w] = out[x];
        }
        out.resize(w + 1);
        std::sort(out.begin(), out.end(), [](const Cand& a, const Cand& b) { return a.score > b.score; });
        if ((int)out.size() > P_MAXC) {
            out.resize(P_MAXC);
            flags |= 2;
        }
    }
    return flags;
}

static int seed_cands(RD& rd, std::vector<Cand>& out, TBuf& tb) {
    int fl = collect_clusters(rd, tb.tmp, tb);
    return eval_clusters(rd, tb.tmp, out, tb, fl);
}

static void build_rhash(RD& rd, int s) {
    rd.rk[s].assign(RH, 0);
    rd.rv[s].assign(RH, 0);
    rd.rbuilt[s] = true;
    const u8* c = rd.c[s].data();
    u32 km = 0;
    int l = 0;
    const u32 mask = (1u << (2 * KR)) - 1;
    u32* rk = rd.rk[s].data();
    u16* rv = rd.rv[s].data();
    for (int i = 0; i < rd.L; i++) {
        if (c[i] > 3) {
            l = 0;
            continue;
        }
        km = ((km << 2) | c[i]) & mask;
        if (++l < KR) continue;
        u32 key = km + 1;
        u32 h = (key * 2654435761u) >> 22;
        while (rk[h] && rk[h] != key) h = (h + 1) & (RH - 1);
        if (!rk[h]) {
            rk[h] = key;
            rv[h] = (u16)(i - KR + 1);
        }
    }
}

// search the mate of anchor `a` inside the insert-size window
static bool rescue(RD& m, const Cand& a, Cand& out, TBuf& tb) {
    const int Lm = m.L;
    if (Lm < KR + 4 || Lm > 600) return false;
    int ms = a.rev ? 0 : 1;
    i64 d0, d1;
    if (!a.rev) {
        d0 = a.es + g_minins - Lm;
        d1 = a.es + g_maxins - Lm;
    } else {
        d0 = a.ee - g_maxins;
        d1 = a.ee - g_minins;
    }
    int ctg = G.contig_of((a.rs + a.re) / 2);
    i64 cs = G.off[ctg], ce = cs + G.len[ctg];
    if (d0 < cs - Lm / 2) d0 = cs - Lm / 2;
    if (d1 > ce - Lm / 2) d1 = ce - Lm / 2;
    if (d1 < d0) return false;
    if (!m.rbuilt[ms]) build_rhash(m, ms);
    int nd = int(d1 - d0 + 1);
    tb.votes.assign(nd, 0);
    u16* votes = tb.votes.data();
    const u8* ref = G.seq.data();
    i64 r0 = d0, r1 = d1 + Lm;
    u32 km = 0;
    int l = 0;
    const u32 mask = (1u << (2 * KR)) - 1;
    const u32* rk = m.rk[ms].data();
    const u16* rv = m.rv[ms].data();
    for (i64 r = r0; r < r1; r++) {
        u8 c = ref[r];
        if (c > 3) {
            l = 0;
            continue;
        }
        km = ((km << 2) | c) & mask;
        if (++l < KR) continue;
        u32 key = km + 1;
        u32 h = (key * 2654435761u) >> 22;
        while (rk[h] && rk[h] != key) h = (h + 1) & (RH - 1);
        if (rk[h]) {
            i64 d = (r - KR + 1) - rv[h];
            if (d >= d0 && d <= d1) votes[d - d0]++;
        }
    }
    int bv = 0, bd = -1;
    for (int i = 0; i < nd; i++)
        if (votes[i] > bv) {
            bv = votes[i];
            bd = i;
        }
    if (bv < 2) return false;
    int thr = std::max(2, bv / 8), lo = bd, hi = bd;
    for (int i = std::max(0, bd - 16); i <= std::min(nd - 1, bd + 16); i++)
        if (votes[i] >= thr) {
            lo = std::min(lo, i);
            hi = std::max(hi, i);
        }
    Cand c;
    c.rev = (u8)ms;
    c.diag = d0 + bd;
    c.dlo = d0 + lo;
    c.dhi = d0 + hi;
    c.multi = (lo != hi);
    c.nseed = 0;
    c.gapped = 0;
    c.paired = 0;
    c.split = 0;
    c.sp = c.st = 0;
    c.score = 0;
    if (c.diag < 64 || c.diag + Lm + 64 > G.total) return false;
    eval_ungapped(m, c);
    if (c.qs >= P_CLIPMIN || Lm - c.qe >= P_CLIPMIN) run_dp(m, c, tb);
    if (c.score < min_score(Lm)) return false;
    out = c;
    return true;
}

static bool add_cand(std::vector<Cand>& v, const Cand& c, int L) {
    const int tol = L / 3;
    for (auto& x : v)
        if (x.rev == c.rev && std::llabs(x.es - c.es) <= tol) {
            if (c.score > x.score) {
                x = c;
                return true;
            }
            return false;
        }
    v.push_back(c);
    return true;
}

static inline int ins_pen(i64 isz) {
    double z = (isz - g_mean) / g_sd;
    double p = 0.5 * z * z;
    return p > 15 ? 15 : (int)p;
}

static void do_pair(const std::vector<Cand>& A, const std::vector<Cand>& B, TBuf& tb, int& bi, int& bj, int& bs) {
    tb.bp1.assign(A.size(), INT_MIN);
    tb.bm1.assign(A.size(), -1);
    tb.bp2.assign(B.size(), INT_MIN);
    tb.bm2.assign(B.size(), -1);
    bi = bj = -1;
    bs = INT_MIN;
    if (A.empty() || B.empty()) return;
    auto& pf = tb.pf;
    auto& pr = tb.pr;
    pf.clear();
    pr.clear();
    for (size_t j = 0; j < B.size(); j++) {
        if (B[j].rev)
            pr.emplace_back(B[j].ee, (int)j);
        else
            pf.emplace_back(B[j].es, (int)j);
    }
    if (pf.size() > 1) std::sort(pf.begin(), pf.end());
    if (pr.size() > 1) std::sort(pr.begin(), pr.end());
    for (size_t i = 0; i < A.size(); i++) {
        const Cand& a = A[i];
        i64 lo, hi;
        if (!a.rev) {
            lo = a.es + g_minins;
            hi = a.es + g_maxins;
        } else {
            lo = a.ee - g_maxins;
            hi = a.ee - g_minins;
        }
        auto& v = a.rev ? pf : pr;
        size_t p = 0;
        if (v.size() > 8) p = std::lower_bound(v.begin(), v.end(), std::make_pair(lo, -1)) - v.begin();
        for (; p < v.size(); p++) {
            i64 x = v[p].first;
            if (x < lo) continue;
            if (x > hi) break;
            int j = v[p].second;
            const Cand& b = B[j];
            i64 isz = a.rev ? a.ee - b.es : b.ee - a.es;
            int s = a.score + b.score - ins_pen(isz);
            if (s > tb.bp1[i]) {
                tb.bp1[i] = s;
                tb.bm1[i] = j;
            }
            if (s > tb.bp2[j]) {
                tb.bp2[j] = s;
                tb.bm2[j] = (int)i;
            }
            if (s > bs) {
                bs = s;
                bi = (int)i;
                bj = j;
            }
        }
    }
}

static inline int mq_from(double others) {
    double perr = others / (1.0 + others);
    if (perr < 1e-6) return 60;
    int q = (int)(-10.0 * log10(perr) + 0.5);
    return q > 60 ? 60 : (q < 0 ? 0 : q);
}

static void append_int(std::string& s, i64 v) {
    char b[24];
    int n = 0;
    bool neg = v < 0;
    u64 x = neg ? (u64)(-v) : (u64)v;
    do {
        b[n++] = char('0' + x % 10);
        x /= 10;
    } while (x);
    if (neg) s.push_back('-');
    while (n) s.push_back(b[--n]);
}

// clamp an op list (len<<4|op, 0=M 1=I 2=D) starting at ref `start` to contig ctg; produce cigar string
static bool cigar_finish(std::vector<u32>& ops, i64 start, int ctg, std::string& cig, i64& pos, i64& endpos) {
    i64 cs = G.off[ctg], ce = cs + G.len[ctg];
    i64 rp = start;
    size_t a = 0;
    i64 lead = 0;
    while (a < ops.size()) {
        u32 op = ops[a] & 15;
        i64 len = ops[a] >> 4;
        if (rp >= cs && op == 0) break;
        if (op == 0) {
            i64 take = std::min<i64>(len, cs - rp);
            lead += take;
            rp += take;
            len -= take;
            if (len) {
                ops[a] = (u32)(len << 4);
                break;
            }
            a++;
        } else if (op == 1) {
            lead += len;
            a++;
        } else {
            rp += len;
            a++;
        }
    }
    i64 rend = rp;
    for (size_t x = a; x < ops.size(); x++)
        if ((ops[x] & 15) != 1) rend += ops[x] >> 4;
    size_t b = ops.size();
    i64 trail = 0;
    while (b > a) {
        u32 op = ops[b - 1] & 15;
        i64 len = ops[b - 1] >> 4;
        if (rend <= ce && op == 0) break;
        if (op == 0) {
            i64 take = std::min<i64>(len, rend - ce);
            trail += take;
            rend -= take;
            len -= take;
            if (len) {
                ops[b - 1] = (u32)(len << 4);
                break;
            }
            b--;
        } else if (op == 1) {
            trail += len;
            b--;
        } else {
            rend -= len;
            b--;
        }
    }
    if (a >= b) return false;
    pos = rp - cs + 1;
    endpos = rend - cs;
    cig.clear();
    if (lead) {
        append_int(cig, lead);
        cig.push_back('S');
    }
    for (size_t x = a; x < b; x++) {
        append_int(cig, ops[x] >> 4);
        cig.push_back("MID"[ops[x] & 15]);
    }
    if (trail) {
        append_int(cig, trail);
        cig.push_back('S');
    }
    return true;
}

struct Fin {
    bool ok = false;
    int ctg = 0;
    i64 pos = 0, endpos = 0;
    std::string cig;
    u8 rev = 0;
    int score = 0;
};

static void push_op(std::vector<u32>& ops, u32 op, i64 len) {
    if (len <= 0) return;
    if (!ops.empty() && (ops.back() & 15) == op)
        ops.back() += (u32)(len << 4);
    else
        ops.push_back((u32)(len << 4) | op);
}

static void final_aln(const RD& rd, const Cand& c0, TBuf& tb, Fin& f) {
    const int L = rd.L;
    std::vector<u32> ops;
    i64 start;
    Cand c = c0;
    if (c.gapped && c.split) {
        push_op(ops, 0, c.sp);
        if (c.st > 0) {
            push_op(ops, 2, c.st);
            push_op(ops, 0, L - c.sp);
        } else {
            push_op(ops, 1, -c.st);
            push_op(ops, 0, L - c.sp + c.st);
        }
        start = c.es;
    } else if (c.gapped) {
        std::vector<u32> core;
        Cand t = c;
        t.score = 0;
        band_align(rd, t, c.dlo, c.dhi, tb, &core);
        if (g_verbose) g_ndp_final++;
        push_op(ops, 0, t.qs);
        for (u32 o : core) push_op(ops, o & 15, o >> 4);
        push_op(ops, 0, L - t.qe);
        start = t.rs - t.qs;
        c = t;
    } else {
        push_op(ops, 0, L);
        start = c.es;
    }
    f.ctg = G.contig_of((c.rs + c.re) / 2);
    f.rev = c.rev;
    f.score = c0.score;
    f.ok = cigar_finish(ops, start, f.ctg, f.cig, f.pos, f.endpos);
}

static void sam_record(std::string& out, const Rec& r, int flag, const Fin* f, int mq, const Fin* mate, bool paired_rec) {
    out.append(r.name, r.nlen);
    out.push_back('\t');
    append_int(out, flag);
    out.push_back('\t');
    if (f && f->ok) {
        out += G.names[f->ctg];
        out.push_back('\t');
        append_int(out, f->pos);
        out.push_back('\t');
        append_int(out, mq);
        out.push_back('\t');
        out += f->cig;
        out.push_back('\t');
    } else
        out += "*\t0\t0\t*\t";
    if (paired_rec && mate && mate->ok) {
        if (f && f->ok && f->ctg == mate->ctg)
            out.push_back('=');
        else
            out += G.names[mate->ctg];
        out.push_back('\t');
        append_int(out, mate->pos);
        out.push_back('\t');
        i64 tlen = 0;
        if (f && f->ok && f->ctg == mate->ctg) {
            i64 lo = std::min(f->pos, mate->pos), hi = std::max(f->endpos, mate->endpos);
            tlen = hi - lo + 1;
            if (f->pos > mate->pos || (f->pos == mate->pos && f->rev)) tlen = -tlen;
        }
        append_int(out, tlen);
    } else
        out += "*\t0\t0";
    out += "\t*\t*";
    if (f && f->ok) {
        out += "\tAS:i:";
        append_int(out, f->score);
    }
    out.push_back('\n');
}

static void dbg_cands(const char* tag, const RD& rd, const std::vector<Cand>& v) {
    fprintf(stderr, "DBG %s %.*s L=%d ncand=%zu\n", tag, rd.rec->nlen, rd.rec->name, rd.L, v.size());
    for (auto& c : v) {
        int ctg = G.contig_of(c.diag);
        fprintf(stderr, "   %s:%lld rev=%d nseed=%d paired=%d score=%d qs=%d qe=%d gapped=%d multi=%d\n", G.names[ctg].c_str(),
                (long long)(c.diag - G.off[ctg]), c.rev, c.nseed, c.paired, c.score, c.qs, c.qe, c.gapped, c.multi);
    }
}

static void map_pair(RD& r1, RD& r2, TBuf& tb, std::string& out) {
    auto& A = tb.A;
    auto& B = tb.B;
    int fl1 = collect_clusters(r1, tb.tmp, tb), fl2 = collect_clusters(r2, tb.tmp2, tb);
    mark_pairs(tb.tmp, r1.L, tb.tmp2, r2.L);
    mark_pairs(tb.tmp2, r2.L, tb.tmp, r1.L);
    bool dbg = !g_dbg_name.empty() && g_dbg_name == std::string(r1.rec->name, r1.rec->nlen);
    if (dbg) {
        dbg_cands("clusters1", r1, tb.tmp);
        dbg_cands("clusters2", r2, tb.tmp2);
    }
    fl1 = eval_clusters(r1, tb.tmp, A, tb, fl1);
    fl2 = eval_clusters(r2, tb.tmp2, B, tb, fl2);
    if (dbg) {
        dbg_cands("eval1", r1, A);
        dbg_cands("eval2", r2, B);
        fprintf(stderr, "DBG flags %d %d\n", fl1, fl2);
    }
    int bi, bj, bs;
    do_pair(A, B, tb, bi, bj, bs);
    int bestA = A.empty() ? 0 : A[0].score, bestB = B.empty() ? 0 : B[0].score;
    bool added = false;
    {
        size_t nA = A.size(), nB = B.size();
        int nr = 0;
        for (size_t i = 0; i < nA && nr < P_NRESC; i++) {
            if (A[i].score < bestA - 20) break;
            int j = tb.bm1[i];
            if (j >= 0 && B[j].score >= bestB - 5) continue;
            nr++;
            Cand c;
            if (rescue(r2, A[i], c, tb)) added |= add_cand(B, c, r2.L);
        }
        nr = 0;
        for (size_t j = 0; j < nB && nr < P_NRESC; j++) {
            if (B[j].score < bestB - 20) break;
            int i = tb.bm2[j];
            if (i >= 0 && i < (int)nA && A[i].score >= bestA - 5) continue;
            nr++;
            Cand c;
            if (rescue(r1, B[j], c, tb)) added |= add_cand(A, c, r1.L);
        }
    }
    if (added) {
        do_pair(A, B, tb, bi, bj, bs);
        bestA = 0;
        bestB = 0;
        for (auto& c : A) bestA = std::max(bestA, c.score);
        for (auto& c : B) bestB = std::max(bestB, c.score);
    }
    bool paired = (bi >= 0 && bs >= bestA + bestB - P_UNPAIRED);
    int i1 = -1, i2 = -1, mq1 = 0, mq2 = 0;
    const double lam = P_LAMBDA;
    if (paired) {
        i1 = bi;
        i2 = bj;
        double o1 = 0, o2 = 0;
        for (size_t i = 0; i < A.size(); i++) {
            if ((int)i == bi) continue;
            int T = std::max(tb.bp1[i], A[i].score + bestB - P_UNPAIRED);
            int d = T - bs;
            if (d > -40) o1 += exp(lam * d);
        }
        for (size_t j = 0; j < B.size(); j++) {
            if ((int)j == bj) continue;
            int T = std::max(tb.bp2[j], B[j].score + bestA - P_UNPAIRED);
            int d = T - bs;
            if (d > -40) o2 += exp(lam * d);
        }
        // truncated candidate lists hide further alternatives
        if (fl1 & 2) o1 = o1 * P_TRUNCMUL + P_TRUNCADD;
        if (fl2 & 2) o2 = o2 * P_TRUNCMUL + P_TRUNCADD;
        mq1 = mq_from(o1);
        mq2 = mq_from(o2);
        if ((fl1 & 3) && (fl2 & 3)) {
            mq1 = std::min(mq1, 25);
            mq2 = std::min(mq2, 25);
        }
        // a pair of two poor alignments is weak evidence whatever the alternatives look like
        if (A[bi].score * 2 < r1.L && B[bj].score * 2 < r2.L) {
            mq1 = std::min(mq1, 10);
            mq2 = std::min(mq2, 10);
        }
    } else {
        if (!A.empty()) {
            i1 = 0;
            for (size_t i = 1; i < A.size(); i++)
                if (A[i].score > A[i1].score) i1 = (int)i;
            double o = 0;
            for (size_t i = 0; i < A.size(); i++)
                if ((int)i != i1 && A[i].score - bestA > -40) o += exp(lam * (A[i].score - bestA));
            mq1 = mq_from(o);
            if (fl1 & 3) mq1 = std::min(mq1, 20);
            if (A[i1].score < r1.L / 2) mq1 = std::min(mq1, 10);
        }
        if (!B.empty()) {
            i2 = 0;
            for (size_t j = 1; j < B.size(); j++)
                if (B[j].score > B[i2].score) i2 = (int)j;
            double o = 0;
            for (size_t j = 0; j < B.size(); j++)
                if ((int)j != i2 && B[j].score - bestB > -40) o += exp(lam * (B[j].score - bestB));
            mq2 = mq_from(o);
            if (fl2 & 3) mq2 = std::min(mq2, 20);
            if (B[i2].score < r2.L / 2) mq2 = std::min(mq2, 10);
        }
    }
    Fin f1, f2;
    if (i1 >= 0) final_aln(r1, A[i1], tb, f1);
    if (i2 >= 0) final_aln(r2, B[i2], tb, f2);
    bool proper = paired && f1.ok && f2.ok;
    int fg1 = 0x1 | 0x40, fg2 = 0x1 | 0x80;
    if (!f1.ok) {
        fg1 |= 0x4;
        fg2 |= 0x8;
    } else if (f1.rev) {
        fg1 |= 0x10;
        fg2 |= 0x20;
    }
    if (!f2.ok) {
        fg2 |= 0x4;
        fg1 |= 0x8;
    } else if (f2.rev) {
        fg2 |= 0x10;
        fg1 |= 0x20;
    }
    if (proper) {
        fg1 |= 0x2;
        fg2 |= 0x2;
    }
    sam_record(out, *r1.rec, fg1, &f1, mq1, &f2, true);
    sam_record(out, *r2.rec, fg2, &f2, mq2, &f1, true);
}

static void estimate_insert(const std::string& t1, const std::string& t2, int nt) {
    std::vector<Rec> a, b;
    parse_fastq(t1, a);
    parse_fastq(t2, b);
    i64 n = (i64)std::min(a.size(), b.size());
    std::vector<i64> isz;
    std::mutex m;
    std::vector<TBuf> tbs(nt);
    std::vector<RD> rds(2 * nt);
    parallel_for(n, nt, [&](i64 i, int t) {
        RD& r1 = rds[2 * t];
        RD& r2 = rds[2 * t + 1];
        prep_read(a[i], r1);
        prep_read(b[i], r2);
        TBuf& tb = tbs[t];
        seed_cands(r1, tb.A, tb);
        seed_cands(r2, tb.B, tb);
        auto& A = tb.A;
        auto& B = tb.B;
        if (A.empty() || B.empty()) return;
        if (A[0].score < r1.L * 7 / 10 || B[0].score < r2.L * 7 / 10) return;
        if (A.size() > 1 && A[1].score > A[0].score - 10) return;
        if (B.size() > 1 && B[1].score > B[0].score - 10) return;
        if (A[0].rev == B[0].rev) return;
        const Cand& f = A[0].rev ? B[0] : A[0];
        const Cand& r = A[0].rev ? A[0] : B[0];
        i64 d = r.ee - f.es;
        if (d <= 0 || d > 5000) return;
        std::lock_guard<std::mutex> lk(m);
        isz.push_back(d);
    });
    if (isz.size() >= 100) {
        std::sort(isz.begin(), isz.end());
        double med = (double)isz[isz.size() / 2];
        std::vector<double> dev;
        for (i64 x : isz) dev.push_back(fabs(x - med));
        std::sort(dev.begin(), dev.end());
        double sd = 1.4826 * dev[dev.size() / 2];
        if (sd < 5) sd = 5;
        g_mean = med;
        g_sd = sd;
    } else {
        g_mean = 400;
        g_sd = 120;
    }
    double hw = std::max(6.0 * g_sd, 40.0);
    g_minins = (int)std::max(20.0, g_mean - hw);
    g_maxins = (int)std::min(5500.0, g_mean + hw);
    if (g_verbose)
        fprintf(stderr, "[%8.2fs] insert size: n=%zu mean=%.1f sd=%.1f window=[%d,%d]\n", now_s() - g_t0, isz.size(), g_mean, g_sd,
                g_minins, g_maxins);
}

// ------------------------------------------------------------------ long reads
static int L_CAP1 = 32, L_CAP2 = 1500, L_LOOK = 64, L_LOOK2 = 200, L_MAXGAP = 5000, L_BW = 500;
static i64 L_BUDGET2 = 60000;
static int g_gapcost[2048];

struct Chain {
    int score, end, n, first;
    u32 qs, qe;
};

// one chaining pass over the seeds in tb.seeds; fills tb.anchors/f/pred, returns primary chain and runner-up score
static bool long_chain(TBuf& tb, int L, u32 cap, i64 budget, int look, int skip, Chain& P, int& s2) {
    const int k = IDX.k;
    auto& seeds = tb.seeds;
    auto& an = tb.anchors;
    an.clear();
    // respect the anchor budget strictly: rarest seeds first, ties spread over the read
    {
        i64 tot = 0;
        for (auto& s : seeds)
            if (s.n <= cap) tot += s.n;
        auto& sel = tb.ckey;
        sel.clear();
        if (tot > budget) {
            for (size_t i = 0; i < seeds.size(); i++)
                if (seeds[i].n <= cap) sel.push_back(((u64)seeds[i].n << 40) | ((mixbits(i + 1, 0xFFFFF) & 0xFFFFF) << 20) | (u64)i);
            std::sort(sel.begin(), sel.end());
            i64 acc = 0;
            size_t keep = 0;
            for (; keep < sel.size(); keep++) {
                i64 o = (i64)(sel[keep] >> 40);
                if (acc + o > budget) break;
                acc += o;
            }
            sel.resize(keep);
            for (u64& x : sel) x &= 0xFFFFF;
        } else {
            for (size_t i = 0; i < seeds.size(); i++)
                if (seeds[i].n <= cap) sel.push_back((u64)i);
        }
        for (u64 si : sel) {
            const Seed& s = seeds[si];
            for (u32 j = 0; j < s.n; j++) {
                u64 e = s.p[j];
                u64 rpos = (e >> 1) & IDX.posmask;
                u64 rev = (e & 1) ^ s.st;
                u32 q = rev ? (u32)(L - k - s.qpos) : (u32)s.qpos;
                an.push_back((rev << 63) | (rpos << 32) | q);
            }
        }
    }
    const int N = (int)an.size();
    if (N == 0) return false;
    sort_keys(an, tb.hits2, 64);
    tb.f.resize(N);
    tb.pred.resize(N);
    int* f = tb.f.data();
    int* pred = tb.pred.data();
    const u64* a = an.data();
    for (int i = 0; i < N; i++) {
        const u64 ai = a[i];
        const i64 ri = (i64)((ai >> 32) & 0x7fffffff);
        const i64 qi = (i64)(u32)ai;
        const u64 sti = ai >> 63;
        int best = k, bp = -1, since = 0;
        int jlo = std::max(0, i - look);
        for (int j = i - 1; j >= jlo; j--) {
            const u64 aj = a[j];
            if ((aj >> 63) != sti) break;
            i64 dr = ri - (i64)((aj >> 32) & 0x7fffffff);
            if (dr > L_MAXGAP) break;
            i64 dq = qi - (i64)(u32)aj;
            if (dq <= 0 || dr <= 0 || dq > L_MAXGAP) continue;
            i64 g = dr > dq ? dr - dq : dq - dr;
            if (g > L_BW) continue;
            int sc = f[j] + (int)std::min<i64>(std::min(dr, dq), k) - g_gapcost[g];
            if (sc > best) {
                best = sc;
                bp = j;
                since = 0;
            } else if (bp >= 0 && ++since > skip)
                break;
        }
        f[i] = best;
        pred[i] = bp;
    }
    // chain ends: anchors without a better-scoring successor
    tb.used.assign(N, 0);
    u8* used = tb.used.data();
    for (int i = 0; i < N; i++)
        if (pred[i] >= 0 && f[i] > f[pred[i]]) used[pred[i]] = 1;
    auto& order = tb.order;
    order.clear();
    for (int i = 0; i < N; i++)
        if (!used[i]) order.push_back(i);
    std::sort(order.begin(), order.end(), [&](int x, int y) { return f[x] != f[y] ? f[x] > f[y] : x < y; });
    memset(used, 0, N);
    std::vector<Chain> chains;
    int bestsc = f[order[0]];
    const int NO = (int)order.size();
    for (int oi = 0; oi < NO; oi++) {
        int idx = order[oi];
        if (f[idx] < std::max(2 * k, bestsc / 8)) break;
        if (used[idx]) continue;
        int j = idx, n = 0, lastj = idx;
        while (j >= 0 && !used[j]) {
            used[j] = 1;
            lastj = j;
            n++;
            j = pred[j];
        }
        int sc = f[idx] - (j >= 0 ? f[j] : 0);
        if (n < 2 && !chains.empty()) continue;
        Chain c;
        c.score = sc;
        c.end = idx;
        c.n = n;
        c.first = lastj;
        c.qs = (u32)a[lastj];
        c.qe = (u32)a[idx] + k;
        chains.push_back(c);
        if (chains.size() >= 64) break;
    }
    if (chains.empty()) return false;
    size_t pi = 0;
    for (size_t x = 1; x < chains.size(); x++)
        if (chains[x].score > chains[pi].score) pi = x;
    P = chains[pi];
    s2 = 0;
    for (size_t x = 0; x < chains.size(); x++) {
        if (x == pi) continue;
        const Chain& c = chains[x];
        i64 ov = (i64)std::min(c.qe, P.qe) - (i64)std::max(c.qs, P.qs);
        i64 ml = std::min<i64>(c.qe - c.qs, P.qe - P.qs);
        if (ov * 2 >= ml && c.score > s2) s2 = c.score;
    }
    return true;
}

static inline bool chain_weak(const TBuf& tb, const Chain& P, int L) {
    const u64* a = tb.anchors.data();
    i64 qspan = (i64)P.qe - (i64)P.qs;
    i64 rspan = (i64)((a[P.end] >> 32) & 0x7fffffff) - (i64)((a[P.first] >> 32) & 0x7fffffff) + IDX.k;
    if (qspan * 10 < (i64)L * 7) return true;
    if (std::llabs(rspan - qspan) * 12 > qspan) return true;
    if ((i64)P.score * 8 < L) return true;
    return false;
}

static void map_long(const Rec& r, TBuf& tb, std::string& out) {
    const int L = r.L, k = IDX.k;
    tb.lc.resize(L + 1);
    for (int i = 0; i < L; i++) tb.lc[i] = g_code[(unsigned char)r.seq[i]];
    auto& seeds = tb.seeds;
    seeds.clear();
    sketch(tb.lc.data(), L, IDX, [&](u64 h, i64 pos, u8 st) {
        Seed s;
        s.h = h;
        s.qpos = (int)pos;
        s.st = st;
        s.p = nullptr;
        s.n = 0;
        __builtin_prefetch(&IDX.boff[h >> IDX.bshift]);
        seeds.push_back(s);
    });
    {
        const size_t ns = seeds.size(), PF = 16;
        for (size_t i = 0; i < std::min(PF, ns); i++) __builtin_prefetch(IDX.ent.data() + IDX.boff[seeds[i].h >> IDX.bshift]);
        size_t w = 0;
        for (size_t i = 0; i < ns; i++) {
            if (i + PF < ns) __builtin_prefetch(IDX.ent.data() + IDX.boff[seeds[i + PF].h >> IDX.bshift]);
            Seed s = seeds[i];
            IDX.lookup(s.h, s.p, s.n);
            if (s.n) seeds[w++] = s;
        }
        seeds.resize(w);
    }
    auto unmapped = [&]() {
        out.append(r.name, r.nlen);
        out += "\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\n";
    };
    if (seeds.empty()) {
        unmapped();
        return;
    }
    u32 cap = (u32)L_CAP1;
    {
        int need = std::max(12, (int)seeds.size() / 12);
        int nlow = 0;
        for (auto& s : seeds)
            if (s.n <= cap) nlow++;
        if (nlow < need) {
            std::vector<u32> occ;
            occ.reserve(seeds.size());
            for (auto& s : seeds) occ.push_back(s.n);
            size_t kth = std::min((size_t)need, occ.size()) - 1;
            std::nth_element(occ.begin(), occ.begin() + kth, occ.end());
            cap = std::min((u32)L_CAP2, std::max(cap, occ[kth]));
        }
    }
    Chain P;
    int s2 = 0;
    bool ok = long_chain(tb, L, cap, 400000, L_LOOK, 1 << 30, P, s2);
    int pass = 1;
    if (!ok || chain_weak(tb, P, L)) {
        // second, more thorough pass: more repetitive seeds and a much longer look-back
        Chain P2;
        int s22 = 0;
        int sc1 = ok ? P.score : -1;
        bool ok2 = long_chain(tb, L, (u32)L_CAP2, L_BUDGET2, L_LOOK2, 80, P2, s22);
        if (ok2 && P2.score >= sc1) {
            P = P2;
            s2 = s22;
            ok = true;
            pass = 2;
        } else if (ok) {
            long_chain(tb, L, cap, 400000, L_LOOK, 1 << 30, P, s2);  // restore pass-1 state
        }
    }
    if (!ok) {
        unmapped();
        return;
    }
    const u64* a = tb.anchors.data();
    const int* pred = tb.pred.data();
    int mq;
    {
        double ratio = (double)s2 / (double)std::max(1, P.score);
        double q = 250.0 * (1.0 - ratio);
        if (q > 60) q = 60;
        if (P.n < 10) q *= P.n / 10.0;
        double cov = (double)(P.qe - P.qs) / (double)std::max(1, L);
        if (cov < 0.5) q *= cov / 0.5;
        double dens = (double)P.score / (double)std::max(1, L);
        if (dens < 0.1) q *= dens / 0.1;
        mq = (int)q;
        if (mq < 0) mq = 0;
        if (mq > 60) mq = 60;
    }
    // collect primary chain anchors
    std::vector<int> ch;
    for (int j = P.end; j >= 0; j = pred[j]) {
        ch.push_back(j);
        if (j == P.first) break;
    }
    std::reverse(ch.begin(), ch.end());
    std::vector<u32> ops;
    u8 rev = (u8)(a[P.end] >> 63);
    auto AR = [&](int x) { return (i64)((a[x] >> 32) & 0x7fffffff); };
    auto AQ = [&](int x) { return (i64)(u32)a[x]; };
    i64 q0 = AQ(ch[0]), r0 = AR(ch[0]);
    i64 start = r0 - q0;
    i64 qspan = AQ(ch.back()) - q0, rspan = AR(ch.back()) - r0;
    if (std::llabs(rspan - qspan) * 10 > std::max<i64>(qspan, 200)) {
        // inconsistent chain (tandem repeats): project the read along the median diagonal
        std::vector<i64> dg;
        dg.reserve(ch.size());
        for (int x : ch) dg.push_back(AR(x) - AQ(x));
        std::nth_element(dg.begin(), dg.begin() + dg.size() / 2, dg.end());
        start = dg[dg.size() / 2];
        push_op(ops, 0, L);
        mq = std::min(mq, 3);
    } else {
        push_op(ops, 0, q0);
        i64 lq = q0, lr = r0;
        for (size_t x = 1; x < ch.size(); x++) {
            i64 q = AQ(ch[x]), rr = AR(ch[x]);
            if (q - lq < 96 && x + 1 < ch.size()) continue;
            i64 dq = q - lq, dr = rr - lr;
            if (dq <= 0 || dr <= 0) continue;
            i64 m = std::min(dq, dr);
            push_op(ops, 0, m);
            if (dq > dr)
                push_op(ops, 1, dq - dr);
            else if (dr > dq)
                push_op(ops, 2, dr - dq);
            lq = q;
            lr = rr;
        }
        push_op(ops, 0, L - lq);
    }
    int ctg = G.contig_of(AR(ch[ch.size() / 2]));
    std::string cig;
    i64 pos, endpos;
    if (!cigar_finish(ops, start, ctg, cig, pos, endpos)) {
        unmapped();
        return;
    }
    out.append(r.name, r.nlen);
    out.push_back('\t');
    append_int(out, rev ? 16 : 0);
    out.push_back('\t');
    out += G.names[ctg];
    out.push_back('\t');
    append_int(out, pos);
    out.push_back('\t');
    append_int(out, mq);
    out.push_back('\t');
    out += cig;
    out += "\t*\t0\t0\t*\t*\tAS:i:";
    append_int(out, P.score);
    out += "\ts2:i:";
    append_int(out, s2);
    out += "\tcp:i:";
    append_int(out, pass);
    out.push_back('\n');
}

// ------------------------------------------------------------------ main
int main(int argc, char** argv) {
    g_t0 = now_s();
    memset(g_code, 4, sizeof(g_code));
    g_code['A'] = g_code['a'] = 0;
    g_code['C'] = g_code['c'] = 1;
    g_code['G'] = g_code['g'] = 2;
    g_code['T'] = g_code['t'] = 3;
    g_code['U'] = g_code['u'] = 3;
    if (argc < 5) {
        fprintf(stderr, "usage: tamarin <ref.fa> <manifest.tsv> <out.sam> <threads> [-v] [-k K] [-w W]\n");
        return 2;
    }
    std::string refp = argv[1], manp = argv[2], outp = argv[3];
    int nt = atoi(argv[4]);
    if (nt < 1) nt = 1;
    int optk = 0, optw = 0;
    for (int i = 5; i < argc; i++) {
        std::string o = argv[i];
        auto nexti = [&]() { return i + 1 < argc ? atoi(argv[++i]) : 0; };
        if (o == "-v")
            g_verbose = 1;
        else if (o == "--dbg" && i + 1 < argc)
            g_dbg_name = argv[++i];
        else if (o == "-k")
            optk = nexti();
        else if (o == "-w")
            optw = nexti();
        else if (o == "--noqual")
            P_QUAL = 0;
        else if (o == "--occlow")
            P_OCC_LOW = nexti();
        else if (o == "--minsel")
            P_MINSEL = nexti();
        else if (o == "--occmax")
            P_OCC_MAX = nexti();
        else if (o == "--budget")
            P_BUDGET = nexti();
        else if (o == "--maxeval")
            P_MAXEVAL = nexti();
        else if (o == "--go")
            P_GO = nexti();
        else if (o == "--ge")
            P_GE = nexti();
        else if (o == "--truncmul")
            P_TRUNCMUL = nexti() / 10.0;
        else if (o == "--truncadd")
            P_TRUNCADD = nexti() / 100.0;
        else if (o == "--lambda")
            P_LAMBDA = nexti() / 100.0;
        else if (o == "--tailwin")
            P_TAILWIN = nexti();
        else if (o == "--splitgate")
            P_SPLITGATE = nexti();
        else if (o == "--splitfb")
            P_SPLITFB = nexti();
        else if (o == "--splitwin")
            P_SPLITWIN = nexti();
        else if (o == "--splitmm")
            P_SPLITMM = nexti();
        else if (o == "--nosplit")
            P_NOSPLIT = 1;
        else if (o == "--bandpad")
            P_BANDPAD = nexti();
        else if (o == "--clipmin")
            P_CLIPMIN = nexti();
        else if (o == "--dporder")
            P_DPORDER = nexti();
        else if (o == "--dpmargin")
            P_DPMARGIN = nexti();
        else if (o == "--cheap")
            P_CHEAP = nexti();
        else if (o == "--maxunp")
            P_MAXUNP = nexti();
        else if (o == "--maxc")
            P_MAXC = nexti();
        else if (o == "--maxdp")
            P_MAXDP = nexti();
        else if (o == "--nresc")
            P_NRESC = nexti();
        else if (o == "--lcap1")
            L_CAP1 = nexti();
        else if (o == "--lcap2")
            L_CAP2 = nexti();
        else if (o == "--llook2")
            L_LOOK2 = nexti();
        else if (o == "--lbudget2")
            L_BUDGET2 = nexti();
        else if (o == "--llook")
            L_LOOK = nexti();
    }
    // manifest
    std::string tech;
    std::vector<std::string> files;
    {
        FILE* f = fopen(manp.c_str(), "rb");
        if (!f) die("cannot open manifest");
        std::string txt;
        char b[4096];
        size_t r;
        while ((r = fread(b, 1, sizeof(b), f)) > 0) txt.append(b, r);
        fclose(f);
        std::vector<std::string> lines;
        size_t p = 0;
        while (p < txt.size()) {
            size_t e = txt.find('\n', p);
            if (e == std::string::npos) e = txt.size();
            std::string ln = txt.substr(p, e - p);
            while (!ln.empty() && (ln.back() == '\r' || ln.back() == ' ')) ln.pop_back();
            if (!ln.empty()) lines.push_back(ln);
            p = e + 1;
        }
        if (lines.size() < 2) die("manifest has no data row");
        auto split = [](const std::string& s, char d) {
            std::vector<std::string> v;
            size_t p = 0;
            for (;;) {
                size_t e = s.find(d, p);
                if (e == std::string::npos) {
                    v.push_back(s.substr(p));
                    break;
                }
                v.push_back(s.substr(p, e - p));
                p = e + 1;
            }
            return v;
        };
        std::vector<std::string> hd = split(lines[0], '\t'), row = split(lines[1], '\t');
        int ct = 1, cf = 2;
        for (size_t i = 0; i < hd.size(); i++) {
            if (hd[i] == "tech") ct = (int)i;
            if (hd[i] == "files") cf = (int)i;
        }
        if ((int)row.size() <= std::max(ct, cf)) die("bad manifest row");
        tech = row[ct];
        for (auto& c : tech) c = (char)tolower(c);
        std::string dir;
        size_t sl = manp.rfind('/');
        if (sl != std::string::npos) dir = manp.substr(0, sl + 1);
        for (auto& x : split(row[cf], ',')) {
            std::string y = x;
            while (!y.empty() && y.back() == ' ') y.pop_back();
            while (!y.empty() && y[0] == ' ') y.erase(0, 1);
            if (y.empty()) continue;
            files.push_back(y[0] == '/' ? y : dir + y);
        }
        if (files.empty()) die("manifest names no files");
    }
    bool is_long = !(tech == "illumina");
    bool paired = !is_long && files.size() >= 2;
    int k, w;
    if (tech == "hifi") {
        k = 19;
        w = 12;
    } else if (is_long) {
        k = 15;
        w = 10;
    } else {
        k = 19;
        w = 6;
    }
    if (optk) k = optk;
    if (optw) w = optw;
    if (k > 31) k = 31;
    if (w > 60) w = 60;
    for (int g = 0; g < 2048; g++) g_gapcost[g] = g ? (int)(0.01 * k * g + 0.5 * log2((double)g)) : 0;

    // start decompression first (fork before threads)
    FqReader rd1, rd2;
    rd1.open(files[0]);
    if (paired) rd2.open(files[1]);
    BQ q1, q2;
    int nrec = is_long ? 32 : 2048;
    std::thread th1(reader_thread, &rd1, nrec, &q1);
    std::thread th2;
    if (paired) th2 = std::thread(reader_thread, &rd2, nrec, &q2);

    load_ref(refp.c_str());
    logmsg("reference loaded");
    build_index(k, w, nt);
    logmsg("index built");

    FILE* fo = fopen(outp.c_str(), "wb");
    if (!fo) die("cannot open output");
    std::vector<char> obuf(8 << 20);
    setvbuf(fo, obuf.data(), _IOFBF, obuf.size());
    {
        std::string hd = "@HD\tVN:1.6\tSO:unsorted\n";
        for (size_t i = 0; i < G.names.size(); i++) {
            hd += "@SQ\tSN:" + G.names[i] + "\tLN:";
            append_int(hd, G.len[i]);
            hd.push_back('\n');
        }
        hd += "@PG\tID:tamarin\tPN:tamarin\tVN:0.1.0\n";
        fwrite(hd.data(), 1, hd.size(), fo);
    }
    std::mutex gm, om;
    std::string first1, first2;
    bool have_first = false;
    if (paired) {
        bool x = q1.get(first1), y = q2.get(first2);
        if (x && y) {
            have_first = true;
            estimate_insert(first1, first2, nt);
        }
    }
    std::atomic<i64> nreads(0);
    std::vector<std::thread> workers;
    for (int t = 0; t < nt; t++) {
        workers.emplace_back([&, t] {
            (void)t;
            TBuf tb;
            std::string a, b, out;
            std::vector<Rec> ra, rb;
            RD d1, d2;
            for (;;) {
                {
                    std::lock_guard<std::mutex> lk(gm);
                    if (have_first) {
                        a = std::move(first1);
                        b = std::move(first2);
                        have_first = false;
                    } else {
                        if (!q1.get(a)) break;
                        if (paired && !q2.get(b)) break;
                    }
                }
                out.clear();
                parse_fastq(a, ra);
                if (paired) {
                    parse_fastq(b, rb);
                    size_t n = std::min(ra.size(), rb.size());
                    for (size_t i = 0; i < n; i++) {
                        prep_read(ra[i], d1);
                        prep_read(rb[i], d2);
                        map_pair(d1, d2, tb, out);
                    }
                    nreads += 2 * n;
                } else if (is_long) {
                    for (auto& r : ra) map_long(r, tb, out);
                    nreads += ra.size();
                } else {
                    // single-end short reads: map each read alone
                    static RD dummy;
                    for (auto& r : ra) {
                        prep_read(r, d1);
                        int fl = seed_cands(d1, tb.A, tb);
                        Fin f;
                        int mq = 0;
                        if (!tb.A.empty()) {
                            double o = 0;
                            for (size_t i = 1; i < tb.A.size(); i++) o += exp(P_LAMBDA * (tb.A[i].score - tb.A[0].score));
                            mq = mq_from(o);
                            if (fl & 3) mq = std::min(mq, 20);
                            final_aln(d1, tb.A[0], tb, f);
                        }
                        sam_record(out, r, f.ok ? (f.rev ? 16 : 0) : 4, &f, mq, nullptr, false);
                    }
                    nreads += ra.size();
                }
                std::lock_guard<std::mutex> lk(om);
                fwrite(out.data(), 1, out.size(), fo);
            }
        });
    }
    for (auto& x : workers) x.join();
    // drain (in case of mismatched inputs)
    {
        std::string s;
        while (q1.get(s)) {
        }
        if (paired)
            while (q2.get(s)) {
            }
    }
    th1.join();
    if (paired) th2.join();
    fclose(fo);
    if (g_verbose)
        fprintf(stderr, "[%8.2fs] done, %lld reads; dp multi=%ld shift=%ld (of %ld tests) final=%ld split=%ld\n", now_s() - g_t0,
                (long long)nreads.load(), g_ndp_multi.load(), g_ndp_shift.load(), g_nshift_test.load(), g_ndp_final.load(), g_nsplit.load());
    return 0;
}
