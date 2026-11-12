// treebuild: maximum-likelihood phylogeny (GTR+G4 / LG+G4), parsimony start + lazy SPR hill climbing.
#include <cstdio>
#include <cstdarg>
#include <array>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <string>
#include <vector>
#include <unordered_map>
#include <map>
#include <random>
#include <chrono>
#include <algorithm>
#include <functional>
#include <omp.h>
#include "model.h"

using namespace std;

static double now() { return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count(); }
static double T0;
static double DEADLINE;  // absolute time after which search stops
static bool timeUp() { return now() > DEADLINE; }
static void logmsg(const char* fmt, ...) __attribute__((format(printf, 1, 2)));
static void logmsg(const char* fmt, ...) {
    va_list ap; va_start(ap, fmt);
    fprintf(stderr, "[%8.1fs] ", now() - T0);
    vfprintf(stderr, fmt, ap);
    fprintf(stderr, "\n");
    va_end(ap);
}

// ---------------- data ----------------
static int ntax, S, npat, NCAT = 4, ncodes;
static vector<string> names;
static vector<vector<uint8_t>> tipcode;  // [tax][pat]
static vector<double> weight;
static vector<float> codeVec;            // ncodes * S
static vector<uint32_t> codeMask;        // bitmask of states for each code
static bool isDNA;

static const char* AA = "ARNDCQEGHILKMFPSTWYV";

static void readFasta(const char* fn, vector<string>& seqs) {
    FILE* f = fopen(fn, "r");
    if (!f) { fprintf(stderr, "cannot open %s\n", fn); exit(1); }
    string line; char buf[1 << 16];
    string* cur = nullptr;
    string acc;
    while (fgets(buf, sizeof buf, f)) {
        line = buf;
        size_t len = strlen(buf);
        bool endl = len > 0 && buf[len - 1] == '\n';
        // handle long lines: accumulate
        acc += line;
        if (!endl && !feof(f)) continue;
        line.swap(acc); acc.clear();
        while (!line.empty() && (line.back() == '\n' || line.back() == '\r' || line.back() == ' ' || line.back() == '\t')) line.pop_back();
        if (line.empty()) continue;
        if (line[0] == '>') {
            string nm = line.substr(1);
            size_t p = nm.find_first_of(" \t");
            if (p != string::npos) nm = nm.substr(0, p);
            names.push_back(nm);
            seqs.emplace_back();
            cur = &seqs.back();
        } else if (cur) {
            for (char c : line) if (!isspace((unsigned char)c)) cur->push_back(toupper(c));
        }
    }
    fclose(f);
}

static void setupData(const vector<string>& seqs) {
    ntax = seqs.size();
    size_t L = seqs[0].size();
    for (auto& s : seqs) if (s.size() != L) { fprintf(stderr, "unequal sequence lengths\n"); exit(1); }
    // detect type
    size_t acgt = 0, tot = 0;
    for (int i = 0; i < min(ntax, 200); i++) for (char c : seqs[i]) {
        if (c == '-' || c == '?' || c == 'N' || c == 'X' || c == '.') continue;
        tot++;
        if (c == 'A' || c == 'C' || c == 'G' || c == 'T' || c == 'U') acgt++;
    }
    isDNA = tot == 0 || acgt > 0.9 * tot;
    uint8_t map[256];
    if (isDNA) {
        S = 4; ncodes = 16;
        for (int i = 0; i < 256; i++) map[i] = 15;
        map['A'] = 1; map['C'] = 2; map['G'] = 4; map['T'] = 8; map['U'] = 8;
        map['R'] = 5; map['Y'] = 10; map['S'] = 6; map['W'] = 9; map['K'] = 12; map['M'] = 3;
        map['B'] = 14; map['D'] = 13; map['H'] = 11; map['V'] = 7;
        codeMask.resize(16);
        for (int m = 0; m < 16; m++) codeMask[m] = m == 0 ? 15 : m;
    } else {
        S = 20; ncodes = 24;
        for (int i = 0; i < 256; i++) map[i] = 20;
        for (int i = 0; i < 20; i++) map[(int)AA[i]] = i;
        map['B'] = 21; map['Z'] = 22; map['J'] = 23;
        codeMask.resize(24);
        for (int i = 0; i < 20; i++) codeMask[i] = 1u << i;
        codeMask[20] = (1u << 20) - 1;
        codeMask[21] = (1u << 2) | (1u << 3);
        codeMask[22] = (1u << 5) | (1u << 6);
        codeMask[23] = (1u << 9) | (1u << 10);
    }
    codeVec.assign(ncodes * S, 0);
    for (int c = 0; c < ncodes; c++) for (int s = 0; s < S; s++) codeVec[c * S + s] = (codeMask[c] >> s) & 1;
    // compress patterns
    unordered_map<string, int> pm;
    vector<string> cols;
    string col(ntax, 0);
    for (size_t j = 0; j < L; j++) {
        bool allmissing = true;
        for (int i = 0; i < ntax; i++) {
            col[i] = map[(unsigned char)seqs[i][j]];
            if ((uint32_t)codeMask[(uint8_t)col[i]] != codeMask[isDNA ? 15 : 20]) allmissing = false;
        }
        if (allmissing) continue;
        auto it = pm.find(col);
        if (it == pm.end()) { pm[col] = cols.size(); cols.push_back(col); weight.push_back(1); }
        else weight[it->second] += 1;
    }
    npat = cols.size();
    tipcode.assign(ntax, vector<uint8_t>(npat));
    for (int p = 0; p < npat; p++) for (int i = 0; i < ntax; i++) tipcode[i][p] = cols[p][i];
    logmsg("%d taxa, %zu columns, %d patterns, %s", ntax, L, npat, isDNA ? "DNA" : "protein");
}

// ---------------- tree ----------------
static int nnodes;
static vector<array<int, 3>> nb;
static vector<array<double, 3>> blen;
static const double MINBL = 1e-6, MAXBL = 20.0;

static int slotOf(int x, int y) {
    for (int k = 0; k < 3; k++) if (nb[x][k] == y) return k;
    fprintf(stderr, "slotOf: %d not neighbor of %d\n", y, x); abort();
}
static double getLen(int x, int y) { return blen[x][slotOf(x, y)]; }
static void setLen(int x, int y, double t) { blen[x][slotOf(x, y)] = t; blen[y][slotOf(y, x)] = t; }
static void link(int x, int kx, int y, int ky, double t) { nb[x][kx] = y; nb[y][ky] = x; blen[x][kx] = t; blen[y][ky] = t; }

// ---------------- parsimony starting tree ----------------
static void parsimonyStart(uint64_t seed) {
    // informative sites only
    vector<int> sites;
    for (int p = 0; p < npat; p++) {
        int cnt[32] = {0};
        for (int i = 0; i < ntax; i++) { uint8_t c = tipcode[i][p]; uint32_t m = codeMask[c]; if (__builtin_popcount(m) == 1) cnt[__builtin_ctz(m)]++; }
        int k = 0; for (int s = 0; s < S; s++) if (cnt[s] >= 2) k++;
        if (k >= 2) sites.push_back(p);
    }
    if (sites.empty()) for (int p = 0; p < npat; p++) sites.push_back(p);
    int W = (sites.size() + 63) / 64;
    int VW = W * S;  // words per vector
    vector<uint64_t> tipv((size_t)ntax * VW, 0);
    vector<uint32_t> wsites(sites.size());
    for (int i = 0; i < ntax; i++) for (size_t j = 0; j < sites.size(); j++) {
        uint32_t m = codeMask[tipcode[i][sites[j]]];
        for (int s = 0; s < S; s++) if ((m >> s) & 1) tipv[(size_t)i * VW + s * W + j / 64] |= 1ull << (j % 64);
    }
    // weights ignored for simplicity except via duplication: use weight as cost multiplier is costly; ignore
    vector<uint64_t> down((size_t)nnodes * VW), up((size_t)nnodes * VW);
    auto fitch = [&](const uint64_t* a, const uint64_t* b, uint64_t* o) {
        for (int w = 0; w < W; w++) {
            uint64_t any = 0;
            for (int s = 0; s < S; s++) any |= a[s * W + w] & b[s * W + w];
            for (int s = 0; s < S; s++) {
                uint64_t x = a[s * W + w], y = b[s * W + w];
                o[s * W + w] = ((x & y) & any) | ((x | y) & ~any);
            }
        }
    };
    auto cost = [&](const uint64_t* a, const uint64_t* b) {
        int c = 0;
        for (int w = 0; w < W; w++) {
            uint64_t any = 0;
            for (int s = 0; s < S; s++) any |= a[s * W + w] & b[s * W + w];
            if (w == W - 1 && sites.size() % 64) any |= ~((1ull << (sites.size() % 64)) - 1);
            c += __builtin_popcountll(~any);
        }
        return c;
    };
    vector<int> order(ntax);
    for (int i = 0; i < ntax; i++) order[i] = i;
    mt19937_64 rng(seed);
    shuffle(order.begin(), order.end(), rng);
    for (int i = 0; i < nnodes; i++) { nb[i] = {-1, -1, -1}; blen[i] = {0.05, 0.05, 0.05}; }
    for (int i = 0; i < ntax; i++) memcpy(&down[(size_t)i * VW], &tipv[(size_t)i * VW], VW * 8);
    int root = order[0];
    int nextInner = ntax;
    {   // 3-taxon star
        int c = nextInner++;
        link(c, 0, order[0], 0, 0.05); link(c, 1, order[1], 0, 0.05); link(c, 2, order[2], 0, 0.05);
    }
    vector<int> pre; pre.reserve(nnodes);
    vector<int> par(nnodes, -1);
    for (int ii = 3; ii < ntax; ii++) {
        int t = order[ii];
        // BFS levels from root tip
        pre.clear();
        int r1 = nb[root][0];
        par[r1] = root; pre.push_back(r1);
        vector<int> lvl{0};
        size_t head = 0;
        while (head < pre.size()) {
            size_t end = pre.size();
            for (; head < end; head++) {
                int x = pre[head];
                if (x >= ntax) for (int k = 0; k < 3; k++) { int y = nb[x][k]; if (y != par[x]) { par[y] = x; pre.push_back(y); } }
            }
            lvl.push_back(end);
        }
        int nl = lvl.size() - 1;
        // down pass (bottom-up by levels)
        for (int L = nl - 1; L >= 0; L--) {
            int lo = lvl[L], hi = lvl[L + 1];
#pragma omp parallel for schedule(static) if (hi - lo > 32)
            for (int i = lo; i < hi; i++) {
                int x = pre[i];
                if (x < ntax) continue;
                int c[2], m = 0;
                for (int k = 0; k < 3; k++) if (nb[x][k] != par[x]) c[m++] = nb[x][k];
                fitch(&down[(size_t)c[0] * VW], &down[(size_t)c[1] * VW], &down[(size_t)x * VW]);
            }
        }
        // up pass + scoring (top-down by levels)
        memcpy(&up[(size_t)r1 * VW], &tipv[(size_t)root * VW], VW * 8);
        int best = -1, bestc = INT32_MAX;
        for (int L = 0; L < nl; L++) {
            int lo = lvl[L], hi = lvl[L + 1];
#pragma omp parallel if (hi - lo > 32)
            {
                vector<uint64_t> tmp(VW);
                int lb = -1, lc = INT32_MAX;
#pragma omp for schedule(static)
                for (int i = lo; i < hi; i++) {
                    int x = pre[i];
                    fitch(&down[(size_t)x * VW], &up[(size_t)x * VW], tmp.data());
                    int c = cost(tmp.data(), &tipv[(size_t)t * VW]);
                    if (c < lc || (c == lc && x < lb)) { lc = c; lb = x; }
                    if (x >= ntax) {
                        int c2[2], m = 0;
                        for (int k = 0; k < 3; k++) if (nb[x][k] != par[x]) c2[m++] = nb[x][k];
                        fitch(&up[(size_t)x * VW], &down[(size_t)c2[1] * VW], &up[(size_t)c2[0] * VW]);
                        fitch(&up[(size_t)x * VW], &down[(size_t)c2[0] * VW], &up[(size_t)c2[1] * VW]);
                    }
                }
#pragma omp critical
                if (lc < bestc || (lc == bestc && lb < best)) { bestc = lc; best = lb; }
            }
        }
        // insert t on edge (best, par[best])
        int x = best, y = par[best];
        int kx = slotOf(x, y), ky = slotOf(y, x);
        int w = nextInner++;
        link(w, 0, x, kx, 0.05); link(w, 1, y, ky, 0.05); link(w, 2, t, 0, 0.05);
    }
}


// ---------------- newick input (for diagnostics / user start trees) ----------------
static void readNewickStart(const char* fn) {
    FILE* f = fopen(fn, "r"); string s; int ch;
    while ((ch = fgetc(f)) != EOF) if (!isspace(ch)) s.push_back(ch);
    fclose(f);
    unordered_map<string, int> idx; for (int i = 0; i < ntax; i++) idx[names[i]] = i;
    nb.assign(nnodes + 4, {-1, -1, -1}); blen.assign(nnodes + 4, {0.05, 0.05, 0.05});
    int nextInner = ntax; size_t pos = 0;
    // parse recursively into rooted structure: returns node id; children list
    function<int()> parse = [&]() -> int {
        if (s[pos] == '(') {
            pos++;
            vector<pair<int, double>> ch;
            while (true) {
                int c = parse();
                double bl = 0.05;
                if (s[pos] == ':') { pos++; size_t e; bl = stod(s.substr(pos, 30), &e); pos += e; }
                ch.push_back({c, max(bl, MINBL)});
                if (s[pos] == ',') { pos++; continue; }
                if (s[pos] == ')') { pos++; break; }
            }
            while (pos < s.size() && s[pos] != ':' && s[pos] != ',' && s[pos] != ')' && s[pos] != ';') pos++;
            // resolve multifurcation into binary: chain
            while (ch.size() > 2 && !(ch.size() == 3 && pos >= s.size() - 1)) {
                int w = nextInner++;
                link(w, 1, ch[0].first, ch[0].first < ntax ? 0 : 0, ch[0].second);
                link(w, 2, ch[1].first, 0, ch[1].second);
                ch.erase(ch.begin(), ch.begin() + 2);
                ch.insert(ch.begin(), {w, MINBL});
            }
            if (ch.size() == 3) {
                int w = nextInner++;
                for (int k = 0; k < 3; k++) link(w, k, ch[k].first, 0, ch[k].second);
                return w;
            }
            int w = nextInner++;
            link(w, 1, ch[0].first, 0, ch[0].second);
            link(w, 2, ch[1].first, 0, ch[1].second);
            return w;
        } else {
            size_t e = s.find_first_of(":,);", pos);
            string nm = s.substr(pos, e - pos); pos = e;
            return idx.at(nm);
        }
    };
    int r = parse();
    if (nb[r][0] == -1) {  // rooted binary: remove root node
        int a = nb[r][1], b = nb[r][2];
        double t = blen[r][1] + blen[r][2];
        int ka = slotOf(a, r), kb = slotOf(b, r);
        nb[a][ka] = b; blen[a][ka] = t; nb[b][kb] = a; blen[b][kb] = t;
        // move last inner node into slot r to keep ids compact
        int last = nextInner - 1;
        if (last != r) {
            nb[r] = nb[last]; blen[r] = blen[last];
            for (int k = 0; k < 3; k++) { int y = nb[r][k]; if (y >= 0) nb[y][slotOf(y, last)] = r; }
        }
    }
    nb.resize(nnodes); blen.resize(nnodes);
}

// ---------------- likelihood engine ----------------
static Model model;
static vector<float*> clv;        // per inner node
static vector<int*> scl;          // per inner node cumulative scale counts
static vector<int> parSlot;       // orientation
static vector<char> valid;
static const float SCALE_THR = 1.0f / 1099511627776.0f;  // 2^-40
static const float SCALE_FAC = 1099511627776.0f;          // 2^40
static const double LOG_SCALE = 40.0 * 0.6931471805599453;
static size_t clvSize;
static long long nNewview = 0;

struct Side {
    bool tip;
    const uint8_t* codes;
    const float* v;
    const int* sc;
};
static Side sideOf(int x) {
    if (x < ntax) return Side{true, tipcode[x].data(), nullptr, nullptr};
    return Side{false, nullptr, clv[x - ntax], scl[x - ntax]};
}

static int ompThreads = 1;

template <int SS>
static void newviewK(float* out, int* osc, const Side& a, const float* Pa, const Side& b, const float* Pb) {
    const int nc = NCAT;
    // tip lookup tables
    vector<float> ta, tb;
    if (a.tip) {
        ta.resize(nc * ncodes * SS);
        for (int c = 0; c < nc; c++) for (int code = 0; code < ncodes; code++) for (int i = 0; i < SS; i++) {
            float s = 0; for (int j = 0; j < SS; j++) s += Pa[c * SS * SS + i * SS + j] * codeVec[code * SS + j];
            ta[(c * ncodes + code) * SS + i] = s;
        }
    }
    if (b.tip) {
        tb.resize(nc * ncodes * SS);
        for (int c = 0; c < nc; c++) for (int code = 0; code < ncodes; code++) for (int i = 0; i < SS; i++) {
            float s = 0; for (int j = 0; j < SS; j++) s += Pb[c * SS * SS + i * SS + j] * codeVec[code * SS + j];
            tb[(c * ncodes + code) * SS + i] = s;
        }
    }
    const float* TA = ta.data(); const float* TB = tb.data();
    long work = (long)npat * nc * SS * SS;
#pragma omp parallel for schedule(static) if (work > 30000) num_threads(ompThreads)
    for (int p = 0; p < npat; p++) {
        float* o = out + (size_t)p * nc * SS;
        float mx = 0;
        for (int c = 0; c < nc; c++) {
            float va[SS], vb[SS];
            if (a.tip) { const float* t = TA + (c * ncodes + a.codes[p]) * SS; for (int i = 0; i < SS; i++) va[i] = t[i]; }
            else {
                const float* l = a.v + ((size_t)p * nc + c) * SS; const float* P = Pa + c * SS * SS;
                for (int i = 0; i < SS; i++) { float s = 0; for (int j = 0; j < SS; j++) s += P[i * SS + j] * l[j]; va[i] = s; }
            }
            if (b.tip) { const float* t = TB + (c * ncodes + b.codes[p]) * SS; for (int i = 0; i < SS; i++) vb[i] = t[i]; }
            else {
                const float* l = b.v + ((size_t)p * nc + c) * SS; const float* P = Pb + c * SS * SS;
                for (int i = 0; i < SS; i++) { float s = 0; for (int j = 0; j < SS; j++) s += P[i * SS + j] * l[j]; vb[i] = s; }
            }
            for (int i = 0; i < SS; i++) { float v = va[i] * vb[i]; o[c * SS + i] = v; mx = max(mx, v); }
        }
        int sc = (a.tip ? 0 : a.sc[p]) + (b.tip ? 0 : b.sc[p]);
        if (mx < SCALE_THR && mx > 0) {
            for (int i = 0; i < nc * SS; i++) o[i] *= SCALE_FAC;
            sc++;
        }
        osc[p] = sc;
    }
}

static void pmats(double t, vector<float>& P) {
    P.resize(NCAT * S * S);
    for (int c = 0; c < NCAT; c++) model.pmatrix(t, c, &P[c * S * S]);
}

static void computeView(float* out, int* osc, int a, double ta, int b, double tb) {
    static thread_local vector<float> Pa, Pb;
    pmats(ta, Pa); pmats(tb, Pb);
    Side A = sideOf(a), B = sideOf(b);
    if (S == 4) newviewK<4>(out, osc, A, Pa.data(), B, Pb.data());
    else newviewK<20>(out, osc, A, Pa.data(), B, Pb.data());
    nNewview++;
}

// ensure CLV of x is oriented toward neighbor 'toward' (i.e., represents subtree away from it)
static void orient(int x, int toward) {
    if (x < ntax) return;
    int k = slotOf(x, toward);
    int i = x - ntax;
    if (valid[i] && parSlot[i] == k) return;
    int c1 = nb[x][(k + 1) % 3], c2 = nb[x][(k + 2) % 3];
    orient(c1, x); orient(c2, x);
    computeView(clv[i], scl[i], c1, blen[x][(k + 1) % 3], c2, blen[x][(k + 2) % 3]);
    parSlot[i] = k; valid[i] = 1;
}
static void invalidateAll() { fill(valid.begin(), valid.end(), 0); }

// log-likelihood at edge between sides A and B with length t
template <int SS>
static double evalK(const Side& A, const Side& B, double t) {
    const int nc = NCAT;
    static thread_local vector<float> P;
    pmats(t, P);
    const float* PP = P.data();
    vector<double> pi(model.pi);
    double total = 0;
    long work = (long)npat * nc * SS * SS;
#pragma omp parallel for schedule(static) reduction(+ : total) if (work > 30000) num_threads(ompThreads)
    for (int p = 0; p < npat; p++) {
        double site = 0;
        for (int c = 0; c < nc; c++) {
            const float* lb; float tbv[SS];
            if (B.tip) { const float* cv = &codeVec[B.codes[p] * SS]; for (int j = 0; j < SS; j++) tbv[j] = cv[j]; lb = tbv; }
            else lb = B.v + ((size_t)p * nc + c) * SS;
            const float* la; float tav[SS];
            if (A.tip) { const float* cv = &codeVec[A.codes[p] * SS]; for (int j = 0; j < SS; j++) tav[j] = cv[j]; la = tav; }
            else la = A.v + ((size_t)p * nc + c) * SS;
            const float* Pc = PP + c * SS * SS;
            double s = 0;
            for (int i = 0; i < SS; i++) {
                float q = 0; for (int j = 0; j < SS; j++) q += Pc[i * SS + j] * lb[j];
                s += pi[i] * la[i] * q;
            }
            site += s;
        }
        site /= nc;
        int sc = (A.tip ? 0 : A.sc[p]) + (B.tip ? 0 : B.sc[p]);
        if (site < 1e-300) site = 1e-300;
        total += weight[p] * (log(site) - sc * LOG_SCALE);
    }
    return total;
}
static double evalSides(const Side& A, const Side& B, double t) {
    return S == 4 ? evalK<4>(A, B, t) : evalK<20>(A, B, t);
}
static double evalEdge(int x, int y) {
    orient(x, y); orient(y, x);
    return evalSides(sideOf(x), sideOf(y), getLen(x, y));
}

// Sumtable for Newton-Raphson on an edge
static vector<double> sumtab;
static vector<int> sumsc;
template <int SS>
static void buildSumK(const Side& A, const Side& B) {
    const int nc = NCAT;
    sumtab.resize((size_t)npat * nc * SS);
    const double* U = model.U.data(); const double* Ui = model.Uinv.data(); const double* pi = model.pi.data();
    long work = (long)npat * nc * SS * SS;
#pragma omp parallel for schedule(static) if (work > 30000) num_threads(ompThreads)
    for (int p = 0; p < npat; p++) {
        for (int c = 0; c < nc; c++) {
            double la[SS], lb[SS];
            if (A.tip) for (int j = 0; j < SS; j++) la[j] = codeVec[A.codes[p] * SS + j];
            else for (int j = 0; j < SS; j++) la[j] = A.v[((size_t)p * nc + c) * SS + j];
            if (B.tip) for (int j = 0; j < SS; j++) lb[j] = codeVec[B.codes[p] * SS + j];
            else for (int j = 0; j < SS; j++) lb[j] = B.v[((size_t)p * nc + c) * SS + j];
            for (int i = 0; i < SS; i++) la[i] *= pi[i];
            double* o = &sumtab[((size_t)p * nc + c) * SS];
            for (int k = 0; k < SS; k++) o[k] = 0;
            for (int i = 0; i < SS; i++) { double v = la[i]; if (v == 0) continue; for (int k = 0; k < SS; k++) o[k] += v * U[i * SS + k]; }
            for (int k = 0; k < SS; k++) { double r = 0; for (int j = 0; j < SS; j++) r += Ui[k * SS + j] * lb[j]; o[k] *= r; }
        }
    }
}
// returns lnL (without scaling constants) and derivatives at t
static double sumDerivs(double t, double& d1, double& d2) {
    const int nc = NCAT, SS = S;
    double ex[4 * 20], lr[4 * 20];
    for (int c = 0; c < nc; c++) for (int k = 0; k < SS; k++) {
        lr[c * SS + k] = model.lambda[k] * model.rates[c];
        ex[c * SS + k] = exp(lr[c * SS + k] * t);
    }
    double f = 0, g = 0, h = 0;
    long work = (long)npat * nc * SS * 4;
#pragma omp parallel for schedule(static) reduction(+ : f, g, h) if (work > 30000) num_threads(ompThreads)
    for (int p = 0; p < npat; p++) {
        const double* o = &sumtab[(size_t)p * nc * SS];
        double L = 0, L1 = 0, L2 = 0;
        for (int i = 0; i < nc * SS; i++) {
            double v = o[i] * ex[i];
            L += v; L1 += v * lr[i]; L2 += v * lr[i] * lr[i];
        }
        if (L < 1e-300) L = 1e-300;
        double r1 = L1 / L, r2 = L2 / L;
        double w = weight[p];
        f += w * log(L / nc);
        g += w * r1;
        h += w * (r2 - r1 * r1);
    }
    d1 = g; d2 = h;
    return f;
}

static double optimizeEdge(int x, int y, int maxit = 10) {
    orient(x, y); orient(y, x);
    Side A = sideOf(x), B = sideOf(y);
    if (S == 4) buildSumK<4>(A, B); else buildSumK<20>(A, B);
    double t = getLen(x, y);
    double lo = MINBL, hi = MAXBL;
    double d1, d2;
    double f = 0;
    for (int it = 0; it < maxit; it++) {
        f = sumDerivs(t, d1, d2);
        if (d1 > 0) lo = t; else hi = t;
        double nt;
        if (d2 < 0) nt = t - d1 / d2;
        else nt = d1 > 0 ? t * 3 + 1e-4 : t * 0.3;
        if (nt <= lo || nt >= hi) {
            if (d1 > 0) nt = hi < MAXBL ? 0.5 * (t + hi) : min(t * 3 + 1e-4, MAXBL);
            else nt = 0.5 * (t + lo);
        }
        nt = min(max(nt, MINBL), MAXBL);
        if (fabs(nt - t) < 1e-6 * max(0.01, t)) { t = nt; break; }
        t = nt;
    }
    setLen(x, y, t);
    return f;
}

// full likelihood (anchored at node 'anchor' edge)
static int anchorTip = 0;
static double fullLnL() { return evalEdge(anchorTip, nb[anchorTip][0]); }

// optimize all branches by traversal
static void optAllRec(int x, int from, int maxit) {
    for (int k = 0; k < 3; k++) {
        int y = nb[x][k];
        if (y == from || y < 0) continue;
        optimizeEdge(x, y, maxit);
        if (y >= ntax) optAllRec(y, x, maxit);
        if (x >= ntax && y >= ntax) optimizeEdge(x, y, 3);  // revisit on way back (cheap; focus adjacent)
    }
}
static double optimizeAllBranches(int passes, int maxit = 8) {
    for (int p = 0; p < passes; p++) {
        int r = nb[0][0];
        optimizeEdge(0, r, maxit);
        optAllRec(r, 0, maxit);
    }
    return fullLnL();
}

// ---------------- model parameter optimization ----------------
static double brent(function<double(double)> f, double a, double b, double x0, double tol, int maxit) {
    // minimize f on [a,b], start x0
    const double CG = 0.3819660;
    double x = x0, w = x0, v = x0, fx = f(x0), fw = fx, fv = fx, d = 0, e = 0;
    for (int it = 0; it < maxit; it++) {
        double xm = 0.5 * (a + b), tol1 = tol * fabs(x) + 1e-10, tol2 = 2 * tol1;
        if (fabs(x - xm) <= tol2 - 0.5 * (b - a)) break;
        if (fabs(e) > tol1) {
            double r = (x - w) * (fx - fv), q = (x - v) * (fx - fw), p = (x - v) * q - (x - w) * r;
            q = 2 * (q - r); if (q > 0) p = -p; q = fabs(q);
            double et = e; e = d;
            if (fabs(p) >= fabs(0.5 * q * et) || p <= q * (a - x) || p >= q * (b - x)) { e = (x >= xm) ? a - x : b - x; d = CG * e; }
            else { d = p / q; double u = x + d; if (u - a < tol2 || b - u < tol2) d = xm - x >= 0 ? tol1 : -tol1; }
        } else { e = (x >= xm) ? a - x : b - x; d = CG * e; }
        double u = fabs(d) >= tol1 ? x + d : x + (d >= 0 ? tol1 : -tol1);
        double fu = f(u);
        if (fu <= fx) { if (u >= x) a = x; else b = x; v = w; fv = fw; w = x; fw = fx; x = u; fx = fu; }
        else { if (u < x) a = u; else b = u;
            if (fu <= fw || w == x) { v = w; fv = fw; w = u; fw = fu; } else if (fu <= fv || v == x || v == w) { v = u; fv = fu; } }
    }
    if (fx > f(x0)) { f(x0); return x0; }  // safety (reset state)
    f(x);
    return x;
}

static double optimizeModel(int rounds) {
    double lnl = fullLnL();
    for (int r = 0; r < rounds && !timeUp(); r++) {
        // alpha
        auto fa = [&](double la) { model.alpha = exp(la); model.update(); invalidateAll(); return -fullLnL(); };
        brent(fa, log(0.02), log(100.0), log(model.alpha), 1e-3, 20);
        if (isDNA) {
            // rates: AC AG AT CG CT (GT=1)
            int pairs[5][2] = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}};
            for (int q = 0; q < 5; q++) {
                int i = pairs[q][0], j = pairs[q][1];
                auto fr = [&](double lr) { model.exch[i * 4 + j] = model.exch[j * 4 + i] = exp(lr); model.update(); invalidateAll(); return -fullLnL(); };
                brent(fr, log(0.01), log(200.0), log(model.exch[i * 4 + j]), 1e-3, 20);
            }
        }
        double nl = fullLnL();
        logmsg("model round %d: lnL %.4f alpha %.4f", r, nl, model.alpha);
        if (nl - lnl < 0.1) { lnl = nl; break; }
        lnl = nl;
    }
    return lnl;
}

// ---------------- SPR search ----------------
static float* scratch; static int* scratchSc;
static long long nAccepted = 0;

struct Cand { double lnl; int x, y; };
static int TOPK = 5;
static double STOPREL = 2e-6;
static double THOROUGH_DELTA = 5.0;
static void pushCand(vector<Cand>& top, const Cand& c) {
    if ((int)top.size() < TOPK) { top.push_back(c); }
    else if (c.lnl > top.back().lnl) top.back() = c;
    else return;
    sort(top.begin(), top.end(), [](const Cand& a, const Cand& b) { return a.lnl > b.lnl; });
}

static void sprExplore(int from, int y, int depth, int maxDepth, int s, double tps, vector<Cand>& best, int origA, int origB) {
    // candidate edge (from, y)
    if (!((from == origA && y == origB) || (from == origB && y == origA))) {
        orient(from, y); orient(y, from);
        double t = getLen(from, y);
        computeView(scratch, scratchSc, from, t * 0.5, y, t * 0.5);
        Side P{false, nullptr, scratch, scratchSc};
        double l = evalSides(P, sideOf(s), tps);
        pushCand(best, Cand{l, from, y});
    }
    if (depth >= maxDepth || y < ntax) return;
    for (int k = 0; k < 3; k++) {
        int z = nb[y][k];
        if (z == from) continue;
        sprExplore(y, z, depth + 1, maxDepth, s, tps, best, origA, origB);
    }
}

// try to move the subtree s attached at inner node p. returns lnL gain
static double trySPR(int p, int s, int radius, double& curLnL) {
    int ks = slotOf(p, s);
    int a = nb[p][(ks + 1) % 3], b = nb[p][(ks + 2) % 3];
    double tpa = blen[p][(ks + 1) % 3], tpb = blen[p][(ks + 2) % 3], tps = blen[p][ks];
    // skip if both sides tiny
    if (a < ntax && b < ntax) return 0;
    double L0 = evalEdge(p, s);  // focus at (p,s): a,b oriented toward p
    curLnL = L0;
    // detach
    int ka = slotOf(a, p), kb = slotOf(b, p);
    double tab = min(tpa + tpb, MAXBL);
    nb[a][ka] = b; blen[a][ka] = tab;
    nb[b][kb] = a; blen[b][kb] = tab;
    valid[p - ntax] = 0;
    vector<Cand> best;
    for (int k = 0; k < 3; k++) { int z = nb[a][k]; if (a >= ntax && z != b) sprExplore(a, z, 1, radius, s, tps, best, a, b); }
    for (int k = 0; k < 3; k++) { int z = nb[b][k]; if (b >= ntax && z != a) sprExplore(b, z, 1, radius, s, tps, best, a, b); }
    auto insertAt = [&](int x, int y, double tx, double ty, double ts) {
        orient(x, y); orient(y, x);
        int kx = slotOf(x, y), ky = slotOf(y, x);
        nb[x][kx] = p; blen[x][kx] = tx;
        nb[y][ky] = p; blen[y][ky] = ty;
        nb[p][(ks + 1) % 3] = x; blen[p][(ks + 1) % 3] = tx;
        nb[p][(ks + 2) % 3] = y; blen[p][(ks + 2) % 3] = ty;
        blen[p][ks] = ts; blen[s][slotOf(s, p)] = ts;
        valid[p - ntax] = 0;
    };
    for (auto& c : best) {
        if (c.lnl < L0 - THOROUGH_DELTA) break;
        int x = c.x, y = c.y;
        double t = getLen(x, y);
        insertAt(x, y, t * 0.5, t * 0.5, tps);
        optimizeEdge(p, s, 6);
        optimizeEdge(p, x, 6);
        optimizeEdge(p, y, 6);
        double nl = evalEdge(p, s);
        if (nl > L0 + 1e-3) {
            nAccepted++;
            optimizeEdge(p, s, 6);
            nl = evalEdge(p, s);
            curLnL = nl;
            return nl - L0;
        }
        // undo: remove p from (x,y)
        orient(p, s);
        int kx = slotOf(x, p), ky = slotOf(y, p);
        nb[x][kx] = y; blen[x][kx] = t;
        nb[y][ky] = x; blen[y][ky] = t;
        valid[p - ntax] = 0;
    }
    insertAt(a, b, tpa, tpb, tps);
    curLnL = L0;
    return 0;
}

static double sprRound(int radius, double& curLnL) {
    // order: DFS order of inner nodes (keeps focus moves local)
    vector<int> order; order.reserve(nnodes);
    {
        vector<pair<int, int>> stk; stk.push_back({nb[0][0], 0});
        while (!stk.empty()) {
            auto [x, from] = stk.back(); stk.pop_back();
            if (x < ntax) continue;
            order.push_back(x);
            for (int k = 0; k < 3; k++) if (nb[x][k] != from) stk.push_back({nb[x][k], x});
        }
    }
    double start = curLnL;
    double lastLog = now();
    for (size_t i = 0; i < order.size(); i++) {
        int p = order[i];
        for (int k = 0; k < 3; k++) {
            int s = nb[p][k];
            trySPR(p, s, radius, curLnL);
        }
        if (timeUp()) break;
        if (now() - lastLog > 30) { lastLog = now(); logmsg("  spr %zu/%zu lnL %.4f accepted %lld", i, order.size(), curLnL, nAccepted); }
    }
    return curLnL - start;
}

// ---------------- output ----------------
static void writeNewick(int x, int from, string& out) {
    char buf[64];
    if (x < ntax) { out += names[x]; }
    else {
        out += "(";
        bool first = true;
        for (int k = 0; k < 3; k++) {
            int y = nb[x][k]; if (y == from) continue;
            if (!first) out += ",";
            first = false;
            writeNewick(y, x, out);
        }
        out += ")";
    }
    if (from >= 0) { snprintf(buf, sizeof buf, ":%.8f", getLen(x, from)); out += buf; }
}

int main(int argc, char** argv) {
    T0 = now();
    if (argc < 3) { fprintf(stderr, "usage: treebuild msa.fasta out.nwk [threads]\n"); return 1; }
    int threads = argc > 3 ? atoi(argv[3]) : 8;
    if (threads < 1) threads = 1;
    ompThreads = threads;
    omp_set_num_threads(threads);
    vector<string> seqs;
    readFasta(argv[1], seqs);
    if (seqs.empty()) { fprintf(stderr, "no sequences\n"); return 1; }
    ntax = seqs.size();
    if (ntax < 4) {
        FILE* f = fopen(argv[2], "w");
        string o = "(";
        for (int i = 0; i < ntax; i++) { if (i) o += ","; o += names[i] + ":0.1"; }
        o += ");\n";
        fputs(o.c_str(), f); fclose(f); return 0;
    }
    setupData(seqs);
    seqs.clear(); seqs.shrink_to_fit();
    double budget = ntax > 3000 ? 9.0 * 3600 : 85 * 60;
    if (getenv("TB_BUDGET")) budget = atof(getenv("TB_BUDGET"));
    DEADLINE = T0 + budget;

    nnodes = 2 * ntax - 2;
    nb.assign(nnodes, {-1, -1, -1});
    blen.assign(nnodes, {0.05, 0.05, 0.05});
    if (getenv("TB_START")) readNewickStart(getenv("TB_START")); else parsimonyStart(getenv("TB_SEED") ? atoi(getenv("TB_SEED")) : 12345);
    logmsg("parsimony start tree built");

    // model init
    model.S = S; model.ncat = NCAT;
    model.pi.assign(S, 1.0 / S);
    model.exch.assign(S * S, 1.0);
    if (isDNA) {
        vector<double> cnt(4, 1.0);
        for (int i = 0; i < ntax; i++) for (int p = 0; p < npat; p++) {
            uint32_t m = codeMask[tipcode[i][p]]; int k = __builtin_popcount(m);
            if (k == 4) continue;
            for (int s = 0; s < 4; s++) if ((m >> s) & 1) cnt[s] += weight[p] / k;
        }
        double tot = 0; for (double c : cnt) tot += c;
        for (int s = 0; s < 4; s++) model.pi[s] = cnt[s] / tot;
    } else {
        double tot = 0;
        for (int s = 0; s < 20; s++) tot += LG_FREQ[s];
        for (int s = 0; s < 20; s++) model.pi[s] = LG_FREQ[s] / tot;
        int k = 0;
        for (int i = 1; i < 20; i++) for (int j = 0; j < i; j++) { model.exch[i * 20 + j] = model.exch[j * 20 + i] = LG_EXCH[k++]; }
    }
    model.alpha = 0.8;
    model.update();

    // allocate CLVs
    clvSize = (size_t)npat * NCAT * S;
    int ninner = nnodes - ntax;
    clv.resize(ninner); scl.resize(ninner);
    for (int i = 0; i < ninner; i++) { clv[i] = (float*)malloc(clvSize * sizeof(float)); scl[i] = (int*)malloc(npat * sizeof(int)); }
    scratch = (float*)malloc(clvSize * sizeof(float)); scratchSc = (int*)malloc(npat * sizeof(int));
    parSlot.assign(ninner, -1); valid.assign(ninner, 0);
    logmsg("CLV memory %.2f GB", (double)clvSize * 4 * ninner / 1e9);

    double lnl = fullLnL();
    logmsg("start lnL %.4f", lnl);
    lnl = optimizeAllBranches(2);
    logmsg("after BL opt lnL %.4f", lnl);
    for (int r = 0; r < 3; r++) {
        double prev = lnl;
        lnl = optimizeModel(1);
        lnl = optimizeAllBranches(1);
        if (lnl - prev < 1e-5 * fabs(lnl)) break;
    }
    logmsg("after model opt lnL %.4f", lnl);

    if (getenv("TB_NOSEARCH")) DEADLINE = 0;
    if (getenv("TB_TOPK")) TOPK = atoi(getenv("TB_TOPK"));
    if (getenv("TB_DELTA")) THOROUGH_DELTA = atof(getenv("TB_DELTA"));
    if (getenv("TB_STOPREL")) STOPREL = atof(getenv("TB_STOPREL"));
    double cost = (double)npat * S * S * ntax;
    int radius = cost > 8e9 ? 3 : (cost > 3e9 ? 4 : 5);
    if (getenv("TB_RADIUS")) radius = atoi(getenv("TB_RADIUS"));
    double cur = lnl;
    for (int round = 0; round < 15 && !timeUp(); round++) {
        long long acc0 = nAccepted;
        double gain = sprRound(radius, cur);
        cur = optimizeAllBranches(1, 5);
        logmsg("SPR round %d radius %d: gain %.4f lnL %.4f accepted %lld newviews %lld", round, radius, gain, cur, nAccepted - acc0, nNewview);
        if (round <= 2 || round % 3 == 0) { cur = optimizeModel(1); }
        if (gain < max(0.5, STOPREL * fabs(cur)) || nAccepted - acc0 == 0) break;
    }
    cur = optimizeModel(2);
    cur = optimizeAllBranches(2, 10);
    logmsg("final lnL %.4f alpha %.4f", cur, model.alpha);
    if (getenv("TB_DEBUG")) {
        for (int x = ntax; x < ntax + 5; x++) logmsg("lnL at edge %d-%d: %.6f", x, nb[x][1], evalEdge(x, nb[x][1]));
        fprintf(stderr, "PARAMS alpha %.10g pi", model.alpha);
        for (double v : model.pi) fprintf(stderr, " %.10g", v);
        fprintf(stderr, " exch");
        for (int i = 0; i < S; i++) for (int j = i + 1; j < S; j++) fprintf(stderr, " %.10g", model.exch[i * S + j]);
        fprintf(stderr, " rates");
        for (double v : model.rates) fprintf(stderr, " %.10g", v);
        fprintf(stderr, "\n");
    }

    string out;
    int r = nb[0][0];
    // write rooted at inner node r (trifurcation)
    out += "(";
    bool first = true;
    for (int k = 0; k < 3; k++) {
        if (!first) out += ",";
        first = false;
        writeNewick(nb[r][k], r, out);
    }
    out += ");\n";
    FILE* f = fopen(argv[2], "w");
    if (!f) { fprintf(stderr, "cannot write %s\n", argv[2]); return 1; }
    fputs(out.c_str(), f);
    fclose(f);
    logmsg("done");
    return 0;
}
