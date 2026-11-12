// Progressive multiple sequence alignment for protein families.
//
// Pipeline: pairwise Gotoh alignments of all sequence pairs (a library of
// matched residue pairs) -> identity distances -> UPGMA guide tree ->
// progressive profile-profile alignment (Gotoh affine gaps, sum-of-pairs
// column scores, library and triangle consistency bonus, free terminal gaps)
// -> iterative tree-edge refinement that keeps a realignment only when the
// objective (sum-of-pairs + library term) improves.
//
// Usage: msa <in.fasta> <out.afa> [threads]

#include <algorithm>
#include <cctype>
#include <cmath>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>
#include <thread>
#include <vector>

using std::string;
using std::vector;

namespace {

const char* kOrder = "ARNDCQEGHILKMFPSTWYV";
const int NSYM = 21;  // 20 amino acids plus X (any other letter)
const double kNeg = -1e18;

// BLOSUM62 in half-bit units, rows and columns in kOrder.
const int kBlosum[20][20] = {
    {4, -1, -2, -2, 0, -1, -1, 0, -2, -1, -1, -1, -1, -2, -1, 1, 0, -3, -2, 0},
    {-1, 5, 0, -2, -3, 1, 0, -2, 0, -3, -2, 2, -1, -3, -2, -1, -1, -3, -2, -3},
    {-2, 0, 6, 1, -3, 0, 0, 0, 1, -3, -3, 0, -2, -3, -2, 1, 0, -4, -2, -3},
    {-2, -2, 1, 6, -3, 0, 2, -1, -1, -3, -4, -1, -3, -3, -1, 0, -1, -4, -3, -3},
    {0, -3, -3, -3, 9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1},
    {-1, 1, 0, 0, -3, 5, 2, -2, 0, -3, -2, 1, 0, -3, -1, 0, -1, -2, -1, -2},
    {-1, 0, 0, 2, -4, 2, 5, -2, 0, -3, -3, 1, -2, -3, -1, 0, -1, -3, -2, -2},
    {0, -2, 0, -1, -3, -2, -2, 6, -2, -4, -4, -2, -3, -3, -2, 0, -2, -2, -3, -3},
    {-2, 0, 1, -1, -3, 0, 0, -2, 8, -3, -3, -1, -2, -1, -2, -1, -2, -2, 2, -3},
    {-1, -3, -3, -3, -1, -3, -3, -4, -3, 4, 2, -3, 1, 0, -3, -2, -1, -3, -1, 3},
    {-1, -2, -3, -4, -1, -2, -3, -4, -3, 2, 4, -2, 2, 0, -3, -2, -1, -2, -1, 1},
    {-1, 2, 0, -1, -3, 1, 1, -2, -1, -3, -2, 5, -1, -3, -1, 0, -1, -3, -2, -2},
    {-1, -1, -2, -3, -1, 0, -2, -3, -2, 1, 2, -1, 5, 0, -2, -1, -1, -1, -1, 1},
    {-2, -3, -3, -3, -2, -3, -3, -3, -1, 0, 0, -3, 0, 6, -4, -2, -2, 1, 3, -1},
    {-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4, 7, -1, -1, -4, -3, -2},
    {1, -1, 1, 0, -1, 0, 0, 0, -1, -2, -2, 0, -1, -2, -1, 4, 1, -3, -2, -2},
    {0, -1, 0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1, 1, 5, -2, -2, 0},
    {-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1, 1, -4, -3, -2, 11, 2, -3},
    {-2, -2, -2, -3, -2, -1, -2, -3, 2, -1, -1, -2, -1, 3, -3, -2, -2, 2, 7, -1},
    {0, -3, -3, -3, -1, -2, -2, -3, -3, 3, 1, -2, 1, -1, -2, -2, 0, -3, -1, 4},
};

double S[NSYM][NSYM];  // substitution scores; index 20 (X) scores -1
double gOpen = -12.0;  // per-sequence gap open (SP units)
double gExt = -1.0;    // per-sequence gap extension
double gBudget = 240.0;  // seconds allowed for refinement
double gAlpha = 1.0;     // gap cost of a profile scales as rows^alpha
double gLambda = 2.0;    // weight of pairwise-library consistency bonus
size_t gN = 0;           // number of sequences
// gPartner[x * gN + y][r] = residue of y aligned to residue r of x in their
// pairwise alignment, or -1. Filled by pairwise_library().
vector<vector<int>> gPartner;
int gTriZ = 30;          // third sequences used for triangle consistency (0 = off)
double gMu = 0.5;        // weight of one triangle in the bonus
bool gUseTri = false;    // triangles are used in the progressive pass only

int gCode[256];  // residue letter -> symbol index (0..20)

void init_tables() {
  for (int a = 0; a < NSYM; ++a)
    for (int b = 0; b < NSYM; ++b)
      S[a][b] = (a < 20 && b < 20) ? kBlosum[a][b] : -1;
  for (int c = 0; c < 256; ++c) gCode[c] = 20;
  for (int a = 0; a < 20; ++a) {
    gCode[(unsigned char)kOrder[a]] = a;
    gCode[(unsigned char)tolower(kOrder[a])] = a;
  }
  // Ambiguity codes map to a close residue, anything else to X.
  gCode[(unsigned char)'B'] = gCode[(unsigned char)'b'] = 2;  // D
  gCode[(unsigned char)'Z'] = gCode[(unsigned char)'z'] = 5;  // Q
  gCode[(unsigned char)'J'] = gCode[(unsigned char)'j'] = 9;  // I
  gCode[(unsigned char)'U'] = gCode[(unsigned char)'u'] = 4;  // C
  gCode[(unsigned char)'O'] = gCode[(unsigned char)'o'] = 11; // K
}

inline bool is_gap_char(char c) {
  return c == '-' || c == '~' || c == '.' || c == '+' || c == '#';
}

struct Seq {
  string name;
  string res;  // residues only, gap characters removed
};

bool read_fasta(const char* path, vector<Seq>& seqs) {
  std::ifstream in(path);
  if (!in) return false;
  string line;
  while (std::getline(in, line)) {
    while (!line.empty() && (line.back() == '\r' || line.back() == ' ' ||
                             line.back() == '\t'))
      line.pop_back();
    if (line.empty()) continue;
    if (line[0] == '>') {
      Seq s;
      s.name = line.substr(1);
      seqs.push_back(s);
    } else if (!seqs.empty()) {
      for (char c : line) {
        if (c == ' ' || c == '\t' || is_gap_char(c)) continue;
        seqs.back().res.push_back(c);
      }
    }
  }
  return true;
}

// ---------------------------------------------------------------------------
// Alignment container: rows are indexed by sequence id in the original input
// order; all rows of one alignment have equal length.
struct Aln {
  vector<int> ids;
  vector<string> rows;
};

// Remove columns where every row is a gap.
void compact(vector<string>& rows) {
  if (rows.empty()) return;
  size_t L = rows[0].size();
  vector<size_t> keep;
  for (size_t c = 0; c < L; ++c) {
    for (const string& r : rows)
      if (r[c] != '-') {
        keep.push_back(c);
        break;
      }
  }
  if (keep.size() == L) return;
  for (string& r : rows) {
    string t;
    t.reserve(keep.size());
    for (size_t c : keep) t.push_back(r[c]);
    r.swap(t);
  }
}

// Sum-of-pairs over residue pairs in each column plus affine gap penalties
// for every internal gap run (terminal gap runs are free).
double sp_score(const vector<string>& rows) {
  if (rows.empty()) return 0.0;
  size_t L = rows[0].size();
  double s = 0.0;
  vector<int> cnt(NSYM);
  for (size_t c = 0; c < L; ++c) {
    std::fill(cnt.begin(), cnt.end(), 0);
    for (const string& r : rows) {
      char ch = r[c];
      if (ch != '-') cnt[gCode[(unsigned char)ch]]++;
    }
    for (int x = 0; x < NSYM; ++x) {
      if (!cnt[x]) continue;
      s += S[x][x] * cnt[x] * (cnt[x] - 1) / 2.0;
      for (int y = 0; y < x; ++y) s += S[x][y] * cnt[x] * cnt[y];
    }
  }
  for (const string& r : rows) {
    size_t first = r.find_first_not_of('-');
    if (first == string::npos) continue;
    size_t last = r.find_last_not_of('-');
    size_t i = first;
    while (i <= last) {
      if (r[i] != '-') {
        ++i;
        continue;
      }
      size_t j = i;
      while (j <= last && r[j] == '-') ++j;
      s += gOpen + gExt * (double)(j - i - 1);
      i = j;
    }
  }
  return s;
}

// Number of residue pairs that share a column in the alignment and are also
// aligned in their pairwise alignment (the library term of the objective).
// rows are indexed by sequence id.
double library_score(const vector<string>& rows) {
  if (gPartner.empty() || rows.empty()) return 0.0;
  size_t N = rows.size();
  size_t L = rows[0].size();
  // Residue index of every non-gap cell, per row.
  vector<vector<int>> ridx(N, vector<int>(L, -1));
  for (size_t x = 0; x < N; ++x) {
    int r = 0;
    for (size_t c = 0; c < L; ++c)
      if (rows[x][c] != '-') ridx[x][c] = r++;
  }
  double tot = 0.0;
  vector<int> col;  // sequence ids present in the current column
  for (size_t c = 0; c < L; ++c) {
    col.clear();
    for (size_t x = 0; x < N; ++x)
      if (ridx[x][c] >= 0) col.push_back((int)x);
    for (size_t p = 0; p < col.size(); ++p)
      for (size_t q = p + 1; q < col.size(); ++q) {
        int x = col[p], y = col[q];
        const vector<int>& pv = gPartner[(size_t)x * gN + y];
        if (pv[ridx[x][c]] == ridx[y][c]) tot += 1.0;
      }
  }
  return tot;
}

// Objective maximised by the DP, summed over the whole alignment.
double objective(const vector<string>& rows) {
  double v = sp_score(rows);
  if (gLambda != 0.0 && !gPartner.empty()) v += gLambda * library_score(rows);
  return v;
}

// Symbol counts per column for a set of rows: cnt[c*NSYM + sym].
void profile_counts(const vector<string>& rows, size_t m, vector<double>& cnt) {
  cnt.assign(m * NSYM, 0.0);
  for (const string& r : rows)
    for (size_t c = 0; c < m; ++c)
      if (r[c] != '-') cnt[c * NSYM + gCode[(unsigned char)r[c]]] += 1.0;
}

// Gotoh DP between profiles A (m columns, nA rows) and B (n columns, nB
// rows). Column score is the sum over all residue pairs; a gap run in a
// profile costs gOpen (gExt per further column) for each of its rows.
// Terminal gaps are free. Returns the ops in forward order: 'M' pairs a
// column of A with a column of B, 'X' consumes A against gap, 'Y' consumes B
// against gap.
vector<char> align_profiles(size_t m, const vector<double>& cntA, double nA,
                            size_t n, const vector<double>& cntB, double nB,
                            const vector<double>* bonus = nullptr) {
  // Reused across calls to avoid repeated large allocations.
  thread_local vector<double> PA, M, X, Y;
  thread_local vector<uint8_t> tM, tX, tY;
  thread_local vector<int> nzStart, nzSym;
  thread_local vector<double> nzCnt;
  PA.assign(m * NSYM, 0.0);
  for (size_t i = 0; i < m; ++i)
    for (int b = 0; b < NSYM; ++b) {
      double s = 0;
      for (int a = 0; a < NSYM; ++a) s += cntA[i * NSYM + a] * S[a][b];
      PA[i * NSYM + b] = s;
    }
  // Sparse view of profile B: nonzero symbols per column.
  nzStart.assign(n + 1, 0);
  nzSym.clear();
  nzCnt.clear();
  for (size_t j = 0; j < n; ++j) {
    for (int a = 0; a < NSYM; ++a)
      if (cntB[j * NSYM + a] != 0.0) {
        nzSym.push_back(a);
        nzCnt.push_back(cntB[j * NSYM + a]);
      }
    nzStart[j + 1] = (int)nzSym.size();
  }
  const double fA = std::pow((double)nA, gAlpha), fB = std::pow((double)nB, gAlpha);
  const double openA = fA * gOpen, extA = fA * gExt;
  const double openB = fB * gOpen, extB = fB * gExt;
  size_t W = n + 1;
  size_t tot = (m + 1) * W;
  // Every cell is written below, so the buffers need no clearing.
  if (M.size() < tot) {
    M.resize(tot);
    X.resize(tot);
    Y.resize(tot);
    tM.resize(tot);
    tX.resize(tot);
    tY.resize(tot);
  }
  M[0] = 0.0;
  X[0] = Y[0] = kNeg;
  for (size_t i = 0; i <= m; ++i) {
    for (size_t j = 0; j <= n; ++j) {
      if (i == 0 && j == 0) continue;
      size_t k = i * W + j;
      if (i >= 1 && j >= 1) {
        size_t p = (i - 1) * W + (j - 1);
        double best = M[p];
        int t = 0;
        if (X[p] > best) { best = X[p]; t = 1; }
        if (Y[p] > best) { best = Y[p]; t = 2; }
        const double* pa = &PA[(i - 1) * NSYM];
        double e = 0;
        for (int q = nzStart[j - 1]; q < nzStart[j]; ++q) e += pa[nzSym[q]] * nzCnt[q];
        if (bonus) e += gLambda * (*bonus)[(i - 1) * n + (j - 1)];
        M[k] = best + e;
        tM[k] = (uint8_t)t;
      } else {
        M[k] = kNeg;
      }
      if (i >= 1) {  // A column against gap in B
        if (j == 0) {
          X[k] = 0.0;  // leading A-only columns are free
        } else {
          size_t p = (i - 1) * W + j;
          double a = M[p] + openB, b = X[p] + extB, c = Y[p] + openB;
          double best = a;
          int t = 0;
          if (b > best) { best = b; t = 1; }
          if (c > best) { best = c; t = 2; }
          X[k] = best;
          tX[k] = (uint8_t)t;
        }
      } else {
        X[k] = kNeg;
      }
      if (j >= 1) {  // B column against gap in A
        if (i == 0) {
          Y[k] = 0.0;  // leading B-only columns are free
        } else {
          size_t p = i * W + (j - 1);
          double a = M[p] + openA, b = X[p] + openA, c = Y[p] + extA;
          double best = a;
          int t = 0;
          if (b > best) { best = b; t = 1; }
          if (c > best) { best = c; t = 2; }
          Y[k] = best;
          tY[k] = (uint8_t)t;
        }
      } else {
        Y[k] = kNeg;
      }
    }
  }
  // Choose the end cell. Trailing columns of one profile are free.
  double bestVal = kNeg;
  size_t bi = m, bj = n;
  int bs = 0;
  auto consider = [&](size_t i, size_t j) {
    size_t k = i * W + j;
    double v[3] = {M[k], X[k], Y[k]};
    for (int s = 0; s < 3; ++s)
      if (v[s] > bestVal + 1e-9) {
        bestVal = v[s];
        bi = i;
        bj = j;
        bs = s;
      }
  };
  consider(m, n);
  for (size_t j = 0; j < n; ++j) consider(m, j);
  for (size_t i = 0; i < m; ++i) consider(i, n);

  vector<char> rev;
  rev.reserve(m + n);
  // Trailing free columns.
  for (size_t jj = n; jj > bj; --jj) rev.push_back('Y');
  for (size_t ii = m; ii > bi; --ii) rev.push_back('X');

  size_t i = bi, j = bj;
  int st = bs;
  while (i > 0 || j > 0) {
    size_t k = i * W + j;
    if (st == 0) {
      rev.push_back('M');
      int p = tM[k];
      --i;
      --j;
      st = p;
    } else if (st == 1) {
      rev.push_back('X');
      if (j == 0) {
        --i;
        continue;
      }
      int p = tX[k];
      --i;
      st = p;
    } else {
      rev.push_back('Y');
      if (i == 0) {
        --j;
        continue;
      }
      int p = tY[k];
      --j;
      st = p;
    }
  }
  std::reverse(rev.begin(), rev.end());
  return rev;
}

// Align two alignments and return the merged one (rows of A then B).
Aln merge_alns(const Aln& A, const Aln& B) {
  size_t m = A.rows.empty() ? 0 : A.rows[0].size();
  size_t n = B.rows.empty() ? 0 : B.rows[0].size();
  vector<double> cntA, cntB;
  profile_counts(A.rows, m, cntA);
  profile_counts(B.rows, n, cntB);
  vector<double> bonus;
  if (gLambda != 0.0 && !gPartner.empty()) {
    // Count pairwise-alignment matches between each column of A and each
    // column of B.
    bonus.assign(m * n, 0.0);
    auto residue_columns = [](const vector<string>& rows) {
      vector<vector<int>> cols(rows.size());
      for (size_t r = 0; r < rows.size(); ++r)
        for (size_t c = 0; c < rows[r].size(); ++c)
          if (rows[r][c] != '-') cols[r].push_back((int)c);
      return cols;
    };
    vector<size_t> tri_set;
    if (gUseTri && gTriZ > 0) {
      size_t step = std::max<size_t>(1, gN / (size_t)gTriZ);
      for (size_t z = 0; z < gN; z += step) tri_set.push_back(z);
    }
    vector<vector<int>> colsA = residue_columns(A.rows);
    vector<vector<int>> colsB = residue_columns(B.rows);
    for (size_t a = 0; a < A.ids.size(); ++a)
      for (size_t b = 0; b < B.ids.size(); ++b) {
        const vector<int>& pv = gPartner[(size_t)A.ids[a] * gN + B.ids[b]];
        for (size_t ra = 0; ra < pv.size(); ++ra) {
          int sb = pv[ra];
          if (sb >= 0) bonus[(size_t)colsA[a][ra] * n + colsB[b][sb]] += 1.0;
          if (!gUseTri || gTriZ <= 0) continue;
          // Triangles x(ra) ~ z(t) ~ y(s) through a third sequence z.
          for (size_t z : tri_set) {
            if ((int)z == A.ids[a] || (int)z == B.ids[b]) continue;
            int t = gPartner[(size_t)A.ids[a] * gN + z][ra];
            if (t < 0) continue;
            int s2 = gPartner[z * gN + B.ids[b]][t];
            if (s2 >= 0) bonus[(size_t)colsA[a][ra] * n + colsB[b][s2]] += gMu;
          }
        }
      }
  }
  vector<char> ops = align_profiles(m, cntA, (double)A.rows.size(), n, cntB,
                                    (double)B.rows.size(),
                                    bonus.empty() ? nullptr : &bonus);
  Aln C;
  C.ids = A.ids;
  C.ids.insert(C.ids.end(), B.ids.begin(), B.ids.end());
  C.rows.reserve(C.ids.size());
  for (const string& r : A.rows) {
    string s;
    s.reserve(ops.size());
    size_t ia = 0;
    for (char op : ops) {
      if (op == 'M' || op == 'X')
        s.push_back(r[ia++]);
      else
        s.push_back('-');
    }
    C.rows.push_back(s);
  }
  for (const string& r : B.rows) {
    string s;
    s.reserve(ops.size());
    size_t ib = 0;
    for (char op : ops) {
      if (op == 'M' || op == 'Y')
        s.push_back(r[ib++]);
      else
        s.push_back('-');
    }
    C.rows.push_back(s);
  }
  return C;
}

// k-mer fractional sharing distances: d = 1 - shared k-mers / min(count).
vector<vector<double>> kmer_distances(const vector<Seq>& seqs, int K) {
  size_t KS = 1;
  for (int k = 0; k < K; ++k) KS *= 20;
  size_t N = seqs.size();
  vector<vector<int>> cnt(N, vector<int>(KS, 0));
  vector<int> total(N, 0);
  for (size_t s = 0; s < N; ++s) {
    const string& r = seqs[s].res;
    for (size_t i = 0; i + K <= r.size(); ++i) {
      size_t code = 0;
      bool ok = true;
      for (int k = 0; k < K; ++k) {
        int a = gCode[(unsigned char)r[i + k]];
        if (a >= 20) {
          ok = false;
          break;
        }
        code = code * 20 + a;
      }
      if (!ok) continue;
      cnt[s][code]++;
      total[s]++;
    }
  }
  vector<vector<double>> D(N, vector<double>(N, 0.0));
  for (size_t x = 0; x < N; ++x)
    for (size_t y = x + 1; y < N; ++y) {
      long shared = 0;
      for (size_t k = 0; k < KS; ++k) shared += std::min(cnt[x][k], cnt[y][k]);
      double denom = (double)std::min(total[x], total[y]);
      double d = denom > 0 ? 1.0 - shared / denom : 1.0;
      D[x][y] = D[y][x] = d;
    }
  return D;
}

// Fill gPartner from global pairwise alignments of every sequence pair.
void pairwise_library(const vector<Seq>& seqs, int threads) {
  size_t N = seqs.size();
  gN = N;
  gPartner.assign(N * N, vector<int>());
  vector<std::pair<size_t, size_t>> pairs;
  for (size_t x = 0; x < N; ++x)
    for (size_t y = x + 1; y < N; ++y) pairs.push_back({x, y});
  auto one_hot = [](const string& r) {
    vector<double> c(r.size() * NSYM, 0.0);
    for (size_t i = 0; i < r.size(); ++i) c[i * NSYM + gCode[(unsigned char)r[i]]] = 1.0;
    return c;
  };
  auto worker = [&](size_t t, size_t stride) {
    for (size_t k = t; k < pairs.size(); k += stride) {
      size_t x = pairs[k].first, y = pairs[k].second;
      const string& a = seqs[x].res;
      const string& b = seqs[y].res;
      vector<int> pxy(a.size(), -1), pyx(b.size(), -1);
      if (!a.empty() && !b.empty()) {
        vector<char> ops = align_profiles(a.size(), one_hot(a), 1.0, b.size(),
                                          one_hot(b), 1.0);
        size_t ia = 0, ib = 0;
        for (char op : ops) {
          if (op == 'M') {
            pxy[ia] = (int)ib;
            pyx[ib] = (int)ia;
            ++ia;
            ++ib;
          } else if (op == 'X') {
            ++ia;
          } else {
            ++ib;
          }
        }
      }
      gPartner[x * N + y] = std::move(pxy);
      gPartner[y * N + x] = std::move(pyx);
    }
  };
  size_t nt = std::max(1, std::min<int>(threads, (int)pairs.size()));
  vector<std::thread> pool;
  for (size_t t = 1; t < nt; ++t) pool.emplace_back(worker, t, nt);
  worker(0, nt);
  for (auto& th : pool) th.join();
}

struct Tree {
  vector<int> left, right;             // children per node id (-1 for leaves)
  vector<vector<int>> leaves;          // leaf ids under each node
};

// UPGMA (average linkage) guide tree. Node ids: leaves 0..N-1, internal
// nodes N..2N-2; the root is 2N-2.
Tree upgma(const vector<vector<double>>& D0) {
  size_t N = D0.size();
  Tree T;
  T.left.assign(2 * N - 1, -1);
  T.right.assign(2 * N - 1, -1);
  T.leaves.resize(2 * N - 1);
  for (size_t i = 0; i < N; ++i) T.leaves[i] = {(int)i};
  vector<vector<double>> D = D0;
  vector<int> node(N), size(N, 1);
  vector<bool> active(N, true);
  for (size_t i = 0; i < N; ++i) node[i] = (int)i;
  for (size_t step = 0; step + 1 < N; ++step) {
    size_t ba = 0, bb = 0;
    double best = 1e300;
    for (size_t a = 0; a < N; ++a) {
      if (!active[a]) continue;
      for (size_t b = a + 1; b < N; ++b) {
        if (!active[b]) continue;
        if (D[a][b] < best) {
          best = D[a][b];
          ba = a;
          bb = b;
        }
      }
    }
    int id = (int)(N + step);
    T.left[id] = node[ba];
    T.right[id] = node[bb];
    T.leaves[id] = T.leaves[node[ba]];
    T.leaves[id].insert(T.leaves[id].end(), T.leaves[node[bb]].begin(),
                        T.leaves[node[bb]].end());
    for (size_t c = 0; c < N; ++c) {
      if (!active[c] || c == ba || c == bb) continue;
      double d = (size[ba] * D[ba][c] + size[bb] * D[bb][c]) /
                 (size[ba] + size[bb]);
      D[ba][c] = D[c][ba] = d;
    }
    size[ba] += size[bb];
    active[bb] = false;
    node[ba] = id;
  }
  return T;
}

// Iterative refinement: for each tree edge, realign the leaves below the edge
// against the rest and keep the result only if sum-of-pairs improves.
void refine(vector<string>& rows, const Tree& T, size_t N, int rounds,
            std::chrono::steady_clock::time_point t0) {
  double cur = objective(rows);
  size_t totalNodes = 2 * N - 1;
  size_t root = totalNodes - 1;
  for (int round = 0; round < rounds; ++round) {
    bool improved = false;
    for (size_t v = 0; v < totalNodes; ++v) {
      if (v == root) continue;
      double el = std::chrono::duration<double>(
                      std::chrono::steady_clock::now() - t0)
                      .count();
      if (el > gBudget) return;
      vector<char> in(N, 0);
      for (int id : T.leaves[v]) in[id] = 1;
      Aln A, B;
      for (size_t i = 0; i < N; ++i) {
        if (in[i]) {
          A.ids.push_back((int)i);
          A.rows.push_back(rows[i]);
        } else {
          B.ids.push_back((int)i);
          B.rows.push_back(rows[i]);
        }
      }
      compact(A.rows);
      compact(B.rows);
      Aln C = merge_alns(A, B);
      vector<string> cand = rows;
      for (size_t k = 0; k < C.ids.size(); ++k) cand[C.ids[k]] = C.rows[k];
      double sc = objective(cand);
      if (sc > cur + 1e-6) {
        cur = sc;
        rows.swap(cand);
        improved = true;
      }
    }
    if (!improved) break;
  }
}

void write_fasta(const char* path, const vector<Seq>& seqs,
                 const vector<string>& rows) {
  std::ofstream out(path);
  for (size_t i = 0; i < seqs.size(); ++i) {
    out << '>' << seqs[i].name << '\n' << rows[i] << '\n';
  }
}

}  // namespace

int main(int argc, char** argv) {
  auto t0 = std::chrono::steady_clock::now();
  if (argc < 3) {
    std::fprintf(stderr, "usage: %s in.fasta out.afa [threads]\n", argv[0]);
    return 2;
  }
  init_tables();
  if (const char* e = std::getenv("MSA_GO")) gOpen = std::atof(e);
  if (const char* e = std::getenv("MSA_GE")) gExt = std::atof(e);
  if (const char* e = std::getenv("MSA_ALPHA")) gAlpha = std::atof(e);
  if (const char* e = std::getenv("MSA_LAMBDA")) gLambda = std::atof(e);
  int rounds = 3;
  if (const char* e = std::getenv("MSA_ROUNDS")) rounds = std::atoi(e);

  vector<Seq> seqs;
  if (!read_fasta(argv[1], seqs)) {
    std::fprintf(stderr, "cannot read %s\n", argv[1]);
    return 1;
  }
  size_t N = seqs.size();
  if (N == 0) {
    std::ofstream out(argv[2]);
    return 0;
  }
  if (N == 1) {
    write_fasta(argv[2], seqs, {seqs[0].res});
    return 0;
  }

  int threads = argc > 3 ? std::max(1, std::atoi(argv[3])) : 1;
  if (gLambda != 0.0) pairwise_library(seqs, threads);
  vector<vector<double>> D = kmer_distances(seqs, 3);
  if (const char* e = std::getenv("MSA_TRIZ")) gTriZ = std::atoi(e);
  if (const char* e = std::getenv("MSA_MU")) gMu = std::atof(e);
  Tree T = upgma(D);
  gUseTri = true;
  const bool verbose = std::getenv("MSA_VERBOSE") != nullptr;
  auto secs = [&]() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  };
  if (verbose) std::fprintf(stderr, "tree done %.2f s\n", secs());

  // Progressive alignment in node order (children precede parents).
  vector<Aln> aln(2 * N - 1);
  for (size_t i = 0; i < N; ++i) {
    aln[i].ids = {(int)i};
    aln[i].rows = {seqs[i].res};
  }
  for (size_t v = N; v < 2 * N - 1; ++v) {
    aln[v] = merge_alns(aln[T.left[v]], aln[T.right[v]]);
    aln[T.left[v]] = Aln();
    aln[T.right[v]] = Aln();
  }
  // Rows indexed by sequence id.
  vector<string> rows(N);
  const Aln& fin = aln[2 * N - 2];
  for (size_t k = 0; k < fin.ids.size(); ++k) rows[fin.ids[k]] = fin.rows[k];

  if (verbose) std::fprintf(stderr, "progressive done %.2f s\n", secs());
  gUseTri = std::getenv("MSA_REFTRI") != nullptr;
  if (N >= 3 && rounds > 0) refine(rows, T, N, rounds, t0);
  if (verbose) std::fprintf(stderr, "refine done %.2f s\n", secs());

  write_fasta(argv[2], seqs, rows);
  return 0;
}
