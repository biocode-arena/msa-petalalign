# Aligner notes

## Entry point

`run.sh <in.fasta> <out.afa> <threads>` runs `msa`, one C++17 program
(`msa.cpp`). `build.sh` compiles it with `g++ -O3 -pthread -static-libstdc++
-static-libgcc`; `run.sh` runs `build.sh` first if the binary is missing.
Gap characters `-~.+#` are stripped from input (as the scorer does). Output
rows keep the input header text and input order. Letters are case-insensitive.
Residues outside the 20 standard amino acids are scored as X (B, Z, J, U, O
map to D, Q, I, C, K). `threads` sets the thread count of the pairwise-library
stage; the rest is single-threaded.

## Algorithm

1. **Guide-tree distances.** Fractional 3-mer sharing,
   `d = 1 - sum_k min(c_x[k], c_y[k]) / min(n_x, n_y)`, where n is the number of
   3-mers in each sequence. Cheap, and the best of the options tried on the
   tuning set (see below).
2. **Guide tree.** UPGMA (average linkage) on those distances.
3. **Pairwise library.** Every sequence pair is aligned by a global Gotoh
   alignment (BLOSUM62 half-bit scores, gOpen = -12, gExt = -1, free terminal
   gaps). The matched residue pairs are stored, so `gPartner[x,y][r]` is the
   residue of y aligned to residue r of x, or -1. Pairs run on up to `threads`
   threads.
4. **Progressive alignment.** Walk the tree bottom-up and merge the child
   alignments with one profile-profile DP.
   - Column pair score: the sum over all residue pairs in the two columns of the
     BLOSUM62 score. Together with the gap model below this is exact
     cross-group sum-of-pairs (SP).
   - Consistency bonus: lambda (= 2) times the number of residue pairs that share
     the two columns and are matched in the pairwise library (step 3). Triangles
     add mu (= 0.5) for each third sequence z for which x(r) ~ z(t) ~ y(s) in
     the pairwise alignments. Up to 30 third sequences (evenly spaced) are used.
   - Gap model: affine per sequence. Opening a gap column costs
     `nRows * gOpen` (alpha = 1; env `MSA_ALPHA`), and each further column costs
     `nRows * gExt`. Terminal gaps of a profile are free.
   - Gotoh three-state DP (M, X = A residue vs gap, Y = B residue vs gap) with
     traceback. Buffers are thread-local and reused between calls.
5. **Iterative refinement.** For each guide-tree edge (each non-root node,
   including single sequences), the leaves below the edge are realigned against
   the rest: all-gap columns are removed from each side, the two profiles are
   aligned with the DP above (library bonus on, triangles off), and the new
   alignment is kept only if the objective strictly improves. The objective is
   SP plus gap-run penalties (terminal runs free) plus lambda times the library
   term, counted on the full alignment. Up to 3 rounds; the loop stops early
   when a round makes no change, or after a 240 s budget.

No GPU is used. No alignment program or library is called, linked, or copied.
The BLOSUM62 table is the standard public substitution matrix. The design
(Gotoh DP, UPGMA, a pairwise-alignment library with triplet consistency, and
tree-edge refinement) follows well-known public methods; no code was copied.

## Tuning (agent-mode development only)

Tuning sets: (a) the dev set, 8 families of 4 to 14 sequences; (b) a derived set
of 48 families, made from the dev families by drawing 6 random subsets of each
family (reference restricted to the subset, input uppercased to match the dev
inputs). The tuning-set builder was run outside `align/`.

Final settings: dev TC 0.390, SP 0.595; tuning set TC 0.379, SP 0.565. Before
the library work the dev set gave TC 0.241, SP 0.477.

Measured effects, tuning set:
- Refinement matters: 0 rounds vs 3 rounds, TC 0.205 vs 0.265 in an early version.
- Library consistency bonus: lambda 0 / 1 / 2 / 3 give TC 0.321 / 0.335 / 0.374 /
  0.356. lambda 2 is the best.
- Triangles: mu 0 / 1 / 0.5 give TC 0.353 / 0.366 / 0.374. mu 0.5 is the best.
  Triangles inside refinement as well: 0.375 (no clear gain, not used).
- Gap open: -10 / -11 / -12 / -13 / -14 give TC 0.341 / 0.353 / 0.374 / 0.360 /
  0.342. Gap extend -0.5 / -1 / -1.5 give 0.372 / 0.374 / 0.370. Gap scaling
  alpha 0.75 / 0.9 / 1.0 give 0.371 / 0.374 / 0.379.
- Guide tree: 3-mer tree 0.374 vs pairwise-identity tree 0.367 on the tuning set;
  on dev they tie in TC (0.390). The 3-mer tree is used. 4-mer tree: about equal.
- Henikoff sequence weights in the DP lowered TC (0.276 vs 0.321 at that stage),
  so they are not used.

Caveat: an earlier identity-tree result (0.388 on the tuning set) came from a
tuning set with lowercase input letters, which the dev inputs do not have. It
does not hold; the table above uses uppercase inputs throughout.

The tuning set has families of at most 14 sequences. The hidden families reach
142 sequences, and the alpha, cap on triangles, and time budget are not
validated at that size.

## Timing and memory (8 threads, development machine)

- Dev families: at most about 1 s each (peak about 82 MB).
- Synthetic 142 sequences, length about 400 plus extensions: about 62 s wall,
  0.5 GB peak.
- Synthetic 60 sequences, length 1200: about 100 s wall, 1.3 GB peak
  (refinement dominates).
- Edge cases checked: 1 sequence, 2 sequences, an empty sequence, lowercase, X,
  B, Z, *, names with spaces and commas, identical sequences, gap characters in
  input. Output checked against the scorer's integrity rules.

## Commands run (from `work/`)

    ./align/build.sh
    for each ../dev/mini/<family>:  ./align/run.sh ../dev/mini/<family>/in.fasta dev-output/<family>/out.afa 8
    python -I (runpy ../score.py score_run on ../dev/mini, dev-output)
    python -I synth/gen.py <seed> <N> <L> <out.fa>      (synthetic large families)
    python -I tune/mk.py                                (48 subset tuning families)
    env overrides for sweeps: MSA_GO, MSA_GE, MSA_ALPHA, MSA_LAMBDA, MSA_MU,
        MSA_ROUNDS, MSA_TRIZ, MSA_REFTRI, MSA_VERBOSE
