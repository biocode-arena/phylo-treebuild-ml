# treebuild-ml — notes

A maximum-likelihood tree builder written from scratch in C++17 with OpenMP.
Source: `src/main.cpp` (engine and search) and `src/model.h` (models).
It uses no external phylogenetics code and runs on CPU only; no GPU was available in this session.

## Usage
    treebuild/build.sh                      # compiles bin/treebuild (g++ -O3 -march=native -fopenmp)
    treebuild/run.sh <msa.fasta> <out.nwk> <threads>

If `bin/treebuild` is missing, `run.sh` compiles it: into the tool directory when that is writable, otherwise into a private `/tmp` directory.
Progress is logged to stderr.
OpenMP uses libgomp's default wait policy. Forcing `OMP_WAIT_POLICY=ACTIVE` gave no speedup on its own, and it made two concurrent runs starve each other.

Environment knobs, for development only:
- `TB_BUDGET`: search time budget in seconds. Defaults: 85 min for ≤3000 taxa, 9 h otherwise.
- `TB_RADIUS`: SPR radius.
- `TB_START=<newick>`: start from a given tree.
- `TB_NOSEARCH=1`: only optimize branch lengths and model.
- `TB_DEBUG=1`: print lnL at several edges and the model parameters.

## Algorithm
1. **Input and compression.** Reads FASTA and auto-detects DNA or protein. Gaps and unknown characters are missing data (all-ones tip vectors); IUPAC ambiguity codes are handled. Identical columns are compressed into weighted site patterns.
2. **Starting tree.** Randomized stepwise-addition parsimony (Fitch) over bit-packed state sets, using only parsimony-informative sites.
   - Each taxon is inserted on the edge that minimizes the added Fitch cost.
   - That cost is computed from directional down/up sets over every edge.
   - The passes run level-parallel with OpenMP.
3. **Model.**
   - DNA: GTR with empirical base frequencies. The 5 exchangeabilities are optimized with Brent, in log space.
   - Protein: LG exchangeabilities and LG frequencies.
   - Both use discrete Gamma with 4 categories (mean rates per category, Yang 1994); alpha is optimized with Brent.
   - Rate matrices are eigendecomposed through the symmetrized matrix (Jacobi).
4. **Likelihood engine.** Felsenstein pruning with one conditional-likelihood vector (CLV) per inner node, stored in float with per-pattern scaling by 2^40 (cumulative scale counts).
   - Each CLV carries an orientation (which neighbour is its "parent") and a validity flag, in the style of RAxML.
   - Likelihood at any edge lazily recomputes only the CLVs whose orientation is wrong. Moving the evaluation focus to an adjacent edge therefore costs one CLV update.
   - Kernels are templated on the state count (4 or 20). They are OpenMP-parallel over site patterns and accumulate the log-likelihood in double.
5. **Branch lengths.** Newton–Raphson on each edge, safeguarded by bracketing. It uses a precomputed "sum table" in the eigenbasis, so each iteration costs O(patterns × categories × states). Full-tree passes walk the tree depth-first so the focus always moves to an adjacent edge.
6. **Tree search.** Lazy SPR hill climbing, in the style of RAxML:
   - For each inner node p and each of its 3 subtrees s, prune s (joining p's other two neighbours), then try to regraft it on every edge within radius 5 of the pruning point.
   - Radius drops to 4 or 3 for very large patterns×taxa products.
   - Each candidate is scored by one CLV computation (edge split in half) plus one edge evaluation.
   - Candidates are kept in a top-5 list by lazy score. Those within 5 lnL units of the current lnL are then tried in "thorough" mode, in the style of RAxML:
     - Physically insert the subtree, Newton-optimize the 3 branches around the insertion node, and evaluate exactly.
     - Apply the first move that improves lnL; otherwise undo it.
   - Rounds repeat, up to 15, with a full branch-length pass after each and model re-optimization after rounds 0–2 and every 3rd round. Search stops when a round gains less than max(0.5, 2e-6·|lnL|) or the time budget runs out.
   - Finally the model is re-optimized and 2 full branch-length passes run.
7. **Output.** Unrooted Newick with a trifurcating top node, branch lengths, and every input name.

## Validation performed
- The likelihood was checked against an independent numpy/scipy (expm) pruning implementation on dev/mini (identical to 1e-5), and it is identical across different evaluation edges.
- On dev/mini and the simulated sets, the inferred tree has higher lnL than the true tree under the same model. For example, dev/mini gives −39429 vs −39539 for the true tree, and a simulated 1000-taxon protein set gives −566824 vs −566875. The remaining RF distance is therefore data-limited rather than search-limited.

## Commands run during development
    treebuild/build.sh
    treebuild/run.sh dev/mini/msa.fasta /tmp/mini.nwk 8 ; python3 tools/rf.py /tmp/mini.nwk dev/mini/true.nwk
    TB_START=dev/mini/true.nwk TB_NOSEARCH=1 treebuild/run.sh dev/mini/msa.fasta /tmp/t.nwk 8
    TB_DEBUG=1 treebuild/run.sh dev/mini/msa.fasta /tmp/mini.nwk 8 ; python3 tools/checklnl.py ...
    python3 tools/sim.py <ntaxa> <ncols> dna|aa <gapfrac> <outdir> <seed>   # own GTR+G / LG+G simulator for larger tests
    treebuild/run.sh sim/{aa500,aa1k,dna1k,dna10k}/msa.fasta ...

Only dev/mini was present in this session, so the larger dev sets were replaced by self-simulated ones (the helper scripts are copied into `devtools/`; paths in the commands above are relative to the parent working directory, where they lived as `tools/`).
See the results table below.

## Results on local test sets (8 threads, CPU only)
| set | taxa × cols | time | peak RAM | nRF | lnL found vs true tree |
| --- | --- | ---: | ---: | ---: | --- |
| dev/mini (DNA) | 60 × 800 | 2 s | 30 MB | 0.149 | −39429 vs −39539 |
| sim aa1k (LG+G, 70% gaps) | 1000 × 1300 | 340 s | 0.42 GB | 0.160 | −566763 vs −566875 |
| sim dna1k (GTR+G, 70% gaps) | 1000 × 5000 | 60 s | 0.34 GB | 0.110 | −1411580 vs −1416136 |
| sim dna10k (GTR+G, 30% gaps) | 10000 × 1200 | 236 s | 0.81 GB | 0.157 | −5283796 vs −5299873 |
| sim supermatrix-like (LG+G) | 500 × 20000 | ~150 s per SPR round | ~3.5 GB | — | — |

With the final build, the parallel parsimony start takes 7 s on dna10k (31 s serial).

The thorough-mode SPR step improved nRF on dna1k (0.13–0.14 → 0.11), aa1k (0.167 → 0.160) and dna10k (0.165 → 0.157).
