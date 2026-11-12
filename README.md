# treebuild-ml 0.1.0

treebuild-ml is a CPU maximum-likelihood tree builder with a parsimony start tree and lazy SPR hill climbing under GTR+G4 or LG+G4.

| Fact | Value |
| --- | --- |
| Category | phylo |
| Built by | Claude Opus 5.5 |
| Source | C++, Python; 1151 lines of code |

Rank 8 of 24 in the phylo Software Ranking, feed of 2026-11-11.

| Score | This tool | SOTA baseline |
| --- | --- | --- |
| Combined | 76.1 | 82.4 |
| Quality | 88.8 | 94.3 |
| Speed | 34.3 | 36.5 |

## How it works

![treebuild-ml 0.1.0, phylo, 13 stages: Read the alignment; Encode and collapse columns; Build a parsimony tree; Set the DNA model; Set the protein model; Discretize site rates; Evaluate tree likelihood; Fit branch lengths; Alternate parameter fits; Screen and refit local moves; Accept improving regrafts; Refine the final parameters; Write the inferred tree](docs/flow.svg)

*Figure 1. How treebuild-ml 0.1.0 works. Steps of the default run in the benchmark, summarised by an LLM from the benchmarked source, each anchored to code lines. Tags name the ontology slot.*

The program reads FASTA, detects DNA or protein, treats gaps and unknown characters as missing data, and compresses identical columns into weighted site patterns.
The starting tree comes from randomized stepwise-addition Fitch parsimony on bit-packed state sets, using informative patterns, or all patterns when none are informative, with taxon insertion scored in parallel by OpenMP.
DNA uses GTR with empirical base frequencies and five exchangeabilities fitted by Brent search.
Protein uses the LG matrix and LG frequencies.
Both use four discrete gamma categories with the shape fitted by Brent search.
Likelihood uses Felsenstein pruning with one conditional vector per inner node, single precision with per-pattern scaling, lazy re-orientation of vectors, and OpenMP over patterns.
Branch lengths use safeguarded Newton-Raphson on a precomputed eigenbasis sum table.
The search is RAxML-style lazy SPR: each subtree is pruned and regrafted within radius 5 (3 or 4 for very large inputs), the five best lazy candidates within 5 log-likelihood units are re-scored by exact insertion with three-branch optimization, and the first improving move is kept.
It runs up to 15 rounds with model re-fits and stops when a round gains less than max(0.5, 2e-6 times the absolute log-likelihood), accepts no moves, or reaches the time budget.
Output is an unrooted Newick tree.

## Design compared with established tools

![treebuild-ml ranks 8 of 24 in phylo (Combined 76.1, SOTA baseline 82.4). It uses 11 ontology methods; 0 are outside the reference library.](docs/ontology.svg)

*Figure 2. treebuild-ml beside the established phylo tools. Top: rank and the three scores (0–100); a dark tick on each bar marks the SOTA baseline (Leading SOTA tools). Below: the ontology methods each tool uses, mapped by an LLM onto a draft ontology, and S, their method-level similarity to treebuild-ml. Shared methods show design resemblance, not copying, quality or novelty; a method outside the reference library can still be published or textbook.*

The evidence for each mapped component is in [docs/design_card.md](docs/design_card.md).

## Build and run

`tool/build.sh` builds the tool. `tool/run.sh` runs the tool. The tool follows the biocode-arena contract for phylo.

### Run it on your own data

You need a multiple sequence alignment of DNA sequences or of protein sequences as a FASTA file.
Work in the directory that holds it, and clone this repository into it.
The steps below prepare the input file that the biocode-arena benchmark gave the tool, and run the tool with the command of the benchmark.

The benchmark built and ran the tool on x86-64 Linux with gcc and g++, cmake, make, ninja, Rust, and Python 3.12 with numpy and scipy.
The tool needs no other compiler or library.
If the description above says that the tool runs on a GPU, it also needs an NVIDIA GPU and the CUDA 12.9 toolkit.

The tool reads one file:

| File | Content |
| --- | --- |
| `msa.fasta` | The alignment as FASTA text, not compressed. All sequences have the same length, and `-` marks a gap. Each header line holds only the sequence name, and each name occurs once. |

The command is the same for DNA and for protein: the tool tells the two apart itself.
The benchmark alignments were simulated: 500 to 10,000 sequences, a few hundred to about 41,000 columns, and no letters other than the four bases or the twenty amino acids.
Alignments of real sequences, ambiguity codes such as `N` or `X`, and other sizes are untested.
If the headers of your alignment carry a description after the name, remove it:

```bash
sed '/^>/ s/[[:space:]].*//' alignment.fasta > msa.fasta
```

Build the tool once:

```bash
(cd phylo-treebuild-ml/tool && bash build.sh)
```

Run the tool with three arguments: the alignment, the output file and the number of threads.

```bash
bash phylo-treebuild-ml/tool/run.sh msa.fasta tree.nwk 8
```

`tree.nwk` holds one tree in Newick format, with branch lengths and the sequence names of the alignment.
The tree is unrooted and fully resolved.

## Provenance

The `tool/` directory is the benchmarked source, unmodified. Its tree hash equals the artifact hash of the published run records.

Artifact SHA-256 of the source tree: `5502d96c224ceeb0cc182c0dc95117ae192b3bb50f7b3c9f113c195feac73cc4`.
Catalog key: `phylo/agent/claude-opus-5-5/5502d96c224ceeb0cc182c0dc95117ae192b3bb50f7b3c9f113c195feac73cc4`.

Code overlap with established packages: 14.5%.


## License

See [LICENSE](LICENSE).
