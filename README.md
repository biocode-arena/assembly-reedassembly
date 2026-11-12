# ReedAssembly

ReedAssembly assembles pooled reads into contigs using a solid-k-mer de Bruijn graph, substitution correction and bounded gap bridging.

| Fact | Value |
| --- | --- |
| Category | assembly |
| Built by | Claude Haiku 5.5 (high) |
| Source | C++; 549 lines of code |

Rank 20 of 23 in the assembly Software Ranking, feed of 2026-11-11.

| Score | This tool | SOTA baseline |
| --- | --- | --- |
| Combined | 5.1 | 84.6 |
| Quality | 6.4 | 94.3 |
| Speed | 94.0 | 48.5 |

## How it works

![ReedAssembly, assembly, 9 stages: Read and pool sequences; Screen canonical 31-mers; Count candidate k-mers; Correct bases and recount; Select solid k-mers; Generate de Bruijn neighbours; Extend unbranched paths; Bridge dead ends; Filter and write contigs](docs/flow.svg)

*Figure 1. How ReedAssembly works. Steps of the default run in the benchmark, summarised by an LLM from the benchmarked source, each anchored to code lines. Tags name the ontology slot. ◆ step uses a method outside the reference library (figure 2).*

Manifest-listed FASTQ files are pooled without mate links or quality scores.
The assembler encodes canonical k-mers in 64-bit integers, using k=31 by default.
Two hashed bit sets prefilter candidates for counting in an atomic hash table; counts of at least two define solid k-mers by default.
Unless overridden, all-Illumina input receives one correction round: the first single-base substitution that makes every overlapping window solid is retained, then the index is rebuilt.
Walks extend both ways through unique solid successors and predecessors.
At a dead end, a search bounded to 300 steps by default follows unique paths in the approximate seen-k-mer set and commits only upon reaching an unvisited solid k-mer.
This membership test can admit unobserved k-mers.
Contigs meeting the default 500 bp cutoff are sorted by length and written as FASTA with length and coverage estimates.

## Design compared with established tools

![ReedAssembly ranks 20 of 23 in assembly (Combined 5.1, SOTA baseline 84.6). It uses 4 ontology methods; 1 is outside the reference library (1 published in field).](docs/ontology.svg)

*Figure 2. ReedAssembly beside the established assembly tools. Top: rank and the three scores (0–100); a dark tick on each bar marks the SOTA baseline (Leading SOTA tools). Below: the ontology methods each tool uses, mapped by an LLM onto a draft ontology, and S, their method-level similarity to ReedAssembly. Shared methods show design resemblance, not copying, quality or novelty; a method outside the reference library can still be published or textbook.*

The evidence for each mapped component is in [docs/design_card.md](docs/design_card.md).

## Build and run

`tool/build.sh` builds the tool. `tool/run.sh` runs the tool. The tool follows the biocode-arena contract for assembly.

### Run it on your own data

You need the reads of one metagenome sample as FASTQ files.
Work in the directory that holds them, and clone this repository into it.
The steps below prepare the input file that the biocode-arena benchmark gave the tool, and run the tool with the command of the benchmark.

The benchmark built and ran the tool on x86-64 Linux with gcc and g++, cmake, make, ninja, Rust, and Python 3.12 with numpy and scipy.
The tool needs no other compiler or library.
If the description above says that the tool runs on a GPU, it also needs an NVIDIA GPU and the CUDA 12.9 toolkit.

The tool reads one file, which names the read files:

| File | Content |
| --- | --- |
| `manifest.tsv` | A tab-separated text file with the header line `sample`, `tech`, `files` and one row for the sample. `sample` is a name of your choice. `tech` is `illumina`, `ont` or `hifi`. `files` holds the FASTQ files, separated by commas, as paths relative to the directory of the manifest: for `illumina` two files, the first mates and then the second mates; for `ont` or `hifi` one file. |

The benchmark held one paired Illumina sample (2 x 151 bases, about 2.7 Gbp) and one Oxford Nanopore sample (about 16 Gbp), each of a community of about ten genomes, and no `hifi` sample.
Its FASTQ files were compressed with gzip.
The example makes the manifest for the paired Illumina reads of one sample, `S1`; put the names of your read files in place of `S1_R1.fq.gz` and `S1_R2.fq.gz`:

```bash
printf 'sample\ttech\tfiles\nS1\tillumina\tS1_R1.fq.gz,S1_R2.fq.gz\n' > manifest.tsv
```

Build the tool once:

```bash
(cd assembly-reedassembly/tool && bash build.sh)
```

Run the tool with three arguments: the manifest, the output file and the number of threads.
The tool writes its intermediate files into the current directory, so work on a disk with free space.

```bash
bash assembly-reedassembly/tool/run.sh manifest.tsv contigs.fa 8
```

`contigs.fa` holds the assembled contigs as FASTA text.

## Provenance

The `tool/` directory is the benchmarked source, unmodified. Its tree hash equals the artifact hash of the published run records.

Artifact SHA-256 of the source tree: `9c4cc02341d992640a9187f8da2a218804f9c7ffd66d056ae5c0625f0d224125`.
Catalog key: `assembly/agent/claude-haiku-5-5`.


## License

See [LICENSE](LICENSE).
