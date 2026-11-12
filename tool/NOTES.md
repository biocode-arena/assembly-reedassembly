# nbb metagenome assembler: notes

## Entry points

- `build.sh`: compiles `src/asm.cpp` with `g++ -O3 -std=c++17 -pthread` into `bin/asm` (no prebuilt binary is shipped).
- `run.sh <manifest.tsv> <out.fa> <threads>`: runs `build.sh` if `bin/asm` is missing, then runs `bin/asm`.
- Read technologies: illumina (paired files are pooled as unpaired reads), ont and hifi (file lists are pooled).
  Only the illumina path has been tested on real data (the supplied dev set). The ont path was tested on
  simulated reads from the dev references (see Development checks).
- No GPU. Single binary, pthreads, no external libraries. Reads are decompressed with `pigz -dc` if present, else `gzip -dc`.

## Algorithm

1. **Load**: each FASTQ is decompressed through a pipe. Bases are stored one byte each (0..3 = ACGT, 4 = other), with per-read offsets.
2. **Index (two Bloom bit sets + exact table)**: canonical k-mers (k = 31, 2 bits per base, packed in a uint64) are hashed with a 64-bit mixer.
   - Pass 1 sets bit `b1` (seen at least once) and sets bit `b2` when `b1` was already set (seen at least twice).
   - Pass 2 counts exactly, in an atomic open-addressing hash table, only the k-mers whose `b2` bit is set. The table therefore holds exact counts for k-mers seen at least twice.
   - `b1` is kept afterwards as an approximate "seen at least once" set, used for singleton bridging.
   - Bloom size is about 4 bits per k-mer (capped at 2^36 bits). The table is sized from the estimated number of k-mers seen at least twice.
3. **Read correction (illumina only, one round)**: a k-mer is solid if its count is at least T = 2. For each window that is not solid, the code tries single-base substitutions inside it and accepts the first one after which every window covering that base is solid. This removes most sequencing errors and boosts the counts of true k-mers. The index is then rebuilt from the corrected reads.
4. **Graph**: nodes are solid k-mers (count at least 2). Unitigs are extended by unique successor and unique predecessor in the solid graph. Walks are done in both directions (left by walking the reverse complement) and each k-mer is used once.
5. **Gap bridging**: at a dead end with no solid successor, the walk may pass through singleton k-mers (seen once, per `b1`) along a unique path, for at most 300 k-mers (`NBB_BRIDGE`), and commits only if that path reaches a solid k-mer. This never runs when the walk has two or more solid options, so it does not resolve ambiguous repeats.
6. **Output**: unitigs of at least 500 bp, sorted by length, with the mean k-mer count in the header.

Conservative by design: the walk stops at every branch (repeats, strains, errors), so misassemblies are rare, at the cost of contiguity.

## Known limits (honest)

- At low per-genome coverage (dev set: median 3-7x) about 7-9% of genome k-mers are not covered by any read, so unitigs break there. Genome fraction on the dev set is low (about 0.25-0.27 by the k-mer proxy). This is a coverage limit, not a bug. The hidden set (2.7 Gbp) should be much deeper.
- No repeat resolution beyond stopping at branches. No bubble popping and no tip clipping (the graph is built only from solid k-mers, so error tips are absent by construction).
- Long reads: the same k-mer approach, without correction (correction is disabled when any dataset is not illumina), is applied to raw ONT reads. Accuracy is unverified on real ONT data. At the coverage I could simulate (about 3.7x average per genome) it produced only 195 contigs (116 kb), because raw ONT k-mers at 3-4% error are rarely seen twice. This is a weak result, and the ONT path is the least developed part of the tool. Read-level linking and consensus polishing are not implemented.
- Memory for the full 16 Gbp ONT set is not tested. The Bloom arrays are capped at 2^36 bits each (about 8 GB each). The table grows with k-mers seen at least twice, so peak memory could be large at full scale. The 103 Mbp ONT test peaked at 1.1 GB RSS.
- The benchmark limit is 4 h for ONT and 2 h for illumina. Measured speed on 0.2 Gbp illumina is about 12 s at 8 threads, so the illumina cap is far away. ONT speed was not measured at full scale.

## Development checks

- Dev data: `../dev/mini`, 1.32 M paired reads (200 Mbp), 8 reference genomes (31 Mbp).
- Self-score: `work/scratch/kscore.py` (k-mer proxy for MetaQUAST, dev only). It reports genome fraction (fraction of reference canonical 31-mers present in the contigs), duplication (contig k-mers that map to references, relative to unique covered reference k-mers), novel-k-mer mismatch rate, and a misassembly proxy (contigs whose k-mers hit more than one genome). It is a proxy only; the official scorer is run by the harness.
- Threshold sweep (before bridging and correction): T = 2 gave proxy asm 0.176; T = 3, 4, 6 were worse (0.164, 0.068, 0.006). Choosing the threshold from the histogram valley failed on this data (no genomic valley at this coverage), so T = 2 is fixed.
- Bridging: 0.183 proxy (vs 0.176 without). Correction + bridging: 0.196 proxy.
- ONT test: simulated long reads from the dev references (8 kb median, 1.5% substitution, 0.7% deletion, 0.7% insertion), 30x weighted by a lognormal abundance (about 100 Mbp total, average about 3.7x per genome). A 150x run was started but stopped for time (the Python simulator is slow). Its result is not reported.

## Commands run

```
cd work/assemble && ./build.sh
./run.sh ../../dev/mini/manifest.tsv out.fa 8              # with defaults (T=2, 1 correction round)
NBB_T=2 NBB_CORR=1 ./run.sh ../../dev/mini/manifest.tsv corr1.fa 8
NBB_CORR=0 NBB_MINLEN=1 ./run.sh ../../dev/mini/manifest.tsv all.fa 8     # diagnostics
python3 -I work/scratch/kscore.py corr1.fa ../../dev/mini/refs            # proxy score
python3 -I work/scratch/covdiag.py                                        # per-reference coverage (exact counts, dev only)
python3 -I work/scratch/simont.py work/scratch/ont/ont.fastq.gz 30        # simulated ONT reads from dev refs
```

## Research references

- Unitig and solid k-mer graph ideas follow the standard de Bruijn approach used by MEGAHIT and metaSPAdes (described in their papers). No code was copied from them, and none of the banned tools are called or linked.
- Two-Bloom-filter k-mer counting is a standard approach (Melsted and Pritchard 2011, BFCounter-style).
