# AlderTrace 0.1.0

## Algorithm

AlderTrace searches for both direct alignments and evidence through intermediate proteins. It estimates substitution statistics and position-specific residue preferences from the FASTAs during each invocation. There is no saved index or fitted substitution table.

### From residue groups to input-specific scores

A hand-designed initial score adds contributions for membership in overlapping groups such as aliphatic residues, aromatics, small residues and charged residues. Identities have separate scores. I exponentiate the scores and iteratively rescale the resulting symmetric odds so that their marginals agree with smoothed residue frequencies from the input. Unrecognized symbols have their own row and column.

I sample up to 96 evenly spaced query records and screen for strong nonidentical matches. A local forward and backward dynamic program sums paths with a match state and two gap states. At each cell, forward mass through that match times the remaining path mass divided by the partition sum gives its correspondence probability. I accumulate symmetric residue pair counts with less weight per pair for queries with many matches. Two rounds update the odds using these counts, a prior equivalent to 10,000 observations, and the same marginal normalization. Training for this step uses only the sequences in the current invocation. With no usable pairs the group-based prior determines the odds.

### Screening and refinement

For most databases I sort subjects by length, pack their scores into blocks, and scan all targets for their best ungapped segments. The shortlist size starts at 192 and increases with database size. Small databases go directly to the gapped screen. An alternative for very large inputs uses an inverted index on four positions of a five-residue window in a reduced alphabet, dropping very frequent words and extending promising diagonals until their score falls sufficiently. The next screen computes local alignments with a first gap cost of 11 and continuation cost of 1. The AVX2 code packs 32 independent subjects into signed byte lanes and fuses several query rows. Both screens saturate at 255. Length-adjusted scores select 16 candidates plus up to 24 additional strong hits.

I discount scrambled fragments by comparing multiset overlap of adjacent residue pairs with the number that can occur in the same order. When almost all adjacent pairs are shared but fewer than 68% of the shared pairs can be placed in order, I skip the alignment. If that removes every candidate, I retain a weak fallback. The test has length and length-ratio guards.

A second forward sum over candidate alignments allows gap runs with either a short or a long geometric length distribution. Terminal weights favor alignments reaching corresponding ends. The emission odds incorporate the input-specific substitution statistics and penalize matches expected from biased amino acid composition. For two cysteine-rich sequences I also compare the distances to the preceding and following cysteines. For longer proteins, sufficiently strong matches get a reverse pass to estimate the aligned intervals. A length and coverage adjustment reduces support for small isolated regions. On AVX2 machines the ordinary forward sum runs on antidiagonals across eight rows with periodic rescaling. There is a scalar implementation for other CPUs and for the spacing correction.

### Shared neighbors and residue profiles

Each query can nominate up to two additional database sequences for searches. I merge the resulting edges in both directions. Strong neighbors contribute soft residue counts from the correspondence probabilities described above. Profiles combine up to six such alignments with each sequence's own residues. The program transforms each column into expected odds against each amino acid and adds an identity component that grows with column depth. For intermediate-strength edges it combines the original score with a second alignment sum using these profiles. For two profiles it uses the average of the two directional column comparisons.

Two rounds of graph scoring combine multiple paths to a target. Edge weights grow exponentially in the score up to a cap. Each two-edge path contributes its weaker weight times a fixed discount. Paths through disjoint regions of the intermediate protein are excluded when both intervals are available. A log transform maps the sum back to score units, with a bonus for direct evidence. The strongest contributing path supplies the next round's coordinates. This allows recovery of candidates missed by the original query screen.

The approximate bit score is `B = 0.58 s + 4.4` for the final length-adjusted score `s`. I chose this scale using the development distribution of false positives. The E-value estimate is `N * 160^2 * 2^(-B)` for N database records, using a reference pair of length 160 because the alignment scores already include length corrections. This is a heuristic exponential-tail approximation. Underflow can give zero. Scores remain ordered by descending B then stable input index, including when E-values round to the same number.

## Workflow

Build and run offline in a writable copy of the tool directory.

```bash
./build.sh
./run.sh queries.faa db.faa out.tsv 8
```

- `tool.json` advertises the CPU protein profile. `build.sh` compiles `main.cpp` with C++17, OpenMP and native CPU instructions to `alder` in the copy. `run.sh` builds if needed and passes through both FASTA paths, output path and thread count.
- `main.cpp` reads the first whitespace-separated identifier token and encodes residues case-insensitively. A query with the same ID and sequence as a database record uses the same graph node. Other queries receive separate nodes. No truth information is read by the tool.
- `estimate.hpp` supplies the probability calculations for substitution estimates and profiles. `screen.hpp` builds the screening data and selects pairs. `words.hpp` contains the large-input word index. `refine.hpp` and `diagonal.hpp` compute the detailed alignment scores.
- `main.cpp` assembles the candidate graph. `profile.hpp` builds profiles and rescores edges. `link.hpp` checks residue order, combines paths and writes the ranked UTF-8 TSV. Each row contains the query ID, database ID, E-value and bit score, without a header.
- Searches use no randomness. Sample reductions, center selection, tie breaks and output have fixed order. OpenMP schedules independent work dynamically. The two profile edge directions are updated by a single worker per pair. Query blocks are written in input order.

## References

The implementation is original C++. I consulted bibliographic records for these related methods. I used no competing program, imported scoring matrix, pretrained model or external sequence data.

- Smith and Waterman, [Identification of common molecular subsequences](https://pubmed.ncbi.nlm.nih.gov/7265238/), for local alignment.
- Gotoh, [An improved algorithm for matching biological sequences](https://pubmed.ncbi.nlm.nih.gov/7166760/), for affine gap states.
- Do et al., [ProbCons](https://pubmed.ncbi.nlm.nih.gov/15687296/), for background on probabilistic consistency in protein alignment.
- [Detection of homologous proteins by an intermediate sequence search](https://pubmed.ncbi.nlm.nih.gov/14691221/), for background on searching through intermediate proteins.

## Development results

### Data and measurements

I used only `../dev/mini-v2` and subsets of those FASTAs. I read `../TASK.md` and used `../score.py` with the supplied development truth. Full mini-v2 contains 250 queries (38,485 residues) and 2,700 database sequences (410,792 residues). The scorer found 143 eligible family queries, 250 eligible homolog queries and a family ceiling of 1. The database contains 1,350 real records and 1,350 decoys. I used this set for tuning as well as measurement.

The machine reported AMD EPYC 7543. The prefix compiler was G++ 15.3.0. Unless noted the tests used eight threads. The elapsed times cover launching the entry point, FASTA reading, construction of all data structures, searching and closing the output. Build and scoring ran separately. RSS is the peak reported by GNU time in KiB. These are individual runs, rounded to the precision of the timer.

| Run | Rows | Family AUC1 | Homolog AUC1 | Wall s | RSS KiB |
|---|---:|---:|---:|---:|---:|
| First local alignment smoke test | 1,024 | 0.31250 | 0.41270 | 0.02 | 9,792 |
| First local alignment, full | 32,000 | 0.39154 | 0.30106 | 0.24 | 25,568 |
| First integrated neighbor search, full | 43,819 | 0.77367 | 0.65298 | 0.59 | 30,824 |
| Final smoke subset | 178 | 0.43750 | 0.51190 | 0.06 | 11,456 |
| Final full, tuned.tsv | 24,701 | 0.80843 | 0.70118 | 0.44 | 72,792 |
| Disjoint subset | 20,817 | 0.81755 | 0.69825 | 0.43 | 68,768 |
| Portable build, full | 24,719 | 0.80843 | 0.70118 | 6.25 | 70,192 |
| Forced word filter, full | 22,099 | 0.73819 | 0.65650 | 0.42 | 70,728 |
| Undefined behavior sanitizer, full | 24,698 | 0.80843 | 0.70118 | 3.85 | 70,332 |

The scorer accepted every result in the table. For the final native full run the superfamily and fold AUC1 were 0.39570 and 0.03906. Family AUC1 excluding decoys was 0.82904. The scorer's mean false positives per real query at E-value cutoffs 0.01, 0.1 and 1 were 0.004, 0.092 and 0.708. On the disjoint subset they were 0.152, 0.260 and 1.052. This variability is one reason to interpret the E-values cautiously. The disjoint subset kept all queries and 2,450 targets, with 137 eligible family queries. Its different denominator precludes a direct comparison with the full run.

### Commands for the final version

These commands start in `work/`. I used a 16 GiB virtual memory limit and ran one test at a time. The first eight queries and first 256 targets were the smoke subset.

```bash
set -eu
ulimit -v 16777216
D=../dev/mini-v2
mkdir -p small disjoint
awk '/^>/{n++}n<=8' "$D/queries.faa" > small/queries.faa
awk '/^>/{n++}n<=256' "$D/db.faa" > small/db.faa
cp "$D/queries.faa" disjoint/queries.faa
awk 'NR==FNR{if(/^>/)q[$1]=1;next} /^>/{skip=($1 in q)} !skip' "$D/queries.faa" "$D/db.faa" > disjoint/db.faa

measure_alder() {
  /usr/bin/time -f '%e wall %U user %S sys %M RSS' timeout 300 "$1/run.sh" "$2/queries.faa" "$2/db.faa" "$3.tsv" 8
  wc -l "$3.tsv"
  timeout 90 env PYTHONPATH=.. python3 -c 'import score,sys,pathlib;print(score.score_run(pathlib.Path(sys.argv[1]),pathlib.Path(sys.argv[2]),pathlib.Path("../dev/mini-v2"),None))' "$2" "$3.tsv"
}

cp -r search/. trial/
timeout 90 trial/build.sh
measure_alder trial small small
head -3 small.tsv
cp -r search/. trial/
timeout 90 trial/build.sh
measure_alder trial "$D" tuned
head -3 tuned.tsv
for threads in 8 8 8 1; do
  /usr/bin/time -f '%e wall %U user %S sys %M RSS' timeout 300 trial/run.sh "$D/queries.faa" "$D/db.faa" repeat.tsv "$threads"
  cmp tuned.tsv repeat.tsv
done
measure_alder trial disjoint split

cp -r search/. alt/
sed -i 's/-march=native/-march=x86-64/' alt/build.sh
timeout 90 alt/build.sh
measure_alder alt "$D" portable
cp -r search/. alt/
sed -i 's/sparse=residues>64000000/sparse=residues>0/' alt/main.cpp
timeout 90 alt/build.sh
measure_alder alt "$D" sparse
cp -r search/. alt/
sed -i 's/-O3/-O1 -g -fsanitize=undefined -fno-sanitize-recover=undefined/' alt/build.sh
timeout 90 alt/build.sh
measure_alder alt "$D" san
```

The three eight-thread repeats took 0.45 s each. The one-thread run took 2.96 s. All four outputs were byte-identical to tuned.tsv. The sanitizer emitted no diagnostics. The alternative builds were isolated checks. The portable and instrumented builds gave slightly different hit lists from the optimized native build.

I also checked automatic compilation from a fresh copy and exercised the small-database branch. The first run on the first eight queries and 96 targets returned 151 rows and passed the scorer (family AUC1 0.33333, homolog AUC1 0.71667). I did not time that run separately because it included the build. The full rerun took 0.44 s, used 69,648 KiB peak RSS, and matched tuned.tsv byte for byte. Separate row checks found all 250 query blocks with 20 to 256 unique nonself hits each.

```bash
checkdir=$(mktemp -d ./rebuild.XXXXXX)
cp -r search/. "$checkdir/"
mkdir -p tiny
awk '/^>/{n++}n<=8' "$D/queries.faa" > tiny/queries.faa
awk '/^>/{n++}n<=96' "$D/db.faa" > tiny/db.faa
timeout 90 "$checkdir/run.sh" tiny/queries.faa tiny/db.faa tiny.tsv 8
wc -l tiny.tsv
timeout 90 env PYTHONPATH=.. python3 -c 'import score,sys,pathlib;print(score.score_run(pathlib.Path(sys.argv[1]),pathlib.Path(sys.argv[2]),pathlib.Path("../dev/mini-v2"),None))' tiny tiny.tsv
/usr/bin/time -f '%e wall %U user %S sys %M RSS' timeout 300 "$checkdir/run.sh" "$D/queries.faa" "$D/db.faa" audit.tsv 8
cmp tuned.tsv audit.tsv
```

### Development decisions and failures

Earlier versions used the same input paths, CPU and limits. The initial baseline used the copy and measurement recipe above with tags `small` and `baseline`. I used separate experimental builds in `exp/` and `next/` for the following comparisons. Environment variables below were switches in those earlier revisions only. The final source has fixed settings. The commands refer to those experiments, whose helpers and artifacts are outside the submission.

```bash
timeout 90 exp/build.sh
measure_alder exp "$D" forward
# Separate exploratory version emitting the whole internal database graph
timeout 90 exp/build.sh
/usr/bin/time -f '%e wall %U user %S sys %M RSS' timeout 300 env ALL=1 ADAPT=2 SHIFT=.035 exp/run.sh "$D/queries.faa" "$D/db.faa" net.tsv 8

# Rebuilt after each code change in the experimental directory
timeout 90 next/build.sh
measure_alder next "$D" firstnet
ANC=1 measure_alder next "$D" sweep
ANC=4 measure_alder next "$D" sweep
timeout 90 next/build.sh
measure_alder next "$D" firstprof
PROFCUT=42 measure_alder next "$D" sweep
timeout 90 next/build.sh
measure_alder next "$D" wave
FAST=0 measure_alder next "$D" fullwave
g++ -march=native -O2 -fopenmp compare.cpp -o comp
timeout 20 ./comp
timeout 90 next/build.sh
measure_alder next "$D" fixwave
timeout 90 next/build.sh
measure_alder next "$D" pretest
MID=1 LIMIT=128 measure_alder next "$D" sweep
MID=1 LIMIT=192 measure_alder next "$D" mid
```

- Summing paths after a single matrix update gave 0.52757 family AUC1 in 0.84 s. The first E-value scale underestimated errors. I later used development false-positive score quantiles to choose the final approximate scale.
- One full database graph took 4.39 s. Attempting to score its intermediate edges failed with an unknown query because it included database-only nodes. The search now reports only input queries. The first integrated version used three additional search centers per query. One center gave 0.76919 in 0.39 s and four gave 0.78081 in 0.65 s. I chose two for the usual case.
- Building profiles from weak hits spread erroneous similarities. In the first profile version a threshold of 32 gave 0.74936 in 0.83 s. Raising it to 42 gave 0.77807 in 0.79 s. I also explored alignment and gap preferences, composition adjustment, cysteine spacing, interval overlap, path weights, screen size and graph width using the same full set.
- A first implementation of the vectorized forward sum gave 0.76142 in 0.45 s versus 0.79338 in 0.64 s with the scalar path. I fixed an off-by-one error in transferring state across row blocks. A local helper compared scalar and vector forward scores using the initial preferences on all 8 by 256 smoke pairs. After the fix there were zero differences above 0.001 score units. The corrected full run gave 0.79338 in 0.51 s.
- Before final cleanup the exhaustive affine screen gave 0.80843 in 0.57 s. Ungapped shortlisting to 128 or 192 targets gave the same family AUC1 in 0.48 or 0.49 s. I kept the wider shortlist for sensitivity. Forced word filtering was less sensitive, so I reserved it for much larger workloads.

## Limits

- CPU protein search only. Native builds should be made on the execution machine. The code uses AVX2 when available. Different instruction sets, compiler options or input orders can change results. The first occurrence of a FASTA ID is used. A database with no possible nonself pair cannot give a nonempty valid output.
- Screening, profile construction, the rearrangement filter and bounded graph expansion can lose true hits. Indirect support can propagate false positives, especially in repeats, low-complexity regions and multidomain proteins. Interval checks are approximate and are only attempted for longer pairs. Position-specific scores depend on the other sequences provided.
- The final list is capped at 4,000. To bound output and scoring work, weak tails beyond ranks 64 and 256 are pruned using score thresholds that increase with database size. The bit and E-value scales are empirical. No independent significance calibration was measured.
- The initial dense scan scales with the product of query and database residue counts. Above 64 million database residues or 50 trillion residue pairs the program switches to spaced words. Above 3 trillion residue pairs it allows one extra center per query. These thresholds are engineering choices. Only the forced word branch was tested on mini-v2. Actual large-input speed, memory use and sensitivity are unmeasured because no larger set was supplied. Very long or highly redundant proteins can still take substantial time.
- Posterior calculations for odds estimation and profile building skip very large pairs and very large partition sums. Profile comparisons are limited to 1.2 million cells per pair. A budget of 12 million sequence positions limits profile storage. Screening can saturate, and exceptionally strong alignments can lose weak contributions during floating-point rescaling.
- The supplied set was used for both tuning and evaluation. Hidden quality and runtime, other hardware, comparisons against external tools and performance on other collections are unmeasured. No hidden data or competing search programs were used. Build and scorer wall times were outside the requested inference timing and were not measured.
