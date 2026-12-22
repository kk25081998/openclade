# OpenClade validation

All tests use the 31 published morphological matrices distributed with the TreeSearch R package (`inst/datasets`; the benchmark set of Brazeau, Guillerme & Smith 2019), plus synthetic cases. Commands are in `package.json`. Figures are from version 0.3.0, run on 21 and 22 December 2026, except the comparison with TreeSearch and the tests marked *0.2.0*, which were run on 14 November 2026. Those concern the JavaScript engine's scoring, which has not changed since.

Version 0.3.0 searches with a new WebAssembly kernel. The JavaScript engine (`src/engine.js`) is kept as the reference: it is the one checked against TreeSearch and against independent scoring code, and the kernel is checked against it.

## Correctness of scoring

| Test | Method | Result |
|---|---|---|
| Inapplicable algorithm | 41 hand-worked single-character cases with expected lengths from the MorphyLib test suite, on two rootings | 41/41 |
| Root invariance | 41 cases × 12 rootings | 41/41 |
| Fitch scoring | Engine vs an independent Sankoff dynamic-programming implementation, 930 random trees, all 31 matrices, random rootings | 930/930 identical |
| Ordered characters, weights, exclusions, implied weights | 372 random trees on all 31 matrices with 761 characters ordered at random, random weights (including 0.5) and random exclusions. Steps per character, weighted length and implied-weights fit vs an independent Sankoff scorer with \|i−j\| costs; minimum steps per character vs a brute-force search over sets of states (`test/char_model.js`) | 1,519/1,519 |
| **Search kernel vs the JavaScript engine** | Random trees on all 31 matrices: equal and implied weights, random ordered, weighted and excluded characters, three gap treatments, constraints (`test/kernel.js`). Every score; the score at the end of every stage of a search; whole TBR neighbourhoods of equally short trees; the two builds of the kernel (with and without SIMD) against each other | 6,696 scores, 2,232 search stages, 180 neighbourhoods, 18 build comparisons: 0 differences |
| Fast rescoring during search (JavaScript engine, *0.2.0*) | Each candidate's shortcut score (indirect Fitch calculation + incremental inapplicable passes) vs full rescoring; unit and random character weights; three gap treatments; 7 matrices | 2,028,648/2,028,648 identical |
| The same, with the character settings of 0.2.0 (*0.2.0*) | 5 matrices with random ordered characters, weights and exclusions, three gap treatments, equal weights and implied weights (k = 3, 12), both ways of counting regions; SPR, TBR, ratchet weights and drifting | about 4.8 million candidates, all identical |
| Lower bound used to skip rearrangements | For every inapplicable-type column, Fitch length with gaps read as missing vs the length from the inapplicable algorithm: 217,272 column–tree pairs on all 31 matrices (`test/screen_bound.js`), and every candidate in the two rows above | bound never exceeded the exact length |
| Returned trees | Every tree returned by every benchmark run re-scored independently | all equal to the reported score |
| Changes on branches | 400 random trees × 6 characters, unordered and ordered, with polymorphic and missing cells. Every assignment of states to internal nodes is enumerated, giving all most parsimonious reconstructions (MPRs). Unambiguous changes = changes in every MPR; ACCTRAN and DELTRAN are MPRs with changes nearest the root / the tips; a collapsed branch = one with a zero-change MPR for every character (`test/reconstructions.js`) | 14,800/14,800 |
| **Agreement with TreeSearch** | OpenClade's best tree plus 25 random trees for each of the 31 matrices, scored independently with `TreeSearch::TreeLength()`, by `validation/treesearch/check.R` | see below |

### Agreement with TreeSearch

| Analysis | Result |
|---|---|
| Equal weights, inapplicable algorithm | 806/806 identical |
| Implied weights, k = 10 (fit to 6 decimals) | 806/806 identical |
| Ordered characters (odd-numbered multistate characters not scored with the inapplicable algorithm; `TreeTools::Decompose()`) | 806/806 identical |
| Ordered characters including those scored with the inapplicable algorithm, in OpenClade's TreeSearch-compatible mode | 806/806 identical |

The first row has run in GitHub Actions against TreeSearch 1.7.0 from CRAN since v0.1.1 (`crosscheck.log`). All four rows were run locally for this version against a source build of TreeSearch (development version 1.8.0.9001; see `validation/treesearch/local_crosscheck.log` for how it was built). The GitHub Actions run repeats all four against the CRAN release when these files reach `main`, and overwrites `crosscheck.log` and `openclade_vs_treesearch.csv`.

**Where OpenClade deliberately differs from TreeSearch.** For an ordered character scored with the inapplicable algorithm, TreeSearch analyses the binary characters produced by `Decompose()`, each of which keeps the gaps, so an extra applicable region costs one step *per binary character*. The cost of a region then depends on how many states the character has and on how they are numbered: states 1, 2, 3 give one more binary character than states 0, 1, 2. OpenClade's default counts an extra region once per character. The engine option `orderedRegions: 'decompose'` reproduces TreeSearch exactly (fourth row above); it is not offered in the app. The same applies under implied weights, where OpenClade (like TNT) weights an ordered character as one character and TreeSearch weights each binary character separately. The R script exported by the app states these differences when they apply.

Cells coded as "a state or a gap", such as `{0-}`, are read as unknown (`?`) unless gaps are an extra state. TreeSearch keeps the gap as one of the possibilities, which gave different lengths on 1,314 characters with such cells in 60 random matrices; neither program scores these cells exactly (OpenClade's reading equalled the exact minimum over both readings in 94% of those characters, TreeSearch's in 94% as well, and TreeSearch's was never below it). None of the 31 benchmark matrices has such cells. The page warns when a file has them.

**Exports run in the programs they are for.** The R script exported for the Vinther et al. (2008) example was run in R (50/50 trees agree with TreeSearch), as was one with three ordered characters and a constraint (18/18). The exported MrBayes files (plain, and with ordered characters and a constraint) were run in MrBayes 3.2 to the end of a short analysis; MrBayes reported the ordered characters and the constraint as set. The TNT script has not been run in TNT.

### Hierarchical characters (0.4.0)

The score of Hopkins & St John (2021) for a structure and the characters that depend on it is a minimum over all ways of saying where on the tree the structure is present. OpenClade computes that minimum exactly.

| Test | Method | Result |
|---|---|---|
| Scoring (`test/hierarchy.js`) | 6,000 random small trees with random groups of characters, nested groups, missing cells and polymorphisms: the score against every assignment of the structure to the ancestors. Also: the same score from every root; α = 0 equals ordinary parsimony on the controlling characters alone; and the two trees of Hopkins & St John's Figure 1, which score 6 + α and 3 + 2α | 19,504/19,504 |
| Search kernel vs the JavaScript engine (`test/hierarchy_kernel.js`) | All 31 matrices, α = 1 and 0.5, groups worked out from the gaps: random trees, the score at the end of every search stage, the screening bound, and which branches are collapsed | 3,339/3,339 |
| The app's search vs all possible trees (`test/search_exact.js`) | 8-taxon subsets of all 31 matrices with hierarchical characters added to the analyses below: every shortest tree found, none extra; no Bremer value below the true one | @@SE@@ |
| Against TreeSearch's code (`validation/hierarchical/run.sh`) | 367 groups of characters from the 31 matrices, 20 random trees each, α = 1 and 0.5, scored by `score_hierarchy_block()` of TreeSearch's development version (commit eda7a36, 4 August 2026) | 14,061 of 14,680 scores identical; OpenClade lower in the other 619, by 0.52 on average and at most 2.0; never higher |

**Why the two differ.** TreeSearch's code first gives every ancestor a state for each dependent character by ordinary parsimony, over the whole tree, and then finds the best assignment of the structure's presence given those states. OpenClade chooses both together, so it can only be equal or lower. In the first row its score equals the true minimum on every tree.

The smallest case we found has six taxa and one dependent character, and can be checked by hand. The tree is `(A,(B,(C,(D,(E,F)))))`. The structure is present in A, B, C and F and absent in D and E; the dependent character is 0 in A and C and 1 in B and F. In the best assignment the structure is lost once, in the common ancestor of D, E and F, and gained again in F: 2 steps. The dependent character then changes once among A, B and C, and F has nothing to be compared with. The total is 3 with α = 1. TreeSearch's code gives 4 with the taxa in this order, because it lets F influence the states given to the ancestors of A, B and C, although the structure in F is a separate origin. Its score also depends on the order of the taxa in the matrix, which decides ties: 3 in 480 of the 720 orders and 4 in the other 240. `test/hierarchy.js` includes this case.

## Correctness of search

| Test | Method | Result |
|---|---|---|
| **The app's search vs all possible trees** | 8-taxon subsets of all 31 matrices, all 10,395 trees enumerated, run through the kernel, driver and worker the app uses (`test/search_exact.js`): equal and implied weights, ordered and weighted characters, three gap treatments, groups that must or must not be a clade, collapsing on and off. Best score; every shortest tree, none extra; Bremer support of every clade of the strict consensus | 1,789/1,789. Of 549 Bremer values, none is below the true value and 1 is above it (they are upper bounds) |
| TBR move generator | Neighbourhood visited by the engine vs brute-force TBR (bisect every edge, reconnect every edge pair), 42 random trees of 5–12 taxa | 42/42 identical |
| Exhaustive optimum (JavaScript engine, *0.2.0*) | 9-taxon subsets (2 per matrix) under inapplicable and missing treatments; all 135,135 trees enumerated and scored | optimum found 124/124; every MPT recovered 124/124 |
| Constraints, Bremer support, implied-weights search (JavaScript engine) | 8-taxon subsets of 10 matrices, equal and implied weights; all 10,395 trees enumerated. Best tree with a clade, best tree without it, all such trees found, and the Bremer support of every clade of the strict consensus (76 values) vs the exhaustive answer (`test/constraints.js`) | 257/257 |
| Sectorial search (off by default) | 4 matrices × 2 gap treatments × equal and implied weights, in verify mode: the returned tree re-scores to the reported score and is never worse than the starting tree; where all characters are standard and weights equal, the change of length inside the sector equals the change of length of the whole tree (`test/sectorial.js`) | 16/16 |
| Fixes from the independent review | One check for each defect the review found, each against a hand-worked answer or all trees enumerated: "state or gap" cells, MATCHCHAR, lower-case MISSING/GAP symbols, TNT `piwe` before the matrix, ordered distance with unused states, gap changes as synapomorphies, implied-weights ties, NEXUS TRANSLATE with quoted names, Bremer values and bootstrap replicates under a "must not" constraint (7 taxa, all 945 trees), searches cut by the time limit, support values after re-rooting (`test/review_fixes.js`) | 25/25 |
| Published result | Vinther et al. (2008) machaeridian matrix | length 79 (52 MPTs), matching the TreeSearch documentation |
| Same result on any number of workers | Six analyses (equal weights; implied weights; a constraint with ordered characters; collapsing; a matrix whose best length is found by few replicates; a search that reaches the limit on trees) on 1, 2 and 3 real worker threads: best score, replicates and mixing rounds used, tree set and its order, and for four of them bootstrap frequencies and Bremer values. Every tree re-scored by the JavaScript engine (`test/determinism.js`) | 143/143 |
| Shortcut used when collecting equally short trees | A rearrangement is skipped when its screening score is more than 4 average steps above the current tree's. The equally short neighbours of 663 shortest trees of all 31 matrices were collected with and without the shortcut (`test/collect_slack.js`) | none of 9,771 missed; largest difference seen 3 steps with equal weights, 0.11 with implied weights |
| Parallel pipeline | Real worker threads: result, tree count, merged bootstrap, stopping by hand, the time limit, the limit on trees, the rule that ends the search | 17/17 |
| Tree files, outgroups, collapsing, coding check | Newick, NEXUS (with TRANSLATE) and TNT tree files; re-rooting on several outgroup taxa; ordered characters with gaps by hand; collapsing on real trees; the coding check on a matrix with planted errors (`test/features.js`) | 34/34 |
| Web page | End-to-end tests of the built page in jsdom: the original 68 checks (load, run, map, consensus, exports, re-score exported tree, error handling, stop, gap comparison) and 78 for the newer features, including a taxon or matrix name with a line break (the R script must stay free of code from the file), malformed analysis files, re-scoring exported trees under implied weights and constraints, the PDF's cross-reference table, and opening a saved analysis and reproducing it on a different number of cores | 68/68; 78/78 |
| Real browser (by hand, not part of the automated tests) | The built page driven in headless Chrome: the example; Wills2012 (18,008 shortest trees); an 88-taxon matrix with Bremer support that reaches the limit of 25,000 trees; a search ended by the time limit and one stopped by hand; WebAssembly switched off | no console errors. Longest time the page did not respond: 1.3 s with 18,008 trees, 4.8 s with 25,000 trees and Bremer support |
| User guide | Every link from the app into the guide, and within it, reaches a section that exists; every image was built; the worked gap example's printed lengths (3/4, 3/3, 4/5) match the engine | 16/16 |

### Comparison with TNT

Run on 21 and 22 December 2026 with TNT 1.6 (64-bit Linux), on all 31 matrices with gaps read as missing data, equal weights and every character unordered (TNT's default reading, so a tree has the same length in both programs). Method and scripts: `validation/tnt/README.md`; results: `validation/tnt/openclade_vs_tnt.csv`.

- **TNT:** for each matrix, 1000 random addition sequences with TBR, and separately TNT's driven search (sectorial search, ratchet, drifting and fusing until the best length is hit 10 times), each followed by TBR on all trees held to collect the equally short ones. The trees of both runs are pooled.
- **OpenClade:** the app's Standard search, one seed, on 2 cores.

| Result | 0.2.0, 300 s | 0.2.1, 900 s | 0.3.0 |
|---|---|---|---|
| Same best length as TNT | 31 of 31 | 31 of 31 | **31 of 31** |
| Strict consensus identical to TNT's, clade for clade | 24 of 31 | 25 of 31 | **31 of 31** |
| Every one of TNT's trees found | not compared | not compared | **28 of 31** |
| OpenClade search time, median and longest | – | 43 s and 530 s (one core) | 4 s and 58 s (two cores) |

On the other three matrices each program found some trees the other did not, without effect on the strict consensus:

| Matrix | TNT | OpenClade | Found by both |
|---|---|---|---|
| Aguado2009 | 10,054 | 9,844 | 9,764 |
| Dikow2009 | 302 | 342 | 296 |
| Eklund2004 | 3,060 | 3,015 | 2,970 |

The JavaScript engine gives every one of OpenClade's trees on these three matrices the best length, so the ones TNT did not return are real.

TNT's runs took up to 38 s (1000 random additions) and up to 52 s (driven search) per matrix, on one core. The searches do different amounts of work, so this is not a race. It does show that on matrices of this size the two are now of the same order. TNT is built for much larger data sets, and nothing here tests those.

**What was wrong before 0.3.0.** On 6 of the 31 matrices version 0.2.1 found only some of the equally short trees, so its strict consensus had up to 15 clades too many. Equally short trees often lie in separate islands, and some islands are reached by very few replicates; the search stopped once the best length had been found 10 times, whether or not new trees were still turning up. See "Finding every island" below.

TNT was made available with the sponsorship of the Willi Hennig Society. Goloboff, P. A. & Morales, M. E. (2023). TNT version 1.6, with a graphical interface for MacOS and Linux, including new routines in parallel. *Cladistics*. https://doi.org/10.1111/cla.12524

## Full-size benchmark

Each matrix was analysed twice (seeds 1 and 2) with the app's **Standard** effort under the inapplicable treatment, with one tree kept per collapsed tree, on 2 cores (`npm run benchmark`; full output in `test/convergence_v0.3.jsonl`).

| Summary | v0.2.0 | v0.3.0 |
|---|---|---|
| Matrices where both seeds agree on the best length | 31/31 (one of them wrong, see below) | 31/31 |
| Matrices where both seeds agree on the strict consensus | not measured | 31/31 |
| Matrices finished within 30 s (slower seed) | 21 (one core) | 25 (two cores) |
| Longest search | 600 s, the limit | 126 s |

Implied weights (k = 12) were run on 10 of the harder matrices only (Wortley2006, Sun2018, Capa2011, Conrad2008, Aguado2009, Geisler2001, Dikow2009, Zhu2013, Giles2015, Zanol2014): both seeds agree on the best fit and on the strict consensus of all 10. These searches are slower, up to 428 s on 2 cores.

Standard effort did much less in 0.2.0: 10 to 50 replicates of 10 rounds, against 100 or more of 20 rounds, plus the mixing, in 0.3.0.

| Matrix | Taxa | Best length | Replicates of 100 that found it (seed 1 / 2) | Shortest trees (1 / 2) | Clades in strict consensus (1 / 2) | Seconds (1 / 2) |
|---|---|---|---|---|---|---|
| Agnarsson2004 | 62 | 778 | 100 / 100 | 4 / 4 | 56 / 56 | 10 / 10 |
| Aguado2009 | 76 | 578 | 13 / 23 | 4,511 / 4,447 | 25 / 25 | 126 / 26 |
| Aria2015 | 35 | 143 | 88 / 84 | 711 / 720 | 12 / 12 | 2 / 3 |
| Asher2005 | 23 | 345 | 100 / 100 | 25 / 25 | 11 / 11 | 1 / 1 |
| Capa2011 | 67 | 385 | 100 / 100 | 192 / 192 | 42 / 42 | 12 / 12 |
| Conrad2008 | 64 | 1761 | 53 / 62 | 885 / 867 | 28 / 28 | 21 / 19 |
| DeAssis2011 | 33 | 64 | 100 / 100 | 12 / 12 | 24 / 24 | 1 / 1 |
| Dikow2009 | 88 | 1611 | 39 / 44 | 198 / 194 | 64 / 64 | 40 / 29 |
| Eklund2004 | 54 | 440 | 79 / 80 | 765 / 795 | 24 / 24 | 4 / 4 |
| Geisler2001 | 68 | 1295 | 30 / 41 | 128 / 128 | 53 / 53 | 10 / 10 |
| Giles2015 | 78 | 710 | 97 / 99 | 4,560 / 4,704 | 41 / 41 | 65 / 72 |
| Griswold1999 | 43 | 407 | 84 / 83 | 10 / 10 | 30 / 30 | 6 / 6 |
| Liljeblad2008 | 68 | 2868 | 34 / 32 | 4 / 4 | 38 / 38 | 22 / 22 |
| Loconte1991 | 56 | 539 | 100 / 100 | 6 / 6 | 50 / 50 | 5 / 4 |
| Longrich2010 | 20 | 131 | 100 / 100 | 6 / 6 | 11 / 11 | 0 / 0 |
| OLeary1999 | 40 | 508 | 100 / 100 | 30 / 30 | 21 / 21 | 2 / 2 |
| OMeara2014 | 63 | 1215 | 99 / 98 | 30 / 30 | 52 / 52 | 12 / 12 |
| Rougier2012 | 58 | 1149 | 99 / 95 | 90 / 90 | 47 / 47 | 7 / 7 |
| Rousset2004 | 34 | 259 | 92 / 95 | 38 / 38 | 17 / 17 | 3 / 2 |
| Sano2011 | 36 | 223 | 53 / 57 | 12 / 12 | 26 / 26 | 4 / 4 |
| Sansom2010 | 23 | 189 | 100 / 100 | 46 / 46 | 8 / 8 | 1 / 1 |
| Schulze2007 | 52 | 164 | 93 / 97 | 8,397 / 8,412 | 13 / 13 | 40 / 37 |
| Shultz2007 | 59 | 434 | 100 / 100 | 48 / 48 | 39 / 39 | 7 / 7 |
| Sun2018 | 54 | 628 | 50 / 46 | 16 / 16 | 43 / 43 | 16 / 17 |
| Vinther2008 | 23 | 79 | 100 / 100 | 5 / 5 | 14 / 14 | 1 / 1 |
| Wetterer2000 | 63 | 559 | 60 / 67 | 123 / 123 | 47 / 47 | 10 / 10 |
| Wills2012 | 55 | 273 | 85 / 94 | 18,008 / 18,616 | 17 / 17 | 22 / 25 |
| Wilson2003 | 61 | 879 | 99 / 99 | 66 / 84 | 42 / 42 | 14 / 13 |
| Wortley2006 | 37 | 482 | 10 / 12 | 6 / 6 | 17 / 17 | 4 / 4 |
| Zanol2014 | 74 | 1311 | 15 / 19 | 220 / 203 | 28 / 28 | 76 / 74 |
| Zhu2013 | 75 | 638 | 40 / 49 | 8,328 / 8,498 | 26 / 26 | 56 / 111 |

On 11 matrices the two seeds found slightly different numbers of shortest trees, so at least one set is incomplete; the strict consensus was the same all the same. Two seeds that agree are good evidence, not proof.

### Aguado2009: two seeds that agreed on a wrong length

Version 0.2.0 reported 579 steps for Aguado2009 from both seeds, and this report called it converged. Version 0.3.0 finds a tree of **578**. Two other implementations of the algorithm confirm that length: the JavaScript engine, and the original MorphyLib C code (which also gives the published 79 for Vinther2008).

The old rule asked for 5 replicates with the best length, out of at least 10. On this matrix most replicates end at 579 or 580, and only about one in six of today's longer replicates reaches 578. Both seeds had stopped after 12 replicates, 5 of them at 579. So agreement between two seeds shows only that both searches stopped in the same place; it is worth what the searches are worth. The best lengths of the other 30 matrices are unchanged.

### Finding every island

With the first version of the new stopping rule (stop when the latest 10 hits bring no new tree), both seeds reached the same length on Zanol2014, and both searches reported that they had settled. One strict consensus had 41 clades and the other 29. The shortest trees of this matrix lie in at least 12 islands; of 48 replicates that reached the best length, 45 landed in four of them, and three islands were hit once each.

Three remedies were tried, starting from the search that gave 41 clades:

| Remedy | Result |
|---|---|
| More independent replicates | 7 islands and still 41 clades after 328 replicates (4 minutes on one core) |
| For each clade of the consensus, search for an equally short tree without it (converse constraint) | 41 to 34 clades in 56 s; 6 of the 13 clades that should go were missed |
| **Mixing rounds**: fuse trees of random replicates, near misses included, then search briefly | 41 to 29 clades in 7 s; 28 with more rounds |

The mixing works because most replicates on this matrix (120 of 145) miss the best length, usually by 1 to 3 steps, and those near misses hold parts that the rare islands are made of. The search now ends with mixing rounds, until at least 300 of them (Standard), and at least half of all, have brought no new tree. Both seeds give the same 28 clades on Zanol2014.

## Speed work

Profiling of v0.1.1 showed 97–98% of search time was spent rescoring characters handled by the inapplicable algorithm, almost all of it on rearrangements that were then rejected.

| Change | Outcome |
|---|---|
| **Lower-bound screening** (kept). The Fitch length of a column with gaps read as missing never exceeds its length under the inapplicable algorithm (tested above), and it can be computed for a rearrangement by the same indirect calculation as for ordinary characters. A rearrangement whose bound is already too long is dropped without running the inapplicable algorithm. | Starting tree, then SPR and TBR to a local optimum, same seed, same final length, v0.1.1 engine vs this one: Conrad2008 8.1 s → 1.1 s; Zhu2013 21.3 s → 1.5 s; Dikow2009 6.9 s → 0.65 s. On matrices where most characters have gaps (Zanol2014) the bound rules out fewer rearrangements and the gain is smaller. |
| The same shortcut in random addition sequences (kept) | Starting trees for 60–90 taxa in tens of milliseconds instead of seconds. |
| Tree drifting alternating with the ratchet (kept) | Similar or slightly better hit rate than the ratchet alone at the same cost. |
| Continuing a sweep after an improvement instead of restarting; climbing back with SPR before TBR (rejected) | 15–30% slower per replicate with the same hit rate (Dikow2009, Conrad2008; 12 replicates each). |
| Random sectorial search (implemented, exact, off by default) | Improved SPR-optimal trees in 9 of 16 trials, but did not raise the share of replicates reaching the best length on Dikow2009 or Conrad2008, and cost about 15% more time. May pay off above 100 taxa; `sectors` option of `replicate()`. |
| WebAssembly kernel (measured for 0.2.0, not shipped then) | A C version of the full inapplicable pass was 2.5× faster than the same pass in JavaScript, but slower than the incremental JavaScript scorer (106 vs 72 µs per tree on Zanol2014). See `experiments/wasm-kernel`. |
| **Bit-parallel, incremental kernel (0.3.0)** | One bit per character, with one row of bits per state, so one instruction handles 128 characters, for Fitch and for all four passes of the inapplicable algorithm; and only the nodes a rearrangement touches are recomputed. One replicate with the settings of 0.2, early version of the kernel vs 0.2.1 on the same machine: Dikow2009 5.6 s → 0.23 s; Geisler2001 2.6 s → 0.09 s; Giles2015 46 s → 3.8 s; Zanol2014 104 s → 7.5 s. |
| **Skipping unlikely rearrangements (0.3.0)** | Inside a replicate, a rearrangement whose lower bound is more than 2 average steps above the current length is not scored. The last climb of every replicate skips nothing, so each result is a true TBR optimum. A full replicate on Zanol2014, with 20 ratchet and drift rounds, takes about 0.7 s on one core. |

Earlier: incremental re-evaluation (only cells whose inputs changed, journalled and rolled back) cut a hill-climb roughly in half in v0.1.0. A different screening bound, NA(tree) ≥ NA(part A) + NA(part B), was evaluated then and rejected: it fails in 2.8% of cases.

## Bugs found and fixed by these tests

1. After trying TBR reconnections, the pruned subtree was restored through a different branch, silently changing the tree (found by re-scoring returned trees).
2. Moves of the outgroup taxon itself were never tried, making part of the tree space unreachable (found by exhaustive enumeration).
3. Re-rooting candidates were identified by the current rather than the original rooting, skipping one valid move and repeating another (found by the brute-force TBR comparison).
4. Early stop could return no trees on large matrices (found by the parallel test).
5. With gaps treated as missing data, state 0 was left out of the minimum and maximum steps of each character, so CI and RI were wrong in that treatment in v0.1.x (found by the independent minimum-steps check).
6. The MrBayes export put a non-ASCII character in a comment, which stops MrBayes (found by running the export in MrBayes).
7. The first convergence rule could stop after a few replicates that had all found the same local optimum (found by the two-seed benchmark; see above).
8. An independent review of this version, by a reviewer that had not seen the work, found the defects listed under "Found by an independent review" in `CHANGELOG.md`: among them, Bremer support and bootstrap ignored "must not" constraints, an exported R script could run text from a hostile file, and searches cut by the time limit were counted as complete. Writing the regression test for the first of these found one more: with two or more "must not" constraints, a starting tree could keep a forbidden clade, because breaking one clade could re-create another; the search could then report a tree that broke the constraint.
9. Version 0.2.1 kept one resolved tree per collapsed tree, but made the exported consensus trees, the robustness comparison and the list of clades given Bremer values from the resolved trees, so they could show clades with no support (found while connecting the new kernel to the page; fixed in 0.3.0).
10. The stopping rule of 0.2 could stop at a length one step too long with two different seeds (Aguado2009; found by the new search, see above).
11. The first stopping rule written for 0.3.0 could report a settled search while missing islands of equally short trees (Zanol2014; found by comparing the strict consensus of two seeds, which the earlier benchmark did not do).
