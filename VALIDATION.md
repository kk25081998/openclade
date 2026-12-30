# OpenClade validation

All tests use the 31 published morphological matrices distributed with the TreeSearch R package (`inst/datasets`; the benchmark set of Brazeau, Guillerme & Smith 2019), plus synthetic cases. Commands are in `package.json`. Figures are from version 0.3.0, run on 21 and 22 December 2026, except the comparison with TreeSearch and the tests marked *0.2.0*, which were run on 14 November 2026. Those concern the JavaScript engine's scoring, which has not changed since.

**Version 1.0.0:** every automatic test below, the slow ones included, was run again on 30 December 2026, and all passed. The full-size benchmark was repeated for one seed: on all 31 matrices the best length, the number of trees, the replicates used and the strict consensus were exactly those of 22 December. The searches have not changed since 0.4.0. The comparison with TreeSearch's own scores was not repeated, because the scoring code is the same.

Version 0.3.0 searches with a new WebAssembly kernel. The JavaScript engine (`src/engine.js`) is kept as the reference: it is the one checked against TreeSearch and against independent scoring code, and the kernel is checked against it.

## Correctness of scoring

| Test | Method | Result |
|---|---|---|
| Inapplicable algorithm | 41 hand-worked single-character cases with expected lengths from the MorphyLib test suite, on two rootings | 41/41 |
| Root invariance | 41 cases × 12 rootings | 41/41 |
| Fitch scoring | Engine vs an independent Sankoff dynamic-programming implementation, 930 random trees, all 31 matrices, random rootings | 930/930 identical |
| Ordered characters, weights, exclusions, implied weights | 372 random trees on all 31 matrices with 761 characters ordered at random, random weights (including 0.5) and random exclusions. Steps per character, weighted length and implied-weights fit vs an independent Sankoff scorer with \|i−j\| costs; minimum steps per character vs a brute-force search over sets of states (`test/char_model.js`) | 1,519/1,519 |
| **Search kernel vs the JavaScript engine** | Random trees on all 31 matrices: equal and implied weights, random ordered, weighted and excluded characters, three gap treatments, constraints (`test/kernel.js`). Every score; the score at the end of every stage of a search; whole TBR neighbourhoods of equally short trees; the two builds of the kernel (with and without SIMD) against each other | 7,254 scores, 2,697 search stages, 180 neighbourhoods, 18 build comparisons: 0 differences |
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

**Exports run in the programs they are for.** The R script exported for the Vinther et al. (2008) example was run in R (50/50 trees agree with TreeSearch), as was one with three ordered characters and a constraint (18/18). The exported MrBayes files (plain, and with ordered characters and a constraint) were run in MrBayes 3.2 to the end of a short analysis; MrBayes reported the ordered characters and the constraint as set. The exported TNT scripts were run in TNT 1.6 for version 1.0.0, with gaps as missing data: Vinther2008 and Longrich2010 with equal and with implied weights (k = 12), and Wills2012 with implied weights (600 replicates in place of 5,000). TNT found the same best score and the same number of trees as OpenClade in all five: 78 steps and 36 trees, 1.25495 and 18, 131 and 6, 2.36374 and 1, 8.60205 and 12.

### Hierarchical characters (0.4.0)

The score of Hopkins & St John (2021) for a structure and the characters that depend on it is a minimum over all ways of saying where on the tree the structure is present. OpenClade computes that minimum exactly.

| Test | Method | Result |
|---|---|---|
| Scoring (`test/hierarchy.js`) | 6,000 random small trees with random groups of characters, nested groups, missing cells and polymorphisms: the score against every assignment of the structure to the ancestors. Also: the same score from every root; α = 0 equals ordinary parsimony on the controlling characters alone; and the two trees of Hopkins & St John's Figure 1, which score 6 + α and 3 + 2α | 19,504/19,504 |
| Search kernel vs the JavaScript engine (`test/hierarchy_kernel.js`) | All 31 matrices, α = 1 and 0.5, groups worked out from the gaps: random trees, the score at the end of every search stage, the screening bound, and which branches are collapsed | 3,339/3,339 |
| The app's search vs all possible trees (`test/search_exact.js`) | 8-taxon subsets of all 31 matrices with hierarchical characters added to the analyses below: every shortest tree found, none extra; no Bremer value below the true one | 2,692/2,692 in all (186 analyses; 835 Bremer values, 5 above the true one) |
| Against TreeSearch's code (`validation/hierarchical/run.sh`) | 367 groups of characters from the 31 matrices, 20 random trees each, α = 1 and 0.5, scored by `score_hierarchy_block()` of TreeSearch's development version (commit eda7a36, 4 August 2026; the same counts with commit 4a7c7d2, 23 November 2026) | 14,061 of 14,680 scores identical; OpenClade lower in the other 619, by 0.52 on average and at most 2.0; never higher |
| Against the published algorithm (`validation/hierarchical/algorithm1`) | The same groups and trees, scored by Algorithm 1 of Hopkins & St John (2021), with ties for the best labelling handled in four ways | Too high on 5 of 14,680 scores if every tie is followed, on 261 with ties decided as in the authors' R code. With tied labels merged into one, too high on 5 and too low on 2 |

**Why the two differ.** TreeSearch's code first gives every ancestor a state for each dependent character by ordinary parsimony, over the whole tree, and then finds the best assignment of the structure's presence given those states. OpenClade chooses both together, so it can only be equal or lower. In the first row its score equals the true minimum on every tree.

The smallest case we found has six taxa and one dependent character, and can be checked by hand. The tree is `(A,(B,(C,(D,(E,F)))))`. The structure is present in A, B, C and F and absent in D and E; the dependent character is 0 in A and C and 1 in B and F. In the best assignment the structure is lost once, in the common ancestor of D, E and F, and gained again in F: 2 steps. The dependent character then changes once among A, B and C, and F has nothing to be compared with. The total is 3 with α = 1. TreeSearch's code gives 4 with the taxa in this order, because it lets F influence the states given to the ancestors of A, B and C, although the structure in F is a separate origin. Its score also depends on the order of the taxa in the matrix, which decides ties: 3 in 480 of the 720 orders and 4 in the other 240. `test/hierarchy.js` includes this case.

**The published algorithm.** Algorithm 1 of Hopkins & St John (2021) keeps one labelling of the dependent characters for each ancestor: the cheapest up to that point. On rare trees a labelling that costs a little more there is the better one nearer the root. The smallest case has eight taxa and two dependent characters: `(A,(B,(C,(D,(E,(F,(G,H)))))))` with α = 1, the structure absent in C, E and G, and the dependent characters 00 in A, D and F, 11 in B and 10 in H. The least cost is 4.5, with 00 in every ancestor, and the algorithm gives 5. At the common ancestor of B to H it keeps 11, at a cost of 4, and drops 00, at 4.5. That is not a tie, so no rule for ties repairs it. OpenClade drops a labelling only if another is at least as good whatever the ancestor above it has. `eight_taxon_example.R` prints every step in the authors' own R functions, and `tie_rule_checks.py` tests all small trees.

## Correctness of search

| Test | Method | Result |
|---|---|---|
| **The app's search vs all possible trees** | 8-taxon subsets of all 31 matrices, all 10,395 trees enumerated, run through the kernel, driver and worker the app uses (`test/search_exact.js`): equal and implied weights, ordered and weighted characters, four gap treatments, groups that must or must not be a clade, collapsing on and off. Best score; every shortest tree, none extra; Bremer support of every clade of the strict consensus | 2,692/2,692. Of 835 Bremer values, none is below the true value and 5 are above it (they are upper bounds) |
| TBR move generator | Neighbourhood visited by the engine vs brute-force TBR (bisect every edge, reconnect every edge pair), 42 random trees of 5–12 taxa | 42/42 identical |
| Exhaustive optimum (JavaScript engine, *0.2.0*) | 9-taxon subsets (2 per matrix) under inapplicable and missing treatments; all 135,135 trees enumerated and scored | optimum found 124/124; every MPT recovered 124/124 |
| Constraints, Bremer support, implied-weights search (JavaScript engine) | 8-taxon subsets of 10 matrices, equal and implied weights; all 10,395 trees enumerated. Best tree with a clade, best tree without it, all such trees found, and the Bremer support of every clade of the strict consensus (76 values) vs the exhaustive answer (`test/constraints.js`) | 257/257 |
| Sectorial search (off by default) | 4 matrices × 2 gap treatments × equal and implied weights, in verify mode: the returned tree re-scores to the reported score and is never worse than the starting tree; where all characters are standard and weights equal, the change of length inside the sector equals the change of length of the whole tree (`test/sectorial.js`) | 16/16 |
| Fixes from the independent review | One check for each defect the review found, each against a hand-worked answer or all trees enumerated: "state or gap" cells, MATCHCHAR, lower-case MISSING/GAP symbols, TNT `piwe` before the matrix, ordered distance with unused states, gap changes as synapomorphies, implied-weights ties, NEXUS TRANSLATE with quoted names, Bremer values and bootstrap replicates under a "must not" constraint (7 taxa, all 945 trees), searches cut by the time limit, support values after re-rooting (`test/review_fixes.js`) | 25/25 |
| Published result | Vinther et al. (2008) machaeridian matrix | length 79 (52 MPTs), matching the TreeSearch documentation |
| Same result on any number of workers | Seven analyses (equal weights; implied weights; a constraint with ordered characters; collapsing; a matrix whose best length is found by few replicates; a search that reaches the limit on trees; hierarchical characters) on 1, 2 and 3 real worker threads: best score, replicates and mixing rounds used, tree set and its order, and for four of them bootstrap frequencies and Bremer values. Every tree re-scored by the JavaScript engine (`test/determinism.js`) | 166/166 |
| Shortcut used when collecting equally short trees | A rearrangement is skipped when its screening score is more than 4 average steps above the current tree's. The equally short neighbours of 672 shortest trees of all 31 matrices were collected with and without the shortcut (`test/collect_slack.js`) | none of 9,860 missed; largest difference seen 3 steps with equal weights, 0.11 with implied weights |
| Parallel pipeline | Real worker threads: result, tree count, merged bootstrap, stopping by hand, the time limit, the limit on trees, the rule that ends the search | 17/17 |
| Tree files, outgroups, collapsing, coding check | Newick, NEXUS (with TRANSLATE) and TNT tree files; re-rooting on several outgroup taxa; ordered characters with gaps by hand; collapsing on real trees; the coding check on a matrix with planted errors (`test/features.js`) | 34/34 |
| Web page | End-to-end tests of the built page in jsdom: the original 68 checks (load, run, map, consensus, exports, re-score exported tree, error handling, stop, gap comparison) and 78 for the newer features, including a taxon or matrix name with a line break (the R script must stay free of code from the file), malformed analysis files, re-scoring exported trees under implied weights and constraints, the PDF's cross-reference table, and opening a saved analysis and reproducing it on a different number of cores; then links that open a matrix and hierarchical characters (`test/ui_links.js`), and the layout (`test/ui_layout.js`) | 68/68; 78/78; 41/41; 41/41 |
| Real browser (by hand, not part of the automated tests) | The built page driven in headless Chrome: the example; Wills2012 (18,008 shortest trees); an 88-taxon matrix with Bremer support that reaches the limit of 25,000 trees; a search ended by the time limit and one stopped by hand; WebAssembly switched off | no console errors. Longest time the page did not respond: 1.3 s with 18,008 trees, 4.8 s with 25,000 trees and Bremer support |
| User guide | Every link from the app into the guide, and within it, reaches a section that exists; every image was built; the worked gap example's printed lengths (3/4, 3/3, 4/5) match the engine | 16/16 |

### Comparison with TNT

Run on 21 and 22 December 2026 with TNT 1.6 (64-bit Linux) and OpenClade 0.3.0, and repeated on 30 December 2026 with 1.0.0: every length, number of trees and consensus tree was the same as before. On all 31 matrices with gaps read as missing data, equal weights and every character unordered (TNT's default reading, so a tree has the same length in both programs). Method and scripts: `validation/tnt/README.md`; results: `validation/tnt/openclade_vs_tnt.csv`.

- **TNT:** for each matrix, 1000 random addition sequences with TBR, and separately TNT's driven search (sectorial search, ratchet, drifting and fusing until the best length is hit 10 times), each followed by TBR on all trees held to collect the equally short ones. The trees of both runs are pooled.
- **OpenClade:** the app's Standard search, one seed, on 2 cores.

| Result | 0.2.0, 300 s | 0.2.1, 900 s | 0.3.0 |
|---|---|---|---|
| Same best length as TNT | 31 of 31 | 31 of 31 | **31 of 31** |
| Strict consensus identical to TNT's, clade for clade | 24 of 31 | 25 of 31 | **31 of 31** |
| Every one of TNT's trees found | not compared | not compared | **29 of 31** |
| OpenClade search time, median and longest | – | 43 s and 530 s (one core) | 6 s and 45 s (two cores; 5 s and 61 s with 1.0.0) |

On four matrices the two sets of trees are not the same, without effect on the strict consensus:

| Matrix | TNT | OpenClade | Found by both |
|---|---|---|---|
| Aguado2009 | 10,054 | 10,166 | 10,042 |
| Dikow2009 | 302 | 346 | 302 |
| Eklund2004 | 3,060 | 3,045 | 3,000 |
| Wortley2006 | 356 | 357 | 356 |

The JavaScript engine gives every one of OpenClade's trees on these matrices the best length, so the ones TNT did not return are real.

TNT's runs took up to 38 s (1000 random additions) and up to 52 s (driven search) per matrix, on one core. The searches do different amounts of work, so this is not a race. It does show that on matrices of this size the two are now of the same order. TNT is built for much larger data sets; see "Large matrices" below.

**What was wrong before 0.3.0.** On 6 of the 31 matrices version 0.2.1 found only some of the equally short trees, so its strict consensus had up to 15 clades too many. Equally short trees often lie in separate islands, and some islands are reached by very few replicates; the search stopped once the best length had been found 10 times, whether or not new trees were still turning up. See "Finding every island" below.

TNT was made available with the sponsorship of the Willi Hennig Society. Goloboff, P. A. & Morales, M. E. (2023). TNT version 1.6, with a graphical interface for MacOS and Linux, including new routines in parallel. *Cladistics*. https://doi.org/10.1111/cla.12524

## Full-size benchmark

Each matrix was analysed three times (seeds 1, 2 and 3) with the app's **Standard** effort under the inapplicable treatment, with one tree kept per collapsed tree, on 2 cores (`npm run benchmark -- 1,2,3`; full output in `test/convergence_v0.3.jsonl`). Other tests ran on the same machine for part of the time, so the seconds are a little high.

| Summary | v0.2.0 (two seeds) | v0.3.0 (three seeds) |
|---|---|---|
| Matrices where all seeds agree on the best length | 31/31 (one of them wrong, see below) | 31/31 |
| Matrices where all seeds agree on the strict consensus | not measured | 31/31 |
| Matrices finished within 30 s (slowest seed) | 21 (one core) | 21 (two cores) |
| Longest search | 600 s, the limit | 190 s |

Implied weights (k = 12) were run on some of the harder matrices only. With the final stopping rule, two seeds agree on the best fit and on the strict consensus of all 4 matrices tried (Wortley2006, Sun2018, Capa2011, Conrad2008), in 17 to 171 s; one more run took longer because it was paused. An earlier build of this version, with a weaker stopping rule, also gave the same result from two seeds on 6 others (Aguado2009, Geisler2001, Dikow2009, Zhu2013, Giles2015, Zanol2014), in up to 428 s; these have not been repeated with the final rule.

Standard effort did much less in 0.2.0: 10 to 50 replicates of 10 rounds, against 100 or more of 20 rounds, plus the mixing, in 0.3.0.

Each cell gives seeds 1 / 2 / 3.

| Matrix | Taxa | Best length | Replicates that found it | Replicates run | Shortest trees | Clades in strict consensus | Seconds |
|---|---|---|---|---|---|---|---|
| Agnarsson2004 | 62 | 778 | 100 / 100 / 100 | 100 / 100 / 100 | 4 / 4 / 4 | 56 / 56 / 56 | 8 / 8 / 12 |
| Aguado2009 | 76 | 578 | 50 / 50 / 50 | 286 / 312 / 341 | 4,599 / 4,591 / 4,599 | 24 / 24 / 24 | 140 / 190 / 140 |
| Aria2015 | 35 | 143 | 84 / 82 / 92 | 100 / 100 / 100 | 720 / 720 / 720 | 12 / 12 / 12 | 12 / 8 / 7 |
| Asher2005 | 23 | 345 | 100 / 100 / 100 | 100 / 100 / 100 | 25 / 25 / 25 | 11 / 11 / 11 | 1 / 1 / 1 |
| Capa2011 | 67 | 385 | 100 / 100 / 100 | 100 / 100 / 100 | 192 / 192 / 192 | 42 / 42 / 42 | 14 / 10 / 12 |
| Conrad2008 | 64 | 1761 | 50 / 53 / 54 | 116 / 100 / 100 | 885 / 885 / 885 | 28 / 28 / 28 | 67 / 83 / 34 |
| DeAssis2011 | 33 | 64 | 100 / 100 / 100 | 100 / 100 / 100 | 12 / 12 / 12 | 24 / 24 / 24 | 1 / 1 / 1 |
| Dikow2009 | 88 | 1611 | 50 / 50 / 50 | 150 / 136 / 126 | 198 / 198 / 194 | 64 / 64 / 64 | 66 / 75 / 65 |
| Eklund2004 | 54 | 440 | 78 / 81 / 84 | 100 / 100 / 100 | 795 / 795 / 795 | 24 / 24 / 24 | 16 / 15 / 23 |
| Geisler2001 | 68 | 1295 | 52 / 50 / 50 | 100 / 107 / 103 | 128 / 128 / 128 | 53 / 53 / 53 | 40 / 44 / 42 |
| Giles2015 | 78 | 710 | 99 / 99 / 99 | 100 / 100 / 100 | 4,704 / 4,704 / 4,560 | 41 / 41 / 41 | 79 / 89 / 79 |
| Griswold1999 | 43 | 407 | 86 / 84 / 88 | 100 / 100 / 100 | 10 / 10 / 10 | 30 / 30 / 30 | 15 / 15 / 12 |
| Liljeblad2008 | 68 | 2868 | 50 / 50 / 50 | 192 / 223 / 217 | 4 / 4 / 4 | 38 / 38 / 38 | 40 / 43 / 53 |
| Loconte1991 | 56 | 539 | 100 / 100 / 99 | 100 / 100 / 100 | 6 / 6 / 6 | 50 / 50 / 50 | 4 / 4 / 4 |
| Longrich2010 | 20 | 131 | 100 / 100 / 100 | 100 / 100 / 100 | 6 / 6 / 6 | 11 / 11 / 11 | 0 / 0 / 0 |
| OLeary1999 | 40 | 508 | 100 / 100 / 100 | 100 / 100 / 100 | 30 / 30 / 30 | 21 / 21 / 21 | 2 / 2 / 3 |
| OMeara2014 | 63 | 1215 | 100 / 99 / 99 | 100 / 100 / 100 | 30 / 30 / 30 | 52 / 52 / 52 | 14 / 16 / 14 |
| Rougier2012 | 58 | 1149 | 99 / 96 / 100 | 100 / 100 / 100 | 90 / 90 / 90 | 47 / 47 / 47 | 8 / 13 / 15 |
| Rousset2004 | 34 | 259 | 90 / 92 / 92 | 100 / 100 / 100 | 38 / 38 / 38 | 17 / 17 / 17 | 4 / 3 / 3 |
| Sano2011 | 36 | 223 | 65 / 50 / 50 | 100 / 101 / 112 | 12 / 12 / 12 | 26 / 26 / 26 | 7 / 12 / 12 |
| Sansom2010 | 23 | 189 | 100 / 100 / 100 | 100 / 100 / 100 | 46 / 46 / 46 | 8 / 8 / 8 | 1 / 1 / 1 |
| Schulze2007 | 52 | 164 | 89 / 95 / 90 | 100 / 100 / 100 | 8,412 / 8,412 / 8,412 | 13 / 13 / 13 | 46 / 74 / 67 |
| Shultz2007 | 59 | 434 | 100 / 100 / 100 | 100 / 100 / 100 | 48 / 48 / 48 | 39 / 39 / 39 | 11 / 12 / 11 |
| Sun2018 | 54 | 628 | 51 / 53 / 50 | 100 / 100 / 124 | 16 / 16 / 16 | 43 / 43 / 43 | 21 / 22 / 23 |
| Vinther2008 | 23 | 79 | 100 / 100 / 100 | 100 / 100 / 100 | 5 / 5 / 5 | 14 / 14 / 14 | 1 / 1 / 1 |
| Wetterer2000 | 63 | 559 | 94 / 90 / 91 | 100 / 100 / 100 | 123 / 123 / 123 | 47 / 47 / 47 | 14 / 18 / 14 |
| Wills2012 | 55 | 273 | 85 / 92 / 82 | 100 / 100 / 100 | 18,584 / 18,584 / 18,008 | 17 / 17 / 17 | 35 / 38 / 29 |
| Wilson2003 | 61 | 879 | 100 / 100 / 100 | 100 / 100 / 100 | 66 / 66 / 84 | 42 / 42 / 42 | 10 / 12 / 14 |
| Wortley2006 | 37 | 482 | 50 / 50 / 50 | 354 / 430 / 460 | 6 / 6 / 6 | 17 / 17 / 17 | 15 / 16 / 16 |
| Zanol2014 | 74 | 1311 | 50 / 50 / 50 | 261 / 279 / 227 | 210 / 219 / 234 | 28 / 28 / 28 | 133 / 112 / 74 |
| Zhu2013 | 75 | 638 | 69 / 60 / 63 | 100 / 100 / 100 | 8,432 / 8,462 / 8,478 | 26 / 26 / 26 | 72 / 58 / 96 |

On 7 matrices the seeds found slightly different numbers of shortest trees, so at least one set is incomplete; the strict consensus was the same all the same. Seeds that agree are good evidence, not proof, as the next two sections show.

### Aguado2009: two seeds that agreed on a wrong length

Version 0.2.0 reported 579 steps for Aguado2009 from both seeds, and this report called it converged. Version 0.3.0 finds a tree of **578**. Two other implementations of the algorithm confirm that length: the JavaScript engine, and the original MorphyLib C code (which also gives the published 79 for Vinther2008).

The old rule asked for 5 replicates with the best length, out of at least 10. On this matrix most replicates end at 579 or 580, and only about one in six of today's longer replicates reaches 578. Both seeds had stopped after 12 replicates, 5 of them at 579. So agreement between two seeds shows only that both searches stopped in the same place; it is worth what the searches are worth. The best lengths of the other 30 matrices are unchanged.

### Finding every island

Equally short trees often lie in separate groups (islands) that branch swapping cannot cross. If an island is missed, the strict consensus shows clades it should not. The stopping rule for 0.3.0 was rewritten twice because of this, both times because two seeds that had each reported a settled search gave different answers. Neither build was released.

**First rule: stop when the latest 10 hits bring no new tree.** Both seeds reached the same length on Zanol2014, but one strict consensus had 41 clades and the other 29. Its shortest trees lie in at least 12 islands; of 48 replicates that reached the best length, 45 landed in four of them, and three islands were hit once each. Three remedies were tried, starting from the search that gave 41 clades:

| Remedy | Result |
|---|---|
| More independent replicates | 7 islands and still 41 clades after 328 replicates (4 minutes on one core) |
| For each clade of the consensus, search for an equally short tree without it (converse constraint) | 41 to 34 clades in 56 s; 6 of the 13 clades that should go were missed |
| **Mixing rounds**: fuse trees of random replicates, near misses included, then search briefly | 41 to 29 clades in 7 s; 28 with more rounds |

The mixing works because most replicates on this matrix miss the best length, usually by 1 to 3 steps, and those near misses hold parts that the rare islands are made of.

**Second rule: 10 hits, then 300 mixing rounds without a new tree.** Two seeds agreed on all 31 matrices, which looked like enough. When the search was later made faster, and so took different paths, seeds disagreed on Liljeblad2008 (38 and 59 clades) and Zanol2014 (28 and 29). On Aguado2009 both seeds had agreed on 25 clades, and a longer search showed that one of the 25 is not in every shortest tree.

The reason is arithmetic. An island that takes 5% of the successful replicates is missed 60% of the time with 10 hits and 21% of the time with 30. With 50 hits it is missed 8% of the time, and mixing then has something to work from.

**The rule in 0.3.0** (Standard effort) asks for 50 hits, then 1,000 mixing rounds, and at least half of all rounds, without a new tree. The mixing also has a second kind of move: take 10 to 80% of the taxa off one of the shortest trees, put them back in a random order, and search briefly. It needs no second tree that already holds the missing part, as fusing does. With this rule five seeds agreed on Liljeblad2008 (38 clades) and three on each of the 31 matrices.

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
| **Skipping unlikely rearrangements (0.3.0)** | Inside a replicate, a rearrangement whose lower bound is more than 2 average steps above the current length is not scored (4 in the last climb). In 9,753 replicates with equal weights, going from 2 to 4 in the last climb found a shorter tree in 46, and skipping nothing instead of 4 found one in another 12; with implied weights (about 11,400 replicates) 4 missed nothing. So one more climb that skips nothing is run on the best tree before a search ends, and the reported trees are true TBR optima. |
| **Recomputing only the path to a change (0.3.0)** | The inapplicable algorithm's passes now visit only the nodes near a rearrangement and stop where nothing changes. On a simulated matrix of 300 taxa and 500 characters, half of them with gaps, the drifting stage of a replicate went from 31 s to 0.8 s. The new and old ways of scoring gave the same result for all 261,462 candidates compared. |
| **Searching one region of a large tree at a time (0.3.0)** | Above 60 taxa, a random connected region of the tree (60 branches, or 100 above 100 taxa) is perturbed and searched while the rest stays fixed; then the whole tree is searched again. About 30% more replicates per minute reach the best length on matrices of 64 to 88 taxa. |
| **Screening under implied weights (0.3.0)** | The cost of one more step in each character is rounded down to 8 bits, so rearrangements can be screened 128 characters at a time as with equal weights. The exact fit is still computed for every rearrangement that passes. |

Earlier: incremental re-evaluation (only cells whose inputs changed, journalled and rolled back) cut a hill-climb roughly in half in v0.1.0. A different screening bound, NA(tree) ≥ NA(part A) + NA(part B), was evaluated then and rejected: it fails in 2.8% of cases.

## Large matrices

The 31 benchmark matrices have at most 88 taxa. Larger ones were tested separately, on 2 cores with Standard effort.

| Matrix | Result |
|---|---|
| Simulated, 150 taxa × 300 characters, a quarter of them with gaps | finished in 74 s; all 100 replicates found the best length |
| Simulated, 200 taxa × 400 characters, half with gaps | 116 s; all 75 replicates |
| Simulated, 300 taxa × 500 characters, half with gaps | 194 s; all 50 replicates. An earlier build of this version needed 175 s for one replicate |
| Zilla, 500 taxa of real DNA data, the usual test case for large parsimony searches (an example file of TNT) | 16,218 steps, the best length published; 29 of 31 replicates found it, at about 9 s per replicate on one core. A full Standard search had not finished after 9 minutes: the many equally short trees take longer to settle than the length |

The simulated matrices were made on a known tree and are easier than most real ones, so they show the speed, not how hard a search can get. Real matrices of 150 or more taxa with many gaps have not been tested.

`test/large.js` runs whole searches on simulated matrices above 100 taxa, where the tree is searched region by region (46 checks): the score of every returned tree against the JavaScript engine, a length no longer than that of the tree the data were made on, the same result on 1 and 2 workers and in both builds of the kernel, and constraints respected.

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
11. Two stopping rules written for 0.3.0 could report a settled search while missing islands of equally short trees (Zanol2014, then Liljeblad2008 and Aguado2009; found by comparing the strict consensus of different seeds, which the earlier benchmark did not do). Neither was released; see "Finding every island".
12. A TNT file with no `;` after its matrix failed to load, and `ccode` settings after such a matrix were ignored (found by loading the example files that come with TNT).
