# Changelog

## 1.0.0 (2026-12-30)

The first full release. The searches and their results are the same as in 0.4.0 and 0.5.0, and every test was run again.

- **Character names are read correctly from more files.** A list with one unquoted name per line (as in Wills 2012) gave one name per word, and one missing quotation mark (as in Agnarsson 2004) mixed up the names of all characters. If the names still do not fit the number of characters, characters are shown by number, with a message. The matrix itself was always read correctly, so no tree or length changes.
- **State names may contain commas.** Before, a comma inside a quoted name split it in two and shifted the names of the states after it.
- **The suggested groups of dependent characters are also shown by name**, so that they can be checked, and pairs that explain less than half of the gaps are marked. The page says more clearly that the list is a guess.
- The guide said that several states can mean "absent" in one group. Only one can.
- **Checks of the published algorithm for hierarchical characters** are in `validation/hierarchical/algorithm1`, with an example of eight taxa that can be followed by hand. The algorithm of Hopkins & St John (2021) can end slightly above the least cost on rare trees; OpenClade's score is the least cost.
- The data and scripts of the paper that compares gap treatments on 35 published matrices are in `paper/`.
- `CITATION.cff` and the README also give the reference for Hopkins & St John (2021), whose method the hierarchical treatment uses.

## 0.5.0 (2026-12-22)

A new interface. The searches and their results are the same as in 0.4.0.

- **The matrix is shown beside the tree**, one row per taxon and one coloured column per character, with gaps as dashes. Click a column, or use the arrow keys, to colour the tree by that character. Hovering over a cell names the character, the taxon and the state.
- **A chosen character now colours the branches** of the tree, not only the nodes.
- **Saved figures include the matrix** when it is shown (SVG, PNG and PDF).
- **Every setting is one line with its current value**, so all of them can be read at once. Click a line to change it.
- The result is stated in words, and the tree starts higher on the page and uses its full width.
- A loaded matrix is shown at once, before any analysis. A file can be dropped anywhere on the page.
- Exports are a list, with the text of each file shown on request.
- State colours were chosen again, so that readers with colour-blindness can tell neighbouring states apart more easily.
- Large matrices load much faster. The data check compared every pair of characters taxon by taxon, which froze the page for more than a minute on a matrix of 86 taxa and 4,541 characters; it now takes about a second, with the same results.
- The user guide no longer scrolls sideways on a phone.
- The fonts are part of the page. It no longer asks Google for them, and it looks the same without a connection.

## 0.4.0 (2026-12-22)

### Hierarchical characters

- **A fourth way to treat gaps: the method of Hopkins & St John (2021).** A character that says whether a structure is present is scored together with the characters that describe it. Gaining or losing the structure costs one step; where it is present, its dependent characters cost at most α per branch, however many there are. The page suggests which character controls which from the pattern of gaps, and you can edit the list and α.
- The cost is the exact minimum over all ways of assigning the structure to the ancestors. The code in TreeSearch's development version fixes the dependent states of the ancestors first and can give a slightly higher cost; `VALIDATION.md` has the comparison and a six-taxon example.
- It works with constraints, collapsing, bootstrap, jackknife, Bremer support, the Robustness tab, analysis files and the exports. It needs equal weights.

### Links that open a matrix

- **`#matrix=<address>` opens a matrix that is on the web**, with settings and, if wanted, the search started: useful in a paper, a repository's README or a course page. Step 1 has a box for opening an address.
- **"Copy link with the matrix in it"** puts the matrix and settings themselves into the link, compressed. The part of an address after `#` is not sent to any server.

## 0.3.0 (2026-12-22)

### Results that change

- **Exported consensus trees could contain unsupported clades in 0.2.1.** With "Collapse branches with no support" on (the default), 0.2.1 keeps one fully resolved tree per collapsed tree. The strict and majority-rule consensus trees *on the page* were made from the collapsed trees and are right. But the consensus trees in the Export tab, the strict consensus in the analysis file, the robustness comparison and the list of clades given Bremer values were made from the resolved trees, so they could include clades that no character supports. All of them now use the collapsed trees. If you exported a consensus tree from 0.2.1, run the analysis again.
- **Aguado2009 is 578 steps, not 579.** With gaps as inapplicable, version 0.2 reported 579 from two different seeds and called the search converged. The new search finds 578, and the original MorphyLib code gives the same length for that tree. The best lengths of the other 30 benchmark matrices are unchanged.

### Search

- **A new search engine.** The whole search now runs in one WebAssembly kernel (`src/kernel/kernel.c`) that scores 128 characters at a time and recomputes only the parts of a tree that a rearrangement changed. It covers everything the app offers: the three gap treatments, equal and implied weights, ordered and weighted characters, constraints, collapsing, resampling and Bremer support. The JavaScript engine of earlier versions stays in the code as the reference the kernel is tested against.
- **A stricter stopping rule, with two parts.** The best length must be found by many more replicates than before (5, 50 or 200 for Quick, Standard and Thorough, out of at least 20, 100 or 500). Then the search looks for equally short trees it has missed.
- **Large matrices.** Above 60 taxa the search works on one region of the tree at a time, and rescoring visits only the part of the tree a rearrangement changed. A simulated matrix of 300 taxa and 500 characters, half of them with gaps, takes about 3 minutes for a whole search on two cores. Above 150 taxa fewer replicates are asked for.
- **Implied weights** are screened as fast as equal weights, which makes these searches several times faster.
- **Mixing rounds find rare islands of trees.** Some groups of equally short trees are reached by only one replicate in a hundred, and a strict consensus made without them shows clades it should not. The search now takes trees from random replicates, near misses included, fuses them, or takes some taxa off a shortest tree and puts them back in a random order, and searches briefly from the result, until a long run of attempts brings no new tree (100, 1,000 or 5,000 attempts). Three seeds give the same strict consensus on all 31 benchmark matrices.
- **Trees to keep** is 25,000 by default (was 100) and can be set up to 100,000 (was 5,000).
- **The default time limit is 900 seconds** (was 300).
- Bremer values also use the longer trees met during the main search, so they can be lower (closer to the true value) than before.
- Bootstrap and jackknife replicates now use TBR instead of SPR.

### App

- **The page now starts on Standard effort, as the guide says.** Every earlier version ran its built-in example on Quick and left the setting there, so a matrix loaded afterwards was analysed on Quick unless you changed it.
- TNT files with no `;` after the matrix now load, and settings after such a matrix are read.
- The result says when a limit on trees was reached, or when new trees were still turning up as the search ended.
- Large results stay usable: up to 1,000 trees are listed in the tree menu, and all of them are in the exports.
- The app needs WebAssembly, which every current browser has. Where it is switched off, the page says so and links to version 0.2.1.

## 0.2.1 (2026-11-16)

- **One tree is kept per collapsed tree**, as TNT does: trees that are the same once branches with no support are collapsed (rule 1) count once, so the limit on trees to keep is no longer filled with resolutions of the same tree. This is on by default (the "Collapse branches with no support" setting); analysis files saved with 0.2.0 keep their own setting and reproduce as before. On Capa2011 OpenClade found 226 of TNT's 756 collapsed shortest trees before and finds all 756 now.
- **Compared with TNT 1.6** on the 31 benchmark matrices: same best length on all 31; strict consensus identical on 25 (24 with 0.2.0). On the other 6 OpenClade found only some of the equally short trees: 4 reached the 300-second limit and 2 needed more replicates (see `VALIDATION.md`).
- The TNT scripts now run in TNT 1.6 (fixes to the run script, taxon names in the tree files, memory for sectorial search) and include TNT's driven search. The harness's self-test no longer deletes the results table.

## 0.2.0 (2026-11-15)

### Analyses

- **Ordered characters, weights and exclusions.** Read from NEXUS (`ASSUMPTIONS`, `SETS` and `PAUP` blocks: `TYPESET`, `WTSET`, `EXSET`, `CHARSET`, `CTYPE`, `WEIGHTS`, `EXCLUDE`, `OPTIONS DEFTYPE`) and TNT (`ccode`), applied by default, and editable in step 2. Previously they were ignored with a warning. Step matrices and irreversible or Dollo characters are still unsupported and are reported.
- **Implied weighting** (Goloboff 1993), with the fit reported to five decimals. TNT `piwe` in a file turns it on.
- **Topological constraints.** Groups that must, or must not, form a clade.
- **Several outgroup taxa**, with an option to require a monophyletic ingroup.
- **Bremer support**, by a converse-constraint search for each clade of the strict consensus.
- **Collapsing of branches with no support** (minimum length zero, TNT's rule 1), as an option; the number of distinct collapsed trees is always reported.
- **Synapomorphy lists.** Changes on each branch of a tree, or common to all shortest trees on the strict consensus: unambiguous changes, ACCTRAN or DELTRAN.
- **Your own trees.** Trees from TNT, PAUP* or R (Newick, NEXUS, TNT notation) are scored against the matrix and can be mapped and listed like OpenClade's own.
- **Robustness report.** The gap-treatment comparison now takes any combination of gap treatment, weighting (equal, or implied with several k) and ordering, and exports a consensus tree labelled with the number of analyses that recover each clade.
- **Data check.** Finds, for each character with gaps, the character that controls it, and lists cells coded inconsistently with it.

### Search

- **Stops on convergence, not on the clock.** A search runs numbered replicates until the best score has been found in a set number of them (2, 5 or 10 for Quick, Standard, Thorough). The result reports "found in N of M replicates".
- **Same result on any computer.** A replicate depends only on the seed and its number, so the result no longer depends on the number of CPU cores or on the speed of the machine. The time limit (now 300 s by default) only cuts a search short, and says so.
- **Several times faster on matrices with gaps** (7 to 14 times for a hill-climb on three benchmark matrices; less where most characters have gaps). Rearrangements are first screened with a lower bound (gaps read as missing data), and the inapplicable algorithm runs only on those that could still be good enough. Random addition sequences use the same shortcut.
- Tree drifting (Goloboff 1999) alternates with the ratchet. Sectorial search is implemented but off: it did not help on the benchmark matrices.

### Output

- **Saved analyses.** One file holds the matrix, settings and result; opening it restores everything, and "Run it again and compare" reports whether the result is reproduced.
- **Figures as PNG and PDF**, as well as SVG; node numbers; Bremer values below branches.
- **Exports:** an R script that re-scores the trees in TreeSearch, a MrBayes file, collapsed trees, Bremer values, and a fuller TNT script.
- The methods paragraph covers all of the above.

### Fixes

- **CI and RI were wrong with gaps treated as missing data.** State 0 was left out when the minimum and maximum number of steps of a character were worked out, in that gap treatment only. Tree lengths and trees were not affected.
- Symbols are now ordered digits first, then letters, whatever order the file declares them in.
- The MrBayes export is plain ASCII; MrBayes stops at other characters inside comments.
- Found by an independent review before release:
  - The exported R script could run text from a hostile file: a taxon or matrix name containing a line break was written into a comment line. Names are now written on one line.
  - Bremer support and bootstrap/jackknife replicates ignored groups that the user's constraint said must not form a clade, so Bremer values could be too low (even negative) and support could go to forbidden groups.
  - A Bremer clade or support replicate whose search was cut by the time limit was counted as complete, so its value depended on the clock and on the number of cores. Such searches are now dropped and reported as not done ("?", or fewer replicates).
  - Cells coded "state or gap", such as `{0-}`, were read as the state alone. They are now read as unknown (or as state-or-extra-state with gaps as an extra state), with a warning.
  - NEXUS `MATCHCHAR` is supported, and lower-case `MISSING=`/`GAP=` symbols are recognised; both were read as extra character states.
  - TNT `piwe=` before `xread` (where TNT expects it) was ignored. `cc+1 2;` without a space is now read too.
  - Ordered characters measured distance by position among the states present: with no `SYMBOLS` list and no taxon in state 2, 0 → 3 counted 2 steps instead of 3. Without a `SYMBOLS` list, states are now 0–9 then A–Z.
  - With gaps as an extra state, changes to and from the gap were missing from the unambiguous synapomorphy list and the tree drawing.
  - Under implied weights, trees with exactly the same fit could compare as different after rounding, so one could be dropped from the set of best trees.
  - NEXUS tree files written by OpenClade could not be read back when a taxon name contained an apostrophe or comma.
  - Majority-rule percentages and state dots were missing on some branches when the tree was rooted on several outgroup taxa.
  - A malformed analysis file could leave the previous file's saved-analysis notice on screen, or show "undefined trees".
  - The TNT script now says when the analysis used constraints that it does not include.
  - Found while testing these fixes: with two or more "must not" constraints, breaking one forbidden clade in a starting tree could re-create another, so a search could return a tree that broke the constraint.

### Also in 0.2.0 (made after the 0.1.1 release)

- **Compare gap treatments.** One button runs the same search with gaps as inapplicable, as missing data and as an extra state, and shows how the results differ:
  - a headline count of the clades found under all three treatments;
  - tree lengths, MPT counts and consensus sizes for each treatment;
  - the strict consensus tree, with branches that depend on the treatment drawn in red and marked with which treatments recover them;
  - a table of every treatment-dependent clade;
  - pairwise Robinson–Foulds distances;
  - Newick and tab-separated exports;
  - a methods-and-results paragraph for the paper.

  Each comparison keeps at least 1,000 trees per treatment, because a strict consensus of a truncated tree set is over-resolved and would exaggerate the differences. Searches that hit a limit are flagged.
- Loading a new matrix cancels a running analysis.
- **User guide** at kartikkhosa.com/openclade/docs/ covers:
  - preparing a matrix, and what each data warning means;
  - the three gap treatments, with a worked "tail colour" example whose lengths are checked by the tests;
  - rooting the tree, search settings and branch support;
  - reading and exporting the results, and comparing gap treatments;
  - citing, troubleshooting, limitations and a glossary.
- **Clearer app layout and wording:**
  - a top bar with links to the guide;
  - steps that say what to do (Load a matrix, Choose settings, Run), each setting linked to its section of the guide;
  - Run always in view on wide screens;
  - plain-language summary numbers and a line under each tab saying what it shows;
  - a notice explaining the example analysis;
  - Hide settings, to give the results the full width;
  - wider tree drawings, so support values and change labels have room.
- **Download buttons** for every export.
- The saved SVG figure now uses real colours on a white background. It previously used the page's colour variables, so the tree was invisible when the file was opened elsewhere.
- **The data check warns when a file orders, weights or excludes characters** (NEXUS ASSUMPTIONS blocks, TNT `ccode`). (Superseded in 0.2.0, which applies these settings.)

## 0.1.1 (2026-10-25)

- First release archived on Zenodo.
- The app footer links to the source code and issue tracker.

## 0.1.0 (2026-10-24)

First public release.

- NEXUS and TNT matrix import with data checks (MorphoBank exports supported).
- Equal-weights parsimony with three gap treatments: inapplicable (Brazeau, Guillerme & Smith 2019), missing, extra state.
- Search: random addition sequence, SPR and TBR, parsimony ratchet, tree fusing, collection of equally parsimonious trees; parallel Web Workers.
- Exact indirect length calculation for Fitch characters and incremental rescoring of inapplicable characters during branch swapping.
- Strict and majority-rule consensus, bootstrap and jackknife support, per-character steps, CI and RI, ancestral state mapping.
- Exports: Newick, NEXUS trees, SVG figure, TNT script, methods paragraph.
- Validation suite and full-size benchmark on 31 published matrices (see VALIDATION.md).
