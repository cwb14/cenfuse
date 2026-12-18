# Future development

Open problems after cenfuse 0.20, for developers. Each entry gives the problem, its evidence, what would settle it
(**Settle**) and where to start (**Code**). Entry numbers are stable (the code, tests and docs cite `future.md #N`); a closed
entry keeps its number as one line under [Closed entries](#closed-entries). Release history: [CHANGELOG.md](../CHANGELOG.md).
The next new entry is 90.

**Status.** *open*; *partly done*; *built, unchecked* (in the code, untested by truth); *waiting for data*; *user's decision*.
Ideas measured and not adopted: [Tested, not adopted](#tested-not-adopted) and [Tried and set aside](#tried-and-set-aside-not-in-designmd).

**Words.** *Arm*: one benchmark run of a genome with one input set; *chromosome-run*: one chromosome in one arm. *Release runs*:
every arm rerun for a release, most replaying a stored satellite search (`--satellite-dir`). *Confident*: `high` or `medium`.
*Headroom*: chromosome-runs where some line's own locus is right but the final call is not (`benchmark/headroom.py`). *The panel*:
106 allotetraploids, replayed to check that homoeologous calls agree (#68); 4 of them have CENH3 truth since 0.17.

**Where things live.** The repo: `cenfuse/`, `tests/`, `docs/`, `benchmark/` (truth manifest, frozen scorer, the table chain
`benchmark/release.sh` that writes docs/benchmark.md). docs/constants.md is generated from the code (`python -m cenfuse.consts`):
edit the code. Truth files, stored runs and analysis scripts live outside the repo under `$CENFUSE_BENCH_DATA`, one nested
folder per release (v2-v7 = 0.1.0 development, v8 = 0.8, v9 = 0.9, v10 = 0.10.0, v10.1-v10.3 = 0.10.1, v10.4 = 0.11, v11 = 0.12,
v12 = 0.13, v13 = 0.14, v14 = 0.15, v15 = the 0.16 CpG line, v16 = 0.16, v17-v18 = 0.17, v19 = 0.18, v20 = 0.19.0, v21 = 0.19.3; 0.20's replay of the v21 runs is in `v0.20_dev` beside v2, not nested); scripts are cited as `v14 bench/x.py`.

## Rules for any change

An entry is done only when these hold (design.md, Principles).

1. **Write the check first**: what should change, on which genomes, and what must not.
2. **Give every constant a reason**: a convention (P ≤ 0.01), a majority, a value measured in the data, or a named heuristic. No
   threshold options; never a value chosen because it matches known answers.
3. **A rule prompted by one case** needs a reason independent of that case, a recheck on cases not used to make it, and a row in
   benchmark.md's table of rules changed after a result was seen. A rule built on one genome waits for a second, or stays a named
   heuristic that makes no confident call (#70, #72).
4. **No data are held out** (user's decision, 2026-11-08): every benchmark genome, the 13 tomatoes, *S. verrucosum*, *Ae.
   geniculata* and the panel are development data. Rule 3 does the work that holding data back did. The exceptions are
   the Malayan tapir, held out since 2026-12-09 (#87), and *Xenopus tropicalis* and the Japanese quail, held out since
   2026-12-11 (#88).
5. **Replay on the panel too** (#68). It has no truth, but it caught a bad 0.15 rule and three 0.16 candidates the benchmark favored.
6. **Keep the controls silent** (`cenfuse control`; the methylation one has no generator, #34): randomized Hi-C (57 runs) passes no
   test and changes no call; shuffled LTR positions (270 shuffles of 54 genomes) give no signature; holocentric genomes (196
   chromosome-runs) get no confident call; misplaced methylation passes no test; GC-block shuffles pass the AT test at most at its
   5% level (3.9% of 3,336).
7. **Do no harm**: no right call becomes wrong and no confident error is added, or each change is listed. Right, then unsure
   (`low`), never confidently wrong.
8. **Report a missed criterion as written**; do not reword it.
9. **Test every rule** on a small synthetic fixture. Develop the LTR line on LTR_peel annotations only.

## Where to start

0.19: a census of the 0.18.0 release runs found that the integration already uses nearly everything its tested lines offer:
of the 599 development chromosome-runs without a right call, a line is right in 439, but a line whose own test passed in few
(the repeat-family window 147 times, 70 of them on calls in a terminal eighth, where it cannot see, and 66 within both
readouts' resolution; repeat density 13, and 2 in *S. pombe* where only Hi-C validated it; Hi-C 10; the AT trough and the
Rabl axis about none). What remains needs a better
line or more truth, not another rule over the same readouts: a calibrated family test (#76; 0.19 lets the family line act
where it agrees with repeat density on most chromosomes, `fam_rep_pair`), a second line for LTR cores alone (#79) and
for centromeres away from the main satellite (#78), and the leads of #45 (an array inside a core holding few of its
elements: tested in 0.19, two criteria missed) and #81 (#80 was decided and built in 0.20).

0.17: on the 22 genomes added in 0.17, scored after 0.16.1's rules were fixed, `medium` calls were right 74% of the time against
88% on the development genomes; their confident misses come from centromeres away from the genome's main satellite (#78) and
from CRM cores (#79, #46). 0.16.0: 2,309 of 2,624 chromosome-runs with truth right in the real arms (88.0%), 35 confidently
wrong. The largest headroom was in retrotransposon genomes from the FASTA alone, where the repeat-family window was right on 89
of the 110 `low` calls it contradicted but only flagged them; since 0.18 it replaces an unsure satellite call it contradicts
beyond both readouts' resolution, where its window holds a cluster and nothing else speaks to the call (#76: on the
development genomes 94 wrong calls became right and 2 right ones wrong; on the genomes added in 0.17, 11 and 0), and 77 calls
remain flagged beside their window, within that resolution (window right 64 times, call 13). Next come the competing
clusters (40 chromosome-runs where the second array is right) and yeasts' AT troughs, "right" only at the 250-kb tolerance
(#37). Confident misses: [benchmark.md](benchmark.md#every-confident-miss).

1. **#79, #46, #78**: confidence on genomes cenfuse was not developed on: a CRM core alone, and centromeres away from the
   genome's main satellite (Hi-C or methylation needed).
2. **#76, #27, #72**: retrotransposon centromeres: truth beyond *Solanum* where the repeat-family line passes and the calls are
   `low`; Hi-C settles them only where the library shows the centromeres (TS-60).
3. **#35**: the public truth sets.
4. **#32, #27**: `cis_end_pair` and `cis_trans_pair` are right on 4 of 4 in two genomes each (tomato, TS-60); a third genome
   with the case would let them make confident calls.
5. **#45**: which locus holds CENH3 where an array sits at the edge of a wide LTR core (0.19 tested a form that lowers such
   calls: 8 confident errors and 4 right calls lowered on the development genomes, one right call on the added ones; it missed
   two of its four criteria, and the numbers are in #45).
6. **#37, #38, #50**: the mammal misses (6 scored against other animals' ChIP or another caller).
7. **#74, #76**: the repeat lines' genome-wide sort after reading runs on one thread (the reading is parallel since 0.18).
8. **#63, #60, #65**: the remaining large functions; CI's first result.
9. **#81**: the family line tested against Hi-C (#80, confidence for a composition line alone, was decided and built in 0.20).

## All entries

Grouped by area below; each entry opens with its status.
- **Open:** 2, 6, 16, 27, 28, 38, 41, 42, 43, 45, 48, 49, 50, 51, 54, 55, 57, 61, 70, 71, 72, 77, 78, 79, 81, 82, 86, 87, 88, 89.
- **Partly done:** 1, 5, 8, 9, 10, 14, 15, 34, 35, 37, 39, 44, 46, 47, 52, 53, 56, 58, 60, 62, 63, 65, 66, 73, 76, 83, 84, 85.
- **Built, unchecked by truth:** 30, 31, 32, 68, 74. **Waiting for data:** 4, 13, 22, 29. **User's decision:** 7.
- **Tested, not adopted:** 3, 40, 67, 75 ([below](#tested-not-adopted)). **Closed:** 11, 12, 17-21, 23-26, 33, 36, 59, 64, 69, 80
  ([below](#closed-entries)).

## Benchmark, truth and validation

### 9. CENH3 truths for allopolyploids

Partly done. One allotetraploid has CENH3 truth on its own assembly, *Ae. geniculata* (Yunusbaev 2026, Table S2, Mb
resolution): 0.15 placed 0 of 14 from the FASTA (all `low`) and 13 of 14 with `tes/`, 1 confidently wrong (chr05U, #45).
- **Genomes added in 0.17** ([benchmark.md](benchmark.md#genomes-added-in-017)): four panel allotetraploids now have CENH3 ChIP
  on their own assembly. Cotton ZM113: 24 of 26 right from the FASTA (all `low`), 25 of 26 with `tes/` (1 confidently wrong,
  #78). *Brachypodium hybridum* and *Erianthus rockii*: 15 of 15 each, from the FASTA and with `tes/`. *N. benthamiana*: 10 of
  18, with 6 confidently wrong from the FASTA and 8 with `tes/`, on chromosomes whose centromere sits away from the genome's
  main satellite (#78), not from polyploidy.

### 34. The benchmark cannot be rerun from the repository

Partly done. In the repo: the truth manifest (`benchmark/truth.tsv`), the frozen scorer, the table chain (`benchmark/release.sh`)
and the controls (`cenfuse control`). Outside: each release's doc chain after the repo chain (v16 `bench/docs16.sh`: the genomes
added since 0.14, the tomatoes), the panel check (v14 `bench/polyeval.py`), the truth-making scripts (ChIP mapping, domain calls,
fetches), the analysis scripts the docs cite, and the misplaced-methylation control's generator (never found). Release runs replay
searches mostly made before 0.11 (#5); fresh runs equal the replays where tried (0.15: *V. dahliae*, *M. sympodialis*).
**Settle:** a clean checkout regenerates benchmark.md from the stored runs; a fresh run of every arm reproduces the published
counts or lists each difference.

### 35. Truth on disk or public, not yet used

Partly done (*Ae. geniculata*, *S. verrucosum* and 13 tomatoes scored since 0.14; 22 genomes added in 0.17,
`benchmark/truth_017.tsv`). Confirm each antibody and target first (the
horse CUT&Tag target and the pig antibody are unconfirmed); score with the frozen ChIP rule (#37). Sheep and goat CENP-A ChIP
gives no truth ([Tried and set aside](#tried-and-set-aside-not-in-designmd)).

| data | what it would test |
|---|---|
| tobacco (*N. tabacum*), eggplant CENH3 (accessions to find; *N. benthamiana* was added in 0.17) | CRM that is not centromeric (#46) |
| Grevy's zebra mEquGre1 (GCA_057876975.1; CENP-A ChIP SRR17956804, input SRR17956803, other animals; Cappelletti et al. 2022, 10.1093/molbev/msac162) | 13 of 23 centromeres satellite-free, several beside inactivated satellite centromeres: #78 in a mammal |
| Malayan tapir mTapInd1 (GCA_031878705.1, the paper's hap2; CENP-A ChIP SRR35264170, input SRR35264171, the assembled animal; Biundo et al. 2026, 10.1038/s42003-026-10612-2) | used: held out, scored once against the paper's centromeres, 21 of 25 right (#87) |
| *N. benthamiana* NbT2T Hi-C (GSA only, 180-250 GB) | the 8 chromosomes whose centromere sits away from the main satellite (#78) |
| *Leishmania major* KKT1 ChIP (ERR2030267, input ERR2030268) | no truth at 4-fold (1.5-2.7-fold at best, 10 M reads): kinetoplastid kinetochores need their own rule |
| wheat Chinese Spring (T2T GCA_040256815.2; ChIP SRR9089557/8, DRR821424/5) | a hexaploid; CRM plateaus (#45) |
| *Avena sterilis* (GWHERDU00000000; CRR1339975/6); *A. maroccana*, *A. atlantica*, *A. eriantha*, 'Starter' (CRA007177) | oat's non-centromeric satellite on every chromosome (#42); allopolyploids |
| 6 accessions of Shi et al. 2026, Supp Table 8, published without deposited ChIP | Solanaceae LTR rules (#46, #72), once how their centromeres were found is confirmed |
| 4 more soybean lines (ChiHei23, QiHuang34, ZH13, Williams82); the pan-centromere of 27 accessions (PNAS 2023, Dataset S1; 0.1-0.5-Mb resolution; needs each accession's 2020 pan-genome assembly) | CRM plateaus (#45); centromeres that move within a species (#31) |
| cattle CENP-A CUT&RUN and input (SRR28462359/8) | an all-acrocentric ruminant; the which-end rule (#15) |
| hoolock gibbon CENP-A CUT&RUN | the siamang's failure mode |
| siamang same-cell-line CENP-A DiMeLo-seq (bigWig, 15.1 GB) | the siamang's 2 confident disagreements; `low` references (#30) |
| horse: same-animal assembly (GCA_052323815.1), Hi-C (SRR36069624), CUT&Tag/ChIP with IgG (SRR36096936-9, PRJNA1248178); CENP-A ChIP of about 15 horses (96 runs) | horse chr11 (#50); the horse Hi-C that fails; centromere sliding |
| pig CENP-A ChIP and input of the assembly's breed, Duroc liver (DRR1139646-9; GSA PRJCA032804; antibody not stated) | pig's 3 confident misses (#37) |
| the repaired ape assemblies (56 centromeres misassembled in v2.1, with repair BEDs), both haplotypes | about twice the ape truth; misassembly as a positive control (#43) |
| HGSVC3 CDRs (67 genomes, 2,156 centromeres; Gao 2026; figshare 10.6084/m9.figshare.29921990) | the CpG line (#55) |
| holocentric CENH3: *R. breviuscula* ChIP (SRR27965399/8), *Chionographis japonica* (GSM7120336), *Luzula sylvatica* (358 domains); the last two added in 0.17 as controls, their domains not yet used | the satellite line on satellite holocentromeres (#44) |
| same-plant CHG with CENH3: *S. verrucosum* CPC54, potato DM FAST5 (about 625 GB), rice T2T-NIP modBAMs | the CHG line (#16) |
| Hi-C: *Chlorella* NS4-2 (CRR559578), the primary Bd21 library (CRR611509, 289 M pairs), deeper libraries for the shallow controls (#37) | Hi-C on LTR cores in an alga; the Rabl axis in a grass (#14) |

### 37. Scoring rules and controls to tighten

Partly done (0.14: call and domain widths and midpoint distances reported, `benchmark/precision.py`; the truth rule at 3×, 5× and
50-kb bins moves no outcome). Open:
- **The chance model** draws calls uniformly along the chromosome, optimistic where centromeres sit near a known end (goat, sheep,
  horse, mouse). Condition it on end distance.
- **250 kb without Hi-C** for fungi and *Plasmodium*, whose centromeres span 1-100 kb: *S. cerevisiae*'s AT troughs are "right" on 12
  of 16 that way and overlap on 2. Score small genomes without Hi-C at a fine fixed tolerance. Barley is scored at 8 Mb without Hi-C.
- **Weak truth.** Pig and horse ChIP come from other animals; pig's 3 confident misses lie where that ChIP's second peak (3.0-4.4×)
  falls, and the karyotype agrees with the calls (chr11 bi-armed but its domain at CI 0.002; chr17 acrocentric but at CI 0.24).
  Siamang, sheep, goat, rhesus and giraffe are scored against another caller. Bornean orangutan CM054652.2 may be
  haplotype-specific (#38); *N. crassa* LG VI carries an inversion (Galazka 2016); *C. tropicalis* CENP-A comes from an older
  assembly; *V. dahliae*'s authors inferred its centromeres from this Hi-C; *C. neoformans* counts twice in the calibration. The
  ChIP truth rule (100-kb bins, ≥ 4×) has no stated reason for either number; in cucumber 1 of 7 chromosomes passes it.
- **Shallow controls** (library prefixes): *R. breviuscula* 3.3 M pairs, *B. mori* 5.9 M, *Ae. tauschii* 0.84 M (another
  accession), sorghum 3.9 M, mouse 15.7 M; "no holocentric genome passes" rests on them (#51). Deeper: *B. mori* SRR25988387 (369
  M), *R. breviuscula* SRR17429201 (863 M), soybean SRR37686999 (415 M), *B. rapa* CC1 SRR8633037 (368 M), Col-0 SRR2626163 (143 M).
- **Attribution** (user's decision): benchmark.md credits the ape CDRs to Logsdon et al. 2024; the development notes record an
  unpublished curated set (v1.3, "contact the lab before publication"), and the ape DiMeLo-seq and CUT&RUN tracks as unpublished.
- **Small genomes added in 0.17** are scored within 25 kb (fixed before any of their runs was scored); the development fungi
  stay at 250 kb so that releases compare. **Wide calls.** A call is right however wide it is: *Populus euphratica*'s FASTA
  calls span 5-12 Mb (19 of 19 right, a chance of 44% per chromosome), donkey chr1's 52.7 Mb (26%). Report width and chance
  beside each outcome, not only pooled.
- **Settle:** each scorer change reported beside the old numbers for one release; no README claim rests on overlap alone (an animal
  call is about ten times its CENP-A domain).

### 68. Homoeolog agreement on the polyploid panel

Built in 0.15 as a check, no truth. Each of the 106 allotetraploids is replayed from classify; a call lifted through the
collinear anchors agrees when it lies within 5% of the chromosome of its homoeolog's (v14 `bench/polyeval.py`). 0.15's rules: 663
of 1,103 pairs agree over 105 species (0.14: 657). It stopped a 0.15 rule that let a signature with unspecific cores decide in
*Arachis* (11.6-fold seed, 1.5-fold cores; agreement on the changed pairs 11 → 2 of 14), and three 0.16 candidates (#45, #74,
#76). A disagreement can be a right call on an evolutionarily new centromere. **Settle:** agreement calibrated against CENH3 on
one panel species (#9).

### 79. How far confidence holds on genomes cenfuse was not developed on

Open (0.17). 0.16.1's rules were fixed before the 22 genomes added in 0.17 were scored
([benchmark.md](benchmark.md#genomes-added-in-017)). On the 17 with truth, each with its run with the most inputs, 0.16.1's
`high` calls were right 104 of 110 times (95%), `medium` 23 of 31 (74%) and `low` 57 of 83 (69%), against 453 of 459, 137 of 155
and 149 of 197 on the development genomes. Most confident misses come from centromeres away from the genome's main satellite
(#78) and from `medium` calls on an LTR core alone.
- **An LTR core alone** (`support` te, always `medium`): right on 107 of 126 such calls in the 0.16.1 release (Tekay 81 of 99,
  CRM 21 of 22, Osser 5 of 5; 112 of the 126 in *Solanum*) and on 19 of 29 on the new genomes, all CRM (pepper 14 of 22,
  *Populus euphratica* 3 of 3, *O. australiensis* 2 of 2, *Sesbania* 0 of 2). Registered beforehand: below 80% across at least 3
  lineages held out from it (5 of 7; pepper was its basis), the property that best separated right from wrong calls in the
  development genomes was to be checked on the new ones. That property, a satellite array elsewhere on the chromosome
  (`satellite_away_from_core`: 32 of 41 right against 75 of 85), does not hold there (13 of 20 against 6 of 9; pepper reversed).
  No rule. CRM's standing (#46) is the clearest suspect: 21 of 22 in development, 19 of 29 here; but holding CRM to the other
  lineages' 10-fold would also send pepper's 14 right core calls back to its wrong satellite calls (1 of 12 right from the
  FASTA).
- **Approach.** A calibration that does not come from the genomes the rules were made with: leave one lineage out over the
  development benchmark and report it beside each level. The CRM core's own enrichment does not separate right from wrong core
  calls (pepper: wrong cores 4.0-18.1-fold on their chromosomes, right ones 3.5-12.4; *O. australiensis*'s two right cores 2.9
  and 4.4), so weighing CRM by its core fold (#46) would not fix pepper; Hi-C does (pepper with `tes/` and Hi-C: 11 and 12 of
  12). A second line, not a stricter LTR rule, is what the data point to.
- **Checked in 0.19, no rule.** *Core age:* the signature's copies inside each core against the same families' copies elsewhere
  on its chromosome (one-sided Mann-Whitney, P ≤ 0.01): where young copies concentrate in the cores genome-wide (the premise
  of `ageline`), CRM cores were right 167 of 174 times when young and 62 of 73 otherwise, but pepper's wrong cores are as
  young as its right ones (CRM LTR-core-alone calls where the premise holds, one per chromosome from its `tes/`-only run:
  young 14 of 18 right, not young 4 of 9). *The FASTA's family window* (the
  same genome's FASTA-only run): where it lies beyond both readouts' resolution from an LTR-core-alone call, the core was wrong
  4 of 4 times (*Capsicum* Zunla-1 Chr08, LA1777, both *Sesbania*); where it agrees, 90 of 107 right. A lead: the family line
  does not run where calls are confident, and its test may not oppose a call.
- **Settle:** `medium` on the added genomes as reliable as on the development genomes (88%), with no right confident call lost
  on either. **Code:** `sat/signature.py`, `sat/centromere.py`, `fuse.py` (`_confidence`).

### 87. The Malayan tapir, a held-out mammal

Open. Held out (user's decision, 2026-12-09, the one exception to rule 4). It was scored once and is never tuned against. Each
idea below comes from this one genome, so it is built and tested on the development genomes (rules 1-3), never on the tapir, which
is rescored only to report a release.
- **0.20, the release report.** Run once more from its stored 0.19.3 run and scored the same way: 21 of 25 right, as before. Two
  right `low` calls (CM062938.1, CM062939.1) rose to `medium` by the CpG rule (`cpg_dip`): 13 `high`, 7 `medium`, 1 `low`. The two
  wrong `low` calls were not raised and no call moved.
- **Run and truth.** cenfuse 0.19.3 on the VGP assembly GCA_031878705.1 (NCBI's mTapInd1 hap1, the paper's hap2, 26 chromosomes),
  with HiFi 5mC (reads mapped to both haplotypes, then split), the VGP Dovetail Hi-C and LTR_peel. The truth is the paper's own
  centromeres (Biundo et al. 2026, Commun Biol, 10.1038/s42003-026-10612-2, Supplementary Data 3 and 4), from CENP-A ChIP of the
  assembled animal mapped to both haplotypes. It is the span of the arrays marked centromeric, or this homolog's SNV-phased
  satellite-free domain, on 25 chromosomes. TIN9 has none, its active array falling in an assembly gap on this haplotype. Rule
  `overlap`, fixed before the calls were seen (outside the repository, methbench `truth/published/mTapInd1.paper.bed`). The frozen
  ChIP rule gives truth on only 3 chromosomes, because CENP-A reads spread over 22 near-identical TINSat1 arrays (as for *B. rapa*
  TU1 and CX1).
- **Score.** 21 of 25 right (13 `high`, 5 `medium`, 3 `low`, 1.0 expected by chance), no confident error, all from the satellite
  line. Right on 21 of the 22 satellite centromeres, 0 of the 3 satellite-free ones. Hi-C failed its gate (0 of 14 references) and
  the CpG gate passed. Right calls are 0.07-5.7 Mb wide (median 1.3 Mb), mostly the whole array.
- **Competing arrays are ranked by satellite bp alone.** Six chromosomes carry non-centromeric TINSat1 arrays as similar to the
  centromeric ones as those are to each other, which the paper reads as possible relics of ancestral centromeres inactivated by
  the karyotype's fusions (TIN5, 11, 12, 24 long, TIN22 and 25 short). cenfuse chose the active array on all six. On three the
  relic held at least half the call's satellite (`competing_cluster`), so the right call stayed `low`: TIN11 (CM062925.1, 626
  against 442 kb), TIN22 (CM062938.1, 73 against 46 kb) and TIN24 (CM062939.1, 1,726 against 1,687 kb, a 2% margin). On TIN21
  (CM062936.1) the active array lost. It is 22 kb, 0.1 Mb from the telomere, with CENP-A running past it into unique DNA, and a
  methylated copy 0.8 Mb in won with 24.3 against 21.6 kb (the two look like one 0.9-Mb duplication). `satellite_call` sorts
  clusters by union bp and nothing else. `near_end` is only a flag, set after the choice, and on these four chromosomes it changed
  no confidence. So no end rule helps here: preferring the terminal cluster would fix TIN21 and flip TIN11, TIN22 and probably
  TIN24.
- **The CpG track tells every one of these pairs apart, but the CpG line never compares them.** True against false cluster: TIN21
  median methylation 0.02 against 0.66, TIN22 0.01 against 0.68, deepest dip over background TIN24 0.10 against 0.81 and TIN11
  0.19 against 0.90 (`work/cpg/*.pkl`). The line tests only the call, needs 10 array bins with data (TIN21's call has 5) and looks
  elsewhere (`cpg_elsewhere`) only for a dipless call. **Idea.** Let CpG judge the two clusters of a `competing_cluster` pair,
  small arrays included, first as a confidence check (a right `low` call whose rival is fully methylated), then as a tiebreak.
  Choosing among all arrays was rejected (the most prominent valley across clusters took the wrong cluster on 8-10 of 25 ape
  chromosomes, design.md, Choices tested and rejected), so the test is narrower, the top two clusters only, where one is
  hypomethylated as a whole and the other is not. #38, #41, #55.
- **Satellite-free centromeres, 0 of 3.** TIN4 (CM062932.1) and TIN15 (CM062931.1) have no TINSat1 array and got no call, their
  only candidate being an unsupported long-unit array (`long_unit_unsupported`). TIN18 (CM062930.1) got a `low` call 2 Mb away
  (76.5-82.6 Mb) on chains of partial copies of a 1-kb repeat (`partial_chain`, `diffuse`). No confident error, as on the donkey
  (#50). Leads:
  - *Seed satellite.* TIN18's 70-kb domain holds that chromosome's only copies of the genome's centromeric family. cenfuse
    annotated them (sat01, 7.1 kb at 74.34 Mb and 3.6 kb at 74.50 Mb, the domain's two edges) but called the 1-kb chains. The
    paper reads such tracts, here and on two zebras' X, as the first seeds of satellite expansion. A chromosome with no array of
    the genome's centromeric family, but a few kb of it in one place, may mark a young centromere. One case only, since TIN4's and
    TIN15's few copies lie away from their domains. Check on the donkey and Grevy's zebra (#35).
  - *Hi-C near misses are not evidence here.* TIN4's de novo Hi-C peak lay 50 kb from its domain (`high`) and TIN18's align core
    touched its own. But de novo and anchored peaks each came within 0.5 Mb of the truth on only 3 of 25 chromosomes, and no two
    Hi-C lines agreed beyond chance (`line_tests.tsv`). They do not justify a role for failed Hi-C by themselves. The gap-rank
    test of #50 would need its own P here.
  - *Orthologous hotspots.* TIN4's domain sits at the position orthologous to horse chr11's satellite-free centromere (the
    benchmark's horse truth), and donkey chr8's CENP-A-bound duplications lie in the region orthologous to the interval between
    TIN15's two domains. Three lineages made satellite-free centromeres independently at the same places, so a related genome's
    centromere could nominate a region on a chromosome without a sequence call (#84). The benchmark's horse and donkey, and
    Grevy's zebra (#35), can test it.
  - *What the domains look like* (the paper): 70-370 kb, often a major and a minor CENP-A peak about 50 kb apart, enriched in LTR
    elements and poor in SINEs. The LTR line gave no core on any tapir chromosome.
- **Homologs with different centromeres.** TIN15's two homologs carry CENP-A 3.7 Mb apart (23.73-24.09 Mb for this homolog,
  27.69-27.98 Mb for the other, in this assembly's coordinates), and the paper finds homolog differences at several satellite
  centromeres too. The 5mC reads were mapped to both haplotypes, so CpG mostly reads this homolog, but the Hi-C was mapped to this
  haplotype alone and mixes both. Where both haplotypes are assembled, map Hi-C to both as well and report per-homolog evidence.
  The truth keeps this homolog's domain only.
- **A centromere lost to an assembly gap.** On this haplotype TIN9 (CM062923.1) keeps only a 230-kb pericentromeric TINSat1 array
  without CENP-A, and the paper puts the domain in a local gap. cenfuse called that array `high` (90.55-90.78 Mb). The
  array starts 1 bp after a 200-bp gap (90,551,686-90,551,886), so `call_gaps` is 0 and nothing marks the call. It is probably the
  right locus, but its kinetochore is not in the assembly. A gap abutting the call's array is one of #43's signs of an incomplete
  centromere. TIN9 is not scored.
- **Kinetochore placement inside arrays.** Overlap with whole arrays cannot test where in the array a call puts the kinetochore.
  The paper finds CENP-A on each array's most homogeneous repeats, as in primates. Against the ChIP's own domains inside the
  arrays (methbench domain rule, 10-kb bins), the CpG kinetochore overlapped on 4 of 6 chromosomes (TIN1, TIN16, TIN22, TIN24,
  though TIN22's array is only 73 kb) and lay 30 and 75 kb away on TIN23 and X. On TIN20 it sat on the ChIP's top bin inside the
  array (0.7 Mb). A first check of #55 outside primates. A diploid ChIP remap (methbench `CHIP_DIP`) would sharpen it.
- **The centromeric family is read at a sub-period.** The seed search found TINSat1's 646-bp unit (sat15_646, 99% identical to the
  paper's consensus, the largest genome span of any family, 28.8 Mb), but annotation kept none of its 147,400 hits, and the arrays
  went to sat01_228, a 228-bp family matching parts of TINSat1 at 77-83% (`annotate/*.search_cost.tsv`). Placement did not suffer,
  but monomer-level readouts (HOR units, identity, a homogeneity profile for the item above) see the subunit. Find the rule that
  drops a full-length family for its subunit, and whether it does so in development genomes.
- **CENP-B boxes do not mark centromeres here.** They are absent from TINSat1, TINSat2 and the satellite-free domains. Only TIN9's
  arrays carry them (167 and 210 per haplotype), and only TIN9's primary constriction labels with anti-CENP-B. The CENP-B-box
  feature floated in #38 (from mouse) would not carry to this genome.
- **Hi-C sees nothing here.** The gate failed (0 of 14), four anchored peaks sat at chromosome ends (`telomeric`), and no Hi-C
  line agreed with the satellite line beyond chance. The 22 centromeric arrays are near-identical TINSat1, so contacts in them map
  at MAPQ 0 (#49).
- **Settle:** each idea passes on the development genomes under rules 1-9. The tapir is then rescored to report, and its 21 right
  calls stay right. **Code:** `sat/centromere.py` (`satellite_call`, `finalize`), `sat/classify.py` (`make_clusters`),
  `sat/annotate.py`, `cdr.py` (`assess`, `elsewhere`, `MIN_BINS`), `fuse.py` (`decide`), `interpret.py`.

### 88. *Xenopus tropicalis* and the Japanese quail, two more held-out genomes

Open. Held out (user's decision, 2026-12-11), like the tapir (#87). Each was scored once and is never tuned against. Each idea
below comes from one genome, so it is built and tested on the development genomes (rules 1-3), and these two are rescored only
to report a release. Scores and the per-chromosome story: [benchmark.md](benchmark.md#held-out-genomes).
- **0.20, the release report.** Each was run once more from its stored 0.19.3 run: both call tables are identical to 0.19.3's.
- **Runs.** cenfuse 0.19.3 with the VGP batch's scripts and frozen code, LTR_peel `tes/` and Hi-C of the assembled individual.
  No gene models, and no 5mC (the frog's long reads are RS II CLR, the quail's HiFi was deposited as consensus FASTA and its
  Nanopore reads as plain FASTQ). *X. tropicalis* v10 (GCA_000004195.4, 10 chromosomes; 60 M Hi-C pairs, SRR10427762,
  SRR10427763, SRR10427784). Japanese quail (GCA_061083535.1, 40 chromosomes with W and Z; 300 M pairs, SRR37367063).
- **Truth, frog.** Bredeson et al. 2024 (Nat Commun, 10.1038/s41467-023-43012-9), Supplementary Table 12: one array of the
  205-bp centromeric repeat per chromosome, 41-259 kb, 17-27-fold enriched in CENP-A ChIP (Table 13). Each span is a 205/206-bp
  tandem array on this FASTA. Rule `overlap`, fixed before cenfuse ran (methbench `truth/published/GCA_000004195.4.paper.bed`).
- **Truth, quail.** CENP-A CUT&Tag with an IgG control (PRJNA1414791, SRR38241779 and SRR38241778, about 16 M and 33 M read
  pairs; one replicate, antibody not stated), mapped to this assembly with methbench's `index.sh` and `chip.sh`. The frozen ChIP
  rule (`truth_chip.py`, top 100-kb bin at least 4-fold) gave truth on 5 of 40 chromosomes. Before any cenfuse output existed, a
  second rule replaced it (`scripts/truth_dominant.py`, with tests). The top 100-kb CENP-A/IgG bin (input-normalized, low-input
  bins masked) counts when it is at least 2-fold and at least 1.5 times the best bin more than 1 Mb away, and the span is the
  run of 100-kb bins around it at half the top or more. On the tapir's ChIP against the tapir's paper truth, a dominance of 1.5
  kept 15 chromosomes, all right (1.0 kept 25, 22 right; 2.0 kept 9, all right). On the quail it gives 33 of 40 (none on chr1,
  2, 4, 29 and the dot chromosomes 16, 32 and 37), spans of about 0.1 Mb, each on a tandem-repeat-rich span. The 4-fold rule's 5
  chromosomes are scored as a second check (3 of 5). The quail paper (Liu et al. 2026, Cell Reports,
  10.1016/j.celrep.2026.118099) was not open, so its own calls were not used.
- **Frog: the centromeric family loses on bp.** The 205-bp family (sat25_206) has prevalence 1.000, concentration 1.000 and a
  locus fold of 1,822, one compact cluster per chromosome and 98.5% of its 761 kb inside the truth. The 113-bp family it lost to
  (sat01_113, 18.8 Mb in 25,644 arrays) has concentration 0.517, just over the 0.5 cut, and a locus fold of 2.9. Its main
  clusters, 13-31 Mb wide near one end of each chromosome, became the calls. Clusters are ranked by satellite bp, so the 205-bp
  family is "never the main or co-located cluster on a chromosome" (`sat/classify.py`). The same ranking cost the tapir's TIN21
  (#87), and it is the question of the 40 competing-cluster chromosome-runs where the second array is right (#38). **Idea.**
  Weigh a candidate family's compactness (concentration, locus fold) beside its bp, when choosing the genome's centromeric
  family and a chromosome's main cluster. Check first that no right call is lost where the bp-dominant family is right and
  diffuse.
- **Frog: Hi-C anchored on the chosen family is not independent of it.** The 8 wrong `medium` calls rest on the satellite line
  and the Hi-C anchored on that line's family, the one pair of lines that agree only with each other (7 of 10). The anchored
  peaks lie a median 96 Mb from the truth. The lines that do not use the family agree with one another beyond chance (alignment
  with prior-free Hi-C 7 of 10, with the LTR line 5 of 7, with the repeat line 6 of 10) and lie near the truth (LTR core on 6 of
  7 chromosomes with a core, prior-free Hi-C peak a median 2.4 Mb away). The gates saw nothing wrong (Hi-C gate passed on all
  10, alignment gate passed, Rabl axis detected). **Idea.** Treat the split in `line_tests.tsv`, where two groups of lines each
  agree beyond chance within the group and never across, as evidence against a confident call, or count anchored Hi-C as support
  only where the prior-free peak and the alignment line do not place the centromere elsewhere beyond their resolution. Measure
  on the development genomes with Hi-C how often such a split sits under a right `medium` or `high` call.
- **Frog: the LTR core was right and only flagged.** A chromovirus core (`chromo-outgroup`) overlapped the true array on Chr1,
  2, 4, 5, 6 and 7 and lay 0.18 Mb from it on Chr9, and 3.5% of the 205-bp family lies inside elements of that clade. The
  satellite calls carry `te_discordant` and kept `medium`. A discordant core that the family-free Hi-C and alignment lines also
  support is the case for lowering the satellite call. #46, #79.
- **Quail: telocentric centromeres in the end zone.** On chr3, 5, 7, 8, 9 and 10, CENP-A sits 0.5-2.2 Mb from an end on a
  1,015-bp family (sat02_1015, 22.6 Mb, concentration 0.999), which `sat/classify.py` set aside as `subtelomeric` (`subtel_frac`
  0.73). With no gene models, `terminal_bp` takes the terminal 5% of each chromosome (`subtel_frac_len`, 5.2 Mb on chr3) as
  subtelomere, and every one of these centromeres falls in it. The calls went to neighboring 286-bp arrays 0.13-0.96 Mb away.
  The code already rejects one-end against both-ends as a test (rice TrsC sits at one end), and with gene models the subtelomere
  ends at the outermost gene, which a gene-bearing telocentric arm would move past the centromere. **Idea.** Give the VGP runs
  gene models (miniprot from a related proteome, as LTR_peel already runs), and check how the FASTA-only runs of the mouse and
  chicken, whose telocentric chromosomes pose the same case, classify their centromeric families. Tried on
  all VGP runs: #89.
- **Quail: the other misses.** On chr15, 21 and 36 the call took a 33-bp cluster (sat06_33) 4.7-7.3 Mb from CENP-A, which sits
  on 41-bp (sat03_41) or 31-bp (sat07_31) arrays, the families cenfuse did call centromeric (on 17 and 4 chromosomes). On W the
  call took a 291-bp cluster 6.4 Mb away. Z's CENP-A sits on a 1,907-bp family set aside as `dispersed` (concentration 0.38),
  and the call is 19 Mb away.
- **Quail: Hi-C failed.** The gate failed on 37 of 40 chromosomes and no architecture was found, with 300 M pairs from the
  assembled bird. The 41- and 31-bp families total about 19 and 17 Mb, in arrays up to 0.3 and 1.2 Mb, so contacts in them may
  map at MAPQ 0, as in the tapir (#49). Not checked.
- **Quail: annotate memory grows with threads.** The satellite annotate stage ran out of memory at 20 threads (38 GB) and 36
  threads (70 GB), and finished at 12 threads (41 GB peak, 46 min, all stages). `search_genome` submits every (chunk x model)
  job at once in chunk order, so the ~35 models search the same 2-Mb chunk together, and on chunks full of 41- and 31-bp arrays
  each search probably holds many hits. Across 428 finished VGP runs, peak memory tracked genome size, not thread count.
  **Idea.** Bound the searches in flight on one chunk, or size threads from free memory, so that `-t` cannot exceed a node's
  memory. The VGP batch now caps threads with a per-genome file. Raw hits kept to the end: #61.
- **Settle:** each idea passes on the development genomes under rules 1-9. Then the frog and the quail are rescored to report,
  and the quail's 22 right calls stay right. **Code:** `sat/classify.py` (family roles, `terminal_bp`, `end_zone`),
  `sat/centromere.py` (`satellite_call`), `fuse.py` (`decide`, `_confidence`), `sat/annotate.py` (`search_genome`),
  `interpret.py`.

## Satellites

### 1. Calls on chains of partial copies

Partly done. A family can concentrate at one place without being tandem (under half its bp in tandem, under half in whole-unit
hits): a chain of pieces of a longer repeat, usually a retrotransposon (*Glycine dolichocarpa*: 44 whole hits of 25,732, 65% inside
SIRE; 10-Mb calls). Such calls are `partial_chain` (design.md), a cap that rests on a principle, not on truth. On the panel 41 such
families in 29 species carry 409 of 2,355 calls. No benchmark genome has a dominant chain; its chain calls were 29 right, 4 wrong
of 33 with truth (0.12), `chain_to_core` 7 of 7; *Ae. geniculata* with `tes/` elects a 1,216-bp chain family inside CRM cores (13
of 14 right, none `high`). Never measured: whether short (< 1 kb) single-sequence families lose diverged copies (`min_hmm_seqs` 20).
**Settle:** CENH3 for a genome whose chain dominates without a CRM core (6 cotton species: 23-26 of 26 chromosomes). **Code:**
`sat/classify.py` (roles, LOCUS_FOLD), `sat/centromere.py` (`partial_chain`, `chain_to_core`).

### 2. The 40-family cap

Open. At most 40 clusters per complex are modeled; the dropped ones are listed (`satellite/dropped_clusters.tsv`). Over 71 runs that
dropped any: 2,376 clusters, 1,553 on one chromosome; only 4 reach 20 kb on a chromosome without a call (all *B. carinata*), 349 lie
on a chromosome with a `low` call. No case yet where the cap costs a centromere. Changing the family set is not neutral: overlapping
hits go to the higher-scoring family (`resolve_overlaps`). **Settle:** *B. carinata* without the cap (roles, main families,
arrays, calls); if a genome shows a cost, a budget priced from `search_cost.tsv` instead of a count. **Code:** `sat/families.py`
(`max_families`).

### 38. Which array holds the kinetochore

Open. Where a chromosome holds several candidate arrays, the sequence line takes the largest cluster; no tested line can choose
another.
- **Bornean orangutan CM054652.2** (`high`, 14.3 Mb off; the only confident ape miss): CENP-A on 4 small alpha-satellite arrays (73
  kb), the call on a 3.4-Mb cluster. Hi-C's peak lies 0.26 Mb from the CDR but is `low` (1 of 3 engine tests) and cannot oppose
  `high`; the called array dips in CpG too. The truth may be haplotype-specific (CenSat v2.0 marks the called array active; the CDR
  region was redrawn in 2025; hap2's DiMeLo-seq shows CENP-A at both sites).
- **Bonobo CM055489.2** (`low`, wrong): the true array is the reported competing cluster, but only a strong Hi-C peak may choose it
  (of the two weaker peaks that rule kept out, this one would have been right and CHM13 chr21's wrong).
- **Mouse**: the AT trough chooses the minor satellite (`at_chose_alt`, 18 of 20 from the FASTA, `low`; #70), a rule shaped on mouse
  alone. Chr2, 5 and 14 share one byte-identical end (9,259-807,536).
- **Malayan tapir** (#87, held out): TIN21's 22-kb active array lost to a methylated copy 0.8 Mb in by 2.7 kb of satellite.
  Its CpG track separates that pair and three right `low` calls from their rivals, but the CpG line never compares two clusters.
- **Approach.** Settle the orangutan truth (2025 CDR, CenSat v2.0, both haplotypes). A second line for a weak Hi-C peak against
  `high` (a CpG dip at the peak; CpG alone chose badly: design.md, Choices tested and rejected). For two satellites at one end, a
  sequence feature of the CENP-A satellite (CENP-B boxes in mouse; an idea).
- **Settle:** the orangutan, bonobo and mouse calls; no right ape call lost; CHM13 chr21 stays right. **Code:** `sat/centromere.py`
  (`satellite_call`, `rival_bp`), `fuse.py` (`hic_chose_alt`, `hic_alt_ambiguous`), `cdr.py`.

### 39. Satellite arrays below the engine's absolute sizes

Partly done. One prior, S_MIN = 20 kb, scales the satellite engine's size rules in every genome (the "prior" fields of
`sat/params.py`, 5 kb to 5 Mb), and units under 30 bp or over 30 kb are not searched (`min_period`, `LU_MAX_UNIT`), so the
satellite line places 0 of 14 *C. neoformans*, 0 of 8 *V. dahliae*, 0 of 21 *Z. tritici*. Since 0.16 the repeat-density line
places the first two from the FASTA (#74). In 0.10.1's comparison (readouts picked by the truth) TRASH2 placed 7 of 14 *C.
neoformans* with 0 wrong and satellome's largest tandem region 10 of 14 *C. neoformans* and 7 of 8 *V. dahliae*. **Approach.** A
family-free tandem readout tested like the AT troughs (each chromosome's densest tandem region, accepted where the N densest fall
one per chromosome beyond chance). **Settle:** *Z. tritici* placed; no change where satellites are large; shuffled and holocentric
genomes fail. **Code:** `sat/params.py`, `atline.py`, `sat/karyotype.py`.

### 41. Right calls held at low by the honesty cap

Open. Where no family dominates, every satellite call is `low`, even when mostly right: chicken 27 of 33 (chromosome-specific
satellites), moss 16 of 26 from the FASTA, *Chlamydomonas* 6 of 17. Lifting the cap where the one-per-chromosome test passes was
rejected (chicken +27 right, +5 wrong; pig 8 and 9). Dominance itself is unstable (a fresh 0.8 run split pig's satellites
differently: FASTA-only pig 13 → 8 of 17), and nothing measures how far a small change of the family set moves it. A bird lead: 22
of chicken's 50 interstitial telomeric arrays lie within 100 kb of a CENP-A window (1.4 expected, P 4e-21; Huang 2023); as a line
only chicken beats chance (6 right, 0 wrong), so it needs a second bird T2T genome. **Settle:** a stability test of dominance
(resampled seeds, families pooled by kind); chicken's right calls rise and no wrong one does. **Code:** `sat/centromere.py`
(`no_dominant_satellite`), `telomere.py`.

### 42. The one-per-chromosome test near its level

Open. The test passes on any family that happens to lie once per chromosome (design.md, Known risks), and genomes near its level flip:
- **Potato** fails from the FASTA (7 of 12, P 0.87) but passes with `genes/` (10 of 12, P 0.044), whose gene veto changes the family
  set, so two wrong calls become confident (chr04 3.4 Mb off, chr08 1.7 Mb off): an input that should only help adds 2 errors.
- ***S. chilense*** passes (10 of 12, P 0.045) on mostly non-centromeric arrays; only the honesty cap keeps its calls `low`.
- **Oat**: a 335-360-bp family on every chromosome is not centromeric yet would pass (#35).
- **Siamang** fails (18 of 26, P 0.2): its arrays form two clusters over 500 kb apart on 8 chromosomes.
- **Few chromosomes**: no power at 4 or fewer; the acrocentric test needs about 16; no small acrocentric karyotype tried.
- **Approach.** Report the test's P beside each call that depends on it; measure how the outcome moves with the family set (with and
  without the gene veto; families pooled by kind). **Settle:** no confident error in potato with `genes/`; oat's FASTA-only calls
  against CENH3. **Code:** `sat/karyotype.py`, `sat/genomes.py` (the gene veto).
- **Six chromosomes** (*Sesbania bispinosa*, 0.17): one 139-bp family lies on every chromosome and is centromeric on all 6, but
  two chromosomes hold a second large array, so the 6 largest clusters fall on 4 chromosomes (null 4, P 0.71) and every call is
  capped `low` (6 of 6 right in both lines). With 6 chromosomes even 5 of 6 gives P of about 0.2: the test cannot pass a small
  karyotype unless every chromosome is perfect. With `tes/`, weak CRM cores then replace 3 right `low` calls (SbTA02 chr1 and
  chr5, SbSA44 chr1; #46).

### 43. Assemblies that lack or misassemble the centromeric array

Open. Where the array is missing, a non-centromeric satellite elsewhere can be called with confidence (*B. napus* A06/A09, `high`);
gaps are reported (`call_gaps`) but change nothing. The 56 ape centromeres misassembled in NCBI v2.1, excluded from the truth and
with published repair intervals, are free positive controls. A collapsed array makes spanning pairs farther apart than their
coordinates, mimicking the cis dip (#29); mouse chr2, 5 and 14 share one templated end (#38). **Approach.** Report per call what an
incomplete centromere looks like (a gap in or beside the call, a short array, a call away from its karyotype position).
The Malayan tapir's TIN9 (#87) is a case: a `high` call on a pericentromeric array that starts 1 bp after a gap, its CENP-A
array unassembled. **Settle:** the ape repairs flagged; T2T assemblies not. **Code:** `morphology.py`, `interpret.py`.

### 44. Holocentric genomes: one low call per chromosome

Partly done. Holocentric genomes get no confident call (0 of 196 chromosome-runs) but still one `low` "centromere" per chromosome.
Since 0.16 the report says when no call is confident and no line passed a genome-level test; nothing yet says the genome may be
holocentric. A flag from `no_dominant_satellite` was rejected (it fires on 25 of 26 siamang and 25 of 32 EquCab3 calls too); the
one-per-chromosome test fails there (P 0.13-0.73) and in many monocentric genomes. Never scored: the satellite line on satellite
holocentromeres (*R. breviuscula*, *Chionographis japonica*, *Luzula sylvatica*: #35). An LTR signature can form at the ends (*R.
breviuscula*: Athila, 5.8-fold, cores within 1 Mb of an end on 4 of 5): a non-CRM signature above 10-fold or a CRM seed would place
calls at the ends from `tes/` alone. **Approach.** Several independent signs, each tested on the three genomes with CENH3: no
dominant satellite, a failed one-per-chromosome test, Hi-C's holocentric signature, CENH3-domain-like arrays along the chromosome.
- **Five more holocentric controls** (0.17, [benchmark.md](benchmark.md#genomes-added-in-017)): *Chionographis japonica*, whose
  CENH3 sits on Mb-scale satellite arrays, *Luzula sylvatica*, on satellite arrays of about 100-200 kb and satellite-free
  domains, *Leptidea sinapis*, *Ascaris suum* (germline) and *Cuscuta epithymum*: no confident call on 97 chromosome-runs. The
  satellite line on *Chionographis* and *Luzula* stays `low` (12 and 6 calls). The repeat-family test passes in *Leptidea* (the
  16 calls it places are `low`), so a pass does not rule out holocentry.

### 78. Centromeres away from the genome's main satellite

Open (0.17). In *N. benthamiana* (NbT2T, CENH3 ChIP of the assembled line; [benchmark.md](benchmark.md#genomes-added-in-017))
CENH3 sits on arrays of the 43-bp satellite, the genome's main centromeric family, on 8 of 18 chromosomes. On the other 10 it
sits on other satellites (a 181-bp array on chr4, 143 kb inside the CENH3 domain; a 1-kb-unit array on chr11, 93 kb; a 31-bp
array on chr15, 39 kb) or on at most 5 kb of any satellite (chr6, 7, 10, 12, 13, 14, 19). cenfuse calls arrays of the main
families, right on chr7 and chr14 (an array within 1 Mb) and wrong on the other 8: confidently on 6 chromosomes from the FASTA
and on 8 with `tes/`, 14 of the 29 confident misses on the genomes added in 0.17. On 5 of the 8 (chr4, 6, 10, 11, 19) the called
arrays are of the 43-bp satellite, and the CRM signature (55-fold) sits with them, so the two lines agree on the wrong place
(#46); on 3 (chr12, 13, 15) they are of 164- and 87-bp families. A rule that prefers the genome's dominant family cannot see a
centromere on a minor one or on none. Cotton CM104175.1 is a related case: satellite, CRM core and both Hi-C readouts place it
4.2 Mb from the line's CENH3 domain (86.8-fold), `high` with Hi-C.
- **Approach.** A line that reads function rather than sequence: Hi-C where its tests pass (NbT2T's Hi-C is in GSA only, 180-250
  GB), or CpG or CHG methylation of the same plant (#16). Checked in 0.19 from the FASTA: nothing in the satellite summary
  separates the right calls from the wrong ones (main-family bp, cluster size, monomer identity to the family model 0.835-0.925,
  HOR fraction, spacing); chr4 and chr10 carry 1.9-Mb arrays of the 43-bp family like the right chr8, chr14 and chr17, and
  the most model-like array of each chromosome lies within 1 Mb of CENH3 no more often than the largest (8 of 13 each).
- **Settle:** no confident call on those 8 *N. benthamiana* chromosomes, and no right satellite call of the development
  benchmark lost. **Code:** `sat/centromere.py`, `fuse.py`.

### 89. Gene models drop near-end centromeric families in vertebrates

Open. The VGP batch (586 vertebrate genomes, 0.19.3, 2026-12) ran every genome without gene models and again with them (an
existing RefSeq, GenBank or Ensembl annotation of the same assembly for 561, miniprot alignments of a related species' proteins
for 25). The gene runs reuse the first run's satellite search, so only the gene-dependent stages differ. Of 17,995 chromosomes,
10,581 calls stay, 1,539 move, 338 are gained and 1,223 are lost (45 `high`, 225 `medium`, 953 `low`). Lost calls sit near an
end (median 2.6% of the chromosome's length from it, against 12.3% for calls that stay). Two gene rules in `sat/classify.py`
take away the family under the call.
- **Outermost-gene subtelomere (377 lost calls, 205 confident, 189 of these in birds).** With 2 or more gene loci on a
  chromosome, `terminal_bp` counts everything between an end and its outermost gene as subtelomere, and a family with most of its
  bp there is `subtelomeric` (`max_subtel_frac`). 176 of the 205 confident calls lie beyond the outermost annotated gene of their
  chromosome (3 on chromosomes with no gene). The rule assumes a centromere has a gene-bearing arm on both sides even next to an
  end (*Fragaria* Chr1D). A telocentric or acrocentric chromosome with a gene-free short arm breaks that, and birds have many.
  Genes also widen the zone. The gene-free stretch at the called end is longer than the 5% end zone on 53% of these chromosomes
  (median 5.8% of the length), and half of these calls lie beyond the 5% zone.
- **Gene ratio (802 lost calls, 43 confident).** A family whose main clusters hold at least half the genome's gene density is
  not centromeric (`max_gene_ratio`) and becomes `interstitial`. Which genes sit in those clusters (real genes, gene models on
  satellite arrays, or wide clusters that span gene-rich flanks) was not traced.
- **Truth.** On the six development genomes with CENP-A truth in the batch (bonobo, chimpanzee, Bornean orangutan, horse,
  chicken, stickleback; 97 chromosomes, frozen scorer, rule overlap), right calls go from 79 to 78, wrong from 9 to 7 and no call
  from 9 to 12. The horse's 2 right `medium` calls fall to `low`. Chicken goes from 5 right and 6 wrong to 4 and 4, all `low`.
  So the truth cannot say whether the 270 confident calls lost elsewhere were right. The one-per-chromosome satellite test flips
  in 79 genomes, 47 from pass to fail (19 of them birds) and 32 from fail to pass (chicken among them).
- **Idea.** Let gene models only narrow the subtelomere, to the part of the end zone that lies beyond the outermost gene, which
  is what the *Fragaria* case asks of them. Genes could then never make a family more subtelomeric than the FASTA alone does.
  For the gene ratio, first see which genes the lost families' clusters hold. #88's quail idea (gene models for the VGP runs) was
  tried here, and the quail was not scored.
- **Tried in 0.20, not kept.** The idea above was built: with genes the subtelomere was the part of the terminal 5% beyond the
  outermost gene, never more than the FASTA alone gives. On the 77 benchmark runs with gene models it lost 12 right confident
  calls and fixed none of the losses it aimed at: 10 in pig (chromosomes 13-18, with every input and with FASTA and genes) and
  horse CM128066.1 in the same two runs. Pig's largest family (97.8 Mb in 608 arrays, `Sscrofa_sat01_73`) has `subtel_frac`
  0.99 under 0.19.3's rule and 0.28 under the narrowed one, so it became eligible, displaced the right calls at the chromosome
  ends (`Sscrofa_sat05_336`) and, as the new dominant family, left other pig calls `low`. Horse gained 2 right calls and lost 2
  per run; goat moved 10 calls, all still right. So the wide gene-free zone is what keeps pig's dispersed family out, and
  narrowing it for birds breaks pig. 0.20 keeps 0.19.3's rule (a test pins it). A form that narrows the zone only for a family
  that is not the genome's largest, or only where the family passes the one-per-chromosome test, was not tried.
- **Settle:** on development genomes with gene models and telocentric or acrocentric chromosomes (chicken, horse, mouse, pig), no
  right call lost, and the confident VGP calls lost beyond the outermost gene come back (rules 1-3). **Code:** `sat/classify.py`
  (`terminal_bp`, `near_end_sides`, `family_metrics`, `assign_roles`), `sat/params.py` (`max_subtel_frac`, `max_gene_ratio`,
  `subtel_frac_len`). Runs: the VGP batch's runs/cenfuse (no genes) and runs/cenfuse_genes (with genes; per-chromosome
  comparison in genes_vs_main.tsv).

## LTR retrotransposons

### 4. The decisive CRM test with subgenome-specific lineages

Waiting for data. CRM core counts differ between subgenomes in 3 of 87 species at P ≤ 0.01 (0.9 expected), and the marker is decisive
in 2 of them anyway (*B. napus* A 8/8, B 2/8; *Euphrasia confusa* 10/11 vs 3/11); at P ≤ 0.05, 9 species (4.4 expected, P 0.03), 5
still decisive (*Cerastium alpinum* only flags: 11/18 vs 0/18). No evidence yet that a decisive marker is often lost. **Settle:**
those species against CENH3 (#35), random splits of diploids as the null; then test CRM concentration within subgenomes.

### 10. The LTR retrotransposon line

Partly done. Open questions on the branches that move, overrule or lower a call (design.md, What a decisive core does):
- **Which rule earned which gain.** No benchmark-only switch per rule attributes the gains.
- **The head-to-head test** (a confident call is replaced only if the core is 10-fold enriched and holds significantly more of the
  signature's elements than the call; otherwise `te_discordant`): its cited cases (*B. rapa* A09, soybean chr1/chr6) have not arisen
  since 0.13. In 0.15 it keeps two right calls with truth, grape chr11 (`high`, HT and HTH arms) and *Ae. geniculata* chr05M (`low`).
  Replacing a `low` call needs no such test (of the moves it would have blocked, 2 right, 1 wrong: soybean chr13, #27).
- **`weak_core`** cost *S. verrucosum* 2 right satellite calls (cores of 2 and 4 elements, chr10 and chr12) and is right on 7 of 15
  tomato chromosomes: no confident error, but right `low` calls lost. **`weak_satellite_beside_core`**: one confident error (*S.
  verrucosum* chr06, 1.4 Mb), tomatoes 7 of 7.
- **`te_concordant`** is a weak flag (#45).
- **Settle:** the per-rule switch replayed on every `tes/` arm and on the panel, each branch's right and wrong counts reported.
  **Code:** `sat/centromere.py`, `sat/signature.py`.

### 27. Wrong LTR cores that look right

Open. A signature learned from the other chromosomes can mark where centromeric families accumulated beside the centromere, and no
statistic of the signature tells those cores from the right ones.
- **The tomatoes' own Hi-C (0.16)**: the 13 tomatoes (CNCB CRA018974, 20-31 M mapped pairs each) and *S. verrucosum* (Omni-C, 56 M
  pairs). Hi-C's prior-free peaks are right on 21 of 161 chromosomes, and the cis and trans readouts meet on most chromosomes only
  in TS-60. With `tes/` the 14 *Solanum* genomes go from 123 to 130 of 168 right and 15 to 14 confident errors: TS-60's cis signal
  passes both tests and moves its 2 confident LTR errors onto CENH3 (`cis_trans_pair`), TS-9's lowers its 2, and Hi-C anchored on
  wrong cores adds 2 (LA0111, LA2134). An independent line exists only where the library shows the centromeres
  ([benchmark.md](benchmark.md#the-tomatoes-own-hi-c)).
- **Others.** Soybean chr13: a CRM core 1.8 Mb from CENH3, `medium`. Potato chr08 (#45). *Arabidopsis*: Athila (13.3-fold) has its
  cores 0.46-1.38 Mb beside CENH3 on all 5 chromosomes and only flags because CEN180 passes the one-per-chromosome test. In 6 of 27
  polyploids above 10-fold cores and FASTA-only calls mostly disagree (no truth).
- **Tried in 0.15, none separates them:** seed specificity, the core's share or fold, a second comparable peak (accuracy 0.85 with
  one, 0.83 without; reported as `core_alt`), a super-majority of the core's share; fragments as a locator (#67).
- **Leads.** A core beside the dominant satellite array rather than over it (*Arabidopsis*); Hi-C anchored on the cores.
- **Settle:** non-CRM signatures with truth beyond *Solanum* (#35, #72); *Arabidopsis* with CEN180 masked must not move onto the
  Athila cores; randomized tomato Hi-C silent. **Code:** `sat/signature.py`, `hicfuse.py`.

### 31. A centromere that left its satellite and its LTR families

Built, unchecked (no CENH3). *P. annua* Pa1A: Hi-C (peak 168.0 Mb; the test passes on 14 of 14) and earlier analyses put its
centromere at 163.0-169.4 Mb, 21 Mb from its largest satellite, around which the CRM families learned from the other chromosomes
concentrate (145.1-148.3 Mb). The signature's copies are younger at the Hi-C site (median 0 vs 620,000 years, P 2e-13; within one
CRM family 0 vs 157,000, P 2e-7), as young CRM colonize present maize centromeres and older ones their flanks (Wolfgruber et al.
2009). The age choice between density peaks makes the young peak Pa1A's core (`high`, Hi-C agreeing); `moved_with_age` (0.13) acts
on no benchmark run and has never been scored against truth. **Limits.** The premise is tested on the other chromosomes (Fisher P
5e-10 here); the young copies' core alone is a worse locator than the density core (128 vs 155 of 172 with truth); a younger
family can mimic a move (#71). **Settle:** CENH3 of *P. annua*; genomes with known evolutionarily new centromeres and Hi-C (horse
chr11, #50; the orangutan chr10 neocentromere polymorphism, de Gennaro 2026); within-species centromere tables (#35). **Code:**
`sat/signature.py` (`age_choice`), `ageline.py`, `fuse.py`.

### 45. Confident calls at the edge of a wide LTR core

Open. A call agrees with a core when the gap is at most the wider of the two (`te_concordant`), and an agreeing core lifts both the
honesty cap and the one-per-chromosome cap. Of 130 such calls with truth in the 0.13 FASTA + `tes/` arms, 125 are right and 5
confidently wrong, 5 of the 7 confident errors of those arms. In 3 of the 4 below the core holds CENH3 and the call sits at its
edge:

| chromosome | confidence | call (Mb) | LTR core (Mb) | CENH3 (Mb) |
|---|---|---|---|---|
| maize Mo17 CM039154.1 (chr5) | `high` | 107.19-107.40 | 103.54-108.83 | 103.5-105.2 |
| *Ae. tauschii* Chr5 | `high` | 199.36-201.42 | 194.02-201.03 | 195.4-198.1 |
| *Ae. tauschii* Chr7 | `medium` | 340.27-340.50 (45 kb of satellite) | 340.47-349.60 | 343.6-344.9 |
| potato chr08 | `high` | 15.54-16.92 | 16.46-17.41 (5 elements) | 18.6-18.7 |

The fifth is tomato CM175074.1 (its core misses CENH3: #27); *Ae. geniculata* chr05U has the same shape (2.1 Mb off, in a 9.3-Mb
core whose other edge reaches CENH3). Maize chr5 is the plants' only confident error from the FASTA alone. Where the core is at
least 3 times wider than the call, 11 right and 4 wrong; otherwise 114 and 1 (exploratory).
- **Tested, not adopted.** Agreement at the core's maximum (0.14): lowers 2 of the 5 errors and 3 right calls.
  `satellite_in_core` (0.16, an untested array that agrees with a decisive core gives way to the core): right on *Ae. tauschii*
  Chr5/Chr7 and *S. lycopersicoides* CM175231.1, but on the panel it changed 80 calls in 17 species and the pairs touched came
  apart (67 pairs: 26 closer, 40 farther), also when restricted to arrays overlapping the core.
- **Ties.** Most core profiles have tied maxima, so a core's position can depend on which equal maximum comes first (#75).
- **Approach.** Judge agreement by chance, not by gap (`linetests.py` computes each chromosome's chance of agreement).
- **Genomes added in 0.17.** *O. australiensis* chr2 is `high` from the FASTA and with `tes/`, 1.5 Mb off: a satellite array 1
  Mb outside the LTR core that holds CENH3 (the authors' neocentromere). Not acted on: where a call lies beside a decisive core
  (disjoint, within tolerance), the call is right more often than the core in the 0.16.1 release (13 against 10 of 15); the new
  genomes have too few such cases to say (2 against 3 of 3).
- **The 3-fold split holds out of sample (0.18 check).** On the genomes added in 0.17, which the 0.13 split never saw, satellite
  calls flagged `te_concordant` (every arm with `tes/`, 0.17 release runs) are right 17 of 24 times where the agreeing core is at
  least 3 times wider than the call, against 125 of 131 otherwise (development genomes in the same runs: 55 of 74 against 359
  of 370). A core merely wider than the call does not separate on the added genomes (98 of 107 against 44 of 48), and judging
  agreement by chance does not either (chance of agreement 0.02-1 for every such call; above 0.2 right 203 of 204), so no
  principled cut is in hand; the rule would sit in the satellite engine (`finalize`), which the stored FASTA-only replays
  read as is. A lead, not a rule.
- **A cut without a width: the call's share of the core's elements (0.19).** Over the 0.18.0 release runs, `te_concordant` calls
  holding more than half of their core's elements were right 322 of 329 times (development) and 118 of 125 (added genomes);
  those holding fewer, 92 of 115 and 24 of 30: the split replicates out of sample. Registered as `te_core_elsewhere` with
  criteria before its replay: the head-to-head test the engine already applies to an array beside a core (te.overrules:
  decisive, core ≥ 10-fold on its chromosome, the signature's elements significantly more in the rest of the core than in
  the array, binomial at 1/2, P ≤ 0.01) also judging an array inside or overlapping the core; where it contradicts, the array
  keeps its place and the confidence the satellite line gives it alone. Replayed (v20 c12c): on the development genomes it
  lowered 8 confident errors (*Ae. tauschii* Chr5 and Chr7, with and without Hi-C; LA2093 CM175086.1 twice; tomato
  CM175074.1; TS-60 CM175038.1) and 4 right confident calls (*Ae. geniculata* chr02M, chr03U; LA0426 CM175098.1 twice) to
  `low`, none to wrong, and a fifth right call went from `high` to `medium` through a changed Hi-C reference (LA0426
  CM175091.1 with Hi-C); on the added genomes only pepper G1-36576 Chr07, a right call (`medium` to `low` without Hi-C, `high`
  to `medium` with it): every other added genome's cores are under 10-fold; on the panel it lowered 16 confident calls in 10
  species (4 `high`, 12 `medium`), moving none. Two of its four criteria were missed as written, so it was not adopted: the
  share right among the calls it took out of the confident class had to fall below the confident class's in both sets
  (development 4 of 12 chromosome-runs; added genomes 1 of 1), and no call was to move, but a lowered call becomes movable by a
  tested Hi-C line (*Ae. tauschii* Chr5 with Hi-C, wrong to wrong) and changed Hi-C references moved 2 right pepper calls by a
  bin. Maize Mo17 chr5 is untouched either way (its satellite passes its own tests). A form that also judged long-unit arrays
  was replayed (v20 c12b) and narrowed after its results were read, for a reason of mechanism: without the core's support a
  long-unit array is no call, which left its chromosome without one beside its own decisive core (LA1982 CM175142.1 and
  LA2093 CM175082.1, with and without Hi-C: right `medium` calls became no call; with Hi-C, LA0103 CM175169.1 went from right
  `medium` to wrong `low` when the dropped call left Hi-C's references). The code is kept outside the repository (the v20
  development folder, patches/c2_engine.diff).
- **Maize NAM founders (0.19.2, CENH3 truth).** CENH3 ChIP of 24 founders (Schneider et al. 2016) and 12 (Wang et al. 2021),
  mapped to each founder's own assembly with its WGS reads as input, gives truth for 242 of the 260 chromosomes. The 0.19.2 call
  is right on 210 and the whole CRM core on 232, but the core is wider (median 2.85 against 0.57 Mb). As point calls, the core's
  midpoint is right on 225 and the call's midpoint on 209. Most of the gain is chr5, the Mo17 chr5 shape in 23 of 25 founders.
  CENH3 lies 2-4 Mb beside a CentC array that every founder holds at the same orthologous place (#84), the call sits on the
  array, and 19 calls are wrong against 6 for the core's midpoint. Among `te_concordant` calls the 3-fold split holds in maize
  (core at least 3 times wider than the call, 131 of 158 right, otherwise 64 of 67). In an exploratory analysis the densest
  1-Mb window of the CRM copies with identical LTRs places CENH3 better still, 231-234 of 242 and chr5 25 of 25 (#85).
- **Settle:** the five calls fall to `low` or move onto CENH3; none of the 125 right calls drops below `medium`; CRM-plateau genomes
  not used to make the rule (wheat, the soybean lines: #35). **Code:** `sat/centromere.py` (`te_concordant`), `sat/te.py`
  (`agrees`), `linetests.py`.

### 46. CRM decides by its name

Partly done. CRM decides from 3 significant cores with no fold level; other lineages need 10-fold, specific cores (median core fold
≥ 10) and, to act on a confident call, a core with most of the signature's elements on its chromosome (`TE_MAJOR_SHARE`). CRM's
standing rests on every CRM core short of a majority lying on CENH3 (24 of 24), but those come from thinned annotations of genomes
whose CRM is centromeric (rice, potato, maize, *Brachypodium*). Non-centromeric CRM exists: tobacco (CENH3 binds Tekay; CRM clusters
beside), eggplant, soybean chr13 (#27); LTR_peel labels 14 CHM13 ERVs CRM. The 3-core CRM seed was not retested against the
*Arabidopsis* case that sank an earlier form ([Tried and set aside](#tried-and-set-aside-not-in-designmd)). **Approach.** The same
test for CRM as for other lineages (a fold level, or the decisive test measured per genome), or CRM's standing only where its cores
pass the one-per-chromosome test. **Settle:** no right call lost in the CRM-decisive genomes; no tobacco or eggplant CENH3 domain
overruled by CRM (#35). **Code:** `sat/signature.py` (`seed_of`, `TE_SEED_MIN_CORES`).
- **Weak CRM cores** (0.17, *Sesbania bispinosa*): a CRM signature (11- and 21.5-fold in the two lines, decisive by its name)
  replaced right `low` satellite calls with cores 22 and 9.7 Mb away (SbTA02 chr1, chr5; SbSA44 chr1 likewise), `medium`; those
  cores are 2.8-, 3.2- and 2.9-fold on their chromosomes. Holding such cores to the 10-fold of other lineages was measured after
  this result and not adopted: cores under 10-fold that replaced a satellite were right 10 of 10 in the 0.16.1 release and 39
  against 8 for the replaced arrays in the new genomes. In *N. benthamiana* the CRM signature (55-fold) sits with the 43-bp
  arrays cenfuse calls on 5 of the 8 chromosomes whose centromere sits away from that satellite, and none of its copies lies
  inside CENH3 on any of the 8 (#78).

### 47. Centromeric retroelements the LTR line cannot read

Partly done. The LTR line reads classified LTR elements only. In *Cryptococcus* 89-94% of LTR_peel's elements lie in the CENP-A
domains but none has a REXdb lineage (unknown, chromo-outgroup); since 0.16 the repeat-density line places *C. neoformans* from
the FASTA instead (#74). *Chlamydomonas*' centromeres are clusters of ZeppL, a LINE: LTR_peel finds 669 elements, 613 without
lineage; 6 of 17 right, all `low` (12 of 17 since 0.18, where the repeat-family window takes the place of 6 wrong satellite
calls). Pooling unclassified elements qualified in fish genomes without truth (design.md); all LTR
elements pooled per chromosome (0.15) are right on 6 of 14 *C. neoformans* and 3 of 8 *V. dahliae* but never significant (too few
independent insertions). **Approach.** Lineage labels covering fungal Ty3 and chromoviruses; a non-LTR annotation read by the
family signature; each needs a second genome with truth. **Settle:** *Chlamydomonas* placed with `tes/`; fish and *Oryza*
unchanged; shuffled positions silent. **Code:** `sat/te.py` (reads `LTR_retrotransposon` only), `sat/signature.py`.

### 48. How much the LTR line depends on the annotation

Open. The decisive test needs significant cores on most chromosomes; potato sits at its threshold (8 of 12 in 0.13; a majority is
7). benchmark.md's annotation table holds an early lineage line's numbers (half of potato's CRM elements, EDTA or DANTE_LTR each
lose the gain from `tes/`; rice drops from 8 cores to 3, 1, 1 at 50, 25, 10%); the family signature (0.12 on) was never thinned.
LTR_peel writes no version into its GFF3, so a run records only the `tes/` file's fingerprint. The benchmark annotations were made with one round of
detection and no `--proteins`; inputs.md now gives LTR_peel's defaults (more rounds), which are not benchmarked. **Settle:** the thinning rerun on current code with LTR_peel only (v6 `bench/td_thin.py`), reporting where each signature
stops deciding; the benchmark's `tes/` arms rerun on annotations made with LTR_peel's defaults, with and without `--proteins`. **Code:** `sat/signature.py`, `teline.py`.

### 71. Age choice and family composition

Open (0.15 code review). `signature.age_choice` compares the ages of all recruited families' copies at two peaks; families burst
at different times, so a peak made of a younger family reads as younger with no move of the centromere. In 0.15 it moved 27 cores
over 32 genomes with truth and `tes/` (12 wrong to right, 1 right to wrong); on the panel the 62 pairs it touches agree 32 times,
as before. The maize NAM founders (0.19.1, no truth) show the failure at scale. The age choice moved 23 cores in 26 lines, and 13
final calls sat 29-57 Mb off CentC because of it (chr8 in 6 lines, chr6 in 4, chr10 in 2, chr2 in 1). Their signatures were mostly
Retand and Tekay families recruited at 1.4-3-fold. In CML69 chr8 the commonest of them, a Retand family, is equally old at both
peaks (LTR divergence 1.63% and 1.62%), and the far peak reads as younger only because an older Tekay family sits at the CentC
peak. 0.19.2's recruitment fold floor (#83) keeps those families out and leaves 2 moves, both within 3 Mb of CentC. The
within-family test is still the fix where a signature's own families differ in age. **Settle:** the test within each peak's
commonest family, where copies suffice; compare the moves. **Code:** `sat/signature.py`.

### 72. Minority cores beyond *Solanum*

Open (0.15 code review). `minority_core` was built on the tomatoes (#46). Outside *Solanum* one scored chromosome: cucumber chr1 (HT,
HTH), right in 0.14, 2.1 Mb off since 0.15, still `low`. On the panel it acts on 14 calls in 3 species (*Arabidopsis suecica*,
*Malus toringoides*, *Sphagnum papillosum*); the 11 pairs they touch agree in 7 against 3 under 0.14's rules. It makes no
confident call. **Settle:** non-CRM genomes with truth outside *Solanum* (#35). **Code:** `sat/centromere.py`, `sat/signature.py`.

### 82. A satellite array inside the core that replaced a call

Open (0.19.1, maize NAM; considered, not built). Where a decisive core replaces a satellite call (`satellite_away_from_core`,
`satellite_beside_core`, `weak_satellite_beside_core`, `minority_core`), the call becomes the whole core, however wide. In 0.19.0
on the 26 maize NAM founders (FASTA + LTR_peel `tes/`, no truth), 13 genomes had CRM cores of 8-25 Mb at 2-3.5-fold: the knob
repeat was chosen on every chromosome, the cores replaced its calls, and most calls were 5-25 Mb wide, while CentC, eligible
and with 69% of its bp inside the cores (CML69), was never chosen. 0.19.1 fixes the family choice instead (design.md,
*Rejects a satellite kind*: a core under 10-fold rejects a kind that also fails the one-per-chromosome test). Over the 26
founders CentC-backed calls went from 201 to 244 of 260 and calls wider than 3 Mb from 59 to 15. The wide cores themselves
came from recruitment, and 0.19.2's fold floor (#83) narrows them (median signature core 5.0 to 2.6 Mb, calls over 3 Mb 15 to
8), so in maize the backstop matters less. What remains there is the opposite shape. In 20 NAM calls a 1.5-4 Mb core replaces a
CentC array 0.1-2.4 Mb beside it (`satellite_beside_core`, mostly chr4, chr5, chr7 and chr10). CENH3 ChIP of the founders (#45,
#84) shows the core is the better call there. Of the 16 such calls with truth the core is right on 15 and the main CentC array
beside it on 6. A backstop was considered and not built: narrow a replacing core to the largest cluster of
another eligible family inside it (a flag such as `satellite_in_core`, at the core's confidence). It would still act where
no family choice can help, e.g. a chromosome whose CentC is a minority family the rejection never reaches. Against it: the
largest array is not always the active one (#38), and in maize the call can sit at the core's edge while CENH3 lies
elsewhere inside it (#45: Mo17 chr5, `high` call at 107.19-107.40 Mb, CENH3 at 103.5-105.2 Mb), so under the `gap` rules a
narrowed call can turn a right wide call into a wrong narrow one. **Settle:** score narrowed against whole-core calls on
the CRM genomes with truth and `tes/` arms (maize Mo17, *Ae. tauschii*, *Ae. geniculata*, barley, rice, sorghum). The NAM
founders already argue against narrowing onto CentC. **Code:** `sat/centromere.py` `call_regions`, where
`te_call(core, call)` builds the replacement; `satellite_call` already picks a cluster of chosen families within a window.

### 83. The recruitment fold floor outside maize

Partly done (0.19.2). Recruitment admits a family only when at least 4 times the cores' share of its copies
lies inside them (`TE_RECRUIT_FOLD`), beside the binomial P. Without it, a family of thousands of copies a little denser around
centromeres passes on count alone. In the 26 NAM founders such Retand and Tekay families (up to 18,000 copies, 1.4-3-fold)
outnumbered the CRM families, widened the cores and misled the age choice (#71, #82). Every floor from 3 to 6 gives the same NAM
cores (205 of 206 CRM families kept). Final calls against 0.19.1: 221 of 260 unchanged, 13 moved 29-57 Mb back onto CentC,
`high` 196 to 204, and 18 CentC calls became the CRM core beside them (#82). B73's cores barely move (10-14-fold to 33-57-fold).
Genomes without an LTR signature are untouched (recruitment needs a seed): the 12 vertebrate benchmark genomes replayed for
0.19.1 have none. **Risks.** A genome whose true centromeric families are under 4-fold loses them, and with them cores on the
chromosomes they carried. The age choice acts on the 13 tomatoes and *P. annua* Pa1A (#31), where a changed signature can undo
its moves. *Arachis* (a non-CRM seed at 11.6-fold whose recruited cores were 1.5-fold, so not decisive) may now pass the 10-fold
bar and decide. **Benchmark** (0.19.3 release runs, the changed runs replayed with 0.19.1 and 0.19.2): the floor made 4
confident errors right (*Sesbania bispinosa* chr1 in both accessions, SbTA02 chr5, *O. australiensis* chr2), raised 11 right
calls (tomato LA0458 and LA1982, pepper Zunla-1 Chr03), lowered 1 (Zunla-1 Chr06 with all inputs) and made none wrong. In
*Arachis* (panel, no truth) the floor keeps 1-3 of the 17-21 Tekay families per chromosome (cores 1.4-5.8-fold before,
4.1-27.8-fold after, significant on 12 of 20 chromosomes instead of 20), and 7 satellite calls that the wide cores had
confirmed (`te_concordant`) fall from `high` or `medium` to `low`; the seed stays non-decisive. **Settle:** floors 3-6 on the
plant benchmark, to see whether the plateau holds outside maize. **Code:** `sat/signature.py` `recruit`, `sat/params.py`
`TE_RECRUIT_FOLD`.

### 85. Placing the call on the youngest copies

Partly done (0.19.3). The signature's youngest tenth of dated copies gets a core per chromosome (`young_cores`), gated per
genome by the premise test, and `call_regions` moves a strong core's call there (`young_core`) when its young copies mark it more
than the call. The parameter `young_move` False (`TE_YOUNG_MOVE`) only flags `young_core_elsewhere`, and the Hi-C stage's
`te_hic_pair` and the cis LTR test still use the full core, so Hi-C can move a `young_core` call. Exploratory, on maize NAM.

A core is drawn from all of a signature's copies, old and young, so where a
centromere has moved it spans the old site and the new one, and the call can sit at the wrong end (#45). Copies insert into the
active kinetochore, so the youngest mark where it is now. cenfuse reads their ages (LTR_peel `identity=`, `K2P_T=`) but uses them
only to choose between density peaks (`age_choice`, #71) and as a second line for Hi-C (`ageline.py`).
- **NAM evidence.** On the 26 founders (0.19.2 `tes/`, the CENH3 truth of #45, 242 chromosomes), take each chromosome's CRM copies
  whose two LTRs are identical (13% of CRM copies) and their densest 1-Mb window. It lies within 1 Mb of CENH3 on 231 searched
  over the whole chromosome and 234 searched 6 Mb either side of the call, against 210 for the 0.19.2 call and 214 for the densest
  window of all CRM copies. Chr5, where the call sits on CentC and CENH3 lies 2-4 Mb beside it in 23 of 25 founders, goes from 6
  to 25 of 25. The result barely moves with the age cut (youngest 2-20% of a genome's CRM copies by `K2P_T`, 229-231) or the
  window (0.5-2 Mb, 228-230). Searching only inside the CRM core loses some (227), since a few cores miss CENH3. Recent insertions
  judged from the panel instead of from LTR identity do no better (#84). The rule was chosen after seeing the data, on one
  species.
- **0.19.3 on NAM** (same inputs and truth, 242 chromosomes, `gap` rule). The 0.19.3 call is right on 230 against 210 for
  0.19.2, and no other call changed. The rule moved 25 of them (`young_core`, all `medium`: chr5 18, chr8 6, chr3 1), 20 wrong
  to right and 5 right to right, none right to wrong. Moved calls are wider than CENH3 (median 2.7 Mb, at most 3.6 Mb, CENH3
  covering 58% of the call on average) and hold the whole CENH3 domain in 23 of 26. Four calls carry `young_core_elsewhere`
  (3 of them wrong: B73 chr9, M37W chr10, P39 chr5). None of the moves left an array inside the new call unrecorded. The 9
  wrong calls without a young flag are chr10 (HP301, Il14H, Mo18W), chr9 (Oh7B, P39), chr8 (Il14H, P39), P39 chr4 and CML277 chr5.
- **0.19.3 on the benchmark** (every run of the 0.19.0 release, against 0.19.0). The rule moved 21 calls. All 10 with truth
  are right after the move: 7 were confident errors (maize Mo17 chr5 and *Ae. tauschii* Chr7 in 3 runs each, pepper
  G1-36576 Chr09), 3 were right already (*Ae. geniculata* chr05M `low` to `medium`, G1-36576 Chr09 with Hi-C,
  *O. australiensis* chr4 `high` to `medium`). The other 11 moved on the polyploid panel, whose homoeologous calls agree more
  often (667 of 1,110 pairs to 673 of 1,109). `young_core_elsewhere` marks 52 chromosome-runs; 12 have truth, and the call is a
  confident error on 4 of them.
- **Risks.** Moving satellite calls toward an LTR core went badly on the panel before (#45: `satellite_in_core` changed 80 calls
  in 17 species, and the pairs it touched came apart). Some genomes have few young copies. In Athila, Retand and most Tekay
  lineages young copies avoid the cores, and in tobacco CENH3 binds Tekay, not CRM (#46). The premise test of `ageline.py` (young
  copies lie in the other chromosomes' cores more often than old ones) could gate the rule per genome.
- **Settle:** a genome whose CENH3 binds a non-CRM lineage (tobacco's Tekay, #46) or with few dated copies, with truth; the 4
  confident errors beside a `young_core_elsewhere` flag (a core not strong enough to move to). **Code:** `sat/signature.py`
  (`age_choice`, cores), `sat/centromere.py` (`call_regions`), `ageline.py`.

## Hi-C

### 13. Bird microchromosomes in Hi-C

Waiting for data. Chicken's 2.5-7-Mb microchromosomes stay out of the Hi-C line because its library (the first 40 M read pairs of
SRR15423486; 26.1 M unique) is too shallow for bins under 250 kb. The bin cap is not the limit: at `MAX_CHROM_BINS` 8,000 the depth
rule still chose 250 kb, the gate passed on 0 of 40 and no call changed. **Settle:** deeper chicken Hi-C, scored against the CENP-A
windows. **Code:** `hic/params.py`, `hic/bins.py`, `fold.py`.

### 14. The Rabl axis where the fold has no power

Partly done. The trans arm alignment passes in *C. neoformans* (anaphase, 12/14) and *M. sympodialis* (6/8), but the arm fold, which
must lean the same way first (the holocentric guard), has no power in these small nuclei (1/14; 0/8), so the alignment raises
nothing. In holocentric *C. elegans* the alignment reached 2/5 (P 0.095), and a position-matched null that rejects it also rejects
barley. G1 *C. neoformans* loses the cluster, yet anchored on CENP-A 8 of 14 chromosomes still align (P 0.0014). Other lines now
place these genomes (`at_pair`, the cis-trans line, `at_denovo_pair`, Hi-C alone: #52); with 6 chromosomes *C. tropicalis*' Rabl
test cannot reach P ≤ 0.01 (floor 0.0156). **Approach.** Partners placed on the confident sequence calls as a corroboration test
(a prototype: G1 8/14, anaphase 12/14, randomized 0/14), with a per-genome test like the gate's; a compartment-adjusted alignment
(the E1 sign at centromeres is opposite in plants and apes); the fold at the 5-kb rung. **Settle:** barley, *Neurospora* and the
yeasts pass; *C. elegans*, *Rhynchospora*, *Bombyx* and randomized Hi-C fail. More data: *Cryptococcus* relatives, *Toxoplasma*,
*T. brucei*, other *Candida*; Rabl tissue for grasses (*B. distachyon* root tips, not leaves; barley endosperm loses Rabl; Bd21
CRR611509, never used). The docs give no tissue or cell-cycle advice. **Code:** `fold.py` (`align_profile`), `fuse.py`
(`fold_pair`, `align_pair`).

### 15. Centromeres at the edge of a terminal unmappable array

Partly done. The which-end test (`hic_end`) raises a call at the end with the higher anchored score where that holds on most other
chromosomes (goat, sheep, horse, mouse; 54 of the 55 scored raises right). Open: chicken does not pass (12 of 19): its
microchromosomes' arrays are unmappable for 1-1.25 Mb at the very end, so their peaks are `telomeric` and the calls stay `low`. The
one raise not scored right, sheep CP162266.1 (X, `high`, 83.4 Mb from another caller's locus), agrees with the karyotype (CI 0.054,
acrocentric), so the other caller is probably wrong (#37). **Code:** `hicfuse.py` (`end_test`).

### 29. What the contact crossing a centromere is

Waiting for data. Piled up on CENH3, tomato's two flanks contact each other about twice as much as DNA at the same distance elsewhere
(within 0.25 Mb; 1.79 against 0.97 at random positions); potato shows a smaller central peak between deep dips. Both lose contact
with the arms out to 6 Mb, a mean effect only (per chromosome the lowest arm contact is not the centromere: tomato 0/12, potato
0/11, rice 0/12). *S. pombe* has heterochromatin-dependent inter-arm contacts near its centromeres (Mizuguchi et al. 2014). A fold
of the flanks or an insulated domain could explain all of it: a hypothesis.
- **An artifact first.** Pairs spanning a collapsed or missing array are farther apart than their coordinates, a short-range
  depletion that fades with distance; the dips (potato, *Verticillium*) were never compared with the gaps and collapsed arrays.
- **Chance** comes from simulated maps; on moss's re-paired control the dip lies at the LTR cores on 11 of 26 (about 5 expected, P
  0.011, just short; about one in five of 20 control tests gets this low). If the simulation runs short, rebalance each map.
- **Settle:** the profile at several box sizes; Hi-C of heterochromatin or condensin mutants, or other cell-cycle stages, in a
  genome with the signal. **Code:** `hicfuse.py` (`cis_profile`, `cis_chance`).

### 30. A Hi-C test with too few confident references

Built, unchecked. When the confident references are fewer than the gate needs (4), the `low` calls join them, agreements counted at
clean peaks only (`hic_gate_refs` `mixed`). It acts only on cucumber 9930 with `tes/` (Hi-C passes on 3 of 7, no call changes). The
rule for a genome without confident calls (`low`) acts only in the siamang (no CENP-A truth), where it raises the two calls that
confidently disagree with the satellome locus (CM054514.2 by 1.0 Mb, CM054529.2 by 15.0 Mb). **Settle:** a genome where it acts,
with truth; the siamang's DiMeLo-seq track (#35). **Code:** `hicfuse.py` (`gate`).

### 32. Calls in a terminal eighth that an interior line contradicts

Built in 0.16 as `cis_end_pair` (`low`, a named heuristic); right on 4 of 4 in two genomes. The cis-trans line is read outside
the terminal eighths, so it had no say on a call inside one: tomato without `tes/` kept 2 wrong `low` calls 8.6% and 11.8% from an
end (CM175073.1, CM175075.1; `cis_blind`) while their interior extremes lie on CENH3. The rule takes the chromosome's own trans
pair: the test's trans peak over the whole chromosome (`hicfuse.anchored_on_cores`, clean peaks only, so an end never counts) at
the interior extreme. Both tomato calls move onto CENH3 (extremes 27.00-27.25 in CENH3 26.1-27.5 Mb, 20.25-20.50 in 19.6-20.9
Mb), and TS-60 with its own Hi-C moves its 2 such calls onto CENH3 too; an acrocentric chromosome among metacentric ones has no
pair and keeps its call. **Settle:** a third genome with the case (rule 3), before the rule makes confident calls; goat, sheep
and mouse keep their calls. **Code:** `hicfuse.py` (`cis_trans_line`), `fuse.py`.

### 49. Hi-C cannot see inside megabase arrays

Open. At about 100 M pairs and MAPQ 30, the CENP-A domain lies in bins without a uniquely mapped contact on 139 of 157 T2T mammal
chromosomes (blind blocks of median 2.5 Mb in chimpanzee to 19 Mb in gorilla); the anchored peak overlaps CENP-A on 5 of 157, a
median 3.2 Mb away at the blind block's edge. A passing test certifies that Hi-C sees the array, not the kinetochore. MAPQ ≥ 1
changes nothing (near-identical copies map at MAPQ 0). **Settle:** remap one ape library keeping multi-mapped reads, or through
array-unique k-mers, and measure what is recoverable; Pore-C if public data exist for a T2T genome with CENP-A truth. The
Malayan tapir's Hi-C fails its gate outright (0 of 14, #87). **Code:** `hic/io.py`, `hic/bins.py`, `hicfuse.py` (`visible_window`).

### 50. Satellite-free centromeres in mammals

Open. Horse chr11 (CM128059.1), the classic evolutionarily new centromere and the benchmark's only satellite-free mammal centromere
with truth, gets no call in any arm (nor EquCab3's chr11 and chr31). The rule for its case exists (`hic_medium_peak`, a `low` call),
but horse Hi-C fails its test at every depth; the library comes from another horse, and chr11's CENP-A slides about 500 kb between
horses. The cis signal works in no mammal. A gap-rank test (does the call's gap have the top flank score among its chromosome's
gaps?) reached P ≤ 0.01 in horse (9 of 11), pig (8/11) and rhesus (13/16), where the gate fails, and 0 of 14 on randomized Hi-C;
never adopted. **Settle:** the same-animal horse set and the multi-horse CENP-A union (#35), then the gap-rank test with a stated
role (a `low` call where there is no sequence call); other mammals and controls unchanged. **Code:** `fuse.py`, `hicfuse.py`
(`gate`).
- **Donkey** (0.17, T2T, CENP-A of two other donkeys, [benchmark.md](benchmark.md#genomes-added-in-017)): 14 of 31 right from
  the FASTA, all `low`, no confident error. The satellite calls on its satellite-free centromeres are wrong, but
  `no_dominant_satellite` and the failed one-per-chromosome test keep them `low`.
- **Malayan tapir** (#87, held out): 0 of 3 satellite-free centromeres, no confident error. TIN4's domain is orthologous to horse
  chr11's. The tapir's failed Hi-C lines came near two of the three domains, but no nearer than they came to the truth elsewhere.

### 51. Hi-C tests at their threshold

Open. The tests flip rather than fade with depth: both orangutans pass at full depth and fail at half (the bin doubles to 500 kb); pig
fails at 100% and 50%, passes on 20 chromosomes at 25% and 10% (500-kb and 1-Mb bins), fails at 5%, its calls unchanged; rice passes
at 50% and fails at 25%. A verdict that improves when reads are discarded suggests the bin decides as much as the signal. The depth
series comes from older code; the share of about 8 random halves that pass was never tried (a split-half flag was rejected:
design.md). **Settle:** the depth series rerun on current code; the gate's chance model checked across bin sizes at fixed depth;
the share of passing halves reported as depth guidance, not a threshold. **Code:** `hic/bins.py`, `hicfuse.py` (`gate`).

### 52. Hi-C alone, untested

Partly done. In a genome without sequence calls, a clean `high` prior-free peak becomes a `low` call that nothing tests; the
strongest trans cluster may be something else, and a holocentric genome without sequence calls would get such calls (design.md,
Known risks). A peak held at `medium` only by `null_untestable` counts too (*C. tropicalis* 0 → 6 of 7; on randomized libraries the
flag never occurs without `not_converged`, which keeps a peak unclean).
- **Sharp single-bin peaks**: potato's 7 at 12-27 times the chromosome median are `high` and wrong; one carries `hub`.
- **An effect-size readout** (median peak over median, ≥ 2) separated *C. elegans* (1.21) and randomized libraries (1.05-1.51) from
  yeast (5.96) and *Plasmodium* (5.40); never tried as a guard.
- ***Z. tritici***: 19 of 21, all `low`; 8 of its 21 chromosomes are accessory and may dilute every "most chromosomes" test.
- **Dormant controls** that `cenfuse run` never runs: the read-class split (`--repeats`: trans contacts of reads in repeats against
  unique ones; passed in 6 of 6 mammals in the first benchmark) and `simulate` (cis-only pairs from the assembly).
- **Settle:** the effect-size guard, a single-bin flag and the read-class split by default (satellite arrays and LTR cores as the
  repeat class): holocentric and randomized libraries give no Hi-C-alone call, the yeasts and *Plasmodium* unchanged, *Z. tritici*
  scored on its core chromosomes. **Code:** `fuse.py` (`hic_denovo_only`), `hic/qc.py`, `hicfuse.py` (`repeats=None`),
  `hic/simulate.py`.

### 53. Where the cis-trans line passes, every extreme is trusted

Partly done; the diagnostic is open. Where it passes, the line acts on every chromosome, not only where that chromosome's own trans
peak meets its extreme. Some extremes are far off (*N. crassa* 911 and 82 kb on 2 of 7, *V. dahliae* 112 kb on 1 of 8); no call
changed only because those chromosomes had Hi-C or AT calls. Anchoring at the other chromosomes' extremes once agreed in rice on 8 of
12 (P 2e-10), none right; the line now skips terminal eighths (where rice's extremes lay) and runs only where the gate fails, so it
never ran on rice, soybean or the apes. Acting only at pairs (tested in 0.14) would lose 6 right calls and fix none. Since 0.16 a
cis line at `support` raises the calls it agrees with and moves none (*S. verrucosum* with its own Omni-C, the first at `support`:
its 3 moves under the old rule were all wrong). `cis_agrees` at `support` raised 2 wrong calls there: the cis sign and test come
from the same LTR cores, so at that tier the chromosomes that agree are the ones that made the test pass (a lead). **Settle:** the
line as a diagnostic on gate-passing genomes with truth: rice, soybean and the apes pass nothing; the off extremes would not act.
**Code:** `hicfuse.py` (`cis_trans_line`), `fuse.py`.

### 54. The support tier's evidence

Open. The tier lets Hi-C that finds centromeres beyond chance, but not on most chromosomes, raise the calls its significant peaks
agree with and choose a competing cluster. Its evidence when adopted (agreeing peaks right 61 of 64 times) counts agreement with
another caller as right in goat (12/12), rhesus (8/8) and giraffe (4/4); goat's 8 raises to `high` stand on that caller. The
pre-registered bar (≥ 90% of raises right) was missed: 14 of 16, 88% (pig's two `high` misses). Its risk, raising a wrong call on a
non-centromeric trans cluster (potato: 1 of 64), is not stated in design.md. **Settle:** its raises scored against functional truth
only (cattle and goat CENP-A first: #35), ≥ 90% right or its role narrowed; the risk stated in design.md. **Code:** `fuse.py`
(`hic_support`).

### 86. Hi-C moves that rest on one leave-one-out pass

Open. A Hi-C peak moves a call only when it passes all three of the engine's tests (bootstrap, leave one partner out, null
replicates). Leaving a partner out depends on where the other chromosomes' calls lie, so a change that narrows or moves some
calls can flip it on a chromosome whose own contacts did not change. Pepper Zunla-1 Chr12 with Hi-C (CHANGELOG 0.19.3): its
peak sits on CENH3 at 123.0 Mb in 0.19.0 and 0.19.3 (peak ratio 12.0, the highest in the genome; bootstrap 1.00; null P
0.005), and the sequence call 2.5-4.3 Mb away is wrong in both. In 0.19.0 Hi-C moved the call. In 0.19.3 three of its
references (Chr06, Chr07, Chr10) are long-unit arrays inside the CRM cores instead of the whole cores (0.19.1) and Chr03
joins them (0.19.2); one partner left out now moves the peak, the level falls to `medium`, and the call stays
(`hic_disagrees_weak`). With 0.19.1 alone the gate fell to `support` (4-5 of 10 chromosomes) and 7 right pepper
chromosomes went wrong (6 confidently); 0.19.2 and 0.19.3 restored 6 of them.
**Settle:** over the release runs, count the Hi-C moves and `hic_disagrees_weak` flags whose level hangs on the
leave-one-partner-out test alone, and how often each flips when one reference call is narrowed or dropped; change the test
only for a reason that holds beyond pepper. **Code:** `hicfuse.py` (`lopo_all`), `hic/confidence.py` (`leave_one_out`,
`level`).

## AT troughs

### 28. Where AT troughs do not work

Open. The test passes in *P. falciparum*, *M. sympodialis*, *N. crassa*, *V. dahliae* (deepest trough right on 13/14, 8/8, 7/7, 8/8)
and mouse, on 3.9% of 3,336 GC-shuffled genomes and on no holocentric genome. Where it fails:
- ***C. neoformans*** (P 0.36): its deepest 10-kb troughs are right on 12 of 14 but tie with other AT-rich loci (GC 0.423-0.452 vs
  0.43-0.46), so nothing in the depths sets a class apart. With Hi-C the cis-trans line (G1) and `at_denovo_pair` (anaphase) place
  it, and since 0.16 the repeat-density line from the FASTA (#74). *S. pombe*: `untested` with 3 chromosomes, its troughs right.
- **Rightly failed**: *Z. tritici* (P 0.69; 0 of 21 troughs on the centromere), *C. tropicalis* (P 0.15; 0 of 7).
- ***Chlamydomonas*** no longer passes (P 0.09): its ends make two deep troughs per chromosome (21 of the 30 deepest in a terminal 5%).
- **Latent false passes**: *B. rapa* TC1 (P 0.002), tomato LA0426 (P 0.04); the line acts there only on a chromosome without a call.
- **Genomes added in 0.17**, scored within 25 kb ([benchmark.md](benchmark.md#genomes-added-in-017)): *C. deuterogattii* 14 of
  14 from troughs (the test passes). *P. carinii* passes and its troughs were right on 9 of 17 until `at_interior` (0.17)
  stopped troughs in a terminal 5% placing calls alone: 14 of 17. In *P. murina*, *K. pini*, *C. albicans* and *Toxoplasma* the
  test fails and their troughs lie on the centromere on 6 of 17, 0 of 11, 0 of 8 and 2 of 13 chromosomes, so cenfuse rightly
  places nothing; Hi-C places *C. albicans* 8 of 8 and *Toxoplasma* 12 of 13 (`low`).
- **Settle:** a second feature beside the trough (a gene desert; without `genes/`, low k-mer complexity) so that *Z. tritici*, *C.
  tropicalis*, *Chlamydomonas*, holocentric and shuffled genomes fail while the passing fungi still pass. **Code:** `atline.py`.

### 70. The AT trough choosing between two satellites rests on one genome

Open (0.15 code review); a named heuristic (design.md, AT troughs). `at_chose_alt` lets a tested trough choose a `low` call's
competing cluster, though two satellites differ in composition whatever their centromeres do. Only T2T mouse exercises it (17
chromosomes in 3 arms, all right, all `low`); it never fired on the panel. Of the 136 scored `low` calls with a competing cluster,
the 2 outside mouse where exactly one cluster is right and the trough lies on exactly one (*S. tuberosum*, *S. verrucosum*, whose AT
test fails, so the rule does not act) have the trough on the wrong one; outside mouse the first choice is right on 27 of 46 such
chromosomes. It stays because the call stays `low`, the flag names it and the first choice stays reported (`seq_start`, `seq_end`).
**Settle:** a genome with two satellites at one centromere per chromosome, CENH3 or CENP-A truth and a passing AT test. **Code:**
`fuse.py`, `atline.py`.

## Repeat density and repeat families

### 74. The repeat-density line

Built in 0.16 (`repline.py`; design.md). It passes in *C. neoformans* (14 of 14 on CENP-A), *V. dahliae*, *Chlorella* and
*Chlamydomonas*, every peak right, and places only chromosomes nothing else places (`rep_only`) or pairs with a tested Hi-C call
(`rep_pair`).
- **Calibration.** Block shuffles passed the test 6.5% of the time at 0.05 (2,100 of 8 genomes), 1.3% at 0.01 (3.3% in *B. mori*).
- **Large genomes.** No large benchmark genome passes; 24 of 106 polyploids do, 20 at 500-kb windows with pericentromere-scale
  peaks (0.7-3.5 Mb). Replacing the `low` calls it contradicts was right on 14 of 14 benchmark cases (13 in *Chlamydomonas*) but
  took the panel's homoeologous calls apart (36 pairs: agreeing 21 → 11): not adopted. In *Malus toringoides* it placed 4
  chromosomes that had no call; the 2 homoeologous pairs they form disagree.
- **Speed.** Since 0.18 both repeat lines read the FASTA on the run's threads (`repline.pieces`; outputs byte-identical at any
  thread count): on *E. rockii* (2.0 Gb), 0.17's single-thread code took 206 s (repeat density) and 233 s (repeat families),
  0.18 at 16 threads 34-42 s and 42-51 s, at no higher peak memory (one thread: about 0.4 GB more). What remains serial is
  the genome-wide sort after reading (`np.unique`, a stable `argsort`), about half of the 16-thread time. On a loaded shared
  server at 4 threads per run, stage times in the release replays followed the load more than the code.
- **Settle:** a large genome with truth where it passes. **Code:** `repline.py`, `fuse.py` (`rep_only`, `rep_pair`).

### 76. The repeat-family line and low calls it contradicts

Partly done (0.18: `fam_over_low`). Built in 0.16 (`famline.py`; design.md, where its Results paragraph holds the numbers). Its test
is not calibrated, so since 0.16.1 it places only `low` calls (`fam_pair` removed).
- **What it finds.** Release runs: the line runs in 39 FASTA-only genomes and passes in 18, peaks right on 183 of 211
  chromosomes (13 of the 16 *Solanum* genomes, *Ae. geniculata* 14 of 14, *Chlamydomonas*, *Chlorella*, *N. crassa*, *V.
  dahliae*). The development scan of all 71 FASTA-only genomes passes 32 (also *B. rapa*, soybean, maize, rice, sorghum,
  where confident satellite calls keep the line from running), peaks right on 323 of 363. Holocentric genomes, mammals and
  chicken fail.
- **The move, 0.18.** A `low` satellite call that no other rule changed, outside the terminal eighths, moves to the window and
  stays `low` (`fam_over_low`, `fuse._fam_alone_against`) when the satellite could not vouch for it (`not_one_per_chromosome`,
  `no_dominant_satellite`, or the weak-satellite fallback), the window holds a cluster (at least `famline.MIN_COPIES` family
  K-mers, `fuse._fam_speaks`, which also gates `fam_only` and `fam_elsewhere`), the window lies farther from the call than the
  wider of the two intervals (`sat/te.agrees`, the rule for an array and an LTR core), and no other line speaks to the call on
  the chromosome (a Hi-C reading acting there, an agreeing LTR core, tested AT trough or repeat-density peak, centromere-like
  methylation, a CpG line); any other window off a `low` call only flags it (`fam_elsewhere`). Registered with its criteria
  before the replay, after the counterfactual on the stored runs was known; the resolution rule answers C1's miss in *Populus*
  (below), so it is a rule changed after a result was seen. The guards came after the first replays: a code review found the
  first form also moved low LTR cores (`minority_core`, `weak_core`) and calls other tested lines spoke to (fixed from the
  rule's own reason); the satellite-test guard came from designing for genomes outside the benchmark (it changed no call with
  truth); the cluster guard from the holocentric *Leptidea*, whose test passes on windows of 0-2 family K-mers (a guard on
  the window's rank among the genome's strongest, tried first, was decided there by ties among empty windows and cost a right
  pepper move: withdrawn). Replayed (development, panel, added genomes): development 123 calls moved (122 with truth), 94 wrong
  -> right, 2 right -> wrong (LA0111 CM175153.1 without `tes/`, with and without Hi-C), no confident or control call changed;
  added genomes 18 moved, 11 wrong -> right (pepper 10, cotton 1), none lost, *Populus* untouched; *Leptidea*'s 16 `low`
  `fam_only` calls gone; panel 29 `low` calls moved and 10 `fam_only` calls gone (*Sesamum radiatum*, windows of 0-1 K-mers),
  homoeolog agreement 665 of 1,119 pairs to 666 of 1,110. Per lineage, window right against replaced call right: *Solanum* 76
  vs 4, *Aegilops* 8 vs 0, *Chlamydomonas* 12 vs 0, *Capsicum* 10 vs 0. The 140 moved calls with truth are right 107 times
  where about 11 would be right by chance (the scorer's chance); the calls they replaced, 4 times against about 8. Still
  open: 77 calls flagged beside their window, within the readouts' resolution (15 genomes), window right 64 times and call
  13; and 2 checks with no gain, run on the development and added genomes: running the line in arms where it does not run now
  (+3, -4 on the `low` calls it would reach, from 0.17's F-arm windows) and narrowing a wide call (at least twice the window's
  width) to a window inside it (both right in 64 of 65, but the window's midpoint closer to truth only in *Populus*, 16 of 16;
  farther in *N. crassa*, 24 of 24).
- **The pair test (0.19, `fam_rep_pair`).** The family windows that hold a cluster are tested against the repeat-density peaks
  (`famline.with_repeats`: overlap, chance over the span both lines read, P ≤ 0.01, most chromosomes, each left out in turn);
  where that passes, the line acts as where its own test passed. Registered with criteria after the counterfactual on the
  stored 0.18.0 runs; replayed: 21 `low` calls wrong to right (*Ae. tauschii* 12, LA2134 8, moss 1), none right to wrong, no
  confident call changed, panel agreement 666 to 667 of 1,110 pairs, no change on the genomes added in 0.17. A code review
  found the first form's chance spread over the whole chromosome (a quarter too small, since neither line reads a terminal
  eighth) and empty windows counted as agreements; fixed, which undid its one move in the holocentric *Luzula sylvatica*.
  Still: both lines read K-mer copy number, so the pair cannot tell a centromere from any repeat cluster the two share; it
  passes genome-wide in *Luzula* (acting nowhere) and on siamang's 4 clustered windows of 25. A test of the family line
  against an independent input (Hi-C: #81) is the stronger route.
- **The move not made (0.16-0.17).** Of the `low` calls it contradicts (outside the terminal eighths), its window is right on 89 of 110
  in the release (15 genomes: 13 *Solanum*, *Ae. geniculata*, *Chlamydomonas*) against 8 for the calls, but on the panel the
  homoeologous pairs touched came no closer (64 pairs: 24 closer, 27 farther; agreeing 20 → 17). Such calls are flagged
  `fam_elsewhere`. In *Solanum* FASTA-only arms this is the largest headroom left.
- **The test is not calibrated.** A family 31-mer votes at most once per chromosome, so one family that clusters once per
  chromosome passes wherever it clusters (tomato: the 1-Mb peak on 7 of 12 chromosomes is one family of 365 linked 31-mers).
  With each genome's own copies and every repeat unit moved as a whole to a random place on its chromosome, it passes at its
  1% level in 13-52% of draws in each of 11 monocentric genomes (133 of 400); synthetic genomes whose planted families
  cluster at independent random places pass in 1-10% (3 settings of 100). Holocentric genomes did not pass until 0.17's
  *Leptidea sinapis*, which passes (its calls stay `low`).
- **A family-level null, tried in 0.16.1, not adopted.** 31-mers were grouped into families by linkage (copies side by side
  at the same distance in at least 3 places) and moved as units, against criteria set beforehand (holocentric genomes fail;
  planted controls pass at most 2% at 0.01; seeded; no choice by truth). Moving each 31-mer alone passed 199 of 200 planted
  nulls; moving whole families had no power (planted positives 0 of 50, tomato P 0.93); counting each family once per
  chromosome (four linkage versions) passed none of 20 planted nulls and none of 10 planted positives, but 64% of semi-real
  *N. crassa* draws, where one ~7-kb unit split into several families. The grouping is the problem: a diverged family splits
  into parts that seem to coincide, and a looser linkage merges neighbors and leaves no power.
- **Tested on the genomes added in 0.17, not adopted.** The move (`fam_over_low`: the `low` call moves to the window and stays
  `low`) was registered with its criterion before any new truth was examined: in at least 3 lineages not used to make it, the
  moved calls right at least twice as often as the calls they replace. Held out, the line contradicts `low` calls in two
  lineages only: *Gossypium* (window right 1, call 0, of 1) and *Populus euphratica* (window 2, calls 3, of 3). Pepper, whose
  windows were part of the rule's basis, gives 10 against 0 of 17. On the development benchmark, replayed with the move, 153
  `low` calls became right and 8 wrong (all *Solanum*), no confident call changed, and the panel's homoeolog agreement stayed at
  665 of 1,119 pairs. Why *Populus* differs: its satellite calls are 5-12 Mb wide and right on 19 of 19 chromosomes (chance 44%
  each), while the 200-kb family window is right on 18 of 19; of the three windows the move would take, two lie 270-350 kb
  outside their wide right calls and are right, the third 3.6 Mb past its call and wrong. The window is the more precise readout
  where both are right; the move waits for lineages where calls are narrow and the line passes.
- **Settle:** more truth where the line passes and the calls are `low` (#35: oat, wheat, other Solanaceae with ChIP). For the
  test: a null that deals each family's clusters among chromosomes by length, which tests the line's own claim (the old test
  passes 8 of 100 such planted genomes); or family membership from `tes/` annotations, which removes the grouping problem.
  **Code:** `famline.py`, `fuse.py` (`fam_only`, `fam_over_low`, `_fam_speaks`, `_fam_alone_against`, `fam_elsewhere`).

### 77. Leave-one-out for the one-locus tests

Open. Since 0.16.1 a test that validates one line by its agreement with another acts on a chromosome only at the weaker of the
genome's verdict and the verdict on the other chromosomes (design.md, Principles). Not so yet: the one-per-chromosome tests of the
FASTA lines (`at_only`, `rep_only`, `fam_only`, `at_chose_alt`, `fam_elsewhere`) and the satellite engine's karyotype and
signature tests, where a chromosome's own peak counts toward the pass that then places or flags it; leaving each chromosome out
reruns the 10,000-deal null per window size per chromosome (up to 200 x 9). Choices made on the whole genome also stay: the AT and
repeat window size, the methylation scan direction, the Hi-C engine's partner windows. First measure how many passes depend on one
chromosome. **Code:** `loo.py`, `atline.scan_profiles`, `sat/karyotype.py`.

### 81. The repeat-family line tested against Hi-C

Open (0.19, a lead). The family windows are tested against Hi-C's prior-free peaks and cis extremes in every run with Hi-C
(`fam_hic`, reported only: the line never pairs; since 0.19 only windows that hold a cluster, with chance over the span the
windows can occupy). In the 0.19.0 release runs the test passes on most chromosomes in barley (prior-free 6 of 7, P 3.7e-9;
the family test alone fails, P 0.20), *C. neoformans* (prior-free 9 of 9; cis 9 of 9 in G1), *N. crassa* (3 of 4),
*V. dahliae* (8 of 8), *S. pombe* (3 of 3), and in tomato, TS-60 and LA0458 (cis 9 of 12, 8 of 12, 7 of 12). Two lines from two inputs validating each other
is principle 2, the standard by which a trough pairs with a Hi-C call (`at_pair`, which needs no passing trough test); 0.16.1
removed `fam_pair` because the family test alone is not calibrated, a reason that does not touch this test. A pairing at
`pass` (the Hi-C call takes the window's agreement as a second line, one level up) would raise 19 right `low` calls in the
0.18.0 and 0.19.0 release runs alike (21 counting `cis_end_pair`, which stays `low` by its own rule; tomato and TS-60 with
and without `tes/`, *S. pombe*) and make 2 confident errors (a *C. neoformans* G1 cis
call 1 bin off, in two arms). **Settle:** a pairing rule registered with its criteria; *C. neoformans*' two cis near-misses
(design.md: cis and trans as `medium` would make them confident errors) kept `low` by a reason of their own, or the rule
dropped. **Code:** `famline.py`, `repline.with_hic`, `fuse._refine`.

## Methylation

### 16. The CHG line has changed no call

Open. Only *P. annua*, *Arabidopsis* and rice have CHG data here, and the line has never supported or moved a call on scored data.
*P. annua*'s five samples are other plants, so they do not decide, though the signal is real (the dip is the chromosome's lowest
point on 12 of 14). *Arabidopsis*' expected domain (315 kb, from genome size) is far below its CEN180 arrays (2.2-3.5 Mb), so the
reference ring (1.5-4 times the domain) falls inside the arrays. Rice T2T-NIP with same-assembly ONT CHG (0.16): the signature
forms (leave-one-out on 7 of 12), `centromere_like` on 4 of 12 calls (all right), but every rice call is `high` already. Downloaded,
not run: barley Morex leaf WGBS (bigWig) and *S. verrucosum* CPC54 ONT CG/CHG (another genotype than the benchmark's).
- **D, the domain size**, is a maize prior for every genome (22.2 Mb over Mo17's 10 centromeres, scaled by genome size, slope 0.97,
  Plackova et al. 2021); it sets the window, ring and candidate spacing, depends on the chromosomes listed, and is computed twice
  (`pipeline.py`, `methfuse.py`). A D measured from the anchor calls was never tested on a second same-plant case.
- **A per-site floor** (MIN_CALLS_SITE 3), which the CpG line dropped for per-bin pooling.
- **Fraction-only input**: the reader takes modkit or ENCODE bedMethyl only, so the public *Solanum* bedGraphs cannot be read.
- **Settle:** same-plant CHG with CENH3 truth (#35; *S. verrucosum* CPC54 first), with D from the genome's confident calls (median
  width, else the prior, reported) and CHG pooled per bin. **Code:** `meth/params.py` (D_REF_BP, D_REF_G, D_SLOPE, MIN_CALLS_SITE),
  `meth/track.py`, `meth/io.py`, `methfuse.py`.

### 55. CpG kinetochores outside primates

Open. The CpG line was designed on the primates it is benchmarked on (rhesus, *Arabidopsis* and HG002 were not used to design it),
and its specificity rests on rotated tracks and one plant.
- **No negative**: mouse should fail, but its ONT reads carry no modification tags (a HiFi 5mC track would do). No grass, other
  vertebrate or holocentric genome with truth run. Unused: the HGSVC3 CDRs (#35), giraffe's and rhesus's ONT methylation.
- **A gate without a majority**: with five chromosomes the gate has little power (2 of 4 at chance 0.05: P 0.014); wide calls
  weaken it too (#73). CG-only samples decide without a provenance test.
- **Small arrays** hypomethylated as a whole (bonobo and Bornean orangutan minicentromeres) are never refined (10 bins with data
  needed); a wrong array cannot be told (#38).
- **Genomes without truth**: the duck passes on 2 chromosomes of 50 (0.15.0's own test, with every rotation offset, passes none):
  21 of its 47 calls span at least a sixth of their (micro)chromosome, where no exact test within the chromosome reaches a small P;
  the width alone would pass it (43 chromosomes). The house wren likewise (0.15.0 with every offset: 0 of 40), which the depths pass.
- **Malayan tapir** (#87, HiFi, held out): the gate passes, and the CpG kinetochore lies within 75 kb of the ChIP's domain inside
  the array on 6 of 6 chromosomes where the ChIP shows one, overlapping it on 4.
- **Chromosomes are not independent under a shared move**: the toad's track moved by the same share of every chromosome (a
  quarter, a half) still passes the gate, though moves drawn per chromosome pass on 0.05% of simulated genomes; Fisher's method
  assumes the chromosomes' P values independent. Lead: a gate calibrated against moves shared by all chromosomes.
- **A perturbation**: CHM13 clones whose methylation was changed by dox moved CENP-A (PRJNA1270043, fiber-seq and DiMeLo-seq).
- **CpG raises `low` calls since 0.20** (`cpg_dip`), on vertebrate evidence only. A `low` sequence call nothing contests, whose
  own arrays pass the positional test while no other array of the chromosome holds a CDR-like dip, is `medium`; the gate's
  references fall back to every call where `high` and `medium` ones are too few. On the six development vertebrates with CENP-A
  truth in the VGP batch (bonobo, chimpanzee, Bornean orangutan, horse, chicken, stickleback), calls forced to `low` and then
  raised were right 26 of 26 times, calls put on a wrong array on purpose were raised 0 of 67 times, and with the track
  shifted along the chromosome 0 of 440. In the benchmark replay it raised 2 calls (CHM13, siamang), both right. With the
  rule the VGP batch would raise 366 `low` calls in 74 genomes, which no truth checks. No plant: *Arabidopsis* fails the gate.
  The shared-move weakness of the gate (above) applies to this rule too.
- **Settle:** kinetochores within 50 kb of the HGSVC3 CDRs; a mouse HiFi 5mC track fails the gate; in the perturbed clones the
  called kinetochore follows CENP-A; rotated controls silent; `cpg_dip` calls right at `medium`'s rate on a plant and on a
  vertebrate outside the six. **Code:** `cdr.py` (`Chrom.supports`), `fuse.py` (`_cpg_supports`).

### 73. The CpG test in wide calls

Partly done. The positional test compares a call's dips with those that methylation from anywhere on the chromosome makes on the
same array bins, so its power falls as calls widen. Since the width joined the depths (0.16), gorilla (calls 3.5-8 Mb) and the
macaques pass with both technologies, gorilla's kinetochores on DiMeLo-seq CENP-A on 9 of 9 truth chromosomes. Open for genomes of
small chromosomes (duck, #55). Tried: Stouffer's method for the gate (rescues nothing, lowers siamang); testing only the largest
array run (arrays fill 90-99% of calls). **Leads.** The active array alone, where the satellite line can name it (HOR structure); a
test of the dip's place within the array rather than its depth against the chromosome; for microchromosomes, rotations across
chromosomes (which changes the question: chromosomes differ in methylation as a whole). **Code:** `cdr.py`.

## Inputs, chromosome set and other features

### 8. Large unplaced scaffolds and dot chromosomes

Partly done. On 121 polyploid assemblies with known chromosome lists, the length rule keeps 31 sequences outside the lists (1.5-117
Mb) in 12 assemblies, and extra sequences dilute the prevalence tests (on the lists *Cissus* gains 14 `high` calls, *Mimulus* 16;
*Malus toringoides* moves 19 calls). It also drops a dot chromosome alone after a tenfold gap (*D. melanogaster* chr4 without the Y),
dots before a tapering scaffold tail (a simulated 37-chromosome bird karyotype keeps 31), and small chromosomes spanning a tenfold
range; it keeps organelles (yeast's mitochondrion, NC_001224.1, enters every *S. cerevisiae* denominator). MAX_CHROMOSOMES 50 (a
warning) and MAX_SEQUENCES 5,000 (no one-per-chromosome test) express one concept 100-fold apart. **0.20** leaves out sequences named like unplaced
scaffolds (a name stem of two or more sequences that none of the sequences holding half the assembly has, tenfold shorter in the
median) and, where no length gap exists and most of the set's sequences hold under 0.1% of the assembly each, keeps only the
larger ones with a warning. On 565 VGP assemblies with NCBI's chromosome lists (held-out genomes left out) scaffolds kept as
chromosomes fall from 15,532 in 142 assemblies to 13, the chromosomes missed stay 541 of 14,901, exact sets rise from 343 to
405, and no assembly is worse. Still wrong: assemblies whose scaffolds are named like chromosomes or as long as them
(*Peromyscus*, *Pipistrellus*; both now warn and need a chromosome list), the 541 missed chromosomes (bird microchromosomes and
dots below the gap), and every case above that names give no help with. A cutoff by length alone was tried first and missed
2,102 real chromosomes (design.md, Choices tested and rejected). Complete molecules left out
(telomere arrays at both ends) are named (`left_out_telomeric`), never added; it fired in none of the 0.15 release runs and cannot
act without a telomere unit (#56). **Settle:** large scaffolds kept without a telomere, centromere-like array or genes flagged; an
organelle test from the sequence (the organelle rRNA context `rdna.py` reads, or size and copy number); the 121 lists, *D.
melanogaster*, bird karyotypes and the simulated karyotypes as regression tests, the rule's 383 assemblies unchanged. **Code:**
`inputs.py` (`chromosome_set`, `scaffold_names`, `tiny_tail`, `left_out`), `meth/track.py` (`chromosome_count`).

### 56. Telomeres and rDNA arrays the benchmark does not count

Partly done: benchmark.md ([Other features](benchmark.md#other-features)) lists every genome's telomere unit, ends with an array,
complete chromosomes and 45S arrays. Open: a unit is learned only from arrays at two ends or more (`telomere.MIN_ENDS`), so potato
(one 378-bp TTTAGGG array at chr11's start), *S. pombe* (at most 8 copies of a GGTTAC-like k-mer per 10 kb) and *C. nigoni* (one
240-bp TTAGGC array, under `MIN_ARRAY`) get none, and a single-end array is not reported. NOR recall was never measured (goat:
arrays on 3 of its 5 NOR chromosomes); the 45S scan needs 3 motif copies, so a collapsed 2-unit locus is missed (*Cryptococcus*
JEC21). Four T2T mammal ends hold an array the truth rule (terminal 10 kb) does not count, never inspected. **Settle:** single-end
arrays reported; a 2-copy rDNA rule from the organelle context the 45S scan reads; telomere and NOR recall in the benchmark tables.
**Code:** `telomere.py`, `rdna.py` (`MIN_UNITS`).

## Several plants

### 22. Pa1A in other P. annua plants

Waiting for data. Young CRM insertions of four of the five other plants cluster 9-15 Mb from Pa1A's centromere (163.0-169.4 Mb),
which suggests other centromeres; J10's lie inside it, and C11 and J10 show a plant-only methylation dip at their clusters. 0.15
calls Pa1A at 163.0-169.4 Mb (`high`, #31), with plant verdicts 4 `shared` (C11, J10, P3, R1) and 1 `unclear` (I3). Over all 70
plant-chromosomes: 59 `shared`, 5 `unclear`, 2 `possible_shift` (J10 Pa4B, Pa5A), 2 `call_absent`, 2 `no_data`, none `shifted`, at
4-8× reads. **Settle:** CENH3 ChIP or deeper long reads from those plants.

### 57. Per-plant verdicts that depend on other chromosomes

Open. A plant's verdicts change when another chromosome's call moves: when 0.13 moved Pa1A, J10 Pa4B went from `shifted` (loss q
0.015) to `possible_shift` (q 0.32) at the same site, and R1 Pa3B from `shared` to `unclear`. The cause (the multiple-testing pool
or the between-plant test) was not traced. Untested since 0.1 (plants.md, Untested): the noise model on two samples of one plant,
coverage below about 2.5×, the per-plant Hi-C path (pairs cannot be genotyped, so another plant's library decides as `unknown`).
**Settle:** a leave-one-call-out check of each verdict; one sample's reads split in two must come out as the reference plant.
**Code:** `plants.py`, `provenance.py`.

### 84. Orthologous centromeres across related genomes

Partly done (maize NAM, 0.19.2: placing tested and not adopted, reporting open). Given related genomes (lines, species), cenfuse
could infer orthologous centromeres. Where one genome's call is weak or missing and its ortholog's is strong, the strong call
could place the weak one. Compared side by side, the calls could also show biology: centromeres that shift position or
composition, and replacement (a new centromere activated, the old one silenced). Placement and confidence could then lean on each
other across genomes. The two aims pull apart: placing a weak call from a strong one erases the very shifts the comparison should
report, so only truth separates a shift from an error. A panel check by coordinates alone already caught the 13 0.19.1 calls 29-57
Mb off CentC (#83).
- **Data.** The 26 maize NAM founders, scored against CENH3 ChIP mapped to each founder's own assembly (#45). Orthologous loci
  come from synLTR (formerly LTRtrace), whose genotype table gives 656,506 LTR loci a state in every founder (an insertion, a solo
  LTR, a truncated copy, the empty site where another founder has one, or unresolved). 139,041 of them lie within 30 Mb of a call
  or CRM core in at least 2 founders. The analysis code and outputs sit outside the repository (caleb_nam `scripts/cen_orthology`,
  `scripts/cenh3`, `runs/cen_orthology`, `runs/cenh3`, memo.md of 2026-12-02).
- **Placing from orthologs, tested and not adopted.** Each position was carried between founders through the 20 nearest synLTR
  loci both share, taking each locus's local orientation, so inversions do not break the projection (a single colinear chain did,
  on chr2). The median of the other 25 founders' projected calls is right on 202 of 242 chromosomes and each founder's own call on
  210. It does not help even where the founder's own call is weak (`medium` 37 against 43 of 49, `high` 165 against 167 of 193),
  nor on the 16 `satellite_beside_core` calls of #82 with truth (10 against 15). The consensus lands on the shared CentC array,
  which is where the founders differ.
- **Recent insertions from the panel mark CENH3, but one genome's own LTR ages do as well.** CRM copies present in only 1 or 2
  founders (of at least 8 typed) lie inside the CENH3 domain (within 0.2 Mb) 67% of the time, those shared by 3 or more 42%. The
  densest 1-Mb window of a founder's private CRM copies, searched 6 Mb either side of its call, lies within 1 Mb of CENH3 on 216
  of the 224 chromosomes that have any (chr5 24 of 25). Each founder's CRM copies with identical LTRs do as well without the panel
  (234 of 242, #85), so for placement the panel's recency is at most a backup where LTR ages are unreliable.
- **The disagreements are real shifts.** On chr5 CentC sits at one orthologous place in all 26 founders, yet CENH3 lies 2-4 Mb to
  its left in 14, to its right in 9 and on it in 2. In B73 coordinates the domains fall at two places, 104.1-106.4 Mb and
  110.3-111.9 Mb, not along a continuum. Both flanks are rich in CRM insertions shared by the founders. The right-hand founders
  share one LTR haplotype on the left flank (presence/absence distance 0.05 among them against 0.15 to the rest, permutation p =
  0.0005). On chr10 the domains fall at three places in B73 coordinates: on a minor CentC cluster (48.8-50.1 Mb, HP301, Il14H,
  M37W, Mo18W), between the clusters (51.0-52.7 Mb, 7 founders) and on the main cluster near 52.5 Mb (13 founders, 11 of them
  tropical, whose main cluster usually holds more large arrays). Founders with near-identical haplotypes use different sites (P39
  and HP301 differ at 1.5% of polymorphic LTR loci). Chr7 moves to a second CentC locus in CML69 and Tx303, and chr8 and chr9
  shift 2-3 Mb in B73 and Oh7B, which share one haplotype on each.
- **CentC follows the homolog and the haplotype.** Each centromere's main CentC block was profiled by its 16-mers (square-root
  frequencies, cosine similarity). Homologs in different founders score 0.91 (median), other chromosomes 0.70 whether in the same
  founder or not, and the closest profile is a homolog for 257 of 260 centromeres (B97 chr6 resembles chr1, HP301 chr1 resembles
  chr7). Within a chromosome, founders closer in LTR haplotype (B73's call ±5 Mb) have more similar CentC on 7 of 10 chromosomes
  (Mantel ρ -0.32 to -0.80, p = 0.001). The exceptions are chr1 and chr6, whose CentC varies least, and chr9 (p = 0.07).
- **A chr2 inversion.** The chr2 calls of CML322, Il14H, P39 and Oh7B lay about 18 Mb from the panel under a single colinear chain
  and agree with it under local projection, which points to a large pericentric inversion in those four.
- **Truth checks.** The two ChIP studies agree within 1 Mb on 88 of 93 chromosomes. The five exceptions (Il14H 4, HP301 chr9) were
  left out, with two where uniquely mapped reads put CENH3 elsewhere (CML322 chr2, Ms71 chr5). The 2016 Il14H sample matches its
  assembly as closely as the 2021 one (1.4 mismatches per kb of uniquely mapped reads), and its strongest peaks on chr1
  (117.8-118.3 Mb) and chr3 (218.2-218.6 Mb) lie in arm sequence without CentC or CRM and show weakly (3-4-fold) in the 2021
  sample too. These may be ectopic CENH3 sites. The 2016 HP301 sample fits its assembly less well (3.5 per kb against 1.2-1.6 for
  the other HP301 sets), so it may come from another seed stock.
- **Settle:** what is left is reporting. A comparative output would list where each genome's call, core and main array sit in the
  others' coordinates, flag a call off the orthologous satellite, and say which neighbours share its haplotype. Whether it helps
  outside maize needs related genomes with truth (the *Aegilops* and *Oryza* panels).

## Reporting and outputs

### 58. Report wording and undocumented outputs

Partly done (0.14: failed sections recorded in `incomplete`; every column documented, with a test; 0.16: `hic_sequence_conflict`
reworded as a note, `hic_rabl` documented apart from the Rabl-axis tests, a genome-level verdict, #44). Open:
- **One table of flag → basis phrase, caveat phrase and settling input**, read by `basis` and `caveat`, tested flag by flag (#63).
- **`tes/` advice where it cannot act**: caveats advise `tes/` in mammals and fungi too (`interpret._could`; the siamang's confident
  misses, every *C. tropicalis* no-call); cenfuse does not know the lineage.
- **The HOR summary**: the strongest class period equals the top tandem unit on 6 of 46 HG002 calls (`sat/hor.py`).
- **No per-run homolog check** (homoeologs, haplotypes), though cheap (one goat's assemblies chose different main families); the
  panel check (#68) runs outside cenfuse.
- **Replaced calls**: their own confidence is not stored; `basis` calls a replaced long-unit array a "weak satellite array".
- **A Hi-C call inside a decisive LTR core** (`cis_only`, `cis_trans_pair`) gets no `te` support (`fuse._support` counts the
  core only through a strong peak's second line), so its caveat says "no sequence or LTR evidence at this place"; 0.16.1 only
  stopped listing the core against it. No release call is affected; `support` also feeds the long-unit rule, so change both together.
- **Code:** `interpret.py`, `output.py`, `sat/hor.py`.

## Speed, memory and reproducibility

### 5. A faster search

Partly done: since 0.11 long models search with low-complexity tracts neutral, 1.00-4.93× faster on 14 genomes. Open:
- **What it does to results.** Over 14 full reruns no chromosome with truth (143) changed, but only 8 of those genomes have truth and
  the rest of the benchmark replays older searches (#34). Overlapping families trade the lead in *Cuscuta* and *Panax* (19 calls
  change main family, 2 change place): a neutral model scores less, so a close family without a tract wins the overlaps (cotton: 906
  copies move to a relative). **Settle:** every arm rerun from the search; overlaps compared only on positions both models can score.
- **The cost of real hits.** Chain families hit nearly everywhere; dense short-unit arrays hold the rest (alpha satellite: 62% of
  CHM13's CPU; mouse: 14 dispersed models took 95% of a 2-Mb chunk). Tried: [Tried and set aside](#tried-and-set-aside-not-in-designmd).
  **Settle:** a search that treats the seed arrays apart, with monomer and array tables equal to the stored ones (CEN180 on Col-CEN:
  66,131 in Naish 2021, 67,241 by the satellite engine).
- **The runtime model** of the progress estimate (model length × genome size) fails on heavy genomes (*Panax*: 7.9 h predicted, over
  25 h actual; R² 0.72 over 104 genomes). Runs record their cost (`run_info.json`).
- **Code:** `sat/annotate.py` (`search_cost.tsv`, `resolve_overlaps`), `sat/util.py` (progress).

### 6. Faster seed clustering

Open. BLAST takes 98% of seed clustering, driven by multimeric seeds (*Acanthus* 76 min at 16 threads; median over 106 genomes 0.7
min), and the clustering reads little of its output (*Acanthus*' heaviest round: 7.0% of the HSPs). The thread count changes no
family (*S. verrucosum* and *Acanthus* at 4 and 16 threads), though BLAST's hit lists depend on it below what the clustering reads
(`sat/families.py`'s comment says the hits are identical). Tried: aligning only the consulted pairs (10× faster, but hit lists
differ for 0.2-0.5% of them, so not exact); a fixed partition of queries over single-thread BLAST processes (0.79× on the heaviest
round, not identical). **Settle:** a two-pass search (the best HSP per pair, then full tiling only for consulted pairs) with
identical clusters and representatives on every stored seed set. **Code:** `sat/families.py` (`cluster_seeds`, `blast_pairs`).

### 7. The FasTAN crash, reported upstream

User's decision; not filed yet. A 642.5-kb window of *Oryza minuta* (GWHESQK00000003:29,940,000-30,582,500), about 90% one satellite
array (15-mer spacings of 243 and 342 bp), aborts FasTAN 0.8 every time (`malloc(): corrupted top size`); neither half crashes
alone. *Sonchus oleraceus* crashed at another site. cenfuse recovers by splitting the piece (757 rows after 4 splits, nothing
skipped). **To do:** file with the reproducer (`FAtoGDB`, then `FasTAN -m -p -T1` on the window) and cenfuse's crash table; keep
the splitting.

### 60. Reproducibility across environments

Partly done (design.md, Engineering notes): `run_info.json` records the versions of cenfuse, Python, packages and every tool, the
inputs' fingerprints and the cost; `environment.lock.txt` pins the exact environment; the seed cache keys on FasTAN's binary and
layout state; `--satellite-dir` warns on another version; workers log under every start method. Open: on macOS, without `setarch`,
about 1% of FasTAN's array cuts differ (a warning only): measure what that does to calls and state it. CI
(`.github/workflows/tests.yml`): record its first result. **Code:** `manifest.py`, `sat/seeds.py`, `sat/fastan.py`.

### 61. Memory

Partly done (0.20: the raw hits, below). The satellite search holds about one workspace per thread (about 2 GB for 2-kb units) with no cap, so `-t 32` on a 64-GB
node can be killed. Peaks reach 74 GB (rhesus, 12 threads), well above 12 workspaces, unexplained; the 13 tomatoes (0.8-1.2 Gb, 16
threads) peaked at 7-46 GB, so genome size and threads do not set it. The CHG line holds about threads × 1-2 GB; the 3D
feature-class test builds dense N × N matrices and is skipped above 15,000 bins. Tried: [Tried and set
aside](#tried-and-set-aside-not-in-designmd). **Settle:** profile the rhesus peak; then a `--max-memory` option limiting concurrent
long-model searches, with identical outputs; the feature-class statistic from the sparse matrix. **Code:** `sat/annotate.py`,
`hicfuse.py` (`feature_contacts`).

**Raw hits kept to the end (VGP batch, 2026-12).** `search_genome` keeps every hit nhmmer reports (E ≤ 10, `NHMMER_REPORT_E`) as
an 11-field tuple in `out[c]` until the whole genome is searched, and only then runs the significance test per chromosome. The
short-beaked echidna (GCF_015852505.1, 2.2 Gb) reported 171.5 M raw hits and kept 0.7 M (0.4%) as monomers. A row takes about
264 bytes (measured with `tracemalloc`), so the raw rows alone come to about 45 GB of the run's 106-GiB peak (24 threads, 2 h 43
min). Fewer threads did not help. The run was killed at its memory limit with 29 threads (55 GB), 17 (85 GB) and 8 (91 GB, 60%
through the search). The rhesus peak may be the same cost (not checked). The v4-v5 trial of freeing hit rows ([Tried and set
aside](#tried-and-set-aside-not-in-designmd)) was measured when per-search pipelines held most of the memory. **0.20.** Each search's hits are packed into a typed array as it returns (53 bytes a hit against about 264), without the hits
that can never count: neither significant alone nor a whole copy, the only hits `run_significant` returns or reads, unless
they touch a stretch two chunks share, where the first of two duplicates must stay. A chromosome's hits are freed once
resolved. Monomer and array tables are the same byte for byte on *Arabidopsis*, rice, chicken and the echidna (annotate stage
alone, lab server, `v0.20_dev` `c2_mem.py`). Echidna, 24 threads: peak 97.9 GB with 0.19.3 and 48.3 GB with 0.20, 3 h 18 min
and 3 h 12 min. Genomes with few reported hits barely change (0.19.3 then 0.20: chicken, 4.7 M hits, 53.1 and 51.4 GB;
*Arabidopsis* 7.0 and 7.2 GB; rice 0.60 and 0.54 GB), so the chicken's and probably the rhesus's peaks have another cause. Against the table the Anvil run stored, both
codes on the lab server differ in the last digit of the E-value on 501 of 742,419 monomers (#60); the arrays are identical.
**Still open:** what holds the echidna's remaining 48 GB and the chicken's 51 GB (not profiled; the per-thread workspaces
are about 2 GB each), and resolving each chromosome as soon as its last chunk is collected, which would free a chromosome's
packed hits before the genome is finished. **Settle:** a memory profile of the chicken search by stage.

### 62. Hi-C engine speed

Partly done in 0.14 (the 139 Hi-C stages 4.6 h instead of 8.5 h, every number unchanged). Open: each Hi-C library reruns the
whole stage; a 2n = 80 polyploid was never timed on real data. **Settle:** identical tables, faster on chicken and a 2n = 80
polyploid. **Code:** `hic/confidence.py`, `hicfuse.py`.

## Code and docs

### 63. The integration cascade and other large functions

Partly done in 0.14: `fuse._decide` is one function per rule in a declared order (`CASCADE`, `PHASES`), each call names its rule
(`rule`), and an equivalence test checks it against 0.14.0's single function. Open:
- `interpret.genome_section`, `caveat` and `basis` need coordinated edits for every new flag (#58); `pipeline.Run._run` is long.
- `hicfuse.py` holds four concerns and drives the Hi-C engine through a hand-built argparse Namespace (a library call instead).
- Binomial tails written several ways and the Hi-C confidence tests twice (one `stats.py`); the chromosome-set rule lives in the
  methylation engine; the LTR signature is computed twice per run and `tes/` parsed about six times.
- The four CLIs differ in exit codes, logging and the meaning of `-o`; the engines' CLIs are undocumented.
- Bare numeric literals inside functions (the constants test covers module-level ones only: closed #64).
- **Settle:** byte-identical benchmark outputs before and after; `test_fuse_rules.py` as the per-rule spec. **Code:** `fuse.py`,
  `interpret.py`, `pipeline.py`, `hicfuse.py`.

### 65. Tests that pass without running

Partly done in 0.14: `CENFUSE_REQUIRE_TOOLS=1` turns a skip for a missing tool into a failure; unit tests cover the checkpoint
layer, locks, manifest, constants, `cli.py`, `linetests.py`, `seqcalls.py`, `teline.py` and parts of `loci.py`, `methfuse.py` and
`provenance.py`; 1,232 tests pass (0.16.0). Open: the satellite tests use test-scale values for 13 of the 51 parameters (one slow
test at production values); the parallel family build is exact only while `frame_rotation` writes nothing a later step reads, a
premise guarded by a docstring (make it a test); the report's sentences are tested only end to end (#58); no fixture holds IUPAC
codes; CI's first result (#60). **Code:** `tests/conftest.py`, `tests/sat/sat_common.py`, `tests/fuse/test_fuse_e2e.py`.

### 66. Statements the outputs no longer bear out

Partly done (each release's docs are audited against its runs). Open: the audit as a release step (docs checked against each
release's outputs; docstrings citing benchmark sections, not numbers); figures not redrawn for the release say which release drew
them; potato's dips on CENH3 count 8 of 11 in the cis survey and 9 of 11 in the cis-trans text; `sat/families.py` on BLAST hits at
any thread count (#6).

## Tested, not adopted
## Note
Reopen only with new evidence.

- **3. Satellites specific to subgenomes vs the honesty cap.** Dominance judged within subgenomes (design.md, Choices tested and
  rejected). Reopen with CENH3 for an allopolyploid with subgenome-specific satellites (*Fragaria × ananassa*, Jin 2025: #35).
- **40. A centromeric satellite smaller than a shared family's cluster.** Potato's centromeres sit on kb-unit families (St24, 981
  bp, 299 kb at Cen1) while a 157-bp family dominates. Taking the largest cluster of families on at most 3 chromosomes places 2 of
  11 potato, 0 of 12 tomato, 3 of 12 *S. verrucosum*, 16 of 33 chicken, 4 of 17 *Chlamydomonas* (0.15): these satellites are rarely
  the chromosome's largest array. Reopen with a readout that does not need the largest array (#39).
- **67. Fragments and solo LTRs as a core locator.** The signature families' LTRs mapped back with minimap2 (one chromosome left
  out) peak on CENH3 on 248 of 299 chromosomes with an element core, against 237 for the element core and 248 for the age choice
  (251 both; 0.15): +3 for a new external stage. Reopen with a larger gain.
- **75. Split ties in LTR core profiles.** Of 52,949 core profiles of the 0.15 `tes/` runs, 82% have tied maxima of the smoothed
  counts and 50% tied maxima in separate half-maximum runs, so the leftmost maximum decides half of all cores. A tie-break by the
  run holding more elements moved 24 of 634 final cores (2 wrong → right, 4 right → wrong) and 3 seeds (0.16). A smoother density
  estimator would change cores broadly; not tried. **Code:** `sat/te.py`, `sat/signature.py`.

## Leads for biology

Hypotheses cenfuse's outputs could test; none is a finding yet.

- **Maize centromeres move between a few fixed sites, inherited with the haplotype but not always.** In the 26 NAM founders chr5's
  CENH3 lies at one of two sites 2-4 Mb either side of a shared CentC array and the right-hand site travels with one LTR
  haplotype, while on chr10 founders with near-identical haplotypes use different sites (#84). Schneider et al. (2016), whose ChIP
  this is, reported shifts among inbreds; whether the fixed sites and the haplotype link go beyond their work is unchecked. Test:
  the site each founder's progeny use in the NAM RILs, against the haplotype they inherit.

- **Young insertions mark where a centromere is now.** CRM copies are younger at Pa1A's Hi-C site than at its satellite (#31), and
  choosing the youngest comparable LTR peak moved 27 cores over 32 genomes with truth, 12 wrong to right and 1 right to wrong (#71).
  Test: centromeres that moved within a species with CENH3 tables (soybean, tomatoes: #35) should carry young copies at the new site.
- **Which lineage CENH3 binds.** Tobacco's CENH3 binds Tekay, not the CRM beside it; a Tekay signature marks all 13 tomatoes (18- to
  53-fold). Tekay may be the CENH3-bound lineage across Solanaceae (#46).
- **The Rabl configuration and condensin II.** The Rabl readouts pass in fungi, *Plasmodium* and barley, in no territorial nucleus;
  condensin-II-deficient lineages keep Rabl (Hoencamp et al. 2021). Predictions: Diptera (no CAP-G2) pass; human cells without
  CAP-H2 gain the alignment (public Hi-C); declustering mutants (*S. pombe* csi1) lose it (#14).
- **What clusters in a mammal nucleus.** CHM13's off-target trans peaks sit on pericentromeric HSat2/3 and β-satellite, not the
  active array; clustering differs between mammals at equal depth (pig, horse, sheep, giraffe fail; goat, rhesus reach support).
  `hic_architecture` labels about 50 genomes, without a compartment-matched null (#52).
- **The cis signal's sign**: a peak in tomato, rice and *C. neoformans*, a dip in potato and *Verticillium*, absent in mammals (#29).
- **Telomere repeats at bird centromeres**: chicken's interstitial telomeric arrays lie at its CENP-A windows (P 4e-21; Huang et al.
  2023); other bird T2T assemblies would show whether this is general (#41).
- **5S rDNA beside HSA1q42 genes** in every primate, horse ECA1 and pig SSC14: a 5S locus perhaps conserved across mammals.
- **Methylation and centromere position**: whether the CpG kinetochore follows CENP-A in CHM13 clones with changed methylation
  (PRJNA1270043) tests the CpG line's premise (#55).

## Tried and set aside (not in design.md)

Measured ideas that design.md's "Choices tested and rejected" omits. Reopen only with new evidence. *Where*: the development
folder (see Where things live; cenrep, cenhic: the engines' own projects).

| idea | result | where |
|---|---|---|
| `malloc_trim` after each search; model-major job order; `MALLOC_ARENA_MAX=2`; freeing hit rows | 229 GB; 125 GB; no change; no change (the fix was one pyhmmer pipeline per thread) | v4-v5 (#61) |
| smaller pyhmmer blocks | 5× less memory and 3× faster on a CEN180 job, but about 40% of raw hits keep their position (multimer models align at any phase) | v5 (#5) |
| tandem-copy models for short units | 4 copies: 43 s per 100 kb (1 copy: 0.1 s) | cenrep (#5) |
| a sample screen to skip dispersed families | 128 families skipped on 216 stored genomes with no false skip, none on real runs: under 7 chromosomes cannot reach P ≤ 0.01; array-poor families cannot be measured (moss's fam009, 41% of its CPU); dense chaining families give too few breaks; removing a family shifts the others' arrays | v8 (#5) |
| a BLASTN prefilter for long models; a minimap2 prefilter | lost 12% of the hit bp; never tested | v9 (#5) |
| BLAST `-mt_mode`; single-thread query jobs | identical in 12 of 13 reruns, mixed times; 1.6-1.9× per call, 3 of 873,000 hits differ | v9 (#6) |
| a CRM minority as the genome's marker | two right `high` *Arabidopsis* calls fell to `low`; 41 genomes changed | v6 (#46) |
| a share-in-core cutoff for specificity | a cut in a 0.18-0.24 gap fitted to five clades | v6 |
| sites in the core's binomial test too | cores moved in 113 of 220 replay genomes | v8 |
| element counts without a margin | failed its design case (*B. rapa* A09: call 16, core 18) | v8 |
| a core that may favor any cluster it touches | lost *Ae. geniculata* chr02U's CENH3 call | v3 (#9) |
| every candidate clade must disagree before a satellite is rejected | Triticeae chromosomes give 6-8 clades; nothing is ever rejected | cenrep |
| a two-fold concentration margin between clades | labels *Aegilops* genomes inconsistently | cenrep |
| agreement as "the midpoint of either interval inside the other" | 13 of 14 on *Ae. geniculata*, but overrides CENH3-bound satellite calls (CentO-C 4/8 in *O. minuta* C) | cenrep |
| a minimum fold for recruited families | right cores 155, 155, 148, 131 of 172 at none, 5, 10, 20-fold; barley 7 → 3 at 10-fold | v11 |
| an LTR core choosing the competing cluster | no benchmark case to build on (moss's 5 of 5 were solved another way) | v7, v11 |
| the dispersed test without the locus fold | moved 160 batch calls off retrotransposon-derived arrays (*Coffea*, *Glycine*, *Rosa*) | v3 |
| gate chance from the engine's null replicates | removed 1 of 2 spurious passes on randomized sheep; the whole-set majority removed both | v3 |
| full credit for blind bins; replacing only empty partner windows | supported a wrong bonobo call; right anchored peaks 97 → 86 of 139 | v3 |
| both flanks of an unmappable array rising | 75 of 82 centromeric gaps, but also 67 of 96 other gaps under 5 Mb | v3 |
| the fold center by the lower confidence bound | biased to the middle (barley 2/7) | v3 |
| numpy huge pages | the Hi-C bootstrap 30× slower on fragmented memory (now off at import) | v3 |
| peaks restricted to B-compartment bins | gorilla 0 → 0.60, *P. annua* 0.93 → 0.36: the E1 sign at centromeres is opposite in plants and apes | cenhic (#14) |
| arm-scale segregation across the centromere | CHM13 6 of 23, plants at chance | v10 |
| the compartment eigenvector or the trans fraction as a locator | at or near chance; the trans fraction works on a minority, in mammals only | v10 |
| an effect-size test of nucleus type | separated holocentric and randomized libraries from yeast, not Type I nuclei from Type II | v10 (#52) |
| a confidence cap on `hic_sequence_conflict` | the flag fires where the sequence calls are right | v8 (#58) |
| the arms' depletion as a locator | tomato 0 of 12, potato 0/11, rice 0/12 per chromosome (a mean effect only) | v11 |
| the engine's peak levels required for core-anchored Hi-C | cleaned the controls, but left no real hits outside genomes that pass anyway | v11 |
| the Hi-C table swapped for the core-anchored one | potato 6 of 12, short of a majority | v11 |
| CUSUM on the GC deficit; the window by the largest trough gap | *M. sympodialis* 0 of 8; wrong windows in *C. neoformans* and *S. pombe* | v11 (#28) |
| lifting the honesty cap where one-per-chromosome passes | chicken 27 right, 5 wrong; pig 8 right, 9 wrong | v11 (#41) |
| interstitial telomeric arrays as a line | only chicken beats chance (9 calls carry one, 3.9 expected, P 6e-4) | v11 (#41) |
| a genome-level holocentric flag | also on 25 of 26 siamang and 25 of 32 EquCab3 calls | v4 (#44) |
| CpG: a cluster whose valley floor is at most half the call's | 6 changes in 7 primates: 1 right (CM054652.2), 2 wrong | v4 (#38) |
| a CpG null from other satellite DNA; CpG bins as the mean of per-CpG fractions | infeasible (MFA8: 3.7 Mb outside the calls); MMU8 0 of 21 kinetochores at 1/16 depth | v4, v6 |
| a data-derived CHG domain size | rejected, numbers not kept | v5 (#16) |
| 45S arrays by the Rfam SSU HMM; even spacing for 45S arrays | stalled on low-complexity sequence; only 100 of 272 arrays are regular | v3, v10.3 |
| 5S from the satellite families' Rfam tags | misses units over 2 kb (mammals, birds) | v6 |
| sheep and goat CENP-A ChIP as truth | the antibody (CST #2187) recognizes phospho-Ser7 of CENP-A, absent in those species: at most 1.1-1.7× | v2 (#35) |
| loci split into dense runs; sparse clusters dropped | chimpanzee +5,757 loci; barley lost 108 of 156 subtelomeric loci | v8 |
| the family window and the repeat-density peak together over any `low` call they agree against | interior +44/-10, in a terminal eighth +29/-10 (0.18.0 runs): siamang loses 6 right calls, mouse and *Z. tritici* their right end calls; adopted only as a test (`fam_rep_pair`: on most chromosomes, windows that hold a cluster, interior calls), under which siamang's 6 are spared because their windows hold under 3 family K-mers | v20 (#76) |
| `hic_disagrees_weak` (a validated peak elsewhere, too weak to move) as a contest | such calls right 37 of 39 `high`, 7 of 10 `medium` | v20 |
| AT and repeat-density calls only where the chromosome's window ranks among the genome's N deepest (`first`) | calls off the deepest class right 30 of 32 | v20 (#77) |
| a right call narrowed to its overlap with the lines that support it | the domain stays in the narrowed call: LTR core 87%, Hi-C 75% (plants) and 44% (animals, beside the arrays) | v20 (#37) |
| a one-end (telocentric) rule: a family whose arrays sit at one end of most chromosomes is centromeric | the goat, sheep and horse chromosomes it reads right already have calls (0, 0 and 1 without one); under a sound null (pooled end satellites, the genome's own occupancy) 0 of 104 runs qualify; CpG dips on such arrays 40 of 217 against 30 of 227 elsewhere (P 0.15). Not built | v0.20_dev `c6_sim.py` |
| gene models that only narrow the subtelomere | 12 right confident calls lost in pig and horse (#89) | v0.20_dev runs/d1 |
| a repeat-density peak as a second witness for `low` satellite calls | measured, not built (the user's decision, 2026-12-17): `low` satellite calls right 265 of 496; where the peak overlaps the call 98 of 105 (74 of 80 without cotton), with the family window too 74 of 75; in the VGP batch the peak overlaps 1,401 of 7,180 `low` calls (20%, 8% by chance) | v0.20_dev `next_pairs.py`, `next_vgp.py` |
| the array closest to its family model as the active one | *N. benthamiana*: 8 of 13 within 1 Mb of CENH3, as for the largest | v20 (#78) |

## Closed entries

One line each; the full text is in git history.

- **11. Hi-C anchors where the sequence line is wrong genome-wide.** 0.12: the LTR signature makes better anchors, and where the
  test still fails Hi-C is tested against the LTR cores.
- **12. Cis signals of satellite-free centromeres.** 0.12: the cis profile, its sign and level tested against the LTR cores; without
  cores, #26.
- **17. Knobs and the size floor.** 0.11: `classify.related`'s period test works both ways, so maize's knob family no longer counts
  CentC's chromosomes (size floors: #39).
- **18. Organelle insertions called 45S arrays.** 0.11: a 45S motif hit counts only with nuclear context.
- **19. Long-unit calls are mostly wrong.** 0.11: an unsupported long-unit array is a feature, not the call (`long_unit_unsupported`).
- **20. The rDNA spacer tag at its threshold.** 0.14: the 11 *B. rapa* accessions run as one complex tag the family in all 11, 110
  of 110 calls right.
- **21. Moved calls whose sentences disagree.** 0.11: `caveat` reads the evidence `basis` reports.
- **23. A family's unit length can overstate its copies.** 0.11: `basis` gives the array's own spacing (`seq_spacing`).
- **24. Telomeres outside the rules.** 0.11: 13-29-bp units and loose stretches at sequence ends; genomes with no unit: #56.
- **25. Non-CRM centromeric LTR retrotransposons.** 0.12: the family-level signature, in which another lineage decides at 10-fold;
  CRM's own standing: #46.
- **26. The cis signal without `tes/`.** 0.13: the library's own trans contacts test the cis extremes (`cis_trans_line`); what
  remains: #32, #53.
- **33. Cis and trans at one locus as a confident call.** 0.16: the AT troughs are tested against the cis extremes too, and a cis
  call whose tested trough agrees is `medium` (`at_pair`; G1 *C. neoformans*: 5 calls, all on CENP-A); a tested repeat-density
  peak does the same (`rep_pair`; the repeat-family peak's `fam_pair` was removed in 0.16.1, #76).
- <a name="36-no-held-out-test-of-the-013-rules"></a>**36. No held-out test of the 0.13 rules.** 0.15, the user's decision
  (2026-11-08): no data are held out; rules made on few genomes are checked under Rules for any change, 3-5.
- **59. Checkpoints that miss changed inputs or code.** 0.14: one checkpoint rule (code, parameters, input content), `--force all`,
  an output-folder lock, atomic writes (design.md, Engineering notes); a changed search stage stops for `--force` by design.
- **64. Constants without a reason in design.md.** 0.14: every module-level constant has a reason, enforced by
  tests/fuse/test_constants.py, and docs/constants.md is generated from the code; bare literals inside functions: #63.
- **80. A composition line alone stays `low` however often it is right.** 0.20, the user's decision (2026-12-17): a `rep_only`
  call, and an `at_only` call whose troughs' test reached P ≤ 0.01 and whose deepest trough placed it, is `medium`. Replay of
  the 0.19.3 release: 153 calls raised, 151 right (*P. falciparum* NC_037281.1 wrong, in two runs).
- **69. Why a null test could not be run.** 0.16: a null that ran but could not score a chromosome is flagged `null_degenerate` (P
  written NaN); only `null_untestable` (too few partner chromosomes) counts as a test the peak could not take.
