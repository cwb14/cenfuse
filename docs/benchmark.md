# Benchmarks

How well cenfuse 0.20.0 finds centromeres, scored against centromeres mapped on the same assembly. Every result table
comes from one run of the release (2026-12-18): the 318 benchmark runs and 106 panel runs of 0.19.3 replayed with
0.20.0 (no call moved; 141 chromosome-runs of the benchmark rose from `low` to `medium`, 139 of them right, and
confident errors went 76 → 78, one *P. falciparum* chromosome in two runs: [how the benchmark was
run](#how-the-benchmark-was-run)), and the runs of the 22 genomes added in 0.17, replayed the same way ([their own
section](#genomes-added-in-017): 14 calls rose to `medium`, all right; confident errors 25 → 25).
Per chromosome-run, every result is in [benchmark/results.tsv](../benchmark/results.tsv), and for the added genomes
in [benchmark/results_017.tsv](../benchmark/results_017.tsv). A few checks of parts the release did not change come
from earlier runs, and one table from an early form of the LTR line; each says so: the Hi-C depth series, the CpG
line's kinetochore details, controls and survey of 83 vertebrates, the shuffled-LTR and shuffled-GC controls,
telomeres and rDNA, and T2T mammal runtimes.

- **72 assemblies.** 63 have a mapped centromere: 12 mammals, chicken, 39 plants (13 of them tomatoes), 2 green algae,
  8 fungi and *Plasmodium falciparum*. 5 more mammals are compared with another satellite caller, and 4 holocentric
  genomes are controls. *Poa annua* and *P. infirma* (no ChIP) show the several-plants mode.
- **22 more added in 0.17:** 17 with a mapped centromere (10 plants, the donkey, 6 fungi and parasites) and 5
  holocentric controls, scored in [their own section](#genomes-added-in-017) so that the tables below stay comparable
  across releases.
- **Each genome with each input set it has:** the FASTA alone, gene annotation, an LTR annotation (`tes/`), Hi-C,
  methylation, and randomized Hi-C as a control. The runs reuse each genome's stored satellite search and compute
  everything after it (fresh runs of two genomes from the FASTA give the same tables).
- **Development data.** No benchmark genome is held out: the rules were made with these results in view ([how the benchmark was
  run](#how-the-benchmark-was-run)). The genomes added in 0.17 were scored only after 0.16.1's rules were fixed:
  0.16.1's results on them show how cenfuse does on a genome it was not developed on. Three VGP genomes (the Malayan
  tapir, *Xenopus tropicalis* and the Japanese quail) are held out: scored once with 0.19.3, and once more with 0.20 to
  report this release ([held-out genomes](#held-out-genomes)).
- Every scored chromosome of these runs (call, confidence, rule, outcome, truth):
  [benchmark/results.tsv](../benchmark/results.tsv). Scorer, truth manifest and table scripts:
  [benchmark/](../benchmark/README.md). Every genome's overview: [gallery](gallery.md). How each rule works:
  [design.md](design.md).

## How calls are scored

- **Truth.** CENP-A CDRs (Logsdon et al. 2024: CHM13 and five great apes); CENP-A ChIP (crab-eating macaque; pig and
  horse, from other animals); CENH3 ChIP-seq of the assembled line (most plants, moss, *Chlorella*) or of a related
  line (sorghum, *Arabidopsis*); CUT&Tag (*Chlamydomonas*); the authors' published CENH3 centromeres (two *B. rapa*
  accessions with weak ChIP, *Ae. geniculata*, 11 of the 13 tomatoes); the CenSat active arrays of HG002; CENP-A
  windows (chicken); the CENP-A minor-satellite array (mouse); CEN/CENP-A/CenH3 coordinates (fungi, *Plasmodium*).
- **ChIP domains** come from one frozen rule: 100-kb bins, ChIP over input, the half-maximum run around the maximum, at
  least 4-fold. The outcomes do not hang on its two numbers. In the 18 genomes whose truth it made (60 runs), 3-fold,
  5-fold or 50-kb bins change no outcome on the 604-624 chromosome-runs both rules give truth; they add or drop
  chromosomes whose ChIP sits near 4-fold (3-fold: 26 more, 21 right; 5-fold: 20 fewer, 16 of them right).
- **Right**, as the frozen scorer rules it ([benchmark/score.py](../benchmark/score.py),
  [benchmark/truth.tsv](../benchmark/truth.tsv)):
  - mammals with CENP-A, *Arabidopsis*, HG002: the call overlaps the domain;
  - chicken, mouse: overlap or touch;
  - rice, potato, barley, horse EquCab3: within 4 Hi-C bins, or 1 Mb without Hi-C (barley 8 Mb);
  - the other CENH3 truths: within 1 Mb;
  - moss, *Chlamydomonas*, *Chlorella*: within 100 kb;
  - fungi, *Plasmodium*: within 1 Hi-C bin (10-50 kb), or 250 kb without Hi-C, which is lenient for centromeres of
    1-100 kb ([future.md #37](future.md#37-scoring-rules-and-controls-to-tighten));
  - mammals without CENP-A data: overlap with another caller's satellite locus (agreement, not truth);
  - holocentric genomes: any confident call is wrong.
- **Confident** = `high` or `medium`. `low` = cenfuse says it is unsure.
- **Chance** of a right call by luck, per chromosome: (call + truth + 2 × tolerance) / chromosome length. P is the
  Poisson-binomial tail of the right count.

### How close a right call is

A call is right however wide it is, so here is every right call against its domain
([benchmark/precision.py](../benchmark/precision.py)). In animals a call is the satellite array, about ten times wider
than the CENP-A domain inside it: it says where the centromere is, not which part of the array holds the kinetochore.
The [CpG line](#kinetochores-from-cpg-methylation) says that where it passes.

| truth | calls | right calls | median call width | median domain width | median midpoint distance (90th percentile) | midpoint inside the domain | median share of the call on the domain |
|---|---|---|---|---|---|---|---|
| animals: CENP-A, CenSat active array, minor satellite | all right | 802 | 3.44 Mb | 0.34 Mb | 0.40 Mb (1.66 Mb) | 46% | 17% |
| animals: CENP-A, CenSat active array, minor satellite | `high`, `medium` | 673 | 3.89 Mb | 0.30 Mb | 0.49 Mb (1.73 Mb) | 40% | 11% |
| plants and algae: CENH3 | all right | 868 | 2.36 Mb | 0.90 Mb | 0.33 Mb (1.56 Mb) | 54% | 27% |
| plants and algae: CENH3 | `high`, `medium` | 749 | 2.75 Mb | 0.90 Mb | 0.37 Mb (1.56 Mb) | 53% | 26% |
| fungi and *Plasmodium*: mapped centromeres | all right | 299 | 49 kb | 36 kb | 3 kb (20 kb) | 79% | 63% |
| fungi and *Plasmodium*: mapped centromeres | `high`, `medium` | 201 | 44 kb | 38 kb | 2 kb (18 kb) | 82% | 75% |

## How far to trust each confidence level

47 genomes, each with all its inputs: 633 chromosomes with truth, 599 right (94.6%), 7 confidently wrong.

| confidence | calls | right | wrong | share right |
|---|---|---|---|---|
| `high` | 407 | 404 | 3 | 99.3% |
| `medium` | 88 | 84 | 4 | 95.5% |
| `low` | 129 | 111 | 18 | 86.0% |
| no call | 9 | | | |

Over every genome with truth instead (63 assemblies, the 13 tomatoes, *Ae. geniculata*, *S. verrucosum*, cucumber and
grape included, each with its run with the most inputs; `python -m benchmark.summary`, as the README quotes it): `high`
457 of 462 right, `medium` 141 of 158, `low` 149 of 191. The added genomes hold 15 confidently wrong calls, 14 of them in
*Solanum* (12 in the tomato accessions, 2 in *S. verrucosum*).

- **Satellite centromeres** (apes, macaques, rice, *B. rapa*, soybean, sorghum, *Arabidopsis*, grape): right on nearly
  every chromosome from the FASTA alone, mostly `high` (11 *B. rapa*: 110 of 110; [T2T mammals](#t2t-mammals)).
- **Satellites beside the centromere, or none at it** (barley, potato, tomatoes, *Aegilops*): the FASTA alone gives
  `low` calls, mostly wrong, though since 0.18 a repeat-family window takes the place of many wrong ones (13 tomatoes 20
  → 55 of 156 with 0.19, *Ae. geniculata* 0 → 8 of 14, potato 2 → 5 of 11, barley 0 of 7), and since 0.19 also where the
  family test fails but its windows meet the densest repeats on most chromosomes (*Ae. tauschii* 1 → 7 of 7). `tes/` places most: barley 7 of 7,
  potato 10 of 11, *Ae. geniculata* 13 of 14, 13 tomatoes 115 of 156. Confident calls from an LTR core are less reliable than the table above: in the 13
  tomatoes `medium` is right 56 of 69 times (81%) and `high` 5 of 6.
- **Point and regional centromeres** (fungi, *Plasmodium*): AT troughs place them from the FASTA in AT-rich genomes
  (*P. falciparum* 13 of 14 and *M. sympodialis* 8 of 8, `medium` since 0.20; *N. crassa* 7 of 7 and *V. dahliae* 8 of
  8, `low`), and the repeat-density line places *C. neoformans* (14 of 14, `medium` since 0.20). Hi-C finds most others (yeast 16 of 16, *Z. tritici* 19
  of 21, *C. tropicalis* 6 of 7).
- **Holocentric genomes:** no confident call ([controls](#controls)).
- **Genomes cenfuse was not developed on** (the 17 with truth added in 0.17, scored with 0.16.1): `high` right 104 of
  110 times, `medium` 23 of 31, `low` 57 of 83 ([genomes added in 0.17](#genomes-added-in-017)). The levels above are
  optimistic for a new genome, `medium` most.
- **Failures:** [every confident miss](#every-confident-miss).

**By the rule that set the call** (`rule` column of `<genome>.centromeres.tsv`; the same 47 genomes). `low` mixes two
kinds of call: one tested line alone (Hi-C's own peak, the cis signal, an AT trough whose test passed above P 0.01),
nearly always right, and an untested satellite array, often wrong. Read a `low` call with its rule. Since 0.20 a
repeat-density peak alone, and an AT trough alone whose test reached P ≤ 0.01, are `medium`; most such calls are in the
FASTA-only runs, not in this table.

| rule that set the call | confidence | calls | right | share right |
|---|---|---|---|---|
| the sequence call as it is (satellite) (`sequence`) | `high` | 225 | 222 | 98.7% |
| the sequence call, validated Hi-C agreeing (`hic_agrees`) | `high` | 133 | 133 | 100.0% |
| the sequence call as it is (satellite) (`sequence`) | `low` | 57 | 44 | 77.2% |
| Hi-C's prior-free peak alone (`hic_denovo_only`) | `low` | 31 | 31 | 100.0% |
| a Hi-C call refined by an AT trough (`at_pair`) | `medium` | 23 | 23 | 100.0% |
| a Hi-C call refined by an AT trough (`at_pair`) | `high` | 20 | 20 | 100.0% |
| the competing cluster an AT trough chose (`at_chose_alt`) | `low` | 17 | 17 | 100.0% |
| the sequence call, Hi-C telling its end (`hic_end`) | `high` | 16 | 16 | 100.0% |
| the sequence call as it is (satellite) (`sequence`) | `medium` | 15 | 14 | 93.3% |
| the trans arm alignment with a prior-free peak (`align_pair`) | `medium` | 14 | 14 | 100.0% |
| a Hi-C call refined by a repeat-density peak (`rep_pair`) | `medium` | 14 | 14 | 100.0% |
| the sequence call, the cis Hi-C signal agreeing (`cis_agrees`) | `high` | 13 | 13 | 100.0% |
| the sequence call as it is (retrotransposon) (`sequence`) | `medium` | 12 | 11 | 91.7% |
| a repeat-family peak in place of a low call (`fam_over_low`) | `low` | 6 | 6 | 100.0% |
| the cis Hi-C signal alone (`cis_only`) | `low` | 5 | 3 | 60.0% |
| the sequence call as it is (weak_satellite) (`sequence`) | `low` | 4 | 1 | 25.0% |
| an AT trough with a prior-free Hi-C peak (`at_denovo_pair`) | `low` | 3 | 3 | 100.0% |
| the sequence call, contested by the cis signal (`cis_elsewhere`) | `low` | 3 | 3 | 100.0% |
| the sequence call, the cis Hi-C signal agreeing (`cis_agrees`) | `medium` | 2 | 2 | 100.0% |
| the cis extreme tested twice, own trans pair (`cis_trans_pair`) | `low` | 2 | 2 | 100.0% |
| the sequence call, contested by the cis signal (`cis_elsewhere`) | `medium` | 2 | 0 | 0.0% |
| the sequence call, validated Hi-C agreeing (`hic_agrees`) | `medium` | 2 | 2 | 100.0% |
| an AT trough alone (`at_only`) | `medium` | 1 | 1 | 100.0% |
| a repeat-density peak alone (`rep_only`) | `medium` | 1 | 1 | 100.0% |
| the sequence call, contested by Hi-C (`hic_offset`) | `medium` | 1 | 1 | 100.0% |
| the sequence call as it is (retrotransposon) (`sequence`) | `low` | 1 | 1 | 100.0% |
| the sequence call as it is (weak_satellite) (`sequence`) | `medium` | 1 | 1 | 100.0% |

## Every genome

Right / chromosomes with truth (confidently wrong in brackets), per input set. "All inputs" names the richest set
where it differs from the columns before it. Chance: right calls expected by luck from the FASTA. Where `tes/` forms no
deciding signature (CHM13, fungi, holocentric genomes), its calls equal those from the FASTA. Grape, cucumber,
*Ae. geniculata*, *S. verrucosum* and the 13 tomatoes have their own sections.

| genome | truth | FASTA only | + genes | + `tes/` | + Hi-C | all inputs | chance (FASTA only) |
|---|---|---|---|---|---|---|---|
| **mammals** | | | | | | | |
| human (CHM13) | CENP-A | 23/23 | 23/23 | 23/23 |  | 23/23 (genes, Hi-C) | 0.8 |
| chimpanzee | CENP-A | 18/18 | 18/18 |  |  | 18/18 (genes, Hi-C) | 0.5 |
| bonobo | CENP-A | 17/18 | 17/18 |  |  | 17/18 (genes, Hi-C) | 0.3 |
| gorilla | CENP-A | 9/9 | 9/9 |  |  | 9/9 (genes, Hi-C) | 0.3 |
| Sumatran orangutan | CENP-A | 8/8 | 8/8 |  |  | 8/8 (genes, Hi-C) | 0.3 |
| Bornean orangutan | CENP-A | 15/16 (1) | 15/16 (1) |  |  | 15/16 (1) (genes, Hi-C) | 0.7 |
| crab-eating macaque | CENP-A | 16/16 | 16/16 |  |  | 16/16 (genes, Hi-C) | 1.8 |
| pig | CENP-A | 8/17 | 13/17 (3) |  |  | 13/17 (3) (genes, Hi-C) | 1.8 |
| horse (T2T) | CENP-A | 29/32 | 29/32 |  |  | 29/32 (genes, Hi-C) | 4.0 |
| HG002 (diploid human) | CenSat active array | 46/46 |  |  |  | 46/46 (ONT CpG methylation) | 2.6 |
| horse (EquCab3) | CENP-A | 3/5 |  |  | 3/5 |  | 0.1 |
| mouse (T2T) | minor-satellite array | 18/20 |  |  | 18/20 |  | 0.4 |
| **mammals (no CENP-A data)** | | | | | | | |
| siamang | none (satellome locus) | 18/26 | 19/26 |  |  | 20/26 (2) (genes, Hi-C) | 1.0 |
| rhesus macaque | none (satellome locus) | 22/22 | 22/22 |  |  | 22/22 (genes, Hi-C) | 4.2 |
| sheep | none (satellome locus) | 26/28 (1) | 26/28 (1) |  |  | 26/28 (1) (genes, Hi-C) | 3.0 |
| goat | none (satellome locus) | 30/30 | 30/30 |  |  | 30/30 (genes, Hi-C) | 4.2 |
| giraffe | none (satellome locus) | 15/15 | 15/15 |  |  | 15/15 (genes, Hi-C) | 0.3 |
| **birds** | | | | | | | |
| chicken | CENP-A windows | 27/33 |  |  | 27/33 |  | 6.4 |
| **plants** | | | | | | | |
| rice | CENH3 | 12/12 | 12/12 | 12/12 | 12/12 | 12/12 (`tes/`, genes, Hi-C) | 1.2 |
| barley | CENH3 | 0/7 | 0/7 | 7/7 | 6/7 | 7/7 (`tes/`, Hi-C) | 0.2 |
| potato | CENH3 | 5/11 | 4/11 (2) | 10/11 (1) | 5/11 | 9/11 (1) (`tes/`, genes, Hi-C) | 0.9 |
| maize (Mo17) | CENH3 | 9/10 (1) | 9/10 (1) | 10/10 |  | 10/10 (`tes/`, genes) | 0.2 |
| sorghum | CENH3 | 10/10 |  | 10/10 | 10/10 | 10/10 (`tes/`, Hi-C) | 1.4 |
| *Brachypodium distachyon* | CENH3 | 3/3 |  | 3/3 | 3/3 | 3/3 (`tes/`, Hi-C) | 0.2 |
| *Aegilops tauschii* | CENH3 | 7/7 |  | 6/7 (1) | 7/7 | 6/7 (1) (`tes/`, Hi-C) | 0.1 |
| soybean | CENH3 | 20/20 |  | 19/20 (1) | 20/20 | 19/20 (1) (`tes/`, Hi-C) | 2.2 |
| *Brassica rapa* CC1 | CENH3 | 10/10 |  | 10/10 | 10/10 | 10/10 (`tes/`, Hi-C) | 2.4 |
| *Brassica rapa* CC2 | CENH3 | 10/10 |  | 10/10 |  |  | 2.4 |
| *Brassica rapa* CC3 | CENH3 | 10/10 |  | 10/10 |  |  | 2.5 |
| *Brassica rapa* CCA03 | CENH3 | 10/10 |  | 10/10 |  |  | 2.5 |
| *Brassica rapa* PC1 | CENH3 | 10/10 |  | 10/10 |  |  | 2.4 |
| *Brassica rapa* TC1 | CENH3 | 10/10 |  | 10/10 |  |  | 2.6 |
| *Brassica rapa* TU1 | CENH3 (published domains) | 10/10 |  | 10/10 |  |  | 2.3 |
| *Brassica rapa* OI1 | CENH3 | 10/10 |  | 10/10 |  |  | 2.5 |
| *Brassica rapa* CX1 | CENH3 (published domains) | 10/10 |  | 10/10 |  |  | 2.4 |
| *Brassica rapa* MIZ1 | CENH3 | 10/10 |  | 10/10 |  |  | 2.5 |
| *Brassica rapa* WTC1 | CENH3 | 10/10 |  | 10/10 |  |  | 2.3 |
| *Arabidopsis thaliana* (Col-CC) | CENH3 | 5/5 |  | 5/5 | 5/5 | 5/5 (`tes/`, ONT methylation) | 0.8 |
| tomato | CENH3 | 5/12 |  | 8/12 (2) | 12/12 | 12/12 (`tes/`, Hi-C) | 0.9 |
| moss (*Physcomitrium patens*) | CENH3 | 17/26 |  | 26/26 | 21/26 | 26/26 (`tes/`, Hi-C) | 1.7 |
| **algae** | | | | | | | |
| *Chlamydomonas reinhardtii* | CENH3 | 12/17 |  | 12/17 |  |  | 2.6 |
| *Chlorella sorokiniana* | CENH3 | 9/10 |  | 9/10 |  |  | 1.3 |
| **fungi** | | | | | | | |
| *Saccharomyces cerevisiae* | CEN / CENP-A / CenH3 | 0/16 |  | 0/16 | 16/16 |  | 0.0 |
| *Schizosaccharomyces pombe* | CEN / CENP-A / CenH3 | 0/3 |  | 0/3 | 2/3 |  | 0.0 |
| *Neurospora crassa* | CEN / CENP-A / CenH3 | 7/7 |  | 7/7 | 7/7 |  | 1.7 |
| *Verticillium dahliae* | CEN / CENP-A / CenH3 | 8/8 |  | 8/8 | 8/8 |  | 1.8 |
| *Zymoseptoria tritici* | CEN / CENP-A / CenH3 | 0/21 |  | 0/21 | 19/21 |  | 0.0 |
| *Cryptococcus neoformans* (anaphase Hi-C) | CEN / CENP-A / CenH3 | 14/14 |  | 14/14 | 14/14 |  | 6.8 |
| *Cryptococcus neoformans* (G1 Hi-C) | CEN / CENP-A / CenH3 | 14/14 |  | 14/14 | 13/14 |  | 6.8 |
| *Malassezia sympodialis* | CEN / CENP-A / CenH3 | 8/8 |  |  | 8/8 |  | 5.0 |
| *Candida tropicalis* | CEN / CENP-A / CenH3 | 0/7 |  | 0/7 | 6/7 |  | 0.0 |
| **protists** | | | | | | | |
| *Plasmodium falciparum* | CEN / CENP-A / CenH3 | 13/14 (1) |  |  | 14/14 |  | 5.1 |
| **nematodes (holocentric control)** | | | | | | | |
| *Caenorhabditis elegans* | none (holocentric) | 0 confident / 6 |  | 0 confident / 6 | 0 confident / 6 |  |  |
| *Caenorhabditis nigoni* | none (holocentric) | 0 confident / 6 |  | 0 confident / 6 | 0 confident / 6 |  |  |
| **insects (holocentric control)** | | | | | | | |
| *Bombyx mori* | none (holocentric) | 0 confident / 29 |  | 0 confident / 29 | 0 confident / 29 |  |  |
| **plants (holocentric control)** | | | | | | | |
| *Rhynchospora breviuscula* | none (holocentric) | 0 confident / 5 |  | 0 confident / 5 | 0 confident / 5 |  |  |

## Genomes added in 0.17

Twenty-two assemblies were added in 0.17 to test cenfuse where it was weakest: plant centromeres built from
retrotransposons, four allotetraploids of the polyploid panel, a mammal with many satellite-free centromeres, six small
fungal and parasite genomes, and five holocentric genomes, two of them with CENH3 largely on satellite arrays. 0.16.1's rules were
fixed before any of them was scored (pepper was first run with 0.16.1 itself), so 0.16.1's results on them show how
cenfuse does on a genome it was not developed on. From 0.17 on they are development data like the rest. Manifest:
[benchmark/truth_017.tsv](../benchmark/truth_017.tsv); every scored chromosome:
[benchmark/results_017.tsv](../benchmark/results_017.tsv).

- **Truth.** CENH3 or CENP-A ChIP-seq of the assembled line (CUT&Tag in poplar), by the frozen rule on the first 10
  million read pairs of each ChIP and input run. In poplar the domains overlap the authors' published CENH3 domains on
  all 19 chromosomes. Pepper: the authors' published CENH3 domains. Fungi: published CENP-A, CENP-C or Cse4 centromeres.
  *Toxoplasma*: CenH3 ChIP of strain RH, by the same rule at 2-kb bins on the ME49 assembly. The donkey's CENP-A comes
  from two other donkeys, as the T2T horse's does. *Leishmania major* was dropped: its kinetochore ChIP (KKT1) reaches
  only 1.5-2.7-fold over input.
- **Right**, by rules fixed before any run was scored: plants and donkey within 1 Mb; fungi and *Toxoplasma* within 25
  kb, with or without Hi-C, not the 250 kb of the development fungi, under which most *Pneumocystis* chromosomes
  (0.27-0.64 Mb) would be right by chance; holocentric genomes: any confident call is wrong.

Right / chromosomes with truth (confidently wrong in brackets), cenfuse 0.20.0; for holocentric controls, confident calls /
chromosomes.

| genome | truth | FASTA only | + `tes/` | + Hi-C | + `tes/` + Hi-C | all inputs (+ genes, methylation) | chance (FASTA only) |
|---|---|---|---|---|---|---|---|
| **plants** | | | | | | | |
| pepper G1-36576 (CaT2T) | CENH3 ChIP (published domains) | 6/12 | 8/12 (3) |  | 12/12 |  | 0.3 |
| pepper Zunla-1 | CENH3 ChIP (published domains) | 6/12 | 9/12 (3) |  | 11/12 (1) | 11/12 (1) | 0.3 |
| *Populus euphratica* (haplotype 1) | CENH3 CUT&Tag | 19/19 | 19/19 |  | 19/19 |  | 8.3 |
| *Oryza australiensis* (T2T) | CENH3 ChIP | 9/12 (1) | 12/12 |  |  |  | 0.5 |
| *Sesbania bispinosa* SbTA02 | CENH3 ChIP | 6/6 | 6/6 |  |  |  | 0.2 |
| *Sesbania bispinosa* SbSA44 | CENH3 ChIP | 6/6 | 6/6 |  |  |  | 0.2 |
| cotton *G. hirsutum* ZM113 (allotetraploid) | CENH3 ChIP | 25/26 | 25/26 (1) |  | 25/26 (1) |  | 1.8 |
| *Nicotiana benthamiana* NbT2T (allotetraploid) | CENH3 ChIP | 10/18 (6) | 10/18 (8) |  |  |  | 0.6 |
| *Brachypodium hybridum* IBd483 (allotetraploid) | CENH3 ChIP | 15/15 | 15/15 |  |  |  | 2.1 |
| *Erianthus rockii* DZM (allotetraploid) | CENH3 ChIP | 15/15 | 15/15 |  |  |  | 0.9 |
| **mammals** | | | | | | | |
| donkey (T2T) | CENP-A ChIP (other donkeys) | 14/31 |  |  |  |  | 2.1 |
| **fungi and protists** | | | | | | | |
| *Candida albicans* SC5314 | Cse4 (published CEN) | 0/8 |  | 8/8 |  |  | 0.0 |
| *Pneumocystis carinii* B80 | CENP-A ChIP (published) | 14/17 |  |  |  |  | 3.3 |
| *Pneumocystis murina* B123 | CENP-A ChIP (published) | 0/17 |  |  |  |  | 0.0 |
| *Kwoniella pini* | CENP-A ChIP (published) | 0/11 |  |  |  |  | 0.0 |
| *Cryptococcus deuterogattii* R265 | CENP-C ChIP (published) | 14/14 |  |  |  |  | 1.2 |
| *Toxoplasma gondii* ME49 | CenH3 ChIP | 0/13 |  | 12/13 |  |  | 0.0 |
| **holocentric controls** | | | | | | | |
| *Chionographis japonica* | none (holocentric) | 0 confident / 12 |  |  |  |  |  |
| *Luzula sylvatica* | none (holocentric) | 0 confident / 6 |  |  |  |  |  |
| *Leptidea sinapis* | none (holocentric) | 0 confident / 48 |  |  |  |  |  |
| *Ascaris suum* (germline) | none (holocentric) | 0 confident / 24 |  |  |  |  |  |
| *Cuscuta epithymum* | none (holocentric) | 0 confident / 7 |  |  |  |  |  |

| input set | genomes | chromosome-runs | right | confidently wrong | `high` right | `medium` right | `low` right | no call |
|---|---|---|---|---|---|---|---|---|
| FASTA only | 17 | 252 | 159 (63%) | 7 | 44 of 49 | 16 of 18 | 99 of 135 | 50 |
| + `tes/` | 10 | 141 | 125 (89%) | 15 | 52 of 56 | 72 of 83 | 1 of 2 | 0 |
| + Hi-C | 2 | 21 | 20 (95%) | 0 | 0 of 0 | 0 of 0 | 20 of 21 | 0 |
| + `tes/` + Hi-C | 4 | 69 | 67 (97%) | 2 | 50 of 51 | 17 of 18 | 0 of 0 | 0 |

Each genome with its run with the most inputs (17 genomes, 252 chromosome-runs): `high` 101 of 106, `medium` 44 of 49, `low` 48 of 69 right; 28 without a call.
The same with the previous release, whose rules were made without these genomes (17 genomes, 252 chromosome-runs): `high` 104 of 110, `medium` 23 of 31, `low` 57 of 83 right; 28 without a call.

Holocentric controls: 5 genomes, 97 chromosome-runs, 0 confident calls.

- **Confidence held less well than on the development genomes.** With 0.16.1, `high` calls were right 95% of the time
  and `medium` 74%, against 99% and 89% on the development genomes (above). Read a `medium` call on a new genome as a
  strong lead, not a result.
- **Every confident miss has one of three causes** (table below):
    - **Centromeres away from the genome's main satellite** ([future.md
    #78](future.md#78-centromeres-away-from-the-genomes-main-satellite)): in *N. benthamiana* CENH3 sits on the 43-bp
    centromeric satellite on 8 of 18 chromosomes; on the others it sits on minor satellites (181-bp, 31-bp, 1-kb units)
    or on almost none, and on 8 of them cenfuse calls arrays of the main families elsewhere on the chromosome (14
    confident misses; on 5 the 43-bp satellite, where the CRM signature sits too). Cotton CM104175.1 is a related case:
    satellite, CRM core and Hi-C all place it 4.2 Mb from CENH3.
  - **A CRM core** (`medium`; [future.md
    #79](future.md#79-how-far-confidence-holds-on-genomes-cenfuse-was-not-developed-on)): on a core alone, with 0.16.1,
    right on 14 of 22 such calls in pepper, 0 of 2 in *Sesbania* (chr1 of both lines, 22 Mb from CENH3), 3 of 3 in
    *Populus* and 2 of 2 in *O. australiensis*; in the development genomes such calls were right 107 of 126 times.
    *Sesbania* SbTA02 chr5 was the same kind of miss: a weak CRM core 9.7 Mb from CENH3 replaced a right `low` satellite
    call. With 0.19.3 the three *Sesbania* misses are right, and such calls are right on 24 of 32 in pepper and 4 of 4 in
    *O. australiensis*.
  - **A neighbor of the centromere**: *O. australiensis* chr2 from the FASTA (`high`), a satellite array 1 Mb outside the
    LTR core that holds CENH3 (the authors' neocentromere); with `tes/` 0.19.3 moves the call onto the core.
- **Right but unsure.** *Sesbania* from the FASTA, 6 of 6 in both lines, all `low`: with six chromosomes the
  one-per-chromosome test cannot pass unless every chromosome is perfect. Cotton from the FASTA, 24 of 26 `low`. The
  donkey, 14 of 31 `low`: its satellite calls on satellite-free centromeres are wrong but stay `low`. *Populus* from the
  FASTA, 19 of 19 `low` but 5-12 Mb wide (a chance of 44% per chromosome); with `tes/` its CRM cores narrow 15 of them to
  0.2-0.6 Mb, still 19 of 19, 18 `medium`, and with Hi-C 14 are `high`.
- **No call where the FASTA has no signal.** In *P. murina*, *K. pini*, *C. albicans* and *Toxoplasma* the AT test fails
  (their troughs lie on the centromere on 6 of 17, 0 of 11, 0 of 8 and 2 of 13 chromosomes) and nothing else passes, so
  cenfuse places nothing from the FASTA. With Hi-C, *C. albicans* 8 of 8 and *Toxoplasma* 12 of 13 (`low`).
- **Holocentric controls:** no confident call on 97 chromosome-runs, including *Chionographis* and *Luzula*, whose
  CENH3 sits largely on satellite arrays, which the satellite line finds (all `low`), and *Leptidea*, where the
  repeat-family test passes on windows of 0-2 family K-mers, too few to show a cluster, so since 0.18 the line places
  nothing there (0.17: 16 `low` calls).
- **What 0.17, 0.18, 0.19, 0.19.3 and 0.20 changed.** 0.17, against 0.16.1 on the same genomes and inputs: only *P. carinii*, whose AT
  troughs at chromosome ends no longer place calls (`at_interior`, the case that prompted the rule). 0.18, against 0.17.0:
  18 `low` calls of the FASTA alone moved to a repeat-family window (`fam_over_low`), 11 from wrong to right (pepper 10,
  cotton 1) and none the other way; in the holocentric *Leptidea* the line, whose windows there hold 0-2 family K-mers, no
  longer places its 16 `low` calls. 0.19, against 0.18.0: no call changes; the repeat-family line's test against
  repeat density passes genome-wide in *Luzula sylvatica* (4 of 6) but, each chromosome left out in turn, on none.
  0.19.3, against 0.19.0: 42 chromosome-runs change, all in runs with `tes/` of pepper, *Sesbania* and
  *O. australiensis*. Six confident errors become right: *Sesbania* chr1 (both lines), SbTA02 chr5 and *O. australiensis*
  chr2 by the fold floor of LTR recruitment (0.19.2), pepper G1-36576 Chr09 and, with Hi-C, Chr08 by the young core
  (0.19.3); 8 right calls fall from `high` to `medium` and 4 rise. One right call becomes a confident error, 3.1 Mb off:
  pepper Zunla-1 Chr12 in its two runs with Hi-C. Its sequence call was wrong in 0.19.0 too, and Hi-C moved it onto
  CENH3. 0.19.1 narrows some of the pepper calls Hi-C takes as references to long-unit arrays inside the cores, and the
  Hi-C peak, still on CENH3, no longer passes its leave-one-out test, so the call stays
  ([future.md #86](future.md#86-hi-c-moves-that-rest-on-one-leave-one-out-pass)).
  0.20, against 0.19.3 (below): no call moves; the 14 AT-trough calls of *C. deuterogattii* from the FASTA, all right,
  rise from `low` to `medium` (its trough test passes at P ≤ 0.01).

14 of 592 chromosome-runs changed.

| genome | input set | chromosome | before | after | flags after |
|---|---|---|---|---|---|
| *Cryptococcus deuterogattii* R265 | FASTA only | 1 | low, right_low | medium, right_medium | at_only |
| *Cryptococcus deuterogattii* R265 | FASTA only | 2 | low, right_low | medium, right_medium | at_only |
| *Cryptococcus deuterogattii* R265 | FASTA only | 3 | low, right_low | medium, right_medium | at_only |
| *Cryptococcus deuterogattii* R265 | FASTA only | 4 | low, right_low | medium, right_medium | at_only,long_unit_unsupported |
| *Cryptococcus deuterogattii* R265 | FASTA only | 5 | low, right_low | medium, right_medium | at_only |
| *Cryptococcus deuterogattii* R265 | FASTA only | 6 | low, right_low | medium, right_medium | at_only |
| *Cryptococcus deuterogattii* R265 | FASTA only | 7 | low, right_low | medium, right_medium | at_only |
| *Cryptococcus deuterogattii* R265 | FASTA only | 8 | low, right_low | medium, right_medium | at_only |
| *Cryptococcus deuterogattii* R265 | FASTA only | 9 | low, right_low | medium, right_medium | at_only |
| *Cryptococcus deuterogattii* R265 | FASTA only | 10 | low, right_low | medium, right_medium | at_only |
| *Cryptococcus deuterogattii* R265 | FASTA only | 11 | low, right_low | medium, right_medium | at_only |
| *Cryptococcus deuterogattii* R265 | FASTA only | 12 | low, right_low | medium, right_medium | at_only |
| *Cryptococcus deuterogattii* R265 | FASTA only | 13 | low, right_low | medium, right_medium | at_only |
| *Cryptococcus deuterogattii* R265 | FASTA only | 14 | low, right_low | medium, right_medium | at_only |

Every confident miss on the added genomes (0.20.0, the same as 0.19.3; with 0.16.1 to 0.19.0 the same but for the changes above):

25 confidently wrong chromosome-runs.

| genome | input set | chromosome | confidence | relation | support | against | flags | off by |
|---|---|---|---|---|---|---|---|---|
| pepper Zunla-1 | all inputs (+ genes, methylation) | Chr12 | medium | sequence_only | te | . | hic_disagrees_weak | 3.1 Mb |
| *Nicotiana benthamiana* NbT2T (allotetraploid) | FASTA only | GWHFGPU00000004.1 | high | sequence_only | satellite | . | . | 61.3 Mb |
| *Nicotiana benthamiana* NbT2T (allotetraploid) | FASTA only | GWHFGPU00000010.1 | high | sequence_only | satellite | . | . | 1.7 Mb |
| *Nicotiana benthamiana* NbT2T (allotetraploid) | FASTA only | GWHFGPU00000011.1 | medium | sequence_only | satellite | . | . | 23.5 Mb |
| *Nicotiana benthamiana* NbT2T (allotetraploid) | FASTA only | GWHFGPU00000012.1 | medium | sequence_only | satellite | . | . | 36.1 Mb |
| *Nicotiana benthamiana* NbT2T (allotetraploid) | FASTA only | GWHFGPU00000013.1 | high | sequence_only | satellite | . | . | 11.2 Mb |
| *Nicotiana benthamiana* NbT2T (allotetraploid) | FASTA only | GWHFGPU00000015.1 | high | sequence_only | satellite | . | . | 9.2 Mb |
| *Oryza australiensis* (T2T) | FASTA only | GWHGOKN00000002.2 | high | sequence_only | satellite | . | . | 1.5 Mb |
| pepper G1-36576 (CaT2T) | + `tes/` | Chr05 | medium | sequence_only | te | . | . | 2.7 Mb |
| pepper G1-36576 (CaT2T) | + `tes/` | Chr08 | medium | sequence_only | te | . | . | 42.6 Mb |
| pepper G1-36576 (CaT2T) | + `tes/` | Chr12 | medium | sequence_only | te | . | . | 3.2 Mb |
| cotton *G. hirsutum* ZM113 (allotetraploid) | + `tes/` | CM104175.1 | medium | sequence_only | satellite,te | . | . | 4.2 Mb |
| cotton *G. hirsutum* ZM113 (allotetraploid) | + `tes/` + Hi-C | CM104175.1 | high | concordant | satellite,te,hic | . | . | 4.2 Mb |
| pepper Zunla-1 | + `tes/` + Hi-C | Chr12 | medium | sequence_only | te | . | hic_disagrees_weak | 3.1 Mb |
| *Nicotiana benthamiana* NbT2T (allotetraploid) | + `tes/` | GWHFGPU00000004.1 | high | sequence_only | satellite,te | . | . | 61.3 Mb |
| *Nicotiana benthamiana* NbT2T (allotetraploid) | + `tes/` | GWHFGPU00000006.1 | medium | sequence_only | satellite,te | . | . | 15.0 Mb |
| *Nicotiana benthamiana* NbT2T (allotetraploid) | + `tes/` | GWHFGPU00000010.1 | high | sequence_only | satellite,te | . | . | 1.7 Mb |
| *Nicotiana benthamiana* NbT2T (allotetraploid) | + `tes/` | GWHFGPU00000011.1 | medium | sequence_only | satellite,te | . | . | 23.5 Mb |
| *Nicotiana benthamiana* NbT2T (allotetraploid) | + `tes/` | GWHFGPU00000012.1 | medium | sequence_only | satellite | . | . | 36.1 Mb |
| *Nicotiana benthamiana* NbT2T (allotetraploid) | + `tes/` | GWHFGPU00000013.1 | high | sequence_only | satellite | . | . | 11.2 Mb |
| *Nicotiana benthamiana* NbT2T (allotetraploid) | + `tes/` | GWHFGPU00000015.1 | high | sequence_only | satellite | . | . | 9.2 Mb |
| *Nicotiana benthamiana* NbT2T (allotetraploid) | + `tes/` | GWHFGPU00000019.1 | medium | sequence_only | satellite,te | . | . | 22.4 Mb |
| pepper Zunla-1 | + `tes/` | Chr05 | medium | sequence_only | te | . | . | 2.6 Mb |
| pepper Zunla-1 | + `tes/` | Chr08 | medium | sequence_only | te | . | . | 42.5 Mb |
| pepper Zunla-1 | + `tes/` | Chr12 | medium | sequence_only | te | . | . | 3.1 Mb |

## Satellite centromeres

### T2T mammals

| genome | truth | FASTA only | + genes + Hi-C | chromosomes passing the Hi-C test |
|---|---|---|---|---|
| human (CHM13) | CENP-A | 23/23 | 23/23 | 24 |
| chimpanzee | CENP-A | 18/18 | 18/18 | 25 |
| bonobo | CENP-A | 17/18 | 17/18 | 25 |
| gorilla | CENP-A | 9/9 | 9/9 | 25 |
| Sumatran orangutan | CENP-A | 8/8 | 8/8 | 25 |
| Bornean orangutan | CENP-A | 15/16 (1) | 15/16 (1) | 25 |
| crab-eating macaque | CENP-A | 16/16 | 16/16 | 22 |
| pig | CENP-A | 8/17 | 13/17 (3) | 0 |
| horse (T2T) | CENP-A | 29/32 | 29/32 | 0 |
| siamang | none (satellome locus) | 18/26 | 20/26 (2) | 26 |
| rhesus macaque | none (satellome locus) | 22/22 | 22/22 | 0 (support tier on 22) |
| sheep | none (satellome locus) | 26/28 (1) | 26/28 (1) | 0 |
| goat | none (satellome locus) | 30/30 | 30/30 | 0 (support tier on 31) |
| giraffe | none (satellome locus) | 15/15 | 15/15 | 0 |

- **9 genomes with CENP-A, 157 chromosomes:** from the FASTA 143 right, 1 confidently wrong, 13 `low` or no call; with
  genes and Hi-C 148, 4, 5. `high` calls are right 133 of 136 times.
- **5 genomes without CENP-A data** (121 chromosomes): the calls agree with an independent satellite caller (the
  satellome locus) on 111 from the FASTA and 113 with genes and Hi-C.
- **Pig and siamang** have every FASTA-only call `low`: in pig no satellite family dominates genome-wide (5 misses sit
  0.6-2.0 Mb from CENP-A at the acrocentric ends); siamang's satellites fail the
  [one-per-chromosome test](#one-locus-per-chromosome).

| every miss (all inputs) | call | why |
|---|---|---|
| pig CM000817.6, CM000822.6, CM000828.6 | wrong, confident | The truth is weak ChIP from other pigs, with no centromeric array within 1 Mb of its maximum (5.4-5.6-fold). On all three the ChIP's second peak (3.0-4.4-fold) lies inside the call, and the published karyotype agrees with the call on two (chr11, chr17). Such second peaks also occur on 3 of the 13 right pig calls: evidence, not proof. |
| pig CM001155.3 | wrong, `low` | the same |
| Bornean orangutan CM054652.2 | wrong, `high` | CENP-A sits on 4 small alpha-satellite arrays (73 kb), 14 Mb from the 3.4-Mb array cluster cenfuse calls. Hi-C points weakly to the CENP-A site but cannot move a `high` call. The truth may be haplotype-specific: CenSat marks the called array as active. |
| bonobo CM055489.2 | wrong, `low` | the true array is the reported competing cluster |
| horse CM128059.1 (chr11) | no call | satellite-free centromere; horse Hi-C fails its test, so nothing places it |
| horse CM128050.1, CM128070.1 | wrong, `low` | |

### Plants, chicken, mouse and other satellite genomes

- **Grape** PN40024 (CENH3 ChIP on 18 of 19 chromosomes): 18 of 18, all `high`, with any input set. Its Athila
  signature (10.1-fold) only flags, since grape's satellites pass the one-per-chromosome test.
- **Cucumber** 9930: its CENH3 ChIP reaches 4-fold on 1 of 7 chromosomes only. That call is right (`low`) from the
  FASTA and with Hi-C; with `tes/` a minority LTR core replaces it, 2.1 Mb off (`low`).
- **Maize** Mo17: the 180-bp knob repeat is the most abundant satellite family (23.6 Mb) and gets the role
  `interstitial`; CentC is centromeric on all 10 chromosomes. 9 of 10 right (7 overlap CENH3). The miss, chr5 (`high`),
  has CENH3 on satellite-free DNA 2 Mb from the CentC array; with `tes/` the young core of the CRM signature places it
  there (`medium`): 10 of 10.
- **HG002** (diploid human, 46 chromosomes): 46 of 46 calls on the CenSat active array (45 `high`).
- **Chicken** GGswu (truth on 33 of 40 chromosomes): 27 of 33 (chance 6.4, P 4e-22), 2 more within 1 Mb. Every call
  is `low`: chicken centromeres use chromosome-specific satellites, so no family dominates (chr5, chr27 and Z have none).
- **Mouse** (T2T, all acrocentric): the pericentric major satellite (162 Mb) and the CENP-A minor satellite (16.5 Mb)
  sit side by side at each centromeric end, so the satellite line reports one as the other's competing cluster. The AT
  trough test passes (P 0.0009), and on 17 chromosomes the deepest trough picks the minor satellite (`at_chose_alt`):
  18 of 20 right, all `low`. The 2 misses lie on the major satellite, 14 bp from the minor one. Hi-C cannot choose: no
  mappable DNA separates the arrays. The trough rule rests on mouse alone
  ([future.md #70](future.md#70-the-at-trough-choosing-between-two-satellites-rests-on-one-genome)).
- **Horse EquCab3** (CENP-A ChIP on 5 chromosomes): 3 of 5 right, all `low`; chr11 and chr31 get no call.

### One locus per chromosome

The README's workflow figure (panel B) draws this test on rice and tomato.

A chromosome has one centromere, while other features fall roughly in proportion to chromosome length. So the N largest
clusters of the families called centromeric (N = number of chromosomes) should cover nearly every chromosome if they
are centromeres. The test reads the FASTA alone. Where it fails, satellite calls stay `low` unless an LTR core agrees.
Genomes where it fails:

| genome | chromosomes | covered by the N largest clusters | by chance | P | FASTA only |
|---|---|---|---|---|---|
| siamang | 26 | 18 | 16 | 0.2 | 18/26 |
| barley | 7 | 4 | 5 | 0.91 | 0/7 |
| potato | 12 | 7 | 8 | 0.87 | 5/11 |
| *Aegilops tauschii* | 7 | 4 | 5 | 0.91 | 7/7 |
| tomato | 12 | 9 | 8 | 0.24 | 5/12 |
| *Chlorella sorokiniana* | 12 | 1 | 1 | 1 | 9/10 |
| *Caenorhabditis elegans* | 6 | 5 | 4 | 0.24 | 0 confident / 6 |
| *Caenorhabditis nigoni* | 6 | 4 | 4 | 0.73 | 0 confident / 6 |
| *Bombyx mori* | 29 | 13 | 11 | 0.13 | 0 confident / 29 |
| *Rhynchospora breviuscula* | 5 | 4 | 3 | 0.41 | 0 confident / 5 |

It passes in 36 genomes (P 0.0001-0.038; chromosomes covered by the N largest clusters / N): human (CHM13) 22/24, chimpanzee 25/25, bonobo 20/25, gorilla 24/25, Sumatran orangutan 23/25, Bornean orangutan 23/25, crab-eating macaque 22/22, pig 20/20, horse (T2T) 31/33, HG002 (diploid human) 44/46, horse (EquCab3) 26/32, mouse (T2T) 20/20, rhesus macaque 22/22, sheep 22/28, goat 30/31, giraffe 15/16, chicken 36/40, rice 12/12, maize (Mo17) 9/10, sorghum 10/10, *Brachypodium distachyon* 5/5, soybean 19/20, *Brassica rapa* CC1 9/10, *Brassica rapa* CC2 9/10, *Brassica rapa* CC3 10/10, *Brassica rapa* CCA03 9/10, *Brassica rapa* PC1 10/10, *Brassica rapa* TC1 9/10, *Brassica rapa* TU1 10/10, *Brassica rapa* OI1 10/10, *Brassica rapa* CX1 10/10, *Brassica rapa* MIZ1 10/10, *Brassica rapa* WTC1 10/10, *Arabidopsis thaliana* (Col-CC) 5/5, moss (*Physcomitrium patens*) 20/26, *Chlamydomonas reinhardtii* 15/17. In the fungi and *P. falciparum* no family is called centromeric, so it does not run.

- **Every genome with satellite centromeres passes but the siamang**, down to chicken's chromosome-specific satellites
  and mouse's two satellites at each end. On 8 siamang chromosomes the alpha-satellite arrays form two clusters more
  than 500 kb apart.
- **Tomato, potato, barley and *Ae. tauschii* fail:** their centromeres are satellite-free or beside the satellite.
  From the FASTA alone they make no confident call. The holocentric genomes fail too, as they should.
- **Passing says little about one call:** *Chlamydomonas* and moss pass, but no family dominates, so their satellite
  calls stay `low`.
- **From the FASTA alone, 3 confident errors in all genomes** (maize, sheep, Bornean orangutan), all where the test
  passes.

## Retrotransposon centromeres (`tes/`)

Every genome's LTR signature and cores are drawn on its overview page in the [gallery](gallery.md).

`tes/` = [LTR_peel](https://github.com/cwb14/LTR_peel) annotations, made when the tool was still named LTRquest, with
one round of detection: `ltrquest --genome G --max-rounds 1 --threads T --detect-args ltr-timeout=300 --run-sdust
--reboundary` (the time cap, the sdust filter and re-boundarying are LTR_peel's defaults today; its default is more
rounds). cenfuse learns the signature in each genome: the most specific centromere-concentrated family or lineage
seeds it, and each chromosome's core comes from the families enriched in the other chromosomes' cores. Right /
chromosomes (confidently wrong):

| genome | signature | fold in its cores | decides? | FASTA only | + `tes/` | + `tes/` + Hi-C |
|---|---|---|---|---|---|---|
| rice | CRM | 15.8 | yes | 12/12 | 12/12 | 12/12 |
| barley | CRM | 7.4 | yes | 0/7 | 7/7 | 7/7 |
| potato | CRM | 13.3 | yes | 5/11 | 10/11 (1) | 9/11 (1) |
| maize (Mo17) | CRM | 64.9 | yes | 9/10 (1) | 10/10 |  |
| sorghum | CRM | 18.2 | yes | 10/10 | 10/10 | 10/10 |
| *Brachypodium distachyon* | CRM | 27.5 | yes | 3/3 | 3/3 | 3/3 |
| *Aegilops tauschii* | CRM | 74.5 | yes | 7/7 | 6/7 (1) | 6/7 (1) |
| soybean | CRM | 21.8 | yes | 20/20 | 19/20 (1) | 19/20 (1) |
| *Brassica rapa* CC1 | CRM | 38 | yes | 10/10 | 10/10 | 10/10 |
| *Brassica rapa* CC2 | CRM | 37 | yes | 10/10 | 10/10 |  |
| *Brassica rapa* CC3 | CRM | 7.3 | yes | 10/10 | 10/10 |  |
| *Brassica rapa* CCA03 | CRM | 30.3 | yes | 10/10 | 10/10 |  |
| *Arabidopsis thaliana* (Col-CC) | Athila | 13.3 | no: a dominant satellite falls one per chromosome | 5/5 | 5/5 | 5/5 |
| tomato | Tekay | 32.7 | yes | 5/12 | 8/12 (2) | 12/12 |
| moss (*Physcomitrium patens*) | Bryco | 58.8 | yes | 17/26 | 26/26 | 26/26 |
| *Chlamydomonas reinhardtii* | . | . | none | 12/17 | 12/17 |  |
| *Chlorella sorokiniana* | Osser | 78.9 | yes | 9/10 | 9/10 |  |

- **Any lineage can mark centromeres, and one family says it better than its lineage:** moss's Bryco (58.8-fold),
  *Chlorella*'s Osser (78.9-fold) and one Tekay family in tomato (32.7-fold) decide, as CRM does in the grasses.
- ***Arabidopsis*:** Athila cores flank the CENH3 domain, 0.46-1.38 Mb away, on all 5 chromosomes. CEN180 passes the
  one-per-chromosome test, so Athila only flags and the satellite calls stand. Had Athila decided, all 5 would be wrong.
- ***Ae. tauschii*:** CRM cores hold CENH3 on all 7 chromosomes, beside the satellite arrays; 5 calls move onto them.
  Chr5 and Chr7 stay at a core's edge, 1.3 and 3.1 Mb off; since 0.19.3 the young core moves Chr7 onto CENH3
  (`medium`), and Chr5 stays confidently wrong.
- **Tomato with `tes/` alone:** significant cores on all 12 chromosomes, 7 overlapping CENH3; 8 of 12 calls right. Two
  misses are `medium`, and nothing in the LTR line tells them from the right ones
  ([future.md #27](future.md#27-wrong-ltr-cores-that-look-right)). With Hi-C: 10 of 12, none confidently wrong.
- **A head-to-head test protects right satellite calls:** a decisive core replaces a confident satellite call only if
  its family marks the core significantly more than the call. Here it keeps one right call, *Ae. geniculata* chr05M,
  which the young core then moves onto the chromosome's other CENH3 peak, still right
  ([below](#an-allotetraploid-and-a-wild-potato)).
- **Fungi, CHM13 and the holocentric genomes:** no signature decides; every call equals the call without `tes/`.

**The annotation matters.** The decisive test needs a family concentrated on most chromosomes, so it needs a sensitive
annotation. Measured with an early form of the LTR line that read the lineage, not the family signature (not rerun):
right calls with each annotator, and with LTR_peel's elements thinned at random.

| genome | annotation | TE line alone: right / cores | calls right (confidently wrong) |
|---|---|---|---|
| rice | LTR_peel | 8/8 | 12/12 (0) |
| rice | EDTA intact + TEsorter; DANTE_LTR | 4/4; 3/8 | 12/12 (0) |
| rice | LTR_peel at 50 / 25 / 10% | 3/3, 1/1, 1/1 | 12/12 (0) |
| potato | LTR_peel | 6/7 | 6/11 (2) |
| potato | EDTA + TEsorter; DANTE_LTR; LTR_peel at 50% | 2/2; 1/1; 3/3 | 2/11 (2) |
| maize | LTR_peel, and at 50 / 25 / 10% | 10/10, 10/10, 10/10, 8/8 | 9/10 (1) |
| moss | LTR_peel; at 50% | 25/25; 22/22 | 16/26 (0) |

In potato, every less sensitive annotation lost the gain from `tes/`. Every CRM core short of a majority still lay on
CENH3 (24 of 24 in rice, potato, maize and *Brachypodium*).

### An allotetraploid and a wild potato

*Aegilops geniculata* (UUMM allotetraploid, 14 chromosomes, 7.9 Gb, GCA_053567775.1; CENH3 domains of Yunusbaev et al.
2026, Table S2, at Mb resolution; cenrep, cenfuse's predecessor, used this ChIP to shape two LTR rules) and *Solanum
verrucosum* (diploid wild potato, 12 chromosomes, 0.7 Gb, GCA_031230405.1; CENH3 ChIP SRR18548893 and SRR18548892 by
the frozen rule, with WGS of another accession, SRR5349572, as input). Scored within 1 Mb.

| genome | inputs | right / chromosomes | right `high` / `medium` / `low` | confidently wrong | chance expected | P |
|---|---|---|---|---|---|---|
| *Ae. geniculata* | FASTA | 8/14 | 0 / 0 / 8 | 0 | 0.28 | 6.5e-11 |
| *Ae. geniculata* | FASTA, `tes/` | 13/14 | 0 / 13 / 0 | 1 | 0.34 | 9.1e-21 |
| *S. verrucosum* | FASTA | 7/12 | 0 / 0 / 7 | 0 | 0.93 | 6.2e-06 |
| *S. verrucosum* | FASTA, `tes/` | 8/12 | 3 / 4 / 1 | 1 | 0.72 | 6.1e-08 |

- **From the FASTA,** both fail the one-per-chromosome test (*Ae. geniculata* P 0.67, *S. verrucosum* P 0.24), so
  every call is `low`. In 0.17 all 14 *Ae. geniculata* calls lay on other arrays, 6-395 Mb from CENH3; since 0.18 the
  repeat-family window takes the place of 8 of them, all right.
- ***Ae. geniculata* with `tes/`:** a CRM signature (38.1-fold, significant cores on 14 of 14 chromosomes) decides and
  rejects the satellite families away from its cores. The centromeric family becomes a 1,216-bp chain of partial copies
  of a longer repeat (`partial_chain`, never `high`) in the cores: 13 of 14 right. On chr05M, which has two CENH3 peaks,
  insertion age moves the core onto one, 23 Mb from the right satellite call on the other; the head-to-head test kept
  that call, `low` as it disagrees with its core, until the young core (0.19.3) moved it onto the core's peak (`medium`). The confident
  error, chr05U (2.1 Mb off), lies in the right part of a 9.3-Mb core whose left edge reaches CENH3
  ([future.md #45](future.md#45-confident-calls-at-the-edge-of-a-wide-ltr-core)).
- ***S. verrucosum* with `tes/`** (CRM, 42-fold): 8 of 12 right, 7 of them confident. The confident error, chr06 (1.4 Mb
  off), is a core that replaced a weak satellite array beside it. Thin cores of 2 and 4 elements (`weak_core`) replace
  two right satellite calls (chr10, chr12).
- **Truth caveats:** *Ae. geniculata*'s domains have Mb resolution. *S. verrucosum*'s input is another accession, and
  its chr04 has two CENH3 peaks of nearly equal height (28.4- and 27.3-fold); the frozen rule takes 23.2-23.5 Mb.

### Thirteen tomatoes

The telomere-to-telomere assemblies of Shi et al. 2026 (PRJNA1201608; 12 chromosomes each, 0.8-1.2 Gb): wild species
from every clade of the genus and three cultivated lines. Truth: their Supplementary Table 8 (11 accessions), or the
frozen ChIP rule (LA2093, TS-9). Scored within 1 Mb. One genus, so 13 tests of one lineage's centromeres, not of 13
lineages. The LTR rules were made with these genomes in view.

| accession | truth | FASTA: right | `high` / `medium` / `low` | confidently wrong | P | with `tes/`: right | `high` / `medium` / `low` | confidently wrong | P |
|---|---|---|---|---|---|---|---|---|---|
| *S. juglandifolium* LA2134 | Table 8 | 5/12 | 0 / 0 / 5 | 0 | 0.0045 | 9/12 | 0 / 0 / 9 | 0 | 1.6e-08 |
| *S. lycopersicoides* LA2951 | Table 8 | 6/12 | 0 / 0 / 6 | 0 | 4.3e-05 | 8/12 | 1 / 5 / 2 | 3 | 8.5e-08 |
| *S. habrochaites* LA1777 | Table 8 | 0/12 | 0 / 0 / 0 | 0 | 1 | 10/12 | 0 / 4 / 6 | 1 | 6.2e-11 |
| *S. chilense* LA0458 | Table 8 | 4/12 | 0 / 0 / 4 | 0 | 0.014 | 11/12 | 2 / 1 / 8 | 0 | 1.3e-11 |
| *S. corneliomulleri* LA0103 | Table 8 | 3/12 | 0 / 0 / 3 | 0 | 0.071 | 9/12 | 0 / 5 / 4 | 0 | 1.6e-08 |
| *S. peruvianum* LA0111 | Table 8 | 5/12 | 0 / 0 / 5 | 0 | 0.00071 | 8/12 | 0 / 3 / 5 | 1 | 6.4e-08 |
| *S. huaylasense* LA1982 | Table 8 | 2/12 | 0 / 0 / 2 | 0 | 0.21 | 12/12 | 0 / 8 / 4 | 0 | 5.7e-15 |
| *S. chmielewskii* LA1028 | Table 8 | 1/12 | 0 / 0 / 1 | 0 | 0.63 | 8/12 | 0 / 2 / 6 | 0 | 1.4e-07 |
| *S. galapagense* LA0426 | Table 8 | 7/12 | 0 / 0 / 7 | 0 | 1.4e-05 | 11/12 | 0 / 6 / 5 | 1 | 1.4e-12 |
| *S. lycopersicum var. cerasiforme* TS-623 | Table 8 | 5/12 | 0 / 0 / 5 | 0 | 0.005 | 7/12 | 1 / 6 / 0 | 2 | 5.5e-06 |
| *S. lycopersicum* TS-60 | Table 8 | 5/12 | 0 / 0 / 5 | 0 | 0.0018 | 8/12 | 0 / 5 / 3 | 2 | 6.5e-08 |
| *S. pimpinellifolium* LA2093 | ChIP (frozen rule) | 5/12 | 0 / 0 / 5 | 0 | 0.0011 | 7/12 | 0 / 6 / 1 | 2 | 1.2e-06 |
| *S. lycopersicum* TS-9 | ChIP (frozen rule) | 7/12 | 0 / 0 / 7 | 0 | 7.3e-06 | 7/12 | 1 / 5 / 1 | 2 | 2.1e-06 |

Pooled, from the FASTA: 13 accessions, 55 of 156 chromosomes right (0 of them `high` or `medium`), 0 confidently wrong of 0 confident calls; 156 calls; with `tes/`: 13 accessions, 115 of 156 chromosomes right (61 of them `high` or `medium`), 14 confidently wrong of 75 confident calls (19%); 156 calls.

- **From the FASTA, no confident call.** The CENH3 domains hold a median of 4.5 kb of annotated satellite, and cenfuse
  says it is unsure: 55 of 156 right against 12.6 by chance, all `low` (20 in 0.17, 51 in 0.18: since 0.18 a repeat-family
  window takes the place of an unsure satellite call it contradicts, [repeat families](#repeat-centromeres-from-the-fasta)). In *S. chilense* the one-per-chromosome test
  passes on arrays that are mostly not centromeric (P 0.045), and the calls stay `low` only because no satellite
  dominates: the two safeguards are not redundant.
- **With `tes/`, more than twice as many right, with confident errors.** A Tekay signature decides in all 13 (18- to
  53-fold; in *S. chmielewskii* a family concentrated across the chromosomes seeds it). 14 of the 75 confident calls
  are wrong (19%), a median 4.2 Mb from CENH3, against 2 of 8 in the benchmark's own tomato. Treat a `medium` call from
  a Tekay core in this genus as a place to check.
- **What each branch did:** moving a call to a strong core is right on 37 of 43; thin cores (`weak_core`) on 7 of 15;
  cores holding under half of the signature's elements (`minority_core`) on 39 of 56, all `low`. Calls that merely
  agree with the core are the least reliable confident ones: 5 wrong of 19.

| what the LTR line did (flag) | chromosomes | right | right and confident | confidently wrong | wrong, `low` |
|---|---|---|---|---|---|
| the core replaced a satellite call far from it (`satellite_away_from_core`) | 22 | 17 | 17 | 5 | 0 |
| the core replaced a satellite call beside it (`satellite_beside_core`) | 14 | 13 | 13 | 1 | 0 |
| the core replaced a weak array beside it (`weak_satellite_beside_core`) | 7 | 7 | 7 | 0 | 0 |
| a thin core replaced a call that failed the satellite test (`weak_core`) | 15 | 7 | 0 | 0 | 8 |
| a significant core holding under half of the signature's elements replaced a low call (`minority_core`) | 56 | 39 | 0 | 0 | 17 |
| the call stands and agrees with the core (`te_concordant`) | 27 | 20 | 14 | 5 | 2 |
| the call stands against the core (`te_discordant`) | 0 | 0 | 0 | 0 | 0 |

- **Truth caveats.** LA2951: the frozen rule finds a domain >= 4x on 1 of 12 chromosomes; it overlaps Table 8's on 1 of 1, within 1 Mb on 1; LA1777: the frozen rule finds a domain >= 4x on 10 of 12 chromosomes; it overlaps Table 8's on 10 of 10, within 1 Mb on 10. *S. lycopersicoides*' ChIP is weak (at most 5.2-fold); without it the `tes/`
  arms are 107 of 144 right and 11 confidently wrong.

### The tomatoes' own Hi-C

Each of the 13 tomatoes has Hi-C from the same project (CNCB CRA018974; the first 50 M read pairs of each run, 27-31 M pairs
mapped with chromap's Hi-C preset), and *S. verrucosum* its own Omni-C (SRR18554188, 56 M pairs): Hi-C on 14 more genomes of
the genus where the LTR line is weakest. Right / chromosomes (confidently wrong):

| genome | FASTA | + `tes/` | + Hi-C | + `tes/` + Hi-C |
|---|---|---|---|---|
| LA0103 | 3/12 | 9/12 | 3/12 | 10/12 |
| LA0111 | 5/12 | 8/12 (1) | 5/12 | 8/12 (2) |
| LA0426 | 7/12 | 11/12 (1) | 7/12 | 11/12 (1) |
| LA0458 | 4/12 | 11/12 | 4/12 | 11/12 |
| LA1028 | 1/12 | 8/12 | 1/12 | 8/12 |
| LA1777 | 0/12 | 10/12 (1) | 0/12 | 10/12 (1) |
| LA1982 | 2/12 | 12/12 | 2/12 | 12/12 |
| LA2093 | 5/12 | 7/12 (2) | 5/12 | 7/12 (2) |
| LA2134 | 5/12 | 9/12 | 5/12 | 9/12 (1) |
| LA2951 | 6/12 | 8/12 (3) | 6/12 | 8/12 (3) |
| TS60 | 5/12 | 8/12 (2) | 11/12 (1) | 11/12 |
| TS623 | 5/12 | 7/12 (2) | 5/12 | 7/12 (2) |
| TS9 | 7/12 | 7/12 (2) | 7/12 | 10/12 |
| *S. verrucosum* | 7/12 | 8/12 (1) | 7/12 | 8/12 (2) |

Pooled over the 14 genomes with all four arms: FASTA: 62 of 168 right, 0 of 0 confident calls wrong; + `tes/`: 123 of 168 right, 15 of 83 confident calls wrong; + Hi-C: 68 of 168 right, 1 of 2 confident calls wrong; + `tes/` + Hi-C: 130 of 168 right, 14 of 104 confident calls wrong.

- **Most of these libraries do not show the centromeres.** Hi-C's prior-free peaks are right on 21 of 161 chromosomes over
  the 14 genomes. The cis and trans readouts meet beyond chance in 9 of them, but on at most half of the chromosomes (3-6 of
  12) except in TS-60 (10 of 12), so the line acts only there and the other FASTA-only calls stay as they were. With `tes/`,
  Hi-C anchored on the LTR cores raises the calls it agrees with, and adds 2 confident errors where the core is wrong
  (LA0111, LA2134).
- **Where a library does, Hi-C works as in the benchmark tomato.** TS-60: the cis extremes and the trans contacts meet on 10
  of 12 chromosomes (P 1e-13). From the FASTA, 8 `low` calls move onto CENH3 and the 2 in a terminal eighth move to their
  own trans pair (`cis_end_pair`): 5 -> 11 of 12 (1 -> 11 in 0.17), the remaining wrong call raised to `medium` where an extreme agrees with
  it. With `tes/` the cis signal passes against the LTR cores too, and its 2 confidently wrong LTR calls move onto CENH3
  (`cis_trans_pair`): 8 -> 11 of 12, no confident error (one right `low` call moves to a wrong extreme). TS-60 is the second
  genome for both rules (2 of 2 each), still too few to make them confident. TS-9 with `tes/`: the cis extremes lower
  its 2 confident errors and move 3 `low` calls onto CENH3, 7 -> 10 of 12.
- ***S. verrucosum*'s Omni-C** passes the cis test against the LTR cores only at its support tier (6 of 12); there it raises
  the calls it agrees with (2 of them wrong) and moves none: the 3 `low` calls it would have moved are all wrong
  ([future.md #53](future.md#53-where-the-cis-trans-line-passes-every-extreme-is-trusted)).

What the Hi-C rules did in these arms: `cis_trans_pair` 2 right of 2; `cis_end_pair` 2 right of 2; `cis_only` 13 right of 14; `cis_agrees` 23 right of 26 (23 of 26 confident); `cis_elsewhere` 12 right of 27 (6 of 10 confident); `hic_agrees` 19 right of 19 (19 of 19 confident); `hic_support` 4 right of 4 (4 of 4 confident); `hic_disagrees_weak` 6 right of 11 (3 of 5 confident).

## Point, regional and AT-rich centromeres

With no centromeric repeat the satellite line gives no call; AT troughs and Hi-C remain. Right = within 1 Hi-C bin (250
kb without Hi-C); [`high`/`medium`/`low`]:

| genome | centromeres | Hi-C bin | FASTA only | + Hi-C |
|---|---|---|---|---|
| *Saccharomyces cerevisiae* | point (125 bp) | 10 kb | 0/16 | 16/16 [0/12/4] |
| *Plasmodium falciparum* | AT-rich core | 10 kb | 13/14 (1) | 14/14 [7/7/0] |
| *Schizosaccharomyces pombe* | regional | 50 kb | 0/3 | 2/3 [0/0/2] |
| *Neurospora crassa* | regional, RIP-mutated TE relics | 50 kb | 7/7 | 7/7 [6/1/0] |
| *Verticillium dahliae* | regional | 50 kb | 8/8 | 8/8 [7/1/0] |
| *Zymoseptoria tritici* | regional | 10 kb | 0/21 | 19/21 [0/0/19] |
| *Cryptococcus neoformans* (anaphase Hi-C) | regional, retrotransposon-rich | 10 kb | 14/14 | 14/14 [0/11/3] |
| *Cryptococcus neoformans* (G1 Hi-C) | regional, retrotransposon-rich | 10 kb | 14/14 | 13/14 [0/13/0] |
| *Malassezia sympodialis* | short regional | 10 kb | 8/8 | 8/8 [0/8/0] |
| *Candida tropicalis* | regional (3C-seq) | 50 kb | 0/7 | 6/7 [0/0/6] |

**AT troughs.** If a genome's centromeres are its deepest GC troughs, those troughs fall about one per chromosome, more
evenly than a random deal. The test asks this of the deepest class of troughs, at a window size chosen per genome:

| genome | window | P | test | FASTA only | + Hi-C | troughs vs Hi-C |
|---|---|---|---|---|---|---|
| mouse (T2T) | 200 kb | 0.0009 | pass | 18/20 | 18/20 | 0/20 fail |
| *Chlorella sorokiniana* | 200 kb | 0.979 | fail | 9/10 |  |  |
| *Saccharomyces cerevisiae* | 50 kb | 0.999 | fail | 0/16 | 16/16 | 3/16 fail |
| *Schizosaccharomyces pombe* | 5 kb | 0.557 | untested | 0/3 | 2/3 | 3/3 pass |
| *Neurospora crassa* | 200 kb | 0.0402 | pass | 7/7 | 7/7 | 7/7 pass |
| *Verticillium dahliae* | 100 kb | 0.0104 | pass | 8/8 | 8/8 | 8/8 pass |
| *Zymoseptoria tritici* | 10 kb | 0.695 | fail | 0/21 | 19/21 | 4/20 fail |
| *Cryptococcus neoformans* (anaphase Hi-C) | 10 kb | 0.361 | fail | 14/14 | 14/14 | 7/14 support |
| *Cryptococcus neoformans* (G1 Hi-C) | 10 kb | 0.361 | fail | 14/14 | 13/14 | 1/14 fail |
| *Malassezia sympodialis* | 1 kb | 0.00479 | pass | 8/8 | 8/8 | 8/8 pass |
| *Candida tropicalis* | 20 kb | 0.15 | fail | 0/7 | 6/7 | 1/6 fail |
| *Plasmodium falciparum* | 1 kb | 0.0014 | pass | 13/14 (1) | 14/14 | 13/14 pass |
| *Bombyx mori* | 2 kb | 0.842 | fail | 0 confident / 29 | 0 confident / 29 | 2/12 fail |

- **From the FASTA alone** the troughs place the four AT-rich genomes (tables above). Since 0.20 these calls are
  `medium` where the test reached P ≤ 0.01 (*M. sympodialis* 8 of 8 right; *P. falciparum* 13 of 14, its one miss now a
  confident error) and `low` otherwise (*N. crassa*, *V. dahliae*); in mouse the trough
  picks between two satellite arrays ([mouse](#plants-chicken-mouse-and-other-satellite-genomes)).
- **With Hi-C,** where a prior-free peak or a tested cis extreme agrees with the trough, the call takes the trough's
  interval and rises a level (`at_pair`: 45 calls in the FASTA + Hi-C runs, all right).
- **The test fails** in *Z. tritici*, *C. tropicalis*, *C. neoformans*, yeast, *Chlorella* and *Bombyx*, and cannot run
  on 3 chromosomes (*S. pombe*).

**Hi-C.** The trans arm alignment passes in yeast and *Plasmodium*, the arm fold too in *N. crassa* and *V. dahliae*
([Rabl axis](#the-rabl-axis)). Hi-C's clean prior-free peaks place centromeres alone (`low`: *Z. tritici* 19,
*C. tropicalis* 6, yeast 3) or with a second line (`medium`: an AT trough in *M. sympodialis* 7 and *C. neoformans* in
anaphase 4, the repeat-density peak in *C. neoformans* in anaphase 6). *C. tropicalis* (3C-seq) passes no test; its
peaks count although their null test cannot run there. *C. neoformans* in G1 is placed by the
[cis signal](#hi-cs-two-readouts-test-each-other).

### Repeat centromeres from the FASTA

Two lines read repeats without an annotation, each tested one per chromosome as the AT troughs are ([design](design.md)), and
each runs only where most chromosomes have no confident sequence call. The repeat-family test is not calibrated: with each
genome's repeat units moved to random places it still passes 13-52% of the time at its 1% level
([design](design.md#repeat-families-famlinepy)), so its peaks below are leads. The counts below are the release's FASTA-only runs,
where the repeat-density line ran in 41 genomes and the repeat-family line in 39 (*C. neoformans* counted twice).

- **Repeat density** (each chromosome's densest stretch of repeated sequence): passes in *C. neoformans* (one assembly
  scored twice: 14 of 14 peaks on CENP-A, P 0.0004), *Chlamydomonas* (17 of 17), *Chlorella* (10 of 10) and *V. dahliae*
  (8 of 8); no other genome passes. It places what nothing else places (`rep_only`, `medium` since 0.20): *C. neoformans* from the FASTA,
  0 -> 14 of 14, and *Chlorella* 9 more.
- **Repeat families** (sampled 31-mers that cluster at one locus on most chromosomes): passes in 18 of the 39 genomes,
  its peaks right on 183 of their 211 chromosomes with truth: 13 of the 16 *Solanum* genomes (7-12 per genome, where the
  FASTA-only calls of 0.17 got 1-5; LA1028, LA1777 and LA2134 fail), *Ae. geniculata* 14 of 14 (0.17's FASTA-only calls 0),
  *Chlamydomonas*, *Chlorella*, *N. crassa* and *V. dahliae*. It fails in the mammals, chicken, barley, *Ae. tauschii*,
  moss, *C. neoformans*, *P. falciparum*, *Z. tritici* and *B. mori*. The other three holocentric genomes,
  *C. tropicalis* and *S. pombe* (3-7 chromosomes) cannot be tested: even one peak per chromosome could not reach the
  level.
  T2T mouse, whose centromeres lie in the terminal eighths the line skips, comes near (P 0.015) with every peak
  interstitial. Where the line passes, since 0.18 a `low` satellite call that the satellite could not vouch for (its
  families failed the one-per-chromosome test or none dominates, or the weak-satellite fallback) moves to the window and
  stays `low` (`fam_over_low`) when the window holds a cluster (at least 3 family K-mers), lies farther from the call than
  the wider of the two (the resolution of the two readouts), and no other line speaks to the call there; any other window
  off a `low` call only flags it (`fam_elsewhere`). Over 0.18.0's release runs, 122 calls with truth moved: 94 from wrong to
  right, 2 from right to wrong (one tomato chromosome, LA0111 CM175153.1, with and without Hi-C), 2 stayed right and 24
  wrong; with the added genomes, the 140 moved calls are right 107 times where about 11 would be right by chance, and the
  calls they replaced were right 4 times against about 8 by chance. On the polyploid panel the homoeologous calls agree
  a little more often (666 of 1,110 pairs against 665 of 1,119). Of the 77 calls still flagged beside their window,
  within the readouts' resolution, the window is right on 64 and the call on 13
  ([future.md #76](future.md#76-the-repeat-family-line-and-low-calls-it-contradicts)).
- **The two tested against each other** (0.19): the family windows that hold a cluster against the repeat-density peaks,
  overlap on most such chromosomes beyond chance over the span both lines read (the chromosome outside its terminal
  eighths; P ≤ 0.01, each chromosome left out in turn), as the troughs are tested against Hi-C. Where that passes, the
  family line acts on a chromosome whose window and peak overlap as where its own test passed (`fam_rep_pair`). It passes
  where the family test alone does not in *Ae. tauschii* (7 of 7, P 1.9e-12; family test P 0.015), LA2134 (9 of 12), moss
  (14 of 25), *C. neoformans* (9 of 9; its chromosomes are placed by repeat density first) and siamang (4 of 4: only 4 of
  its 25 family windows hold a cluster; one chromosome flagged in each of its 6 runs, none moved), and on the panel in *Oryza schlechteri* (15 of 22).
  In the holocentric *Luzula sylvatica* (4 of 6) and in *S. pombe* (3 of 3) it passes genome-wide but, each chromosome left
  out in turn, nowhere. The other holocentric genomes fail or hold no family cluster to test. Over 0.19.0's release runs 21
  `low` calls move from wrong to right (*Ae. tauschii* 12, LA2134 8, moss 1) and none the other way; no confident call
  changes; on the panel 1 call moves (agreement 666 to 667 of 1,110 pairs). Where a window lies off a `low` call but
  within both readouts' resolution of it, or another line speaks to the call, the call only gains a flag (`fam_elsewhere`;
  LA2134, moss, siamang, and on the panel *O. schlechteri*). Both
  lines read repeat copy number, so the calls stay `low`.

## Hi-C

### The test, and Hi-C on its own

Before Hi-C may act on a chromosome, its peaks must agree with the other chromosomes' calls on most of them, beyond
chance. Each readout alone, within 4 Hi-C bins of truth:

| genomes (chromosomes) | satellite line | prior-free Hi-C | anchored Hi-C | integrated |
|---|---|---|---|---|
| 9 T2T mammals (157) | 148 | 32 | 44 | 148 |
| rice (12) | 12 | 0 | 7 | 12 |
| barley (7) | 0 | 6 | 0 | 6 |
| potato (11) | 2 | 1 | 0 | 5 |
| horse EquCab3 (5) | 3 | 3 | 3 | 3 |

- **In mammals** the anchored peak sits beside the unmappable centromeric array, often more than 4 bins from CENP-A.
  The satellite line decides and Hi-C confirms (the test passes in CHM13, the great apes, crab-eating macaque, siamang).
- **Prior-free peaks never act untested:** alone they are right on 32 of 157 mammal chromosomes, and potato's strongest
  mutual cluster is not its centromeres.
- **The support tier.** Where Hi-C finds centromeres beyond chance but not on most chromosomes, it may only support
  calls it agrees with: 28 calls, all right (moss without `tes/` 15, `medium`, 5 of them the competing cluster it
  picked; goat 8 and rhesus 5, `high`). In mouse it supports nothing: no mappable bin separates the two arrays.
- **Crops and mouse with Hi-C** (*B. rapa* CC1, soybean, sorghum, *Brachypodium*, *Ae. tauschii*, mouse): the same
  right counts as from the FASTA. Three libraries are shallower than downloaded (sorghum, *Ae. tauschii*, mouse: a mate
  file was damaged in transfer).

### Hi-C and the LTR cores

- **Better calls make better anchors.** With `tes/` the ordinary test passes in barley (7 of 7 chromosomes, none
  without) and moss (26 of 26): barley 7 of 7 right, all `high`; moss 26 of 26.
- **Hi-C anchored on the LTR cores**, used where the ordinary test fails, passes only in *Arabidopsis* (3 of 5, P
  0.0028), flagging 2 right `high` calls. It fails in *Brachypodium*, *Ae. tauschii*, potato, tomato and sorghum.
- **Ends do not count.** In *R. breviuscula* (holocentric) the Athila cores lie at the ends of 4 of 5 chromosomes, and
  its nuclei cluster their ends. The test counts only clean peaks (not at an end, hub or NOR), so it fails there (1 of
  5) and the calls equal those without `tes/`.

### The contact crossing the centromere

![The two flanks of a centromere touch](img/benchmark_cis.png)
*[The contact crossing the centromere](img/benchmark_cis.pdf): the two flanks of every tomato centromere contact each other about twice as often as expected, so with Hi-C all 12 tomato centromeres are placed, against 8 from the FASTA and `tes/` alone; potato shows a dip instead, and across 37 genomes with Hi-C the peak or dip falls on the centromere beyond chance in 11 (7 of 11 plants, 4 of 8 fungi, none of the 16 mammals,* Plasmodium *or chicken). Panels E and F use the stored 0.11 Hi-C runs (the Hi-C engine is unchanged since). Drawn from the 0.16.0 release.*

The contact between the 4 bins left and the 4 bins right of each bin, as observed over expected, has its extreme at the
centromere in many plants and fungi, and in no mammal. In tomato the two flanks of each centromere touch about twice as
often as DNA at the same distance elsewhere; in potato much less. Extreme within 4 bins of truth, chance from contact
maps simulated with the same coverage and distance decay, and the test cenfuse runs against the LTR cores:

| genome | chromosomes | peak on truth | chance | P | dip on truth | chance | P | against the LTR cores |
|---|---|---|---|---|---|---|---|---|
| *Aegilops tauschii* | 7 | 0 | 0.07 | 1 | 4 | 0.06 | 0.00041 | dip at the core on 4/7 chromosomes (P 0.00094): pass |
| barley | 7 | 0 | 0.05 | 1 | 3 | 0.05 | 0.003 | not run: Hi-C test passed |
| *Brachypodium distachyon* | 3 | 3 | 0.45 | 0.082 | 0 | 0.55 | 1 | peak at the core on 5/5 chromosomes (P 0.022): fail |
| *Cryptococcus neoformans* (G1 Hi-C) | 14 | 13 | 0.43 | 6.3e-05 | 6 | 0.48 | 0.76 |  |
| *Arabidopsis thaliana* (Col-CC) | 5 | 5 | 0.38 | 0.006 | 0 | 0.35 | 1 | peak at the core on 2/5 chromosomes (P 0.79): fail |
| *Malassezia sympodialis* | 8 | 0 | 0.14 | 1 | 4 | 0.14 | 0.014 |  |
| potato | 11 | 1 | 0.08 | 0.62 | 8 | 0.09 | 2.9e-07 | dip at the core on 7/12 chromosomes (P 1.4e-05): pass |
| moss (*Physcomitrium patens*) | 26 | 9 | 0.18 | 0.03 | 5 | 0.19 | 0.56 | not run: Hi-C test passed |
| rice | 12 | 8 | 0.34 | 0.016 | 0 | 0.34 | 1 | not run: Hi-C test passed |
| sorghum | 10 | 0 | 0.29 | 1 | 3 | 0.33 | 0.75 | dip at the core on 4/10 chromosomes (P 1): fail |
| *Schizosaccharomyces pombe* | 3 | 3 | 0.31 | 0.023 | 3 | 0.30 | 0.026 |  |
| tomato | 12 | 12 | 0.16 | 4.6e-12 | 1 | 0.15 | 0.89 | peak at the core on 8/12 chromosomes (P 2.4e-05): pass |
| *Verticillium dahliae* | 8 | 2 | 0.26 | 0.65 | 8 | 0.28 | 2.2e-05 |  |

Neither extreme lies on truth beyond chance (P > 0.05) in the other 25 genomes: *Brassica rapa* CC1, *Cryptococcus neoformans* (anaphase Hi-C), *Candida tropicalis*, chicken, soybean, horse (EquCab3), mouse (T2T), *Neurospora crassa*, *Plasmodium falciparum*, *Saccharomyces cerevisiae*, *Zymoseptoria tritici*, human (CHM13), goat, horse (T2T), crab-eating macaque, giraffe, gorilla, rhesus macaque, bonobo, chimpanzee, Sumatran orangutan, Bornean orangutan, siamang, sheep, pig.

- **Tomato:** the peak lies on CENH3 on all 12 chromosomes. Against the LTR cores it passes (8 of 12, P 2.4e-5) and
  moves the `low` calls; the 2 confident calls it contradicts move to it too, since the trans contacts confirm the
  extreme (`cis_trans_pair`, `low`): 12 of 12 right, none confidently wrong.
- **Potato:** the dip, at a flank of the centromere, passes against the cores (7 of 12, P 1.4e-5): 9 of 11 right, 1
  confidently wrong.
- **Effect on calls** (tomato, potato, *Ae. tauschii*): it raises 18 calls a level, all right; moves 6 `low` calls (4
  right after); lowers 7 confident calls it contradicts (4 right, 3 still confidently wrong); and moves the other 2,
  tomato's, to the extreme the trans contacts confirm (`cis_trans_pair`), both right.

### Hi-C's two readouts test each other

![Cis extremes that trans contacts confirm](img/benchmark_cis_trans.png)
*[Hi-C's two readouts test each other](img/benchmark_cis_trans.pdf): in tomato the cis and trans readouts meet on CENH3 on 10 of 12 chromosomes (0.39 expected by chance) and a randomized library shows neither; with Hi-C all 12 calls land on CENH3 (11 `low`, 2 of them by a rule fitted on this genome), against 1 of 12 from the FASTA alone. Across 92 Hi-C libraries the two readouts agree on most chromosomes in tomato (two accessions),* Brachypodium, C. neoformans, N. crassa *and* V. dahliae *but in none of the 46 randomized libraries. Drawn from the 0.16.0 release.*

Without `tes/`, the library's contacts between chromosomes test the cis signal: each chromosome's trans peak, made from
the other chromosomes' cis extremes, must lie at its own extreme on most chromosomes. Terminal eighths are not read,
since chromosome ends cluster whatever the centromere. Runs where it passes or supports:

| genome (inputs) | Hi-C bin | trans peaks at the cis extreme | verdict | acts on | right |
|---|---|---|---|---|---|
| *Brachypodium distachyon* (FASTA, Hi-C) | 250 kb | peak: 3/5 (P 0.00089) | pass | 2 | 3/3 |
| *Cryptococcus neoformans* (G1 Hi-C) (FASTA, Hi-C) | 10 kb | peak: 12/14 (P 1.4e-13) | pass | 14 | 13/14 |
| *Cryptococcus neoformans* (anaphase Hi-C) (FASTA, Hi-C) | 10 kb | peak: 6/14 (P 0.00021) | support | 0 | 14/14 |
| *Neurospora crassa* (FASTA, Hi-C) | 50 kb | dip: 6/7 (P 1.7e-06) | pass | 7 | 7/7 |
| *Schizosaccharomyces pombe* (FASTA, Hi-C) | 50 kb | peak: 3/3 (P 0.0025) | ambiguous | 0 | 2/3 |
| *Verticillium dahliae* (FASTA, Hi-C) | 50 kb | dip: 8/8 (P 2.9e-08) | pass | 8 | 8/8 |
| barley (FASTA, Hi-C) | 2 Mb | peak: 3/7 (P 0.0018) | support | 0 | 6/7 |
| tomato (FASTA, Hi-C) | 250 kb | peak: 10/12 (P 1.2e-13) | pass | 12 | 12/12 |
| rhesus macaque (FASTA, genes, Hi-C) | 250 kb | peak: 4/22 (P 0.0035) | support | 0 | 22/22 |

It fails, and changes nothing, in 23 more runs: *Aegilops tauschii* (FASTA, Hi-C), *Arabidopsis thaliana* (Col-CC) (FASTA, Hi-C), *Bombyx mori* (FASTA, Hi-C), *Caenorhabditis elegans* (FASTA, Hi-C), *Caenorhabditis nigoni* (FASTA, Hi-C), *Candida tropicalis* (FASTA, Hi-C), *Malassezia sympodialis* (FASTA, Hi-C), *Plasmodium falciparum* (FASTA, Hi-C), *Rhynchospora breviuscula* (FASTA, Hi-C), *Saccharomyces cerevisiae* (FASTA, Hi-C), *Zymoseptoria tritici* (FASTA, Hi-C), chicken (FASTA, Hi-C), horse (EquCab3) (FASTA, Hi-C), moss (*Physcomitrium patens*) (FASTA, Hi-C), mouse (T2T) (FASTA, Hi-C), potato (FASTA, Hi-C), sorghum (FASTA, Hi-C), giraffe (FASTA, genes, Hi-C), goat (FASTA, genes, Hi-C), horse (T2T) (FASTA, genes, Hi-C), pig (FASTA, genes, Hi-C), sheep (FASTA, genes, Hi-C), cucumber 9930 (FASTA, Hi-C). On 46 randomized libraries (partners re-paired, coverage kept) the test never passes; it reaches support on 3 (human (CHM13) (dip on 3/23); rhesus macaque (dip on 4/22); soybean (dip on 6/20)), where it does not act.

- **Tomato** from the FASTA and Hi-C: it moves 9 `low` satellite calls onto CENH3 and raises the one it agrees with. The
  other 2 lie in a terminal eighth, where it cannot see; they move to the interior extreme where the
  chromosome's own trans peak lies (`cis_end_pair`, `low`; [future.md #32](future.md#32-calls-in-a-terminal-eighth-that-an-interior-line-contradicts)):
  12 of 12 right. TS-60 repeats both moves ([its own Hi-C](#the-tomatoes-own-hi-c)).
- ***C. neoformans* in G1**, where the prior-free peaks sit at the chromosome ends: the AT trough or the repeat-density
  peak that agrees with a cis call gives its interval and makes it `medium` (`at_pair` 5, `rep_pair` 8): 13 of 14 right,
  all 13 `medium`; the remaining call stays `low`, 19 kb from CENP-A.
- Where the anchored test passes on most chromosomes (rice, soybean, the apes) it does not run.

### Which end

A call in a chromosome's terminal eighth sits where Hi-C's peaks cannot count. But where the anchored score is higher at
the call's end than at the other end on most such chromosomes, the call rises one level:

| genome | calls at a chromosome end | at the higher end | test | raised by it |
|---|---|---|---|---|
| Sumatran orangutan (genes, Hi-C) | 4 | 3 of 3 others | fail or not needed | 0 |
| Bornean orangutan (genes, Hi-C) | 5 | 4 of 4 others | fail or not needed | 0 |
| pig (genes, Hi-C) | 7 | 6 of 6 others | fail or not needed | 0 |
| horse (T2T) (genes, Hi-C) | 20 | 18 of 19 others | pass | 17 |
| horse (EquCab3) (Hi-C) | 8 | 7 of 7 others | fail or not needed | 0 |
| mouse (T2T) (Hi-C) | 20 | 19 of 19 others | fail or not needed | 0 |
| sheep (genes, Hi-C) | 24 | 22 of 23 others | pass | 19 |
| goat (genes, Hi-C) | 31 | 28 of 30 others | pass | 20 |
| chicken (Hi-C) | 20 | 12 of 19 others | fail or not needed | 0 |
| barley (Hi-C) | 6 | 3 of 5 others | fail or not needed | 0 |
| moss (*Physcomitrium patens*) (Hi-C) | 10 | 8 of 9 others | fail or not needed | 0 |

Of the 56 calls raised (`medium` → `high`), 54 of 55 scored are right; the other is a sheep call that disagrees with the
other satellite caller. In mouse each call has the other satellite array at the same end, so the test does not act.

### The Rabl axis

In a Rabl nucleus the arms run from the centromere pole to the telomere pole. Each chromosome's map folds at its
centromere (the arm fold), and arms of different chromosomes align by distance from their centromeres (the trans arm
alignment). Either tests Hi-C without the sequence calls.

- **Barley:** the satellite calls sit near the chromosome ends (centromeric index ≤ 0.14), CENH3 at 0.35-0.48. The arm
  fold agrees with Hi-C's prior-free peaks on 6 of 7 chromosomes (P 3e-5), so 6 calls move, all onto CENH3. On 5H the
  peak sits on CENH3 but outside the fold core, and the call stays `low`.
- **123 runs with Hi-C** (randomized ones included): chromosomes whose prior-free peak lies in the alignment
  core.

| nuclei | runs | alignment passes | examples (k/n, P) |
|---|---|---|---|
| fungi and *Plasmodium* | 9 | 6 | *M. sympodialis* 6/8 (0.00041), yeast 13/16 (3.4e-05), *C. neoformans* anaphase 12/14 (1.5e-07), *Plasmodium* 12/14 (3.6e-08), *V. dahliae* 8/8 (2.1e-05), *Neurospora* 6/7 (0.00031) |
| *C. neoformans* in G1 (centromeres unclustered) | 1 | 0 | best: *C. neoformans* G1 0/14 (1) |
| barley | 2 | 2 | barley 7/7 (3.4e-05) |
| *P. annua* and *P. infirma* (no ChIP truth) | 2 | 2 | *P. annua* 10/14 (1.4e-05), *P. infirma* 5/7 (0.0005) |
| territorial mammals | 25 | 0 | best: CHM13 7/23 (0.0013) |
| other plants and algae, chicken | 23 | 0 | best: *Arabidopsis* 1/5 (0.36) |
| holocentric | 4 | 0 | best: *C. elegans* 2/5 (0.095) |
| randomized Hi-C | 57 | 0 | best: *P. annua* 1/9 (0.071) |

- **One assembly, two nuclear states:** *C. neoformans* aligns its arms in anaphase (12 of 14), not in G1, when its
  kinetochores are unclustered (Polisetty et al. 2025). Placed on the known centromeres, the G1 nucleus still aligns on 8
  of 14 (P 0.0014): the alignment weakens without the cluster rather than vanishing.

### Depth, MAPQ, other pipelines' files, replicates

**Depth.** Pairs thinned at random (nested; a series run with an earlier release). Chromosomes on which the Hi-C test
passes:

| genome | pairs | 100% | 50% | 25% | 10% | 5% | 2% |
|---|---|---|---|---|---|---|---|
| CHM13 | 71 M | 24 | 24 | 24 | 24 | 24 | 0 |
| chimpanzee | 74 M | 25 | 25 | 25 | 25 | 25 | 0 |
| gorilla | 55 M | 25 | 25 | 25 | 0 | 0 | 0 |
| Sumatran; Bornean orangutan | 71 M; 67 M | 25; 25 | 0; 0 | 0; 0 | 0; 0 | 0; 0 | 0; 0 |
| crab-eating macaque | 70 M | 22 | 22 | 22 | 22 | 22 | 22 |
| pig | 54 M | 0 | 0 | 20 | 20 | 0 | 0 |
| horse (T2T); potato | 64 M; 66 M | 0 | 0 | 0 | 0 | 0 | 0 |
| rice | 53 M | 12 | 12 | 0 | 0 | 0 | 0 |
| barley (arm fold, or the trans alignment) | 9.2 M | pass | pass (alignment) | fail | fail | fail | fail |

- Tests flip at their threshold rather than fading: both orangutans fail at half depth (34-35 M pairs). Where a test
  fails, the calls are exactly those made without Hi-C (32 of 32 runs): thinner Hi-C never made a call worse than the
  FASTA alone. **Give at least ~70 M pairs to a 3-Gb genome.**
- **MAPQ ≥ 1** (pairtools' default) instead of 30 changes no test and makes no call confidently wrong in CHM13,
  orangutan, rice, moss or barley.
- **Other pipelines:** rice's pairs as HiC-Pro `allValidPairs`, Juicer `merged_nodups`, or `.hic` converted with
  `hictk` give identical calls and tables. **Replicates:** rice's pairs split into two files give identical tables.
- **A territorial plant nucleus:** with *Arabidopsis* Col-0 leaf Hi-C (15.4 M pairs) the five calls stay right and
  `high`; the prior-free peaks lie 1-4 Mb off CENH3 (chromocenter neighbors).

## Kinetochores from CpG methylation

Inputs: public ONT CpG tracks of the assembled individuals (modkit on R9 Guppy calls for five great apes and siamang,
nanopolish for CHM13 and the crab-eating macaque, Dorado R10 with modkit for rhesus) and, for HG002, the Q100 project's
ONT (R10, Dorado) and PacBio Revio tracks of the same assembly; with genes and Hi-C. Truth:
DiMeLo-seq CENP-A (5 apes), the curated CDRs (from the same ONT data: an implementation check), CENP-A ChIP of another
crab-eating macaque. The line was designed on these primate tracks, so this is not a blind test: its two measures of
depth were chosen on pairs of tracks of the same assembly without truth, and a third, the width of a dip read on each
bin, joined them by a rule fixed beforehand on the same pairs ([design.md](design.md)). The comparisons below were made
on runs of this release's CpG code before the release was numbered; the release's own 11 CpG runs place the same
kinetochores and calls (311 chromosomes).

| test | result |
|---|---|
| the CpG test passes on real tracks | 7 of 7 primates with truth, rhesus and siamang. Chimpanzee passes (positional dips at 8 of 25 calls). The crab-eating macaque and rhesus (calls a median 9 and 12 Mb, up to 20) and gorilla (3.5-8 Mb) pass by the width of their CDRs: methylation from elsewhere makes dips as deep, not as wide |
| it fails on misplaced methylation | rotated tracks 0 of 10 genomes (the 8 primates, HG002 ONT and PacBio); simulated misplaced tracks (36 tracks of both sets, the duck's and two fish's among them, 2,000 each): the test passes on 0.1% of genomes, at most 0.35%; tracks shifted by half a chromosome are rejected by the assembly check on 6 of 8 (0.10.1; the check is unchanged) |
| two technologies, same assembly | HG002, ONT and PacBio: the test passes on 46 and 46 chromosomes (depth alone: 46 and 0); five great apes, ONT R9 and PacBio HiFi (the survey below) on identical assemblies: the test passes on both tracks of all five, and where both tracks place a kinetochore (120) they lie within 50 kb on 103 |
| kinetochore on DiMeLo-seq CENP-A (5 apes) | 53 of 63 within 50 kb (44 overlap); CENP-A higher inside the kinetochore than over the call on 59 of 62 |
| kinetochore on the curated CDR | 87 of 89 |
| crab-eating macaque kinetochore inside the ChIP domain | 12 of 15, inside domains that span several Mb of the call |
| resolution | kinetochores a median 45 kb wide, calls 4.0 Mb (179 kinetochores, 8 primates) |
| calls changed | 0 moved; siamang: 5 calls contested by another array's dip (`cpg_elsewhere`), 2 of them down one level; no new confidently wrong call |

- **HG002** (no CENP-A data): kinetochores on 46 (ONT, median 38 kb; 45 inside the active array) and 45 (PacBio, median
  20 kb; 44 inside). Where both place one (45), they lie within 50 kb on 38. The PacBio track encodes
  methylation on a compressed scale (CDRs at 0.41 of their background, at 0.14 in the ONT track): its dips are spread
  dips, which the scale does not move.
- **Gorilla** passes with either technology (ONT R9 25 of 25, PacBio HiFi 24 of 25 in the survey below); its
  kinetochores lie within 50 kb of DiMeLo-seq CENP-A on 9 of 9. Its calls span 3.5-8 Mb, and methylation from elsewhere
  makes dips as deep on as many array bins: the two depths alone fail it, and so does the width read on the profile
  pooled over three bins; read on each bin, the width carries it.
- **Low coverage** (0.10.1): rhesus thinned to 1/16 of its reads kept 21 of 21 kinetochores within 50 kb of full depth.
- **Wrong calls get kinetochores too** (Bornean orangutan CM054652.2): the line refines a call; it cannot check it.
- ***Arabidopsis*:** the CpG test is right to fail (the strongest dips lie off CENH3 on 4 of 5).

### PacBio HiFi CpG across 83 vertebrate genomes

Inputs: PacBio HiFi 5mC pileups (pb-CpG-tools) of the assembled individual, on its first haplotype, for 82 VGP genomes
and HG002 (hg002v1.1, maternal). The VGP tracks were made at MAPQ >= 60, which leaves the HOR arrays 0.36-0.68 of the
genome's share of bins with data; they were rebuilt at MAPQ >= 1 (0.97 or more), and cenfuse warns of such holes
(`cpg_array_data`). Truth on 12 genomes: CENP-A CUT&RUN of five great apes (unpublished; G. Hartley, O'Neill lab,
UConn, T2T primate browser hub: ask the lab before reuse) and of HG002 (one replicate of CENP-A and of IgG, 25 M
read pairs each); CENP-A
ChIP of other animals of the species (horse, Grevy's zebra, chicken, stickleback, tammar wallaby) or of another species
(pig-tailed macaque: crab-eating macaque testis, Boukaba et al. 2022). The line was designed on 10 of them; the Sumatran
orangutan and Grevy's zebra were held out and run once, after the design was final. Calls come from the satellite line
alone (CpG alone), with Hi-C (10 genomes), and with every line (10 genomes); held-out genomes in all three.
The survey ran this release's CpG code before the release was numbered and was not rerun for it.

| test | result |
|---|---|
| calls moved | 0, in every arm |
| confidence changed (CpG alone, 81 development genomes) | 6 down one level (7 calls contested, 1 already `low`); with Hi-C or with every line (10 genomes), 2 |
| wrong confident calls | 2 (stickleback chromosome 4 drops from `high` to `medium`; its contesting dip lies at the truth) |
| genomes where the CpG test passes | 17 of 81; the duck passes on 2 chromosomes of 50 (below) |
| kinetochores on right calls inside the CENP-A domain (development) | 69 of 80 |
| the same, by the chromosome's own positional P | <= 0.05: 40 of 44; 0.05-0.2: 24 of 27; above 0.2: 5 of 9 |
| resolution | kinetochores a median 30 kb wide, calls 2.1 Mb (261 kinetochores, 17 genomes) |
| HG002 | test passes on 23 of 23; its kinetochores lie inside the CenSat active array, at the 98th percentile of the array's CENP-A (median; top tenth on 20 of 23); on the 4 chromosomes with a clear domain, 4 of 4 |
| held out: Sumatran orangutan | 25 kinetochores; on right calls, 11 of 16 inside the CUT&RUN domain |
| held out: Grevy's zebra | the test fails |
| time | CpG stage a median 32 s, at most 217 s (on a shared, loaded server) |

- **Three measures** ([design.md](design.md)): a dip read only as methylation over its background moves with how a track
  encodes methylation. These HiFi tracks, rebuilt at MAPQ >= 1, read HG002's CDRs at 0.16 of their background, deep
  enough; its PacBio Revio bigWig reads them at 0.41, and that depth alone failed the test on 46 of 46 chromosomes. A
  depth in local SD and the width, read on each 5-kb bin, join it.
  Against the two depths alone (10 genomes), the width regains gorilla, the pig-tailed macaque, the alligator gar (on 23 of
  28 chromosomes) and *fMicPou1*, and adds the brown anole and *fProLin1*; opossum passes on 5 chromosomes (1).
- **Genomes the exact test cannot certify.** 21 of the duck's 47 calls span at least a sixth of their (micro)chromosome,
  where a call's own methylation makes up much of what the rotations bring: with every rotation offset the test passes 2
  of its 50 chromosomes. The house wren passes on 40, by its depths.
- **Dipless calls are contested.** Where the test passes, a call whose arrays hold at least 10 bins of data, no dip and no
  positional P, while another array holds a dip that passes the positional test, is flagged `cpg_elsewhere` and drops one
  level; it never moves. In the development set, 7 calls: stickleback chromosome 4 (the dip lies at the truth), a chimpanzee
  call whose CUT&RUN lies off the satellite arrays, and five without truth (two in the brown anole). The positional width
  spares three calls the two depths alone contest (a bonobo call whose CUT&RUN lies off the arrays, opossum, toad).
- **Pig-tailed macaque** gets 22 kinetochores (the two depths alone: none), 4 of 9 in the other species' ChIP
  domain. Its CENP-A domains hold no CpG dip (methylation 0.97-1.02 of the local background), and its arrays' deepest dips
  sit at the 75th percentile of the ChIP (median; top tenth on 1 of 19): it passes by its valleys' width.
- **Not specific: the plains spadefoot toad** (*aSpeBom1*, no truth) passes on 13 of 13 chromosomes (10 of 12 calls
  positional), but so does its own track moved along every chromosome by a quarter or a half (13 chromosomes; 4 of 12 calls
  positional) or by 0.4 (7); moved by 0.1 or 0.75 it fails, and so does every other passing genome's track moved by a half.
  The two depths alone pass it moved by a half too (9). Moves drawn independently per chromosome pass on 0.05% of simulated
  genomes: a move shared by all chromosomes puts every call at the same relative place, and where chromosomes share their
  methylation landscape the P values the gate combines are not independent (likely; not tested).
- **Horse and zebra:** horse's CENP-A domains are no less methylated than its arrays (0.80 and 0.79). With CpG alone its calls
  are all `low` (no test); with Hi-C, 13 of its 24 calls are positional by their width (none by the depths), and the test
  passes on 30 of 33 chromosomes, placing 9 kinetochores. On the 6 chromosomes with truth all 6 lie inside the
  ChIP domains (1.0-5.7 Mb), which cover 29-71% of their calls: 6 of 6 by chance has P = 0.01. Zebra fails.

## CHG methylation (plants)

- ***Arabidopsis*** Col-CC, same-genotype ONT (~56×): calls identical with and without methylation. The CHG line finds no
  signature: its expected domain size comes from genome size (315 kb), while CEN180 arrays span 2.2-3.5 Mb.
- ***Poa annua*** (five ONT plants, none the assembled one): methylation does not decide.

## Several plants (*Poa annua*)

*P. annua* (allotetraploid, 14 chromosomes) and its diploid progenitor *P. infirma* (7), with FASTA, `tes/`, Hi-C, and
ONT methylation of five other *P. annua* plants. No ChIP, so no truth.

- **Hi-C** passes its test on 14 of 14 and 7 of 7 chromosomes; every call is `high` and agrees with Hi-C.
- **Pa1A:** two comparable CRM peaks lie 20 Mb apart. Insertion age picks the younger (163.0-169.4 Mb) over the older
  one at the largest satellite array, and that core replaces the satellite call. Validated Hi-C peaks inside it (168.0
  Mb), where earlier analyses put the functional centromere. The family signature marks where centromeric families
  accumulated; age marks where they insert now, as recently active CRM colonize the present centromeres in maize
  ([Wolfgruber et al. 2009](https://pmc.ncbi.nlm.nih.gov/articles/PMC2776974/)).
- **With randomized Hi-C** no test passes and the calls stay in place; Pa1A and Pa4A are `medium` instead of `high`.
- **Methylation:** the five plants are recognized as other plants, and the five known missing segments are found (the
  two Pa2A losses in 3 pieces each). On 300 pure-noise genomes the between-plant test gives 5.0% of null tests at P <
  0.05 and no `shifted` verdict.

## Held-out genomes

Three genomes from the VGP run of 0.19.3 have a centromere mapped on the same assembly and are held out. Each truth was
fixed before cenfuse ran on the genome, each genome was scored once with the frozen scorer (rule `overlap`), and none is
used to develop cenfuse. For the 0.20 release each was run once more, from its stored 0.19.3 run, and scored the same
way; the table gives 0.20's scores, and nothing in 0.20 was tuned to them. What they suggest is recorded as ideas to test on the development genomes ([future.md
#87](future.md#87-the-malayan-tapir-a-held-out-mammal),
[#88](future.md#88-xenopus-tropicalis-and-the-japanese-quail-two-more-held-out-genomes)). Inputs are those of the VGP
batch: an LTR annotation (`tes/`, LTR_peel), Hi-C of the assembled individual, and HiFi 5mC only where reads sit on the
assembly.

| genome | inputs | truth | chromosomes | right (`high`, `medium`, `low`) | confidently wrong | wrong `low` | no call | chance |
|---|---|---|---|---|---|---|---|---|
| Malayan tapir, GCA_031878705.1 | `tes/`, Hi-C, CpG | the paper's CENP-A ChIP centromeres (Biundo et al. 2026) | 25 | 21 (13, 7, 1) | 0 | 2 | 2 | 1.0 |
| *Xenopus tropicalis* v10, GCA_000004195.4 | `tes/`, Hi-C | the paper's arrays of the 205-bp centromeric repeat (Bredeson et al. 2024) | 10 | 0 | 8 | 2 | 0 | 1.9 |
| Japanese quail, GCA_061083535.1 | `tes/`, Hi-C | the dominant CENP-A CUT&Tag peak (PRJNA1414791, one replicate) | 33 | 22 (0, 0, 22) | 0 | 11 | 0 | 4.4 |

Over the three, `high` was right 13 of 13 times, `medium` 7 of 15 and `low` 23 of 38. The 8 wrong `medium` calls are all
*X. tropicalis*. The development genomes give 99%, 96% and 86% ([how far to trust each confidence
level](#how-far-to-trust-each-confidence-level)), so `medium` held on the tapir and failed on the frog.

- **What 0.20 changed.** The frog's and the quail's call tables are identical to 0.19.3's. In the tapir two right `low`
  calls (CM062938.1, CM062939.1) rose to `medium` by the CpG rule (`cpg_dip`); its two wrong `low` calls were not raised,
  and no call moved (0.19.3: 21 right, 13 `high`, 5 `medium`, 3 `low`).
- ***X. tropicalis*, the centromeric repeat found but not chosen.** Every call is 13-31 Mb wide and reaches to within 3
  Mb of a chromosome end, while the centromeres lie 17-89 Mb in. cenfuse did find the 205-bp repeat (sat25_206, 761 kb,
  98.5% of it inside the 10 published arrays, one array per chromosome). But clusters are ranked by satellite bp, and
  each chromosome carries 1.3-2.4 Mb of a 113-bp satellite spread over its distal end (sat01_113, 18.8 Mb in 25,644
  arrays). That family became the centromeric one, and the 205-bp family was never a chromosome's main cluster. Hi-C
  anchored on the 113-bp family then peaked at a chromosome end too, at the call's own end on 7 chromosomes and at the
  other end on Chr5, where it moved the call, and so made 8 calls `medium`. The lines that do not depend on the family
  choice pointed to the truth. The LTR core (a chromovirus clade) overlapped the true array on 6 chromosomes and lay
  0.18 Mb from it on a seventh (no core on 3), and the prior-free Hi-C peak lay a median 2.4 Mb away. In
  `line_tests.tsv` the alignment line agrees beyond chance with prior-free Hi-C (7 of 10 chromosomes), the LTR line (5
  of 7) and the repeat line (6 of 10), and the LTR line with prior-free Hi-C (4 of 7). None of them agrees with the
  satellite line, which agrees only with the Hi-C anchored on its own family (7 of 10).
- **Japanese quail, right on 22 of 33 from satellites alone** (P 4e-15). Hi-C failed its gate on 37 of 40 chromosomes,
  so every call is `low` (`no_dominant_satellite`) and none is confidently wrong. Six misses (chr3, 5, 7, 8, 9, 10) lie
  0.13-0.96 Mb from the CUT&Tag peak. On these chromosomes CENP-A sits 0.5-2.2 Mb from an end, on arrays of a 1,015-bp
  satellite (84-86 kb of each truth span). cenfuse set that family aside as `subtelomeric` (`subtel_frac` 0.73) and
  called a neighboring 286-bp array. The run had no gene models, so the subtelomere was the terminal 5% of each
  chromosome (5.2 Mb on chr3), which holds these centromeres. The other five misses (chr15, 21, 36, W and Z) are 4.7-19
  Mb away, on clusters of other families. The truth's resolution is 100 kb, and the frozen 4-fold ChIP rule, which gives
  truth on only 5 chromosomes, scores 3 of 5.

Per chromosome, each held-out score is in the VGP run folders (`heldout_score.chrom.tsv`, `heldout_score.runs.tsv`; the
0.20 reruns and their scores are kept beside the 0.20 development runs), not in this repository. The truth files sit outside it too, in methbench (`truth/published/mTapInd1.paper.bed`,
`truth/published/GCA_000004195.4.paper.bed` and `truth/chip/GCA_061083535.1.dominant.bed`, made by
`scripts/truth_dominant.py`). How the quail truth was made, and why, is in [future.md
#88](future.md#88-xenopus-tropicalis-and-the-japanese-quail-two-more-held-out-genomes).

## Controls

| control | what it checks | result |
|---|---|---|
| randomized Hi-C: partners re-paired with coverage kept, or ends moved (57 runs: 14 mammals both ways, 18 other genomes, 10 genomes with `tes/`, *P. annua*) | Hi-C acts only on real 3D signal | no test passes, the support tier is never reached, no call differs from the run without Hi-C; the cis test by trans contacts reaches support on 3 of 46 libraries and does not act |
| the LTR-core Hi-C tests on randomized Hi-C (10 genomes) | they need real contacts | none passes; the closest is moss (P 0.011 against a level of 0.01), and among 20 tests (10 maps, two signs) one P this small turns up about one time in five |
| LTR element positions shuffled within chromosomes (270 shuffles of 54 genomes; earlier runs) | the signature needs real clustering | no candidate family, no seed |
| GC shuffled among chromosomes (3,336 genomes; earlier runs) | the AT trough test holds its level | 3.9% pass, for a test at 5% |
| CpG tracks rotated (10 genomes: 8 primates, HG002 ONT and PacBio), or shifted by half a chromosome (8 genomes); misplaced tracks simulated from the rotation test (30 tracks); earlier runs | the CpG test needs methylation in place | rotated: 0 of 10 pass; simulated: at most 0.2% of genomes pass; shifted: rejected by the assembly check on 6 of 8 |
| holocentric genomes, every input set (196 chromosome-runs) | no single centromere, so no confident call | 0 confident calls |

| holocentric genome | calls (FASTA only; with 3D data) |
|---|---|
| *C. elegans* CGC1 (no centromeric satellite) | 6 `low`; with N2 Hi-C, the same |
| *C. nigoni* | 6 `low`; with Hi-C, the same |
| *Bombyx mori* (Lepidoptera lost CenH3) | 7 `low`, 22 none; with Arima Hi-C, the same |
| *Rhynchospora breviuscula* (Tyba arrays along every chromosome) | 5 `low`; with Omni-C, the same |

Used without its test, Hi-C's own peaks would make 21 confident calls on these chromosomes. Every Hi-C test fails, so
nothing changes.

## Every confident miss

Each genome with all its inputs:

| genome (inputs besides the FASTA) | chromosome | confidence | distance from truth | caveat (what would settle it) |
|---|---|---|---|---|
| Bornean orangutan (genes, Hi-C) | CM054652.2 | `high` | 14.3 Mb | Hi-C's peak lies elsewhere (25.75-26.00 Mb) but is not strong enough to oppose |
| pig (genes, Hi-C) | CM000817.6 | `high` | 73.3 Mb | . |
| pig (genes, Hi-C) | CM000822.6 | `high` | 37.4 Mb | . |
| pig (genes, Hi-C) | CM000828.6 | `medium` | 58.2 Mb | near a chromosome end; Hi-C failed its test here |
| siamang (genes, Hi-C) | CM054514.2 | `medium` | 1.0 Mb | the largest arrays of the centromeric satellites do not fall one per chromosome in this genome, so they may not be its centromeres -> an LTR core (tes/; plants) would decide |
| siamang (genes, Hi-C) | CM054529.2 | `medium` | 15.0 Mb | the largest arrays of the centromeric satellites do not fall one per chromosome in this genome, so they may not be its centromeres; near a chromosome end -> an LTR core (tes/; plants) would decide |
| sheep (genes, Hi-C) | CP162266.1 | `high` | 83.4 Mb | near a chromosome end |
| potato (`tes/`, genes, Hi-C) | chr08 | `medium` | 1.7 Mb | the cis Hi-C signal has its extreme elsewhere (18.75-19.00 Mb); Hi-C failed its test here |
| *Aegilops tauschii* (`tes/`, Hi-C) | Chr5 | `medium` | 1.3 Mb | the CRM line rejected aetAL878_sat12_44, whose array at 143.81-148.76 Mb lies away from the CRM cores on most chromosomes; the cis Hi-C signal has its extreme elsewhere (146.00-148.00 Mb); Hi-C failed its test here |
| soybean (`tes/`, Hi-C) | chr13 | `medium` | 1.8 Mb | the tandem array at 6.95-8.11 Mb was overruled by the CRM core; Hi-C's peak lies elsewhere (7.00-7.25 Mb) but is not strong enough to oppose |

- In the mammals without CENP-A data, 3 confident calls disagree with the satellome locus (siamang 2, sheep 1); which
  caller is right there is unknown.
- Outside this table: 14 in the [13 tomatoes](#thirteen-tomatoes), *Ae. geniculata* chr05U and *S. verrucosum* chr06
  ([an allotetraploid and a wild potato](#an-allotetraploid-and-a-wild-potato)).

## Other features

- **Telomeres.** Arrays at 687 of the 688 ends of 14 T2T mammals that hold one (≥ 500 bp of TTAGGG in the terminal 10
  kb). Short telomeres count when they reach the end (*Neurospora*, 157-207 bp). Units of 13-29 bp are tried where no
  5-12-bp unit qualifies (*C. tropicalis*' 23-bp unit). Misses: assembly ends without telomere repeat (chicken), TTAGG
  broken by retrotransposons (*Bombyx*). A unit is learned only from arrays at two ends or more, so none is found where
  the assembly's ends hold almost no telomere (potato's DM assembly has one array, 378 bp at chr11's start; *S. pombe*;
  *C. nigoni*; [future.md #56](future.md#56-telomeres-and-rdna-arrays-the-benchmark-does-not-count)). Every assembly
  where an end lacks an array, from the FASTA:

| genome | chromosomes | telomere unit | ends with an array | complete chromosomes | interstitial arrays | 45S arrays (chromosomes) |
|---|---|---|---|---|---|---|
| Bornean orangutan | 25 | AACCCT | 49/50 | 17/25 | 8 | 4 (3) |
| horse (EquCab3) | 32 | AACCCT | 29/64 | 0/32 | 7 | 0 (0) |
| chicken | 40 | AACCCT | 58/80 | 22/40 | 50 | 1 (1) |
| barley | 7 | AAACCCT | 3/14 | 0/7 | 1 | 5 (5) |
| potato | 12 | none found | 0/24 | 0/12 | 0 | 1 (1) |
| *Brachypodium distachyon* | 5 | AAACCCT | 6/10 | 3/5 | 2 | 2 (1) |
| *Aegilops tauschii* | 7 | AAACCCT | 8/14 | 0/7 | 0 | 2 (2) |
| *Arabidopsis thaliana* (Col-CC) | 5 | AAACCCT | 8/10 | 3/5 | 1 | 2 (2) |
| tomato | 12 | AAACCCT | 20/24 | 7/12 | 0 | 5 (2) |
| moss (*Physcomitrium patens*) | 26 | AAACCCT | 39/52 | 14/26 | 3 | 3 (3) |
| *Chlamydomonas reinhardtii* | 17 | AAAACCCT | 21/34 | 4/17 | 0 | 2 (2) |
| *Saccharomyces cerevisiae* | 17 | ACACCC | 7/34 | 0/17 | 0 | 0 (0) |
| *Schizosaccharomyces pombe* | 3 | none found | 0/6 | 0/3 | 0 | 0 (0) |
| *Neurospora crassa* | 7 | AACCCT | 13/14 | 0/7 | 0 | 0 (0) |
| *Verticillium dahliae* | 8 | AACCCT | 5/16 | 0/8 | 0 | 1 (1) |
| *Zymoseptoria tritici* | 21 | AACCCT | 30/42 | 9/21 | 0 | 0 (0) |
| *Cryptococcus neoformans* | 14 | AACCCCCT | 13/28 | 3/14 | 0 | 0 (0) |
| *Malassezia sympodialis* | 8 | AACACTT | 14/16 | 6/8 | 0 | 1 (1) |
| *Candida tropicalis* | 7 | AAGGATGTCACGATCATTGGTGT | 12/14 | 5/7 | 0 | 1 (1) |
| *Plasmodium falciparum* | 14 | AAACCCT | 27/28 | 13/14 | 0 | 0 (0) |
| *Caenorhabditis nigoni* | 6 | none found | 0/12 | 0/6 | 0 | 2 (2) |
| *Bombyx mori* | 29 | AACCT | 43/58 | 15/29 | 1 | 1 (1) |
| *Rhynchospora breviuscula* | 5 | AAACCCT | 3/10 | 0/5 | 0 | 2 (2) |

An array at every chromosome end in 32 assemblies: human (CHM13) (24/24 complete), chimpanzee (20/25 complete), bonobo (20/25 complete), gorilla (23/25 complete), Sumatran orangutan (15/25 complete), crab-eating macaque (22/22 complete), pig (20/20 complete), horse (T2T) (33/33 complete), HG002 (diploid human) (37/46 complete), mouse (T2T) (20/20 complete), siamang (25/26 complete), rhesus macaque (22/22 complete), sheep (28/28 complete), goat (31/31 complete), giraffe (16/16 complete), rice (12/12 complete), maize (Mo17) (10/10 complete), sorghum (10/10 complete), soybean (20/20 complete), *Brassica rapa* CC1 (10/10 complete), *Brassica rapa* CC2 (10/10 complete), *Brassica rapa* CC3 (10/10 complete), *Brassica rapa* CCA03 (10/10 complete), *Brassica rapa* PC1 (10/10 complete), *Brassica rapa* TC1 (10/10 complete), *Brassica rapa* TU1 (10/10 complete), *Brassica rapa* OI1 (10/10 complete), *Brassica rapa* CX1 (10/10 complete), *Brassica rapa* MIZ1 (10/10 complete), *Brassica rapa* WTC1 (10/10 complete), *Chlorella sorokiniana* (11/12 complete), *Caenorhabditis elegans* (6/6 complete).

- **Interstitial telomeric arrays.** CHM13: 16 arrays ≥ 300 bp, one at the 2q13 fusion site. Chicken: 50, 22 of them on
  or within 100 kb of a CENP-A window (expected 1.4; P 4e-21), holding 63% of all interstitial TTAGGG: the
  telomere-repeat centromere cores of Huang et al. 2023, genome-wide.
- **45S rDNA (NORs).** Every checkable array lies on a known NOR chromosome (human chr13/14/15/21/22, *Arabidopsis*
  chr2/chr4, chicken chr16, *C. elegans* chrI, pig chr8/chr10, horse chr1/28/31, barley 1H/2H/5H/6H/7H, mouse
  chr12/15/16/18/19). A hit counts only with nuclear sequence after the 18S motif, which removes plastid and
  mitochondrial copies (11 of 272 arrays); 5.8S genes confirm the split.
- **5S rDNA.** Every array of 100 copies or more lies on a chromosome known to carry 5S rDNA (CHM13 1q42, the HSA1
  homolog in every ape and macaque, mouse chr8, chicken chr9, *Arabidopsis* chr3/4/5, rice chr11, maize 2L, potato
  chr01, barley 2H/4H/7H). None in *S. pombe*, whose 36 5S genes are dispersed.
- **Morphology.** Acrocentric vs bi-armed agrees with the literature karyotype on 117 of 118 calls within 1 Mb of truth
  (mouse, goat, horse, pig, sheep). CHM13's acrocentric chr21 and chr22 come out submetacentric/subtelocentric: their
  T2T short arms, rDNA included, are 11-15 Mb.
- **Completeness.** Assembly gaps equal an independent scan on EquCab3, barley and potato (4,084 gaps). Every features
  GFF3 passes `gt gff3validator -typecheck so`.

## Runtime, memory and reproducibility

The satellite search takes most of the time and grows with satellite content more than genome size. Fresh runs from
the FASTA (GNU time; its memory maximum counts the largest process):

| genome | size | threads | time | peak memory |
|---|---|---|---|---|
| *S. verrucosum* | 0.7 Gb | 16 | 16 min | 3.2 GB |
| 13 tomatoes | 0.8-1.2 Gb | 16 | 13-50 min | 7-46 GB |
| *Ae. geniculata* (allotetraploid) | 7.9 Gb | 32 | 64 min | 17.5 GB |
| T2T mammals (with an earlier, slower search) | 2.6-3.6 Gb | 12 | 1-10 h (median 4.3 h) | up to 74 GB |

- **Adding `tes/` to a finished run:** 1-12 min. Hi-C and the integration take minutes. The LTR_peel annotation itself, as
  made for the benchmark, took 1.8-4.1 h on a tomato at 12 threads.
- **The two repeat lines** (they run only where most chromosomes have no confident sequence call; since 0.18 on the
  run's threads, with the same output at any number): on *E. rockii* (2.0 Gb), 0.17's single-thread code took 206 s
  (repeat density) and 233 s (repeat families), 0.18 at 16 threads 34-42 s and 42-51 s, at no higher peak memory; the
  genome-wide sort after reading stays serial. In the release replays, on a shared server at 4 threads per run, the
  stage times followed the server's load more than the code.
- **Reproducibility:** fresh runs of *V. dahliae* and *M. sympodialis* from the FASTA equal the benchmark's runs (16
  tables, 0 differ).

## How the benchmark was run

- **Criteria first.** Each benchmark's criteria were written before its runs (plants 2026-10-16/19, mammals 2026-10-21,
  then one plan per release), with dated amendments, kept with the runs (outside the repository).
- **Development data.** Every genome was in view while rules were made. Each rule changed after a result was seen is
  listed below, with its reason and a recheck on other cases. A panel of 106 allotetraploids (4 of them with CENH3
  truth since 0.17) checks rule changes by whether homoeologous chromosomes place their calls alike (673 of 1,109
  pairs in 105 species with 0.19.3, 667 of 1,110 with 0.19.0, 666 of 1,110 with 0.18, within 5% of chromosome length; 0.20 moved no call). The 22 genomes added in 0.17 were scored only after 0.16.1's
  rules were fixed; two candidate rules were registered with their criteria before their truth was examined
  (pepper's, part of their basis, excepted), and one rule (`at_interior`) was made on one of them afterwards (below).
  0.18's rule (`fam_over_low`) was registered with its criteria before its replay but after its effect on the stored
  release runs was computed, so it was not a blind prediction. Its guards were added after the first replays, from the
  rule's own reason, a code review and the aim of working on genomes outside the benchmark; they withdrew 4 moves with
  truth (3 that had made a call right, 1 that had made one wrong) and every move in the holocentric *Leptidea*. Every
  registered criterion held (development, added genomes, controls, panel). 0.19's two candidates were registered the same
  way, after their effect on the stored 0.18.0 runs was computed. After `fam_rep_pair`'s first replay a code review changed
  its test (chance over the span both lines read, only windows that hold a cluster), which undid its one move, in the
  holocentric *Luzula*, and added a flag in siamang; the release replay met every criterion. The other candidate was
  narrowed after its replay had been read (a form that also judged long-unit arrays left two chromosomes without a call),
  then missed two criteria (below) and was not adopted. The same correction of chance in the repeat lines' tests against
  Hi-C (and the family line's test against Hi-C read only on windows that hold a cluster) was registered before its replay
  as changing no call, and changed none. The three LTR rules of 0.19.1-0.19.3 (below) were made on the 26 maize NAM
  founders, outside this benchmark, and benchmarked here against criteria registered before the replay: no confident call
  from right to wrong (development and added genomes), no rise in confident errors, no fall in the panel's homoeolog
  agreement, identical calls in the runs without `tes/`, and no new confident call on holocentric genomes and controls.
  All held but the first, which missed on one chromosome (below). 0.20's rules (a tested AT trough or repeat-density peak
  alone, and a CpG dip on the call's own arrays, raise a `low` call to `medium`) were replayed against criteria written
  before the replay was scored: no confident right call lost, no rise in confident errors but the one expected in
  *P. falciparum*, raised calls right at least as often as 0.19.3's `medium` class, identical calls in every run the
  rules cannot reach, and nothing raised by randomized data or in a holocentric genome. All held (raised calls with
  truth: 153 of 155 right). A third change, to how gene models set the subtelomere, missed the first criterion and was
  dropped (below). The three held-out VGP genomes were rerun once only after the rules were final.
- **Criteria that failed as written** (reported, not reworded):
  - Hi-C peaks within 4 bins of CENP-A wherever the test passes: in four apes they sit beside the unmappable array.
  - `high` right more often than `medium`/`low` at P ≤ 0.01: too few `high` errors to test.
  - Methylation supporting ≥ 10 of 13 *P. annua* calls: 0, since every sample is another plant.
  - Crab-eating macaque kinetochores inside the ChIP domain on ≥ 90%: 12 of 15.
  - The *Arabidopsis* CHG line supporting ≥ 3 calls: 0 of 5.
  - ≥ 15 of 20 mouse calls on the minor satellite: 1 of 20 when tested; 18 of 20 now, by a rule made on mouse.
  - ≥ 90% of the calls the Hi-C support tier raised being right: 88% when tested (28 of 28 now).
  - The Rabl axis passing in *Brachypodium* and *Ae. tauschii* (0.84 M pairs): nothing passed.
  - No confident call in a holocentric genome with `tes/`: 3 in *R. breviuscula* with Hi-C; 0 after the rule change
    below.
  - No pass on GC shuffled among chromosomes: the AT test passes at its level, as a test at 5% must.
  - A rule for calls at the edge of a wide LTR core, adopted only if none of 125 right `te_concordant` calls fell below
    `medium`: 3 would, so it was not built.
  - `cis_trans_pair` and `cis_end_pair` made confident if, on the tomatoes' own Hi-C, each had >= 10 calls in >= 3
    genomes, >= 90% right: 2 calls in 1 genome each (all right), so both stay `low`.
  - An array giving way to a decisive LTR core it overlaps (`satellite_in_core`), kept only if the polyploid panel's
    homoeologous calls moved closer at least as often as farther: 26 closer, 40 farther, so it was withdrawn.
  - A passing repeat-family line moving the `low` calls it contradicts, kept only if it gained on the benchmark and the
    panel's homoeologous calls came no farther apart: the benchmark gained, the panel did not (24 pairs closer, 27
    farther), so 0.16 only flagged them ([repeat families](#repeat-centromeres-from-the-fasta)).
  - The same move, registered again for 0.17 with a new criterion before the added genomes' truth was examined (moved calls
    right at least twice as often as the calls they replace, in at least 3 lineages not used to make it): it held in
    1 of the 2 lineages it touched (*Gossypium* 1 against 0; *Populus euphratica* 2 against 3), so 0.17 still only
    flagged them ([genomes added in 0.17](#genomes-added-in-017)); 0.18 moves them under a resolution rule and guards
    (below).
  - `medium` calls on an LTR core alone right at least 80% of the time across 3 lineages added in 0.17 (registered
    beforehand): 5 of 7. The property that separated wrong such calls in the development genomes (a satellite array
    elsewhere on the chromosome) was then checked on the added genomes and did not hold, so no rule.
  - An LTR core no longer lifting an array inside it whose elements lie significantly more in the rest of the core (0.19;
    [future.md #45](future.md#45-confident-calls-at-the-edge-of-a-wide-ltr-core)), adopted only if the calls it lowered
    were right less often than confident calls in both sets and no call moved: development 4 of the 12 chromosome-runs it
    took out of the confident class were right, added genomes 1 of 1, and 3 calls moved as side effects (one lowered call
    then moved by the cis Hi-C line; two pepper calls when Hi-C's references changed), so it was not adopted.
  - No confident call from right to wrong with 0.19.1-0.19.3 (registered before the replay): pepper Zunla-1 Chr12, in
    its two runs with Hi-C, went from right `medium` to a confident error 3.1 Mb off, a knock-on through Hi-C's
    references ([what 0.19.3 changed](#genomes-added-in-017)). The rules were kept.
  - No confident right call lost with 0.20 (written before the replay was scored): gene models that only narrow the
    terminal 5% taken as subtelomere, never widen it, made pig's largest satellite family eligible and cost 12 confident
    right calls in the runs with genes (pig chromosomes 13-18 in two runs, one horse chromosome in two), so 0.20 keeps
    0.19.3's gene rules ([future.md #89](future.md#89-gene-models-drop-near-end-centromeric-families-in-vertebrates)).
  - Lower peak memory on chicken from the packed satellite hits (0.20): 53.1 → 51.4 GB, no real change, as chicken's
    search reports few hits; on the echidna, which prompted the change, 97.9 → 48.3 GB with identical tables.

**Rules changed after a result was seen** (grouped by line):

| change | prompted by | rechecked on |
|---|---|---|
| satellite rules: the tandem test, satellite kinds, competing clusters, the acrocentric test judged per satellite kind, a `dispersed` role for dispersed-repeat families | the first mammal run; T2T mouse; chromosome-scale loci in bonobo | the plant benchmark, a 185-genome batch, 72 earlier satellite runs, a 220-genome replay (calls identical) |
| search speed: families only from seed clusters with a tandem array; low-complexity tracts of long models neutral | search time in T2T sheep, *Lespedeza*, *Panax* | siamang, barley, Bornean orangutan (calls identical); full reruns of 14 genomes (no outcome or confidence changed on 143 chromosomes with truth) |
| a long-unit array is no call without Hi-C, `tes/` or methylation behind it | 24 FASTA-only calls: 2 right, 16 wrong, 6 without truth | 204 arms: 28 wrong `low` calls gone, 8 right `low` gone, 1 wrong replaced by a right Hi-C call |
| calls on chains of partial copies at most `medium`, `low` without an overlapping CRM core | polyploid calls on such chains, in a replay (no truth) | benchmark replay: 17 calls flagged, 1 changed level, none moved |
| the period test of `classify.related` works both ways | maize's knob family counting CentC's chromosomes, kept out only by a size floor | 3,459 chromosomes and 204 arms: only *B. rapa* CX1 and 2 polyploids move |
| the one-per-chromosome test caps satellite calls | the FASTA-only confident errors of tomato, potato, barley, *Ae. tauschii* | every genome, grape, *B. rapa*, 106 polyploids (homoeolog agreement) |
| LTR cores: a floor of 3 independent insertion sites; 10-fold enrichment to overrule a confident call or reject a family; a thin core of a decisive signature takes a chromosome with no call or a failed satellite (`weak_core`); a core too weak to replace a call rejects no family | *Chlorella*; *Oryza minuta* (homoeolog agreement 12 → 8 of 12 with weak cores acting); potato chr04, chr09, chr12; a code review | crop `tes/` arms (no call changed); polyploids; 3 `weak_core` calls, all right; tomato loses one right `low` call |
| a CRM core replaces a confident satellite call, at it or beside it, only if CRM marks the core significantly more | *B. rapa* A09; *Ae. tauschii* Chr2/Chr4 | *B. rapa*, soybean, sorghum, *Ae. tauschii*, tomato; 21 `tes/` arms (only those 2 changed) |
| Hi-C opposes a call only beyond 4 bins, never from end bins | rice chr4; CHM13 | potato, barley, horse, gorilla, mammals |
| Hi-C references and tiers: `low` calls as references when no call is confident (clean peaks only); the support tier counts only significant peaks; no support where no mappable bin separates a call from its competing cluster; a peak is `telomeric` only when it cannot be told from the end | siamang without genes; randomized Sumatran orangutan; mouse (7 confident calls on the major satellite); moss centromeres near the ends | randomized Hi-C (28 controls), chicken, EquCab3; a replay (costs 3 right ape calls, `medium` → `low`); a replay of 34 runs and 13 more genomes |
| the arm fold, centered only at centromeric index ≥ 12.5%; the trans arm alignment acts only where the fold leans the same way | barley; *C. elegans* nearly passed, barley at half depth could not be rescued | rice, all mammals, randomized controls, holocentric folds |
| Hi-C against the LTR cores: partner windows stay at the cores; a peak counts only where clean (not at a chromosome end, hub or NOR) | randomized *Brachypodium* and soybean Hi-C passed with windows moved; *R. breviuscula*: 3 `medium` calls from Athila cores at clustering chromosome ends | 10 randomized controls; the 20 runs where the test runs (only those 3 calls change, back to `low`) |
| the cis profile as observed/expected, chance from simulated contact maps; within 4 bins it neither supports nor opposes, and at `pass` a confident call it contradicts loses a level | the first form passed on randomized sorghum, *Brachypodium*, moss and soybean Hi-C; potato dips 1-2 bins off; tomato's two `medium` misses | 10 randomized controls; 38 genomes surveyed; potato, *Ae. tauschii* |
| the cis signal tested by trans contacts: read outside the terminal eighths, acts only at `pass`, never on a call in a terminal eighth | whole-chromosome extremes agreed in trans only in terminal eighths (*Ae. tauschii* 4 of 7, potato 3 of 12, none on CENH3); randomized soybean Hi-C reached support | every other Hi-C library: tomato and *C. neoformans* G1 still pass; no randomized library, mammal or holocentric genome reaches `pass` |
| an AT trough places only what nothing else places, and pairs only with a Hi-C call it lies by | a code review | 40 paired calls, all right |
| the CpG line, and its positional (rotation) null | designed on the primate tracks; the rotated gorilla control passed the first null | the other rotated controls, rhesus, *Arabidopsis* |
| the CpG line's two measures of depth (level and spread, minP), and spread dips at least 34% below their background | the HG002 PacBio track failed the depth-only test on 46 of 46 chromosomes (ONT passed); chosen on six genomes with two tracks of the same assembly, by a rule fixed beforehand and blind to truth; the 34% after a code review (noise and single aberrant bins made spread dips) | the truth genomes of both sets; 30 tracks' simulated misplaced copies; rotated HG002 tracks |
| 0.15.0's width as a third measure of the CpG test (minP; read on each 5-kb bin; it places no kinetochore) | against 0.15.0, the two depths swapped genomes (gorilla, three macaques, duck, two fish lost); the width read on the profile pooled over three bins still lost gorilla and a fish; reading each bin chosen on the six paired genomes by a rule fixed beforehand and blind to truth | the truth genomes of both sets (against 0.15.0: chimpanzee and human gained, none lost); 36 tracks' simulated misplaced copies; misplaced copies of the survey's tracks it passes (the toad passes); 0.15.0's own code on the genomes without truth |
| 45S motif hits need nuclear context; telomere units of 13-29 bp and loose stretches at ends | rice chr4, a plastid insertion called a NOR; *C. tropicalis*; soybean chr3 | 5.8S genes at kept and removed arrays (a one-base rule was rejected: it deleted a real barley 7H array); T2T assemblies: no end lost, no interstitial array gained |
| a significant LTR core holding under half of the signature's elements replaces a `low` call and stays `low` (`minority_core`) | the 13 tomatoes: 41 of 71 wrong `low` calls had a right core | polyploid panel: the homoeolog pairs it touches agree on 7 of 11, against 3 without it. Outside *Solanum* it changes one scored call, cucumber chr1, from right to wrong (`low`) |
| insertion age picks the youngest of comparable peaks of the signature's elements (`te_age_core`) | the 13 tomatoes; *P. annua* Pa1A | 31 genomes with truth and a signature: 26 cores move, 12 from wrong to right, 2 from right to wrong; polyploid panel: 32 of 62 homoeolog pairs agree with and without it |
| a family concentrated across the chromosomes may seed the signature (pooled seed) | *S. chmielewskii*, seeded by a non-centromeric SIRE lineage | 270 shuffles of LTR positions: no pooled seed |
| a non-CRM signature decides only if its median core is ≥ 10-fold enriched | *Arachis* in the polyploid panel (no truth) | no benchmark genome: every decisive non-CRM signature here has a median core fold of 12.6 or more |
| the AT trough test reads the spread of the deepest troughs (room-aware random deal) | *V. dahliae* and *C. neoformans*: right troughs, failed test | 3,336 GC-shuffled genomes: 3.9% pass; *Z. tritici*, *C. tropicalis* and the holocentric genomes fail; *C. neoformans* still fails |
| a passing AT test lets a `low` call's deepest trough choose its competing cluster (`at_chose_alt`) | T2T mouse | not rechecked: it acts only in mouse |
| a prior-free Hi-C peak held at `medium` only because its null test cannot run counts as Hi-C alone (`low`) | *C. tropicalis* | it changes calls only in *C. tropicalis* (6 of 7 right) |
| a cis call takes the interval of an AT trough or a repeat-density peak that agrees with it and becomes `medium` (`at_pair`, `rep_pair`) | *C. neoformans* in G1: its cis calls `low`, 2 of 14 cis bins 19 kb off CENP-A (future.md #33) | replays of the fungi, algae and holocentric genomes, randomized Hi-C included: no other call changes |
| a confident LTR call the cis line contradicts moves to the extreme the trans contacts confirm (`cis_trans_pair`); a call in a terminal eighth moves to the interior extreme at its own trans peak (`cis_end_pair`); both `low` | the benchmark tomato: 2 wrong LTR calls with Hi-C, 2 wrong calls in terminal eighths without `tes/` | the 13 tomatoes' and *S. verrucosum*'s own Hi-C: TS-60 2 of 2 each, no other genome acts |
| the cis line at its support tier raises the calls it agrees with and moves none | *S. verrucosum*'s own Omni-C: at support it moved 3 `low` calls, none right | no benchmark call changes: every acting cis line there passes |
| the repeat-density line: satellite arrays masked, a level of 0.01; `rep_pair` only where the line passed its own test | *C. elegans* near a pass (P 0.052) with the arrays in; shuffled genomes passed 6.5% of the time at 0.05; *C. tropicalis*: 4 pairs from an untested line, 1 confidently wrong | the holocentric genomes fail; *C. neoformans*, *V. dahliae*, *Chlorella* and *Chlamydomonas* still pass |
| an AT trough centred in the terminal 5% of its chromosome places no call alone: the deepest interior trough does, or none (`at_interior`, 0.17) | *P. carinii* (added in 0.17): its troughs passed the test, and the 5 calls on terminal troughs were all wrong | from the FASTA, outside the acrocentric mouse, troughs in a terminal 5% lay on the centromere on 3 of 22 chromosomes; the 424 development runs replayed: no call changed |
| the repeat-family line acts where its windows and the repeat-density peaks overlap on most chromosomes beyond chance, though its own test did not pass (`fam_rep_pair`, 0.19) | the census of the 0.18.0 runs: the family test failing where its windows are right (*Ae. tauschii* P 0.015, windows right on 7 of 7; LA1028, LA1777, LA2134, P 0.023-0.12) | the holocentric genomes: it passes genome-wide in 1 of 9 (*Luzula sylvatica*, 4 of 6) and acts in none; the panel: 1 call moves, agreement 666 -> 667 of 1,110 pairs; siamang and *C. neoformans* pass and no call changes; a code review then took chance over the span both lines read and left out windows without a cluster (the first form had moved 1 `low` call in *Luzula*) |
| a passing repeat-family window holding a cluster replaces a `low` satellite call it contradicts beyond the wider of the two intervals, still `low` (`fam_over_low`, 0.18), only where the satellite could not vouch for the call and no other line speaks to it | 0.17's form moved a call on any gap and failed its registered test in *Populus euphratica*, whose right 5-12-Mb satellite calls had windows 0.3-3.6 Mb outside them; a code review; the holocentric *Leptidea*, whose windows hold 0-2 family K-mers | the panel: agreement 665 of 1,119 -> 666 of 1,110 pairs (the development and added-genome effects, 94 wrong -> right and 2 right -> wrong, 11 -> right and 0 lost, were computed before the rule was registered) |
| a CRM core under 10-fold may reject a satellite family that also fails the one-per-chromosome test (0.19.1) | the 26 maize NAM founders, outside the benchmark: broad CRM cores let the knob repeat be chosen over CentC | the benchmark replay, against criteria registered before it: of the calls 0.19.3 changed, it changed only pepper's; with its narrower calls as Hi-C's references, right calls with Hi-C turned wrong, all made right again by 0.19.2-0.19.3 but Zunla-1 Chr12, a confident error |
| a family joins the LTR signature only where at least 4 times the cores' share of its copies lies inside them (`TE_RECRUIT_FOLD`, 0.19.2) | the maize NAM founders: Retand and Tekay families little enriched at the centromeres widened the cores | the same replay: 4 confident errors made right (*Sesbania* chr1 of both lines, SbTA02 chr5, *O. australiensis* chr2), 11 right calls raised and 1 lowered, none made wrong |
| a strong core's call moves to the young core, drawn from the youngest tenth of the signature's dated copies, where those copies mark it significantly more than the call (`young_core`, 0.19.3) | the maize NAM founders: CRM copies with identical LTRs lie on CENH3 more often than the calls ([future.md #85](future.md#85-placing-the-call-on-the-youngest-copies)) | the same replay: 8 confident errors made right (maize Mo17 chr5 and *Ae. tauschii* Chr7 in 3 runs each, pepper G1-36576 Chr09 and, with Hi-C, Chr08), none made wrong; over the three rules the panel's homoeolog agreement 667 of 1,110 -> 673 of 1,109 pairs |
| a chromosome placed by a repeat-density peak alone, or by an AT trough alone whose test reached P ≤ 0.01, is `medium`, not `low` (0.20) | the release runs: calls resting on one tested composition line were `low` however often they were right ([future.md #80](future.md#closed-entries)) | the replay, against criteria written before it was scored: 153 calls with truth raised, 151 right (*C. neoformans*, *Chlorella*, *M. sympodialis*, *P. falciparum*, *C. deuterogattii*); one wrong `low` call becomes a confident error (*P. falciparum* NC_037281.1, in its FASTA run and its run with randomized Hi-C); no holocentric genome gains a confident call; panel: 4 *Malus toringoides* calls raised, none moved |
| a `low` sequence call becomes `medium` where the CpG gate passes, its own arrays pass the positional dip test and no other array of the chromosome holds a CDR-like dip (`cpg_dip`, 0.20) | the VGP batch: many `low` satellite calls in genomes with HiFi methylation ([future.md #55](future.md#55-cpg-kinetochores-outside-primates)) | six vertebrates with CENP-A truth (bonobo, chimpanzee, Bornean orangutan, horse, chicken, stickleback): of calls forced to `low`, 26 of 26 raised were right; of 67 calls put on a wrong array, none was raised; methylation shifted along the chromosome, 0 of 440; the replay: 2 calls raised (CHM13, siamang), both right |
