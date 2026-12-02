"""The LTR signature (cenfuse.sat.signature): families and lineages as seeds, leave-one-chromosome-out recruitment, what a
signature may decide. Synthetic GFF3 only."""
import numpy as np

from types import SimpleNamespace

from cenfuse.sat import signature as S

L = 20_000_000
CHROMS = {f"c{i}": L for i in range(1, 9)}
CEN = {f"c{i}": 2_000_000 * i for i in range(1, 9)}        # a different place on each chromosome


def line(c, s, clade, family, age=None):
    a = f"ID=x;clade={clade}" + (f";family={family}" if family else "") + (f";K2P_T={age}" if age is not None else "")
    return f"{c}\tLTR_peel\tLTR_retrotransposon\t{s + 1}\t{s + 5000}\t.\t+\t.\t{a}\n"


def clustered(c, n, clade, family, step=20_000, age=None):
    """n elements at the centromere of c."""
    return [line(c, CEN[c] + i * step, clade, family, age) for i in range(n)]


def dispersed(c, n, clade, family, rng, age=None):
    return [line(c, int(s), clade, family, age) for s in rng.integers(0, L - 6000, n)]


def write(tmp_path, rows):
    p = tmp_path / "g.gff3"
    p.write_text("##gff-version 3\n" + "".join(rows))
    return p


def genome(tmp_path, seed_clade="Tekay"):
    """A centromeric family (fam1) of a broad lineage, a smaller centromeric family (fam2, too few elements to qualify alone),
    and a large dispersed family of the same lineage, on every chromosome."""
    rng = np.random.default_rng(1)
    rows = []
    for c in CHROMS:
        rows += clustered(c, 12, seed_clade, "fam1")
        rows += clustered(c, 2, seed_clade, "fam2", step=30_000)
        rows += dispersed(c, 60, seed_clade, "fam3", rng)
    return write(tmp_path, rows)


def test_load_table_reads_families_and_ages(tmp_path):
    p = write(tmp_path, [line("c1", 1000, "CRM", "f1", 50000), line("c1", 9000, "unknown", "f1"), line("c1", 90000, "Ale", "f2"),
                         line("zz", 5, "CRM", "f1")])
    t = S.load_table(p, CHROMS)
    assert len(t.mid) == 3 and t.families == ["f1", "f2"] and sorted(t.lineages) == ["Ale", "CRM"]
    assert t.age[0] == 50000 and np.isnan(t.age[2])
    assert t.lineages[t.family_lineage[0]] == "CRM"          # the family's lineage: the most common one of its elements


def test_no_family_column_means_no_signature(tmp_path):
    p = write(tmp_path, [line("c1", 1000 + 7000 * i, "CRM", "") for i in range(40)])
    assert S.load_table(p, CHROMS) is None and S.build(p, CHROMS) is None


def test_family_is_more_specific_than_its_lineage(tmp_path):
    t = S.load_table(genome(tmp_path), CHROMS)
    by = {(z["level"], z["name"]): z for z in S.candidates(t)}
    assert by[("family", "fam1")]["specificity"] > 2 * by[("lineage", "Tekay")]["specificity"]
    assert S.candidates(t)[0]["name"] == "fam1"
    assert ("family", "fam3") not in by                       # dispersed: no core on most chromosomes


def test_seed_prefers_crm_then_cores_on_most_chromosomes():
    z = lambda n, lin, k, sp: dict(name=n, lineage=lin, cores=dict.fromkeys(range(k)), specificity=sp)
    tek, few, most = z("t", "Tekay", 8, 50.0), z("a", "CRM", 3, 40.0), z("b", "CRM", 6, 20.0)
    assert S.seed_of([tek, few, most], 8)["name"] == "b"
    assert S.seed_of([tek, few], 8)["name"] == "a"
    assert S.seed_of([tek], 8)["name"] == "t"
    assert S.seed_of([], 8) is None


def test_recruitment_is_leave_one_chromosome_out(tmp_path):
    t = S.load_table(genome(tmp_path), CHROMS)
    seed = S.seed_of(S.candidates(t), len(t.names))
    rounds = S.recruit(t, seed["cores"])
    names = {k: {t.families[f] for f in v[1]} for k, v in rounds.items()}
    assert all({"fam1", "fam2"} <= x and "fam3" not in x for x in names.values())
    # a family concentrated on one chromosome only is not recruited there: the other chromosomes do not hold it
    rows = open(tmp_path / "g.gff3").readlines()[1:] + clustered("c1", 30, "Tekay", "only_c1", step=5_000)
    t2 = S.load_table(write(tmp_path, rows), CHROMS)
    seed = S.seed_of(S.candidates(t2), len(t2.names))
    c1 = t2.names.index("c1")
    assert "only_c1" not in {t2.families[f] for f in S.recruit(t2, seed["cores"])[c1][1]}


def test_recruitment_skips_a_large_family_only_mildly_enriched_in_the_cores(tmp_path):
    """A family of thousands of copies a little denser in the cores (maize NAM CML69: a Retand family of 17,832 copies at
    1.5-fold) is significant by count alone; recruited, it outnumbers the CRM families and widens the cores 5-fold."""
    rng = np.random.default_rng(2)
    rows = open(genome(tmp_path)).readlines()[1:]
    for c in CHROMS:                                          # ~2-fold in the seed's cores: P ~ 1e-9 over 7 chromosomes
        rows += dispersed(c, 400, "Retand", "peri", rng) + clustered(c, 5, "Retand", "peri", step=40_000)
    t = S.load_table(write(tmp_path, rows), CHROMS)
    seed = S.seed_of(S.candidates(t), len(t.names))
    for k, (core, fams) in S.recruit(t, seed["cores"]).items():
        names = {t.families[f] for f in fams}
        assert {"fam1", "fam2"} <= names and "peri" not in names


def test_signature_cores_lie_at_the_centromeres(tmp_path):
    s = S.build(genome(tmp_path), CHROMS)
    assert s.level == "family" and s.seed == "fam1" and s.lineage == "Tekay" and not s.crm
    assert set(s.significant()) == set(CHROMS)
    for c, x in s.significant().items():
        assert x["start"] <= CEN[c] + 100_000 <= x["end"] and x["strong"]
        assert x["source"] == "signature" and "fam1" in x["families"]


def test_crm_decides_on_most_chromosomes(tmp_path):
    s = S.build(genome(tmp_path, "CRM"), CHROMS)
    assert s.crm and s.decisive
    assert "decisive" in S.decisive(s, True, "pass").why


def test_another_lineage_needs_specificity(tmp_path):
    s = S.build(genome(tmp_path), CHROMS)
    assert not s.decisive
    s.specificity = S.TE_SPECIFIC_FOLD - 1
    assert not S.decisive(s).decisive and "fold" in s.why
    s = S.build(genome(tmp_path), CHROMS)
    s.specificity = S.TE_SPECIFIC_FOLD
    assert S.decisive(s).decisive


def test_another_lineage_does_not_stand_against_a_satellite_that_shows_itself(tmp_path):
    for status in ("pass", "untested"):
        s = S.decisive(S.build(genome(tmp_path), CHROMS), True, status)
        assert not s.decisive and "one per chromosome" in s.why
    assert S.decisive(S.build(genome(tmp_path), CHROMS), True, "fail").decisive         # tomato
    assert S.decisive(S.build(genome(tmp_path), CHROMS), False, "pass").decisive        # moss: no dominant satellite


def test_core_is_strong_only_with_most_of_the_elements(tmp_path):
    rng = np.random.default_rng(2)
    rows = []
    for c in CHROMS:
        rows += clustered(c, 12, "Tekay", "fam1")
    rows += dispersed("c1", 40, "Tekay", "fam1", rng)              # c1: most of the family's elements lie outside its core
    s = S.build(write(tmp_path, rows), CHROMS)
    sig = s.significant()
    assert sig["c2"]["strong"] and not sig["c1"]["strong"]
    assert sig["c1"]["start"] <= CEN["c1"] + 100_000 <= sig["c1"]["end"]
    s.lineage = "CRM"                                               # CRM cores are always strong: the known lineage
    assert s.significant()["c1"]["strong"]


def test_seed_core_stands_where_recruitment_finds_nothing(tmp_path):
    """A lineage split into families too small to recruit (Chlorella's Osser: 54 elements): its own cores stand."""
    rows = []
    for i, c in enumerate(CHROMS):
        rows += [line(c, CEN[c] + j * 20_000, "Osser", f"f{i}_{j}") for j in range(6)]
    s = S.build(write(tmp_path, rows), CHROMS)
    assert s.level == "lineage" and s.seed == "Osser" and len(s.significant()) == len(CHROMS)
    assert {x["source"] for x in s.cores.values()} == {"seed"}


def test_table_round_trip(tmp_path):
    s = S.decisive(S.build(genome(tmp_path), CHROMS))
    S.write_table(s, tmp_path / "t.tsv")
    assert S.read_verdict(tmp_path / "t.tsv") == (True, s.why)
    assert S.read_verdict(tmp_path / "none.tsv") == (None, "")
    head, first = open(tmp_path / "t.tsv").readlines()[:2]
    r = dict(zip(head.rstrip("\n").split("\t"), first.rstrip("\n").split("\t")))
    assert r["seed"] == "fam1" and r["marker_lineage"] == "Tekay" and r["significant"] == "True"


def test_younger_elements_in_the_core_are_reported(tmp_path):
    rng = np.random.default_rng(3)
    rows = []
    for c in CHROMS:
        rows += clustered(c, 20, "CRM", "fam1", age=10_000)
        rows += dispersed(c, 15, "CRM", "fam1", rng, age=900_000)
    s = S.build(write(tmp_path, rows), CHROMS)
    assert s.age_core == 10_000 and s.age_out == 900_000 and s.young_old > 1


def _two_peaks(tmp_path, young_age, old_age=1_000_000, young_n=6, old_n=10, same=False):
    """fam1 on every chromosome: an old cluster at the centromere and a younger cluster 6 Mb away."""
    rows = []
    for c in CHROMS:
        rows += clustered(c, old_n, "Tekay", "fam1", age=old_age)
        rows += [line(c, CEN[c] + 6_000_000 + i * 20_000, "Tekay", "fam1", young_age if not same else old_age) for i in range(young_n)]
        rows += dispersed(c, 30, "Tekay", "fam3", np.random.default_rng(int(c[1:])), age=500_000)
    return write(tmp_path, rows)


def test_a_comparable_younger_peak_is_chosen(tmp_path):
    """Where the signature's copies form two comparable peaks, the significantly younger one marks the active centromere
    (age_choice), and the core records where the density maximum was."""
    s = S.build(_two_peaks(tmp_path, young_age=1_000, young_n=6), CHROMS)
    moved = 0
    for c, x in s.cores.items():
        if "age_from" in x:
            moved += 1
            assert abs(x["start"] - (CEN[c] + 6_000_000)) < 200_000      # the young cluster
            assert abs(x["age_from"][0] - CEN[c]) < 200_000              # the old density maximum
    assert moved >= 6                                                     # on most chromosomes


def test_the_highest_peak_stands_without_significantly_younger_copies(tmp_path):
    s = S.build(_two_peaks(tmp_path, young_age=1_000, same=True), CHROMS)    # same ages at both peaks
    assert all("age_from" not in x for x in s.cores.values())
    s2 = S.build(_two_peaks(tmp_path, young_age=1_000, young_n=3), CHROMS)   # the younger peak under half as high
    assert all("age_from" not in x for x in s2.cores.values())


def test_a_thin_family_concentrated_across_chromosomes_seeds_a_pooled_signature(tmp_path):
    """pooled_candidates: a family with a few copies per chromosome (too few to be significant on most one by one) that lies at one
    locus on most chromosomes seeds the signature when no other candidate reaches TE_SPECIFIC_FOLD; where another candidate is
    specific enough it keeps its place."""
    rng = np.random.default_rng(2)
    rows = []
    chroms = list(CHROMS)
    for j, c in enumerate(chroms):
        n = 7 if j < 3 else 3                                 # significant cores on 3 chromosomes only
        rows += clustered(c, n, "Tekay", "famT", step=40_000)
        rows += dispersed(c, 30, "SIRE", "famS", rng)
        rows += dispersed(c, 80, "Athila", "famA", rng)
        rows += dispersed(c, 120, "Tekay", "famD", rng)       # the broad part of the lineage, as in real genomes
    p = write(tmp_path, rows)
    t = S.load_table(p, CHROMS)
    pooled = S.pooled_candidates(t)
    assert pooled and pooled[0]["name"] == "famT" and len(pooled[0]["cores"]) >= 3


def _peaks_table(tmp_path, peaks, scatter=8):
    """One chromosome's family: peaks [(position, copies, age)] and `scatter` dispersed old copies. (Table, the elements)."""
    rng = np.random.default_rng(5)
    rows = []
    for pos, n, age in peaks:
        rows += [line("c1", pos + i * 20_000, "Tekay", "fam1", age) for i in range(n)]
    rows += [line("c1", int(x), "Tekay", "fam1", 500_000) for x in rng.integers(0, L - 6000, scatter)]
    t = S.load_table(write(tmp_path, rows), CHROMS)
    return t, np.flatnonzero(t.chrom == 0)


def test_a_younger_peak_must_be_a_significant_core_to_take_over(tmp_path):
    """age_choice: a comparable younger peak that fails te.core's test stays beside the density maximum (the move would swap a
    tested core for an untested one); with enough copies to pass the same test it takes over."""
    t, sel = _peaks_table(tmp_path, [(2_000_000, 8, 1_000_000), (10_000_000, 4, 1_000)])
    second = S._peaks(t, sel, 0)[1]
    assert not S._peak_core(t, sel, 0, second)["significant"]
    assert S.age_choice(t, sel, 0) is None
    t, sel = _peaks_table(tmp_path, [(2_000_000, 10, 1_000_000), (10_000_000, 7, 1_000)])
    moved = S.age_choice(t, sel, 0)
    assert moved is not None and moved["significant"] and abs(moved["start"] - 10_000_000) < 200_000
    assert moved["k"] == 7 and moved["n"] == len(sel)


def test_the_age_test_is_corrected_for_the_peaks_compared(tmp_path, monkeypatch):
    """A P of 0.006 moves the core where one peak was compared, and not where two were (0.012 after Bonferroni)."""
    monkeypatch.setattr(S, "mannwhitneyu", lambda a, b, alternative: SimpleNamespace(pvalue=0.006))
    t, sel = _peaks_table(tmp_path, [(2_000_000, 10, 1_000_000), (10_000_000, 7, 1_000)], scatter=0)
    assert S.age_choice(t, sel, 0) is not None
    t, sel = _peaks_table(tmp_path, [(2_000_000, 10, 1_000_000), (10_000_000, 7, 1_000), (15_000_000, 7, 1_000)], scatter=0)
    assert S.age_choice(t, sel, 0) is None


def test_a_few_strong_chromosomes_do_not_make_a_pooled_family(tmp_path):
    """Fisher's P can be carried by a few chromosomes: a family clustered on 3 of 8 and dispersed on the rest has a strong combined
    P, a core on most chromosomes and 3 significant ones, and does not pool; concentrated on most chromosomes, it does."""
    rng = np.random.default_rng(3)
    few = []
    for j, c in enumerate(CHROMS):
        few += clustered(c, 12, "Tekay", "famT", step=40_000) if j < 3 else dispersed(c, 12, "Tekay", "famT", rng)
        few += dispersed(c, 100, "Tekay", "famD", rng)
    t = S.load_table(write(tmp_path, few), CHROMS)
    assert not any(z["name"] == "famT" for z in S.pooled_candidates(t))
    broad = []
    for j, c in enumerate(CHROMS):
        broad += clustered(c, 12 if j < 3 else 5, "Tekay", "famT", step=40_000)
        broad += dispersed(c, 100, "Tekay", "famD", rng)
    t = S.load_table(write(tmp_path, broad), CHROMS)
    assert any(z["name"] == "famT" for z in S.pooled_candidates(t))


def test_seed_falls_back_to_a_pooled_family():
    """A pooled family seeds only where no CRM candidate exists and the most specific candidate is under TE_SPECIFIC_FOLD."""
    weak = [dict(name="SIRE", lineage="SIRE", level="lineage", specificity=9.5, cores={i: {} for i in range(7)})]
    pooled = [dict(name="famT", lineage="Tekay", level="family", specificity=28.0, cores={0: {}, 3: {}, 4: {}})]
    s = S.seed_of(weak, 12, pooled)
    assert s["name"] == "famT" and s["pooled"]
    assert S.seed_of(weak, 12, []) is weak[0]                                   # no pooled family: as before
    strong = [dict(name="fam1", lineage="Tekay", level="family", specificity=19.0, cores={i: {} for i in range(12)})]
    s = S.seed_of(strong, 12, pooled)
    assert s["name"] == "fam1" and not s.get("pooled")                          # a specific candidate keeps its place
    crm = [dict(name="CRM", lineage="CRM", level="lineage", specificity=7.0, cores={i: {} for i in range(3)})]
    assert S.seed_of(crm, 12, pooled)["name"] == "CRM"                           # CRM precedes it


def test_a_pooled_signature_decides_without_most_significant_cores():
    sig = S.Signature(lineage="Tekay", level="family", seed="famT", specificity=28.0, seed_cores={}, n_chroms=12, pooled=True,
                      cores={f"c{i}": dict(significant=True, share=0.6) for i in range(1, 5)}, candidates=[])
    S.decisive(sig)
    assert sig.decisive
    S.decisive(S.Signature(lineage="Tekay", level="family", seed="famT", specificity=28.0, seed_cores={}, n_chroms=12, pooled=True,
                           cores={f"c{i}": dict(significant=True, share=0.6) for i in range(1, 5)}, candidates=[]), dominant=True,
               satellite_status="pass")                                         # a satellite that shows itself still stands
    weak = S.Signature(lineage="Tekay", level="family", seed="famT", specificity=8.0, seed_cores={}, n_chroms=12, pooled=True,
                       cores={f"c{i}": dict(significant=True, share=0.6) for i in range(1, 5)}, candidates=[])
    S.decisive(weak)
    assert not weak.decisive                                                    # below 10-fold it only flags


def test_a_second_comparable_peak_is_reported(tmp_path):
    """second_peak: where the signature's elements form a second peak at least half as high as the core's, it is reported beside the core (reported only)."""
    s = S.build(_two_peaks(tmp_path, young_age=1_000, same=True), CHROMS)    # same ages: the core stays at the highest peak
    alts = [(c, x["alt"]) for c, x in s.cores.items() if x.get("alt")]
    assert len(alts) >= 6
    for c, (a, b) in alts:
        assert abs(a - (CEN[c] + 6_000_000)) < 300_000


def test_a_signature_whose_cores_are_not_specific_only_flags():
    """decisive: a lineage other than CRM needs its cores to be specific on their chromosomes (median fold), not only its seed (Arachis:
    the seed family is 11.6-fold enriched, the families recruited from it make cores 1.5-fold enriched)."""
    good = S.Signature(lineage="Tekay", level="family", seed="fam1", specificity=20.0, seed_cores={}, n_chroms=4,
                       cores={f"c{i}": dict(significant=True, share=0.6, fold=20.0) for i in range(1, 5)}, candidates=[])
    S.decisive(good)
    assert good.decisive
    broad = S.Signature(lineage="Tekay", level="family", seed="fam1", specificity=11.6, seed_cores={}, n_chroms=4,
                        cores={f"c{i}": dict(significant=True, share=0.2, fold=1.5) for i in range(1, 5)}, candidates=[])
    S.decisive(broad)
    assert not broad.decisive and "1.5-fold on their chromosomes" in broad.why


YL = 40_000_000
YCHROMS = {f"c{i}": YL for i in range(1, 6)}
OLD_AT, YOUNG_AT = 10_000_000, 30_000_000


def _moved(tmp_path, young=None, arm_zeros=0):
    """CRM fam1 on five 40-Mb chromosomes whose centromeres all moved: a dense old cluster at 10 Mb (40 copies, 2 My), a smaller
    cluster of young copies at 30 Mb (20 copies of age 0, under half as dense: age_choice keeps the old one; young: {chrom: copies}
    to change that) and 70 older copies along the arms (3-6 My), so the cores hold the younger half of the copies (the premise
    holds). arm_zeros: age-0 copies added along each chromosome's arms."""
    rng = np.random.default_rng(7)
    rows = []
    for c in YCHROMS:
        rows += [line(c, OLD_AT - 200_000 + i * 10_000, "CRM", "fam1", 2_000_000) for i in range(40)]
        rows += [line(c, YOUNG_AT - 400_000 + i * 40_000, "CRM", "fam1", 0) for i in range((young or {}).get(c, 20))]
        rows += [line(c, int(s), "CRM", "fam1", int(a))
                 for s, a in zip(rng.integers(0, YL - 6000, 70), rng.integers(3_000_000, 6_000_000, 70))]
        rows += [line(c, int(s), "CRM", "fam1", 0) for s in rng.integers(0, YL - 6000, arm_zeros)]
    return write(tmp_path, rows)


def _table_rows(path):
    head, *rows = open(path).read().splitlines()
    return [dict(zip(head.split("\t"), r.split("\t"))) for r in rows]


def test_family_mask_and_premise_live_in_the_signature():
    """ageline reads them from here (signature cannot import ageline, which imports it)."""
    from cenfuse import ageline
    assert ageline.family_mask is S.family_mask and ageline.premise is S.premise


def test_premise_needs_twice_the_minimum_sites_of_dated_copies(tmp_path, monkeypatch):
    """premise's floor is 2 * TE_MIN_SITES dated copies on the other chromosomes (ageline's AGE_MIN = TE_MIN_SITES)."""
    s = S.build(_moved(tmp_path), YCHROMS)
    t = S.load_table(tmp_path / "g.gff3", YCHROMS)
    assert S.premise(t, s, "c1") <= S.TE_AGE_ALPHA
    monkeypatch.setattr(S, "TE_MIN_SITES", len(t.mid))          # more dated copies needed than the genome holds: untestable
    assert np.isnan(S.premise(t, s, "c1"))


def test_young_core_lies_at_the_young_cluster(tmp_path):
    """The densest cluster of the youngest copies marks where the centromere is now (future.md #85); the core of all copies
    stays at the old, denser cluster."""
    s = S.build(_moved(tmp_path), YCHROMS)
    assert set(s.cores) == set(YCHROMS)
    for c, x in s.cores.items():
        assert x["start"] <= OLD_AT <= x["end"]
        y = x["young"]
        assert y["start"] <= YOUNG_AT <= y["end"]
        assert y["significant"] and y["usable"] and y["premise_p"] <= S.TE_AGE_ALPHA
        assert y["cut"] == 0 and y["fold"] > S.TE_SPECIFIC_FOLD and len(y["mids"]) == y["n"] == 20


def test_young_cut_includes_every_tied_copy(tmp_path):
    """Over a tenth of the copies have age 0 (LTR_peel dates every identical-LTR copy 0): all of them are young, not a tenth."""
    p = _moved(tmp_path, arm_zeros=15)
    s = S.build(p, YCHROMS)
    t = S.load_table(p, YCHROMS)
    for c, x in s.cores.items():
        y = x["young"]
        zero = t.mid[(t.chrom == t.names.index(c)) & (t.age == 0)]
        outside = int(((zero < y["start"]) | (zero >= y["end"])).sum())
        assert y["k"] + outside == len(zero) == 35 and y["cut"] == 0


def test_young_cut_pools_every_chromosome(tmp_path):
    """The cut is genome-wide: a chromosome without a core (400 nested copies of 1 My, one insertion site) still dates the
    signature's copies (family_mask: the seed's). Its copies bring age 0 under a tenth, so the cut rises to 1 My (it would stay
    at 0 over the chromosomes with a core only); the young cores stand where they were."""
    rows = open(_moved(tmp_path)).readlines()[1:] + [line("c6", 1_000_000 + i * 10, "CRM", "fam1", 1_000_000) for i in range(400)]
    chroms = dict(YCHROMS, c6=YL)
    s = S.build(write(tmp_path, rows), chroms)
    assert "c6" not in s.cores and set(s.cores) == set(YCHROMS)
    for x in s.cores.values():
        y = x["young"]
        assert y["cut"] == 1_000_000 and y["start"] <= YOUNG_AT <= y["end"] and y["n"] == 20


def test_young_core_is_not_usable_when_young_copies_spread(tmp_path):
    """Young copies spread along every chromosome, old ones clustered (as in the lineages whose copies gather near centromeres with
    age, docs/design.md): the premise fails, and no young core may act."""
    rng = np.random.default_rng(8)
    rows = []
    for c in YCHROMS:
        rows += [line(c, OLD_AT - 200_000 + i * 10_000, "CRM", "fam1", 1_000_000 + i * 50_000) for i in range(40)]
        rows += [line(c, int(x), "CRM", "fam1", 0) for x in rng.integers(0, YL - 6000, 20)]
    s = S.build(write(tmp_path, rows), YCHROMS)
    assert set(s.cores) == set(YCHROMS)
    for x in s.cores.values():
        assert "young" in x and not x["young"]["usable"] and not x["young"]["premise_p"] <= S.TE_AGE_ALPHA


def test_no_young_core_without_ages(tmp_path):
    """A GFF without K2P_T (not LTR_peel's ages): the signature as before, no young core, its columns '.'."""
    s = S.build(genome(tmp_path, "CRM"), CHROMS)
    assert s is not None and s.cores and all("young" not in x for x in s.cores.values())
    S.write_table(s, tmp_path / "t.tsv")
    for r in _table_rows(tmp_path / "t.tsv"):
        assert [r[k] for k in ("young_start", "young_end", "young_elements", "young_p", "young_premise_p", "young_usable")] == ["."] * 6


def test_no_young_core_with_too_few_young_copies(tmp_path):
    """Two young copies make fewer than TE_MIN_SITES insertion sites: no young core on that chromosome."""
    s = S.build(_moved(tmp_path, young={"c1": 2}), YCHROMS)
    assert "young" not in s.cores["c1"]
    assert all("young" in s.cores[c] for c in YCHROMS if c != "c1")


def test_table_lists_the_young_core(tmp_path):
    s = S.build(_moved(tmp_path), YCHROMS)
    S.write_table(s, tmp_path / "t.tsv")
    rows = _table_rows(tmp_path / "t.tsv")
    assert len(rows) == len(YCHROMS)
    for r in rows:
        y = s.cores[r["chrom"]]["young"]
        assert r["young_start"] == str(y["start"] + 1) and r["young_end"] == str(y["end"])
        assert r["young_elements"] == str(y["k"]) and r["young_usable"] == "True"
        assert float(r["young_p"]) == float(f"{y['p']:.3g}") and float(r["young_premise_p"]) == float(f"{y['premise_p']:.3g}")


def _premise_reference(t, sig, chrom):
    """premise one chromosome at a time, as 0.19.3 first wrote it (every significant core but chrom's gathered anew): the
    reference for the one-pass premises."""
    from scipy.stats import fisher_exact
    names = {c: i for i, c in enumerate(t.names)}
    keep = np.zeros(len(t.mid), dtype=bool)
    inside = np.zeros(len(t.mid), dtype=bool)
    for c, x in sig.cores.items():
        if c == chrom or c not in names or not x.get("significant"):
            continue
        m = S.family_mask(t, sig, c)
        keep |= m
        inside |= m & (t.mid >= int(x["start"])) & (t.mid < int(x["end"]))
    if keep.sum() < 2 * S.TE_MIN_SITES:
        return float("nan")
    age = t.age[keep]
    med = np.median(age)
    young, old, ins = age < med, age > med, inside[keep]
    if not (young.any() and old.any()) or not (ins.any() and (~ins).any()):
        return float("nan")
    table = [[int((young & ins).sum()), int((young & ~ins).sum())], [int((old & ins).sum()), int((old & ~ins).sum())]]
    return float(fisher_exact(table, alternative="greater")[1])


def _same_p(a, b) -> bool:
    return (np.isnan(a) and np.isnan(b)) or a == b


def test_premise_in_one_pass_equals_the_per_chromosome_premise(tmp_path):
    """young_cores tests the premise on every chromosome in one pass (premises: the copies gathered once over the significant
    cores, each chromosome then dropping its own), where a pass per chromosome over every core took O(n^2) in sequences. On
    twelve chromosomes whose core copies differ in age, with two families learned for some, a core that is not significant,
    a chromosome without a core and a core on a sequence the table lacks, every chromosome's P is the per-chromosome
    reference's, exactly; so is premise's (ageline) and each young core's premise_p."""
    rng = np.random.default_rng(11)
    chroms = {f"c{i}": YL for i in range(1, 13)}
    rows = []
    for i, c in enumerate(chroms, 1):
        rows += [line(c, OLD_AT - 150_000 + j * 10_000, "CRM", "fam1" if j % 3 else "fam2", int(a))
                 for j, a in enumerate(rng.integers(0, 300_000 * i, 30))]
        rows += [line(c, int(s), "CRM", "fam1" if j % 2 else "fam2", int(a))
                 for j, (s, a) in enumerate(zip(rng.integers(0, YL - 6000, 60), rng.integers(0, 6_000_000, 60)))]
    path = write(tmp_path, rows)
    t = S.load_table(path, chroms)
    cores = {c: dict(start=OLD_AT - 200_000, end=OLD_AT + 200_000, significant=c != "c11",
                     families=["fam1"] if i % 2 else ["fam1", "fam2"]) for i, c in enumerate(chroms, 1) if c != "c12"}
    cores["zz"] = dict(start=0, end=1_000_000, significant=True, families=["fam1"])
    sig = S.Signature(lineage="CRM", level="family", seed="fam1", specificity=10.0, seed_cores={}, cores=cores, candidates=[])
    fast = S.premises(t, sig, list(chroms) + ["zz"])
    assert set(fast) == set(chroms) | {"zz"}
    for c, p in fast.items():
        ref = _premise_reference(t, sig, c)
        assert _same_p(p, ref) and _same_p(S.premise(t, sig, c), ref), c
    assert len({p for p in fast.values() if np.isfinite(p)}) >= 6           # the chromosomes' P values differ
    s = S.build(_moved(tmp_path), YCHROMS)
    t = S.load_table(tmp_path / "g.gff3", YCHROMS)
    assert all("young" in x for x in s.cores.values())
    for c, x in s.cores.items():
        assert _same_p(x["young"]["premise_p"], _premise_reference(t, s, c)), c
