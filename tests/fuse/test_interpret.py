"""basis and caveat sentences (cenfuse.interpret): one test per relation and per flag the fusion rules or the
satellite engine set."""
from types import SimpleNamespace

import pytest

from cenfuse import interpret as it

BASE = dict(chrom="c1", chrom_len=100_000_000, start=40_000_001, end=42_000_000, length=2_000_000,
            call_source="sequence", relation="sequence_only", confidence="high", support="satellite", against=".",
            flags=".", offset_bp=".", seq_start=40_000_001, seq_end=42_000_000, seq_evidence="satellite",
            seq_confidence="high", seq_flags=".", seq_alt_start=".", seq_alt_end=".", seq_overruled_start=".",
            seq_overruled_end=".", main_family="g_sat01_171",
            te_clade=".", te_start=".", te_end=".", hic_gate=".", hic_anch_peak_start=".", hic_anch_peak_end=".",
            hic_denovo_peak_start=".", hic_denovo_peak_end=".", fold_core_start=".", fold_core_end=".",
            cpg_kt_start=".", cpg_kt_end=".", call_gaps=0)


def row(**kw):
    return SimpleNamespace(**{**BASE, **kw})


def ctx(**kw):
    c = dict(unit={"g_sat01_171": 171}, sat_bp=lambda chrom, s, e: 1_500_000, marker=None, decisive=False, hic=True,
             tes=True)
    return {**c, **kw}


def test_satellite_call_with_every_supporting_line():
    r = row(relation="concordant", support="satellite,te,hic,meth,fold", te_clade="CRM", cpg_kt_start=41_000_001,
            cpg_kt_end=41_060_000)
    b = it.basis(r, ctx())
    assert b.startswith("satellite g_sat01_171 (171-bp unit), 1.50 Mb of centromeric satellite in the call")
    for x in ("the CRM core agrees", "validated Hi-C agrees", "CHG methylation is centromere-like",
              "the arm fold agrees", "CpG kinetochore 41.00-41.06 Mb (60 kb)"):
        assert x in b
    assert it.caveat(r, ctx()) == "."


def moved(**kw):
    """A call the 3D lines moved, `medium`: the row the caveat of a moved call reads."""
    return row(**{**dict(call_source="hic", relation="offset", confidence="medium", offset_bp=5_000_000, support="hic",
                         seq_start=30_000_001, seq_end=30_100_000), **kw})


def test_caveat_of_a_moved_call_says_no_evidence_only_where_there_is_none():
    r = moved()
    assert "no sequence or LTR evidence at this place" in it.caveat(r, ctx())
    assert "rests on the 3D lines alone" in it.caveat(r, ctx())


def test_caveat_of_a_moved_call_reads_the_satellite_its_basis_reports():
    """Moss's moved calls: basis says '21 kb of centromeric satellite inside', the caveat said there was none."""
    r = moved(support="hic,satellite")
    c = ctx(sat_bp=lambda chrom, s, e: 21_000)
    assert "21 kb of centromeric satellite inside" in it.basis(r, c)
    cav = it.caveat(r, c)
    assert "no sequence or LTR evidence" not in cav and "alone" not in cav
    assert "21 kb of centromeric satellite" in cav


def test_caveat_of_a_moved_call_reads_a_core_or_methylation_at_the_peak():
    cav = it.caveat(moved(support="hic,te", te_clade="CRM"), ctx())
    assert "no sequence or LTR evidence" not in cav and "the CRM core" in cav
    cav = it.caveat(moved(support="hic,meth"), ctx())
    assert "no sequence or LTR evidence" not in cav and "CHG methylation" in cav


def test_no_call_where_only_an_unsupported_long_unit_array_stands_says_so():
    r = row(relation="none", start=".", end=".", confidence="none", call_source="none", flags="long_unit_unsupported",
            seq_evidence="long_unit_tandem", seq_confidence="low", support=".", main_family="long_unit")
    c = it.caveat(r, ctx(hic=False, tes=False))
    assert "long-unit tandem array (40.00-42.00 Mb)" in c and "no line" in c
    assert "satellite-free" not in c and c.endswith("-> Hi-C or an LTR core (tes/; plants) can place one")
    assert it.basis(r, ctx()) == "."


def test_a_chain_family_is_not_called_a_satellite():
    r = row(seq_flags="partial_chain", confidence="low", main_family="g_sat01_1790", support="satellite")
    c = ctx(unit={"g_sat01_1790": 1790})
    b = it.basis(r, c)
    assert not b.startswith("satellite") and "g_sat01_1790" in b and "partial copies" in b
    assert "not a tandem satellite" in it.caveat(r, c)


def test_a_chain_caveat_says_what_would_settle_it():
    r = row(seq_flags="partial_chain", confidence="low", support="satellite")
    assert it.caveat(r, ctx(tes=False)).endswith("-> an LTR core (tes/; plants) or CENP-A/CENH3 data would decide")
    assert it.caveat(r, ctx(tes=True)).endswith("-> CENP-A/CENH3 data would decide")


def test_a_family_rejected_by_the_crm_line_is_named():
    r = row(seq_evidence="retrotransposon", te_clade="CRM", support="te", main_family=".", confidence="medium",
            seq_rejected_family="g_sat02_170", seq_rejected_start=10_000_001, seq_rejected_end=11_000_000)
    cav = it.caveat(r, ctx(decisive=True))
    assert "the CRM line rejected g_sat02_170" in cav and "10.00-11.00 Mb" in cav
    assert it.caveat(row(), ctx()) == "."                     # older tables: no such column


def test_copy_spacing_is_named_when_it_differs_from_the_unit():
    c = ctx()
    assert "171-bp unit, copies spaced 155 bp here" in it.basis(row(seq_spacing=155), c)
    assert "copies spaced" not in it.basis(row(seq_spacing=170), c)                      # within LEN_TOL of the unit
    assert "copies spaced" not in it.basis(row(seq_spacing="."), c)
    assert "copies spaced" not in it.basis(row(), c)                                     # older tables: no such column


def test_sequence_evidence_kinds():
    assert it.basis(row(seq_evidence="weak_satellite"), ctx()).startswith("weak satellite g_sat01_171")
    assert it.basis(row(seq_evidence="long_unit_tandem", main_family="long_unit"), ctx()).startswith(
        "long-unit tandem array")
    assert "not a satellite family" in it.caveat(row(seq_evidence="long_unit_tandem"), ctx())
    r = row(seq_evidence="retrotransposon", te_clade="CRM", support="te", main_family=".")
    assert it.basis(r, ctx(decisive=True)) == "CRM retrotransposon core (no satellite call)"
    assert it.caveat(r, ctx(decisive=True)) == "."
    r = row(seq_evidence="retrotransposon", te_clade="Bryco", support=".", confidence="low", main_family=".")
    assert "this lineage does not decide" in it.caveat(r, ctx(decisive=False))


def test_satellite_engine_flags():
    r = row(seq_flags="competing_cluster", confidence="low", seq_alt_start=70_000_001, seq_alt_end=72_000_000)
    c = it.caveat(r, ctx())
    assert "another satellite cluster (70.00-72.00 Mb) competes" in c
    assert c.endswith("-> CENP-A/CENH3 data would decide")
    assert "or Hi-C when mappable DNA separates them" in it.caveat(r, ctx(hic=False))
    assert "or an LTR core (tes/; plants)" in it.caveat(r, ctx(tes=False))
    r = row(seq_flags="competing_cluster,te_discordant", confidence="low", seq_alt_start=70_000_001,
            seq_alt_end=72_000_000, te_clade="Bryco", te_start=70_500_001, te_end=70_700_000)
    c = it.caveat(r, ctx())                             # the marker's core in the rival cluster: said once, there
    assert c.startswith("another satellite cluster (70.00-72.00 Mb) competes, where the Bryco core lies:")
    assert "lies elsewhere" not in c
    c = it.caveat(row(seq_flags="no_dominant_satellite", confidence="low"), ctx(hic=False))
    assert "no satellite family dominates" in c and c.endswith("-> Hi-C would confirm")
    c = it.caveat(row(seq_flags="no_dominant_satellite", confidence="low", hic_gate="fail"), ctx())
    assert c == "no satellite family dominates the genome; Hi-C failed its test here"
    for flag, text in (("low_satellite", "little centromeric satellite"), ("diffuse", "a broad block"),
                       ("near_end", "near a chromosome end"), ("gene_rich", "gene-rich")):
        assert text in it.caveat(row(seq_flags=flag), ctx()), flag
    r = row(seq_flags="te_discordant", te_clade="CRM", te_start=60_000_001, te_end=61_000_000, against="te")
    c = it.caveat(r, ctx())
    assert c.count("CRM core lies elsewhere (60.00-61.00 Mb)") == 1
    assert "acrocentric karyotype" in it.basis(row(seq_flags="acrocentric"), ctx())
    assert "replaced a weak satellite array" in it.basis(row(seq_flags="weak_satellite_beside_core",
                                                             seq_evidence="retrotransposon", te_clade="CRM"), ctx())
    assert "replaced a satellite array elsewhere" in it.basis(row(seq_flags="satellite_away_from_core",
                                                                  seq_evidence="retrotransposon", te_clade="CRM"), ctx())
    b = it.basis(row(seq_flags="satellite_beside_core", seq_evidence="retrotransposon", te_clade="CRM"), ctx())
    assert b == ("CRM retrotransposon core; the CRM core replaced a satellite array beside it that holds "
                 "significantly fewer CRM elements")
    for flag in ("weak_satellite_beside_core", "satellite_away_from_core", "satellite_beside_core"):
        assert "no satellite call" not in it.basis(row(seq_flags=flag, seq_evidence="retrotransposon", te_clade="CRM"),
                                                   ctx()), flag


def test_young_core_sentences():
    """The young-core move names the clade; whether it left an array is not always known (one inside the young core is not
    recorded), so its basis never says 'no satellite call'. A usable young core the call does not follow
    (young_core_elsewhere: flags only, report only) is named after the call's own basis."""
    kw = dict(seq_flags="young_core", seq_evidence="retrotransposon", te_clade="CRM")
    assert it.basis(row(**kw), ctx()) == "CRM retrotransposon core; the youngest CRM copies moved the call to their own cluster"
    b = it.basis(row(seq_flags="te_concordant,young_core_elsewhere", te_clade="Athila"), ctx())
    assert b.startswith("satellite g_sat01_171") and b.endswith("; the youngest Athila copies cluster away from the call")
    assert "youngest" not in it.basis(row(seq_flags="te_concordant", te_clade="CRM"), ctx())


def test_a_young_core_move_states_the_young_counts():
    """A moved call is the young core, not the core of all the signature's copies: the basis gives the two counts of the
    young test, young copies in the young core and in the call it compared (te_young_call): the array it replaced
    (seq_overruled_*), or the core call that had replaced the array (te_start-te_end). Never the whole core's count as if
    it lay in the call, and never a count without the call it was counted in."""
    full = dict(seq_evidence="retrotransposon", te_clade="CRM", te_core_elements=300, te_chrom_elements=320,
                te_start=14_000_001, te_end=15_000_000)
    b = it.basis(row(seq_flags="satellite_away_from_core", **full), ctx())
    assert b.startswith("CRM retrotransposon core, 300 of its 320 elements here")              # a core call: as before
    kw = dict(full, seq_flags="young_core", te_young_elements=40, te_young_call_elements=1, te_young_call="array",
              seq_overruled_start=10_000_001, seq_overruled_end=10_060_000)
    b = it.basis(row(**kw), ctx())
    assert b == ("CRM retrotransposon core; the youngest CRM copies, 40 here against 1 in the array it replaced "
                 "(10.00-10.06 Mb), moved the call to their own cluster")
    b = it.basis(row(**dict(kw, te_young_call_elements=0, te_young_call="core")), ctx())
    assert b == ("CRM retrotransposon core; the youngest CRM copies, 40 here against 0 in the core call it replaced "
                 "(14.00-15.00 Mb), moved the call to their own cluster")
    b = it.basis(row(**dict(kw, te_young_call=".")), ctx())          # the call it compared unknown: its count is not given
    assert b == "CRM retrotransposon core; the youngest CRM copies, 40 here, moved the call to their own cluster"
    assert "300" not in b


@pytest.mark.parametrize("missing", ["absent", ".", float("nan"), -1])
def test_missing_young_counts_are_never_a_number(missing):
    """The young counts missing from the final table ('.', as te_core_elements; NaN when read back by pandas; absent in a
    table made before the columns existed; -1 where a reader's missing value leaked): the sentence names the move without
    a count, never '-1 here'."""
    kw = dict(seq_evidence="retrotransposon", te_clade="CRM", te_core_elements=300, te_chrom_elements=320,
              te_start=14_000_001, te_end=15_000_000, seq_flags="young_core", seq_overruled_start=10_000_001,
              seq_overruled_end=10_060_000)
    young = dict(te_young_elements=40, te_young_call_elements=1, te_young_call="array")
    r = row(**kw) if missing == "absent" else row(**kw, **{k: (missing if k != "te_young_call" else v)
                                                          for k, v in young.items()})
    assert it.basis(r, ctx()) == "CRM retrotransposon core; the youngest CRM copies moved the call to their own cluster"
    if missing != "absent":                                 # one count missing: the other alone, or none
        b = it.basis(row(**kw, **dict(young, te_young_call_elements=missing)), ctx())
        assert b == "CRM retrotransposon core; the youngest CRM copies, 40 here, moved the call to their own cluster"
        b = it.basis(row(**kw, **dict(young, te_young_elements=missing)), ctx())
        assert b == "CRM retrotransposon core; the youngest CRM copies moved the call to their own cluster"


def test_the_te_line_of_a_young_core_call_is_its_young_core():
    """Where the young copies placed the sequence call (young_core), the LTR line's place is the young core
    (sat.te.te_place): a caveat that the line lies elsewhere names the young core's interval, not the core of all the
    copies."""
    kw = dict(call_source="hic", relation="offset", confidence="medium", start=30_000_001, end=30_250_000, support="hic",
              against="te", seq_evidence="retrotransposon", seq_start=10_000_001, seq_end=10_400_000,
              seq_flags="young_core", te_clade="CRM", te_start=29_000_001, te_end=31_000_000, te_young_start=10_000_001,
              te_young_end=10_400_000)
    c = it.caveat(row(**kw), ctx())
    assert "the youngest CRM copies cluster elsewhere (10.00-10.40 Mb)" in c and "29.00" not in c
    c = it.caveat(row(**dict(kw, seq_flags="satellite_away_from_core")), ctx())     # no young core move: the core
    assert "the CRM core lies elsewhere (29.00-31.00 Mb)" in c


def test_overruled_array_is_named():
    """The three sentences that say a CRM core replaced a satellite array end with where that array was, in the position
    style of this module (1-based table columns -> 'a-b Mb'). Without an interval (a table made before the columns
    existed, or no array to name) the sentence is as it was."""
    sentences = {"weak_satellite_beside_core": "the CRM core replaced a weak satellite array beside it",
                 "satellite_away_from_core": "the CRM core replaced a satellite array elsewhere",
                 "satellite_beside_core": "the CRM core replaced a satellite array beside it that holds "
                                          "significantly fewer CRM elements"}
    for flag, text in sentences.items():
        kw = dict(seq_flags=flag, seq_evidence="retrotransposon", te_clade="CRM")
        r = row(seq_overruled_start=21_123_181, seq_overruled_end=21_170_900, **kw)
        assert it.basis(r, ctx()) == f"CRM retrotransposon core; {text} (21.12-21.17 Mb)", flag
        assert it.basis(row(**kw), ctx()) == f"CRM retrotransposon core; {text}", flag          # "."
        older = SimpleNamespace(**{k: v for k, v in vars(row(**kw)).items() if not k.startswith("seq_overruled")})
        assert it.basis(older, ctx()) == f"CRM retrotransposon core; {text}", flag              # no such column


@pytest.mark.parametrize("flag, clade, decisive", [
    ("satellite_away_from_core", "CRM", True), ("satellite_beside_core", "CRM", True),
    ("weak_satellite_beside_core", "CRM", True),
    (".", "CRM", True),                 # a long-unit call that disagrees with a decisive core: replaced, no flag
    (".", "Athila", False),             # ... or with a flags-only marker's core
    (".", ".", False)])                 # a TE line not given in this run (--satellite-dir of a run with tes/)
def test_caveat_names_the_overruled_array(flag, clade, decisive):
    """The array a TE core replaced is known against the call, so the caveat opens with it and its interval, in words
    true for every case that fills seq_overruled_*: a satellite, weak-satellite or long-unit call that a decisive CRM
    core replaced, and a long-unit call that a core of any clade replaced. The rest of the caveat is unchanged. Without
    the columns ('.', or a table made before they existed) the caveat is as it was; the basis keeps its interval."""
    kw = dict(seq_flags=flag, seq_evidence="retrotransposon", te_clade=clade, support="te", main_family=".",
              confidence="medium", seq_confidence="medium", te_start=40_000_001, te_end=42_000_000)
    c = ctx(decisive=decisive, marker=clade)
    before = it.caveat(row(**kw), c)                                                    # seq_overruled_* = "."
    older = SimpleNamespace(**{k: v for k, v in vars(row(**kw)).items() if not k.startswith("seq_overruled")})
    assert it.caveat(older, c) == before and "overruled" not in before
    r = row(seq_overruled_start=21_123_181, seq_overruled_end=21_170_900, **kw)
    clause = f"the tandem array at 21.12-21.17 Mb was overruled by the {clade if clade != '.' else 'TE'} core"
    assert it.caveat(r, c) == (clause if before == "." else f"{clause}; {before}")
    assert "(21.12-21.17 Mb)" in it.basis(r, c) or flag == "."


def test_moves_and_placements():
    r = row(call_source="hic", relation="offset", flags="moved_with_te", offset_bp=10_000_000, te_clade="CRM",
            support="te,hic", start=60_000_001, end=60_500_000)
    b = it.basis(r, ctx())
    assert b.startswith("moved 10.00 Mb from the sequence call (40.00-42.00 Mb) by a strong validated Hi-C peak")
    assert "second line: the CRM core at the peak" in b
    r = row(call_source="hic", relation="offset", flags=".", offset_bp=10_000_000, te_clade="CRM", support="te,hic",
            seq_confidence="medium")                    # not high: no moved_with flag, the core is still named
    assert "the CRM core at the peak agrees" in it.basis(r, ctx())
    r = row(call_source="hic", relation="offset", flags="moved_with_te+meth", offset_bp=10_000_000, te_clade="CRM")
    b = it.basis(r, ctx())
    assert "the CRM core at the peak" in b and "CHG methylation at the peak" in b
    r = row(call_source="hic", relation="offset", flags="fold_pair,moved_with_fold", offset_bp=500_000_000,
            support="hic,fold")
    b = it.basis(r, ctx())
    assert "the arm fold and Hi-C's prior-free peak" in b and "second line: the arm fold" in b
    assert "the arm fold agrees" not in b
    r = row(call_source="hic", relation="functional_only", seq_start=".", seq_end=".", seq_evidence="none",
            support="hic")
    assert it.basis(r, ctx()).startswith("placed by a strong validated Hi-C peak (no sequence call)")
    r = row(call_source="hic", relation="functional_only", flags="hic_medium_peak", seq_start=".", seq_end=".",
            confidence="low", support="hic")
    assert "a clean medium validated Hi-C peak" in it.basis(r, ctx())
    r = row(relation="concordant", flags="hic_chose_alt", seq_flags="competing_cluster", support="satellite,hic",
            seq_alt_start=70_000_001, seq_alt_end=72_000_000)
    assert "the second satellite cluster, chosen by validated Hi-C" in it.basis(r, ctx())
    assert "satellite cluster" not in it.caveat(r, ctx())


def test_oppositions():
    r = row(relation="contested", flags="hic_offset", against="hic", confidence="medium",
            hic_anch_peak_start=80_000_001, hic_anch_peak_end=80_250_000)
    c = it.caveat(r, ctx())
    assert c.startswith("validated Hi-C points elsewhere (80.00-80.25 Mb), with no second line there")
    assert c.count("Hi-C points elsewhere") == 1 and c.endswith("or CENP-A/CENH3 data, would decide")
    r = row(relation="contested", flags="fold_offset,hic_denovo_offset", against="fold,hic",
            fold_core_start=10_000_001, fold_core_end=15_000_000, hic_denovo_peak_start=12_000_001,
            hic_denovo_peak_end=12_500_000)
    c = it.caveat(r, ctx())
    assert "the arm fold points elsewhere (10.00-15.00 Mb)" in c
    assert "prior-free peak points elsewhere (12.00-12.50 Mb)" in c and c.count("points elsewhere") == 2
    r = row(flags="hic_disagrees_weak", hic_anch_peak_start=80_000_001, hic_anch_peak_end=80_250_000)
    assert "not strong enough to oppose" in it.caveat(r, ctx())
    assert it.caveat(row(flags="hic_near"), ctx()) == "."
    c = it.caveat(row(flags="hic_near", confidence="low", hic_anch_peak_start=80_000_001, hic_anch_peak_end=80_250_000), ctx())
    assert "validated Hi-C's peak (80.00-80.25 Mb) lies beside the call" in c          # why Hi-C did not raise a low call


def test_gaps_and_no_call():
    assert it.caveat(row(call_gaps=2), ctx()) == "2 assembly gaps inside the call"
    r = row(relation="none", start=".", end=".", confidence="none", seq_start=".", seq_end=".")
    assert it.basis(r, ctx()) == "."
    assert it.caveat(r, ctx()) == "no line found a centromere (satellite-free?)"
    assert it.caveat(r, ctx(hic=False, tes=False)).endswith("-> Hi-C or an LTR core (tes/; plants) can place one")
    assert it.caveat(r, ctx(hic=True)) == "no line found a centromere (satellite-free?)"
    assert it.caveat(SimpleNamespace(**{**vars(r), "hic_gate": "fail"}), ctx()).endswith("Hi-C failed its test here")


def test_3d_placed_calls_say_so():
    r = row(call_source="hic", relation="functional_only", seq_start=".", seq_end=".", seq_evidence="none",
            support="hic", confidence="medium")
    assert it.caveat(r, ctx()) == "rests on the 3D lines alone: no sequence or LTR evidence at this place"
    assert it.caveat(SimpleNamespace(**{**vars(r), "confidence": "high"}), ctx()) == "."


@pytest.mark.parametrize("bp,txt", [(999, "1 kb"), (60_000, "60 kb"), (999_499, "999 kb"), (1_000_000, "1.00 Mb"),
                                    (5_204_904, "5.20 Mb")])
def test_size(bp, txt):
    assert it.size(bp) == txt


def test_support_tier_says_support_only_and_no_failure():
    r = row(relation="concordant", confidence="medium", support="satellite,hic", flags="hic_support",
            hic_gate="support")
    b = it.basis(r, ctx())
    assert "Hi-C agrees (support only: its peaks find the other chromosomes' centromeres beyond chance" in b
    assert "validated Hi-C agrees" not in b
    assert "Hi-C failed its test here" not in it.caveat(r, ctx())


def test_hic_alone_says_untested_and_what_would_confirm():
    r = row(call_source="hic", relation="functional_only", confidence="low", support="hic", flags="hic_denovo_only",
            seq_start=".", seq_end=".", seq_evidence="none", seq_confidence="none", hic_gate="untested")
    b = it.basis(r, ctx())
    assert "placed by Hi-C's prior-free peak alone (too few reference calls in this genome to test Hi-C against)" in b
    c = it.caveat(r, ctx())
    assert "rests on the 3D lines alone" in c and c.endswith("-> CENP-A/CENH3 data would confirm")


def test_hic_alone_beside_a_passing_axis_line_says_why_the_axis_did_not_act():
    """0.16.1: an axis line that passes its test may still not act on a chromosome: its core misses the prior-free peak there, or
    its test (or the fold's lean) fails without that chromosome (cenfuse.loo)."""
    r = row(call_source="hic", relation="functional_only", confidence="low", support="hic", flags="hic_denovo_only",
            seq_start=".", seq_end=".", seq_evidence="none", seq_confidence="none", hic_gate="untested", fold_gate="fail",
            align_gate="pass")
    assert ("the Rabl-axis test passed genome-wide but does not act here: its core misses the prior-free peak, or the test "
            "fails without this chromosome") in it.basis(r, ctx())


def test_untested_prior_free_peak_elsewhere_is_named():
    r = row(confidence="low", flags="hic_denovo_elsewhere", hic_gate="untested", hic_denovo_peak_start=30_000_001,
            hic_denovo_peak_end=30_010_000)
    c = it.caveat(r, ctx())
    assert "Hi-C's prior-free peak, untested here, lies elsewhere (30.00-30.01 Mb)" in c
    assert c.endswith("-> CENP-A/CENH3 data would decide")


def test_a_call_placed_by_an_at_trough_says_so():
    r = row(call_source="composition", seq_evidence="none", at_gate="pass", at_gc=0.12, support="at", main_family=".",
            confidence="low", relation="sequence_only")
    assert "deepest AT trough" in it.basis(r, ctx()) and "12%" in it.basis(r, ctx())
    assert "where the sequence is AT-rich, not where the kinetochore sits" in it.caveat(r, ctx())
    assert it.caveat(r, ctx(hic=False)).endswith("-> Hi-C would test it")


def test_a_call_placed_by_an_interior_trough_says_why():
    """0.17 (at_interior): the deepest trough lay in a terminal 5%, so the deepest interior one placed the call; the sentence
    names the genome's test as it passed (by itself, or against Hi-C's peaks)."""
    kw = dict(call_source="composition", seq_evidence="none", at_gc=0.14, support="at", main_family=".", confidence="low",
              relation="sequence_only", flags="at_only,at_interior", rule="at_only")
    b = it.basis(row(at_gate="pass", **kw), ctx())
    assert "the deepest AT trough of this chromosome away from its ends (GC 14%; a deeper one lies in a terminal 5%" in b
    assert "in a genome whose deepest troughs fall one per chromosome" in b
    assert "in a genome whose troughs agree with Hi-C's prior-free peaks" in it.basis(row(at_gate="pass_hic", **kw), ctx())
    assert "where the sequence is AT-rich, not where the kinetochore sits" in it.caveat(row(at_gate="pass", **kw), ctx())


def test_a_chromosome_whose_only_trough_is_terminal_says_so():
    """0.17 (at_terminal): the AT test passed, but this chromosome's deepest trough lies at an end and none clear of the
    ends is among its deepest, so nothing is placed; the caveat says why instead of 'no line found a centromere'."""
    r = row(relation="none", start=".", end=".", confidence="none", call_source="none", flags="at_terminal", at_gate="pass",
            at_start=10_001, at_end=40_000, support=".", seq_evidence="none", main_family=".")
    cav = it.caveat(r, ctx())
    assert cav.startswith(f"the only candidate, the deepest AT trough ({it.interval(10_001, 40_000)}), lies in a terminal 5%")
    assert "no line found a centromere" not in cav


def test_a_trough_agreeing_with_hic_is_named():
    r = row(call_source="hic", relation="functional_only", flags="hic_denovo_only,at_pair", at_gc=0.08, support="hic,at",
            confidence="medium", seq_evidence="none", fold_gate=".", align_gate=".")
    assert "an AT trough at the peak agrees" in it.basis(r, ctx())
    assert "an AT trough" in it.caveat(r, ctx())


def test_a_trough_elsewhere_is_said():
    r = row(call_source="hic", relation="functional_only", flags="hic_denovo_only,at_elsewhere", against="at", at_start=500_001,
            at_end=502_000, support="hic", confidence="low", seq_evidence="none", fold_gate=".", align_gate=".")
    assert "the AT trough lies elsewhere (0.50-0.50 Mb)" in it.caveat(r, ctx())


def test_a_pair_of_core_and_hic_is_named():
    r = row(call_source="hic", relation="offset", flags="te_hic_pair", te_clade="CRM", support="te,hic", offset_bp=2_000_000,
            confidence="medium", seq_evidence="satellite")
    assert "the CRM core and Hi-C's peak" in it.basis(r, ctx())
    k = row(relation="concordant", flags="te_hic_pair", te_clade="CRM", support="satellite,te,hic")
    assert "Hi-C's peak lies at the CRM core" in it.basis(k, ctx())


def test_a_weak_core_call_says_why_it_is_low():
    r = row(seq_evidence="retrotransposon", te_clade="Tekay", support="te", main_family=".", confidence="low",
            te_seed="fam7", te_core_elements=6, te_chrom_elements=23)
    assert "seeded by fam7" in it.basis(r, ctx(decisive=True)) and "6 of its 23 elements" in it.basis(r, ctx(decisive=True))
    assert "under half of the signature's elements" in it.caveat(r, ctx(decisive=True))


# ---------------------------------------------------------------- 0.16: the genome-level verdict when nothing is confident
def test_the_verdict_names_a_genome_where_no_line_passed_a_test():
    from cenfuse import interpret
    f = dict(called=6, high=0, medium=0, low=6)
    holo = {"sat_one_per_chromosome": "5/6 chromosomes hold the 6 largest clusters (null 4, P 0.24): fail", "te_decisive": ".",
            "at_gate": ".", "hic_gate_pass": "0", "hic_gate_support": "0", "te_hic": ".",
            "cis_line": "trans peaks at the cis peak on 0/6 chromosomes (P 1): fail, tested by trans contacts; acts on 0", "hic_axis": "."}
    v = interpret.verdict(f, holo, dict(hic=True, tes=True))
    assert "no line of evidence passed a test" in v and "holocentric" in v and "could test" not in v
    v = interpret.verdict(f, holo, dict(hic=False, tes=False))
    assert "Hi-C or an LTR annotation (tes/; plants) could test them" in v
    assert interpret.verdict(f, dict(holo, at_gate="pass"), dict(hic=False, tes=False)) is None       # P. falciparum's troughs
    cis = "trans peaks at the cis peak on 12/14 chromosomes (P 1.4e-13): pass, tested by trans contacts; acts on 14"
    assert interpret.verdict(f, dict(holo, cis_line=cis), dict(hic=True, tes=False)) is None          # C. neoformans in G1
    assert interpret.verdict(dict(f, medium=1, low=5), holo, dict(hic=True, tes=True)) is None
    none = interpret.verdict(dict(called=0, high=0, medium=0, low=0), holo, dict(hic=False, tes=True))
    assert none.startswith("- **No centromere placed**") and "Hi-C could test them" in none


def test_passed_lines_reads_every_test_of_the_summary():
    from cenfuse import interpret
    s = {"sat_one_per_chromosome": "22/24 chromosomes hold the 24 largest clusters (null 15, P 0.0001): pass", "te_decisive": "True",
         "at_gate": "pass", "hic_gate_pass": "3", "te_hic": "8/12 chromosomes (P 1e-4): support", "cis_line": "x: pass",
         "hic_axis": "fold", "cpg_gate_pass": "20", "rep_gate": "pass", "fam_gate": "pass"}
    assert len(interpret.passed_lines(s)) == 9                      # the repeat-family test is not calibrated: not counted
    assert interpret.passed_lines({}) == [] and interpret.passed_lines({"fam_gate": "pass"}) == []


def test_the_caveat_names_the_family_window_a_low_call_disagrees_with():
    """0.16 (fam_elsewhere): the call stays; the caveat says where the repeat families cluster and what would decide."""
    r = row(confidence="low", seq_confidence="low", flags="fam_elsewhere", against="families", fam_start=70_000_001,
            fam_end=72_000_000)
    cav = it.caveat(r, ctx(hic=False))
    assert "the repeat families that cluster at one locus per chromosome in this genome cluster elsewhere on this one" in cav
    assert "70.00-72.00 Mb" in cav and cav.endswith("-> Hi-C or CENP-A/CENH3 data would decide")
    assert it.caveat(r, ctx(hic=True)).endswith("-> CENP-A/CENH3 data would decide")


def test_a_call_moved_to_the_family_window_says_what_it_replaced():
    """0.18 (fam_over_low): the call sits on the family window; the basis describes the window, the caveat names the line's
    uncalibrated test and the unsure call it replaced, and what would decide."""
    r = row(call_source="composition", relation="sequence_only", confidence="low", support="families", flags="fam_over_low",
            rule="fam_over_low", start=70_000_001, end=72_000_000, seq_start=40_000_001, seq_end=41_000_000, fam_votes=16)
    assert "the window where repeat families concentrated at one locus on most chromosomes cluster here" in it.basis(r, ctx(hic=False))
    cav = it.caveat(r, ctx(hic=False))
    assert cav.startswith("a repeat-family cluster, from a test that is not calibrated, in place of the unsure satellite call "
                          "at 40.00-41.00 Mb") and cav.endswith("-> Hi-C or CENP-A/CENH3 data would decide")
    assert "GC trough" not in cav


@pytest.mark.parametrize("flag, line, said", [("rep_only", "repeats", "a repeat-density peak alone"),
                                               ("fam_only", "families", "a repeat-family cluster alone, from a test that is not calibrated")])
def test_a_repeat_line_call_says_its_own_line_not_a_gc_trough(flag, line, said):
    """0.16's repeat-density and repeat-family calls (call_source composition, like an AT trough's) get their own line's caveat
    and what would decide, not the AT trough's (116 rows of the 0.16.0 release runs read 'a GC trough says where the sequence
    is AT-rich')."""
    r = row(call_source="composition", relation="sequence_only", confidence="low", support=line, flags=flag, seq_start=".",
            seq_end=".", seq_evidence="none", seq_confidence="none", main_family=".", rep_density=2.5, fam_votes=16)
    assert it.caveat(r, ctx(hic=False)) == f"{said} -> Hi-C or CENP-A/CENH3 data would decide"
    assert it.caveat(r, ctx(hic=True)) == f"{said} -> CENP-A/CENH3 data would decide"


@pytest.mark.parametrize("placed", ["cis_only", "hic_denovo_only"])
@pytest.mark.parametrize("pair, line, said", [("rep_pair", "repeats", "the densest stretch of repeated sequence"),
                                               ("at_pair", "at", "an AT trough")])
def test_a_hic_call_with_a_second_line_is_not_said_to_stand_alone(placed, pair, line, said):
    """A Hi-C call that a tested AT trough or repeat peak raised to medium, giving its interval (0.16: rep_pair, and
    at_pair on the cis extremes), names that line in its caveat as its basis does, and is not 'alone' (38 rows of the 0.16.0
    release runs: C. neoformans with Hi-C). A cis call without a second line still is."""
    kw = dict(call_source="hic", relation="functional_only", seq_start=".", seq_end=".", seq_evidence="none",
              seq_confidence="none", main_family=".", at_gc=0.3, rep_density=2.5, fam_votes=16, cis_test="trans",
              fold_gate=".", align_gate=".")
    r = row(confidence="medium", flags=f"{placed},{pair}", support=f"hic,{line}", **kw)
    c = it.caveat(r, ctx(tes=False))
    assert c == f"rests on the 3D lines; the other evidence at this place is {said} -> CENP-A/CENH3 data would " \
                f"{'decide' if placed == 'cis_only' else 'confirm'}"
    if placed == "cis_only":
        lone = it.caveat(row(confidence="low", flags="cis_only", support="hic", **kw), ctx(tes=False))
        assert lone == ("rests on the 3D lines alone: no sequence or LTR evidence at this place; a cis Hi-C signal alone -> "
                        "CENP-A/CENH3 data would decide")


def test_a_call_through_the_family_repeat_pair_says_both_readouts():
    """0.19 (fam_rep_pair): the family line acted through its test against the repeat-density line; basis and caveat say that
    the densest repeats lie there too, and that both read repeat copy number (the call stays low)."""
    r = row(call_source="composition", relation="sequence_only", confidence="low", support="families,repeats",
            flags="fam_over_low,fam_rep_pair", rule="fam_over_low", start=70_000_001, end=72_000_000, seq_start=40_000_001,
            seq_end=41_000_000, fam_votes=16)
    assert "these windows and the densest repeats coincide on most chromosomes, as here" in it.basis(r, ctx(hic=False))
    cav = it.caveat(r, ctx(hic=False))
    assert cav.startswith("a repeat-family cluster where the densest repeats lie too (two readouts of repeat copy number), "
                          "in place of the unsure satellite call at 40.00-41.00 Mb")
    r = row(call_source="composition", relation="sequence_only", confidence="low", support="families,repeats",
            flags="fam_only,fam_rep_pair", rule="fam_only", start=70_000_001, end=72_000_000, fam_votes=16)
    assert it.caveat(r, ctx(hic=False)).startswith("a repeat-family cluster where the densest repeats lie too")


@pytest.mark.parametrize("fam_rep, acts, gate, said", [
    ("7/7 pass", "7", "fail", "coincide on 7 of 7 chromosomes beyond chance, on most, so on the 7 where they meet the clusters "
                              "count as if their own test had passed"),
    ("3/3 pass", "0", "untested", "coincide on 3 of 3 chromosomes beyond chance, on most, but with any one of those chromosomes "
                                  "left out the test no longer passes, so the line acts on none"),
    ("12/12 pass", "12", "pass", "coincide on 12 of 12 chromosomes beyond chance, on most"),
    ("9/25 support", "0", "fail", "coincide on 9 of 25 chromosomes beyond chance, on a minority"),
    ("2/3 fail", "0", "fail", "coincide on 2 of 3 chromosomes, too few to count"),
    ("4/12 fail", "0", "fail", "coincide on 4 of 12 chromosomes, not beyond chance"),
    ("0/0 untested", "0", "fail", "too few chromosomes hold both a family cluster and a repeat-density peak to test the two"),
    (".", ".", "fail", None)])
def test_the_genome_section_says_what_the_family_repeat_pair_test_found(fam_rep, acts, gate, said):
    """0.19 (famline.with_repeats): the clause follows the pair test's status, and says the line acts only where the test,
    each chromosome left out in turn, lets it act (fam_rep_acts)."""
    text = it._fam_rep_text(dict(fam_rep=fam_rep, fam_rep_acts=acts, fam_gate=gate))
    assert (text == "") if said is None else (said in text), text
    if gate == "pass":
        assert "count as if" not in text


def test_the_caveat_of_a_flagged_call_names_the_cluster_the_densest_repeats_share():
    """0.19: fam_elsewhere through the pair test speaks of the cluster that the densest repeats share, not of families that
    cluster once per chromosome (their own test did not pass)."""
    r = row(confidence="low", seq_confidence="low", flags="fam_elsewhere,fam_rep_pair", against="families",
            fam_start=70_000_001, fam_end=72_000_000)
    cav = it.caveat(r, ctx(hic=False))
    assert "the repeat-family cluster that the densest repeats share (the two coincide on most chromosomes of this genome) " \
           "lies elsewhere on this one (70.00-72.00 Mb)" in cav
    assert "cluster at one locus per chromosome in this genome" not in cav


def test_the_genome_verdict_names_the_tests_that_passed_but_cannot_make_a_call_confident():
    """0.19: with no confident call and no test passed that can make one (passed_lines), the verdict names what did pass: the
    repeat families' own test (not calibrated), their clusters against the densest repeats (two readouts of copy number; also
    where the pair moved no call, Luzula sylvatica), and either repeat line against Hi-C where the line's own test did not pass
    (C. tropicalis; S. pombe). It then counts the clusters among the possibilities; with nothing passed, the verdict is as before,
    also for malformed or missing summary values."""
    f = dict(high=0, medium=0, called=6)
    base = dict(fam_gate="fail", fam_rep="0/6 fail", rep_hic=".", fam_hic=".")
    ask = lambda **kw: it.verdict(f, dict(base, **kw), ctx(hic=False, tes=False))
    head = ("- **No call is confident, and no test that can make a call confident passed in this genome**: the calls are best "
            "candidates. Tests that passed here, but cannot make a call confident: ")
    tail = ("Either the repeat clusters these tests found are the centromeres, or the centromeres leave no mark in these "
            "inputs, or the chromosomes have no single centromere (holocentric")
    v = ask(fam_gate="pass")
    assert v.startswith(head + "the repeat families cluster once per chromosome (a test that also passes in many genomes with "
                        "their repeat units moved to random places).") and tail in v
    for fam_rep, acts in (("4/6 pass", "2"), ("4/6 pass", "0")):
        v = ask(fam_rep=fam_rep, fam_rep_acts=acts)
        assert v.startswith(head + "the repeat-family clusters meet the densest repeats on 4 of 6 chromosomes beyond chance (both "
                            "read repeat copy number).") and tail in v
    assert "on 6 of 12 chromosomes beyond chance, a minority (both" in ask(fam_rep="6/12 support")
    v = ask(rep_hic="prior-free 4/6 pass")
    assert "the densest repeats meet Hi-C's prior-free peaks on 4 of 6 chromosomes beyond chance (their own test did not pass)" in v
    v = ask(fam_hic="prior-free 0/6 fail; cis 9/12 pass")
    assert ("the repeat-family clusters meet Hi-C's cis extremes on 9 of 12 chromosomes beyond chance (the families never "
            "pair with Hi-C: their own test is not calibrated)") in v and "prior-free" not in v
    v = ask(fam_gate="pass", fam_rep="7/12 pass")
    assert "moved to random places); the repeat-family clusters meet the densest repeats on 7 of 12" in v
    old = ("- **No call is confident, and no line of evidence passed a test in this genome**: each call is one untested line's "
           "best candidate. Either the centromeres leave no mark")
    for kw in (dict(), dict(fam_rep="."), dict(fam_rep="None"), dict(fam_rep=float("nan")), dict(fam_rep="0/0 untested"),
               dict(fam_rep="2/12 fail", rep_hic="prior-free 1/7 fail", fam_hic="prior-free 0/0 untested"),
               dict(fam_gate="untested", fam_rep=None), dict(rep_hic="prior-free x/7 pass")):
        assert ask(**kw).startswith(old), kw
    assert it.verdict(f, dict(high=0), ctx(hic=False, tes=False)).startswith(old)                       # fields absent
    for kw in (dict(), dict(fam_gate="pass")):                                    # each sentence opens with a capital
        assert "). An LTR annotation (tes/; plants) could test them; CENP-A/CENH3" in it.verdict(f, dict(base, **kw), ctx(hic=True, tes=False))
