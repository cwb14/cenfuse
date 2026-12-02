import itertools

import pandas as pd
import pysam
import pytest

from cenfuse.sat.annotate import ARR_COLS
from cenfuse.sat.centromere import finalize, load_regions, longunit_call, satellite_call, write_regions
from cenfuse.sat.longunit import LU_COLS
from cenfuse.sat.params import Params


def test_satellite_call_main_cluster_and_competing():
    a = pd.DataFrame([(0, "c", 5_000_000, 5_200_000, "+", "A", 1100, 0.9, 180),
                      (1, "c", 5_300_000, 5_350_000, "+", "A", 270, 0.9, 180),
                      (2, "c", 8_000_000, 8_120_000, "+", "A", 660, 0.9, 180)], columns=ARR_COLS)
    call = satellite_call(a, {"A"}, 10_000_000, Params())
    assert (call["cen_start"], call["cen_end"]) == (5_000_000, 5_350_000)
    assert call["sat_bp"] == 250_000 and call["second_cluster_bp"] == 120_000 and call["evidence"] == "satellite"


def test_satellite_call_weak_and_absent():
    p = Params()
    small = pd.DataFrame([(0, "c", 100_000, 108_000, "+", "A", 44, 0.9, 180)], columns=ARR_COLS)
    assert satellite_call(small, {"A"}, 10_000_000, p)["evidence"] == "weak_satellite"
    assert satellite_call(small, {"B"}, 10_000_000, p) is None


def test_finalize_flags_gaps_and_near_end(tmp_path):
    seq = "A" * 1000 + "N" * 20 + "A" * 1000 + "N" * 5 + "A" * 2000
    fa = tmp_path / "x.fa"
    fa.write_text(">c\n" + seq + "\n")
    pysam.faidx(str(fa))
    p = Params(subtel_frac_len=0.25)
    call = dict(cen_start=100, cen_end=3000, evidence="satellite", main_family="A", main_family_bp=2000,
                sat_bp=2000, second_cluster_bp=0, cen_families="A")
    with pysam.FastaFile(str(fa)) as h:
        row = finalize("c", len(seq), call, h, None, None, p)
    assert row["n_gaps"] == 1 and row["gap_bp"] == 20
    assert row["flags"] == "low_satellite,near_end,gaps:1" and row["confidence"] == "low"


class _NoGaps:                                     # pysam.FastaFile stand-in: a sequence without N runs
    def fetch(self, chrom, s, e):
        return "A" * (e - s)


def test_confidence_of_every_flag_combination():
    """The four confidence flags, competing_cluster counted twice: none -> high, one level -> medium, two or more
    (all four: five levels) -> low."""
    names, p, L = ("low_satellite", "competing_cluster", "near_end", "diffuse"), Params(), 100_000_000
    for on in itertools.product((False, True), repeat=4):
        low, comp, near, diffuse = on
        s = 1_000_000 if near else 40_000_000                      # end zone: the terminal 5 Mb
        e = s + (6_000_000 if diffuse else 1_000_000)
        sat = 40_000 if low else 200_000
        call = dict(cen_start=s, cen_end=e, evidence="satellite", main_family="A", main_family_bp=sat, sat_bp=sat,
                    second_cluster_bp=sat if comp else 0, cen_families="A")
        row = finalize("c", L, call, _NoGaps(), None, None, p)
        assert row["flags"] == (",".join(f for f, x in zip(names, on) if x) or ".")
        core = low + 2 * comp + near + diffuse
        assert row["confidence"] == ("high", "medium", "low")[min(core, 2)]


def test_none_row_when_no_call():
    row = finalize("c", 1000, None, None, None, None, Params())
    assert row["evidence"] == "none" and row["confidence"] == "none" and row["cen_start"] == "."


def test_longunit_call_requires_concentration():
    p = Params()
    lu = pd.DataFrame([("c", 4_000_000, 4_600_000, 2700, 222.2, 0.95)], columns=LU_COLS)
    call = longunit_call(lu, 10_000_000, None, None, p)
    assert call["evidence"] == "long_unit_tandem" and call["cen_start"] == 4_000_000
    scattered = pd.DataFrame([("c", s, s + 30_000, 2700, 11.1, 0.9) for s in range(1_000_000, 9_000_000, 1_000_000)],
                             columns=LU_COLS)
    assert longunit_call(scattered, 10_000_000, None, None, p) is None


def test_regions_roundtrip(tmp_path):
    rows = {"c1": finalize("c1", 1000, None, None, None, None, Params())}
    rows["c2"] = dict(rows["c1"], chrom="c2", cen_start=10, cen_end=500, evidence="satellite", confidence="high")
    rows["c3"] = dict(rows["c2"], chrom="c3", evidence="retrotransposon", overruled_start=100, overruled_end=300,
                      overruled_family="fam001")
    write_regions(rows, tmp_path / "r.tsv")
    back = load_regions(tmp_path / "r.tsv")
    assert back["c1"]["evidence"] == "none" and back["c2"]["cen_end"] == 500 and back["c2"]["chrom_len"] == 1000
    over = ("overruled_start", "overruled_end", "overruled_family")
    assert [back["c3"][k] for k in over] == ["100", "300", "fam001"]            # the replaced array survives
    assert all(back[c][k] == "." for c in ("c1", "c2") for k in over)           # nothing replaced: absent
    # a regions file written before these columns existed (0.8) loads, and its rows read as absent
    older = pd.read_csv(tmp_path / "r.tsv", sep="\t", dtype=str).drop(columns=list(over))
    older.to_csv(tmp_path / "older.tsv", sep="\t", index=False)
    back = load_regions(tmp_path / "older.tsv")
    assert back["c3"]["cen_end"] == 500 and all(back["c3"].get(k, ".") == "." for k in over)


def test_diffuse_region_is_flagged_and_not_high(tmp_path):
    """Real data (Coffea): arrays scattered through pericentromeric heterochromatin chain into 5-22 Mb regions
    that are only 6-9% satellite; such a region must not be reported as a high-confidence centromere."""
    fa = tmp_path / "x.fa"
    fa.write_text(">c\n" + "A" * 20_000_000 + "\n")
    pysam.faidx(str(fa))
    call = dict(cen_start=5_000_000, cen_end=12_000_000, evidence="satellite", main_family="A",
                main_family_bp=700_000, sat_bp=700_000, second_cluster_bp=0, cen_families="A")
    with pysam.FastaFile(str(fa)) as h:
        row = finalize("c", 20_000_000, call, h, None, None, Params())
    assert "diffuse" in row["flags"] and row["confidence"] == "medium"


def _contigs(tmp_path):
    from cenfuse.sat.genomes import Genome
    fa = tmp_path / "ctg.fa"
    fa.write_text("".join(f">{c}\n{'A' * 200_000}\n" for c in ("c1", "c2", "c3")))
    pysam.faidx(str(fa))
    arrays = pd.DataFrame([(0, "c1", 0, 60_000, "+", "A", 333, 0.9, 180),
                           (1, "c2", 50_000, 58_000, "+", "A", 44, 0.9, 180)], columns=ARR_COLS)
    return Genome("ctg", fa, {"c1": 200_000, "c2": 200_000, "c3": 200_000}), arrays


def test_borrowed_calls_need_satellite_evidence(tmp_path, monkeypatch):
    """On a borrowed (contig) genome only full satellite calls count: a contig without the centromeric
    satellite is no evidence of a satellite-free centromere, so no weak-satellite or long-unit fallback, and
    the long-unit scan covers call flanks only."""
    from cenfuse.sat import centromere, longunit
    from cenfuse.sat.seeds import COLS
    g, arrays = _contigs(tmp_path)
    seen = []
    lu = pd.DataFrame([("c3", 80_000, 140_000, 3000, 20.0, 0.95)], columns=LU_COLS)
    monkeypatch.setattr(longunit, "detect", lambda fa, targets, *a: seen.append(targets) or lu)
    p = Params()
    trf = pd.DataFrame(columns=COLS)
    rows, _ = centromere.call_regions(g, arrays, {"A"}, None, trf, tmp_path / "t1", 1, p)
    assert [rows[c]["evidence"] for c in ("c1", "c2", "c3")] == ["satellite", "weak_satellite", "long_unit_tandem"]
    rows, _ = centromere.call_regions(g, arrays, {"A"}, None, trf, tmp_path / "t2", 1, p, borrowed=True)
    assert [rows[c]["evidence"] for c in ("c1", "c2", "c3")] == ["satellite", "none", "none"]
    assert seen[-1] == [("c1", 0, 200_000)]


def test_borrowed_contig_end_flag_does_not_lower_confidence(tmp_path):
    g, _ = _contigs(tmp_path)
    call = dict(cen_start=0, cen_end=60_000, evidence="satellite", main_family="A", main_family_bp=60_000,
                sat_bp=60_000, second_cluster_bp=0, cen_families="A")
    with pysam.FastaFile(str(g.fasta)) as h:
        own = finalize("c1", 200_000, call, h, None, None, Params())
        bor = finalize("c1", 200_000, call, h, None, None, Params(), borrowed=True)
    assert own["flags"] == "near_end" and own["confidence"] == "medium"
    assert bor["flags"] == "contig_end" and bor["confidence"] == "high"


def test_without_a_dominant_satellite_or_te_evidence_calls_are_capped_low(tmp_path):
    """Aegilops: satellite-free centromeres, but interstitial satellite blocks pass every per-family test. With no
    dominant family and no retrotransposon evidence, satellite evidence cannot tell them apart: confidence low."""
    g, _ = _contigs(tmp_path)
    call = dict(cen_start=60_000, cen_end=120_000, evidence="satellite", main_family="A", main_family_bp=60_000,
                sat_bp=60_000, second_cluster_bp=0, cen_families="A")
    with pysam.FastaFile(str(g.fasta)) as h:
        p = Params(low_sat_bp=10_000)
        free = finalize("c1", 200_000, call, h, None, None, p)
        capped = finalize("c1", 200_000, call, h, None, None, p, capped=True)
        disc = finalize("c1", 200_000, call, h, None, None, p, te_flag="te_discordant")
    assert free["confidence"] == "high" and free["flags"] == "."
    assert capped["confidence"] == "low" and capped["flags"] == "no_dominant_satellite"
    assert disc["confidence"] == "medium" and disc["flags"] == "te_discordant"
    weak = dict(call, evidence="weak_satellite", sat_bp=8_000)
    with pysam.FastaFile(str(g.fasta)) as h:
        conc = finalize("c1", 200_000, weak, h, None, None, p, te_flag="te_concordant")
    assert conc["confidence"] == "medium" and "te_concordant" in conc["flags"]          # was low on its own



def test_a_flags_only_marker_lifts_the_cap_only_for_calls_it_supports(tmp_path):
    """No dominant satellite: the cap holds unless retrotransposon evidence speaks for the call. A non-decisive marker
    (Athila, Tekay: flags only) supports only te_concordant calls; a call it contradicts (te_discordant) or does not
    reach keeps the cap. A decisive (CRM) marker lifts it genome-wide, as before."""
    from cenfuse.sat.centromere import honesty_cap
    assert honesty_cap(None, False, True, False) and not honesty_cap(None, False, True, True)       # no TE evidence
    assert honesty_cap(("Athila", {}, False), False, True, False)                                     # flags only
    assert not honesty_cap(("CRM", {}, True), False, True, False)                                     # decisive
    assert not honesty_cap(None, True, True, False) and not honesty_cap(None, False, False, False)
    g, _ = _contigs(tmp_path)
    call = dict(cen_start=60_000, cen_end=120_000, evidence="satellite", main_family="A", main_family_bp=60_000,
                sat_bp=60_000, second_cluster_bp=0, cen_families="A")
    with pysam.FastaFile(str(g.fasta)) as h:
        p = Params(low_sat_bp=10_000)
        kw = dict(capped=True, te_decisive=False)
        conc = finalize("c1", 200_000, call, h, None, None, p, te_flag="te_concordant", **kw)
        disc = finalize("c1", 200_000, call, h, None, None, p, te_flag="te_discordant", **kw)
        none = finalize("c1", 200_000, call, h, None, None, p, **kw)
    assert conc["confidence"] == "high" and "no_dominant_satellite" not in conc["flags"]
    assert disc["confidence"] == "low" and "no_dominant_satellite" in disc["flags"] and "te_discordant" in disc["flags"]
    assert none["confidence"] == "low" and none["flags"] == "no_dominant_satellite"


def test_a_decisive_core_replaces_a_weak_array_beside_it(tmp_path, monkeypatch):
    """A weak satellite call that agrees with a decisive (CRM) core without overlapping it is replaced by the core
    (S. verrucosum chr01, Ae. geniculata chr07U, potato chr11: the core on CENH3, the weak array 0.8-5 Mb away). A
    strong array beside the core is kept here (te_concordant: these cores carry no element midpoints, so the
    head-to-head test of the next tests cannot run), and a flags-only marker replaces nothing. The replaced array is
    kept as overruled_*; a chromosome that had no call takes its core and overrules nothing."""
    from cenfuse.sat import centromere, longunit
    from cenfuse.sat.seeds import COLS
    g, arrays = _contigs(tmp_path)
    monkeypatch.setattr(longunit, "detect", lambda *a: pd.DataFrame(columns=LU_COLS))
    cores = {"c1": dict(start=70_000, end=100_000), "c2": dict(start=70_000, end=120_000),
             "c3": dict(start=70_000, end=100_000)}                       # c3: a core and no call at all
    trf = pd.DataFrame(columns=COLS)
    rows, _ = centromere.call_regions(g, arrays, {"A"}, None, trf, tmp_path / "t1", 1, Params(),
                                      te=("CRM", cores, True))
    assert rows["c1"]["evidence"] == "satellite" and "te_concordant" in rows["c1"]["flags"]
    assert rows["c3"]["evidence"] == "retrotransposon" and rows["c3"]["flags"] == "."
    assert rows["c2"]["evidence"] == "retrotransposon" and "weak_satellite_beside_core" in rows["c2"]["flags"]
    assert (rows["c2"]["cen_start"], rows["c2"]["cen_end"]) == (70_000, 120_000) and rows["c2"]["confidence"] == "medium"
    over = ("overruled_start", "overruled_end", "overruled_family")
    assert [rows["c2"][k] for k in over] == [50_000, 58_000, "A"]               # the weak call the core replaced
    # never in alt_*: fusion lets validated Hi-C move a call to the alternative cluster, which would change calls
    assert rows["c2"]["alt_start"] == rows["c2"]["alt_end"] == "."
    assert all(rows[c][k] == "." for c in ("c1", "c3") for k in over)           # a kept call; the core of no call
    rows, _ = centromere.call_regions(g, arrays, {"A"}, None, trf, tmp_path / "t2", 1, Params(),
                                      te=("Athila", cores, False))
    assert rows["c2"]["evidence"] == "weak_satellite" and "te_concordant" in rows["c2"]["flags"]
    assert all(rows[c][k] == "." for c in rows for k in over)                   # a flags-only marker replaces nothing



def test_a_decisive_core_replaces_a_confident_call_only_if_the_clade_marks_it_more(tmp_path, monkeypatch):
    """A distant decisive (CRM) core replaces a confident satellite call only when the clade's elements sit in the
    core significantly more often than in the call (te.contradicts); otherwise the call stays, te_discordant, one
    level lower (B. rapa CC1/CC2 A09 and soybean X26 chr1/chr6: CENH3 on the satellite, the core window in a broad
    CRM plateau; P. annua Pa1A and Ae. geniculata 7M/2U: the core on the centromere)."""
    import numpy as np
    from cenfuse.sat import centromere, longunit
    from cenfuse.sat.seeds import COLS
    from cenfuse.sat.te import Mids
    g, arrays = _contigs(tmp_path)
    monkeypatch.setattr(longunit, "detect", lambda *a: pd.DataFrame(columns=LU_COLS))
    trf = pd.DataFrame(columns=COLS)
    in_call = list(np.linspace(5_000, 55_000, 10).astype(int))
    alone = centromere.call_regions(g, arrays, {"A"}, None, trf, tmp_path / "t0", 1, Params())[0]["c1"]["confidence"]
    level = {"high": "medium", "medium": "low", "low": "low"}
    plateau = dict(start=150_000, end=170_000, k=12, mids=Mids(sorted(in_call + list(range(151_000, 170_000, 1_600))), 22))
    rows, _ = centromere.call_regions(g, arrays, {"A"}, None, trf, tmp_path / "t1", 1, Params(),
                                      te=("CRM", {"c1": plateau}, True))
    assert rows["c1"]["evidence"] == "satellite" and "te_discordant" in rows["c1"]["flags"]
    assert rows["c1"]["confidence"] == level[alone]
    over = ("overruled_start", "overruled_end", "overruled_family")
    assert all(rows["c1"][k] == "." for k in over)                      # kept (te_discordant): nothing overruled
    marked = dict(start=150_000, end=170_000, k=40, mids=Mids(sorted(in_call[:2] + list(range(150_200, 170_000, 500))), 42))
    rows, _ = centromere.call_regions(g, arrays, {"A"}, None, trf, tmp_path / "t2", 1, Params(),
                                      te=("CRM", {"c1": marked}, True))
    assert rows["c1"]["evidence"] == "retrotransposon" and "satellite_away_from_core" in rows["c1"]["flags"]
    assert (rows["c1"]["cen_start"], rows["c1"]["cen_end"]) == (150_000, 170_000)
    assert [rows["c1"][k] for k in over] == [0, 60_000, "A"]                    # replaced: the satellite call
    rows, _ = centromere.call_regions(g, arrays, {"A"}, None, trf, tmp_path / "t3", 1, Params(),
                                      te=("Athila", {"c1": marked}, False))
    assert "te_discordant" in rows["c1"]["flags"] and all(rows["c1"][k] == "." for k in over)   # flags only: kept


def test_a_decisive_core_replaces_a_distant_call_that_is_low_on_its_own(tmp_path, monkeypatch):
    """The head-to-head test guards confident calls only: a distant decisive core replaces a call that is `low` on its
    own (here: less centromeric satellite than low_sat_bp) even where the clade does not mark the core more."""
    import numpy as np
    from cenfuse.sat import centromere, longunit
    from cenfuse.sat.seeds import COLS
    from cenfuse.sat.te import Mids
    g, arrays = _contigs(tmp_path)
    monkeypatch.setattr(longunit, "detect", lambda *a: pd.DataFrame(columns=LU_COLS))
    trf = pd.DataFrame(columns=COLS)
    p = Params(low_sat_bp=100_000)                     # the 60-kb array is low on its own (low_satellite)
    assert centromere.call_regions(g, arrays, {"A"}, None, trf, tmp_path / "t0", 1, p)[0]["c1"]["confidence"] == "low"
    in_call = list(np.linspace(5_000, 55_000, 10).astype(int))
    plateau = dict(start=150_000, end=170_000, k=12,
                   mids=Mids(sorted(in_call + list(range(151_000, 170_000, 1_600))), 22))   # 12 vs 10: P 0.42
    rows, _ = centromere.call_regions(g, arrays, {"A"}, None, trf, tmp_path / "t1", 1, p,
                                      te=("CRM", {"c1": plateau}, True))
    assert rows["c1"]["evidence"] == "retrotransposon" and "satellite_away_from_core" in rows["c1"]["flags"]
    assert [rows["c1"][k] for k in ("overruled_start", "overruled_end", "overruled_family")] == [0, 60_000, "A"]


def test_a_minority_core_of_a_decisive_signature_replaces_a_low_call(tmp_path, monkeypatch):
    """A significant core of a decisive signature that holds under half the signature's elements on its chromosome (strong
    False) may not replace a confident call (te_discordant, nothing overruled) but replaces a call that is low on its own, and
    the call stays low (minority_core: 0.15; 13 tomatoes)."""
    import numpy as np
    from cenfuse.sat import centromere, longunit
    from cenfuse.sat.seeds import COLS
    from cenfuse.sat.te import Mids
    g, arrays = _contigs(tmp_path)
    monkeypatch.setattr(longunit, "detect", lambda *a: pd.DataFrame(columns=LU_COLS))
    trf = pd.DataFrame(columns=COLS)
    weak = dict(start=150_000, end=170_000, k=12, share=0.3, strong=False, significant=True,
                mids=Mids(sorted(list(np.linspace(5_000, 55_000, 10).astype(int)) + list(range(151_000, 170_000, 1_600))), 22))
    over = ("overruled_start", "overruled_end", "overruled_family")
    alone = centromere.call_regions(g, arrays, {"A"}, None, trf, tmp_path / "t0", 1, Params())[0]["c1"]["confidence"]
    assert alone in ("high", "medium")                                  # the array is confident on its own: the core may not touch it
    rows, _ = centromere.call_regions(g, arrays, {"A"}, None, trf, tmp_path / "t1", 1, Params(),
                                      te=("Tekay", {"c1": weak}, True))
    assert rows["c1"]["evidence"] == "satellite" and "te_discordant" in rows["c1"]["flags"]
    assert all(rows["c1"][k] == "." for k in over)
    p = Params(low_sat_bp=100_000)                                      # now the same array is low on its own (low_satellite)
    assert centromere.call_regions(g, arrays, {"A"}, None, trf, tmp_path / "t2", 1, p)[0]["c1"]["confidence"] == "low"
    rows, _ = centromere.call_regions(g, arrays, {"A"}, None, trf, tmp_path / "t3", 1, p,
                                      te=("Tekay", {"c1": weak}, True))
    assert rows["c1"]["evidence"] == "retrotransposon" and "minority_core" in rows["c1"]["flags"]
    assert rows["c1"]["confidence"] == "low"                            # replaced, and it stays low
    assert (rows["c1"]["cen_start"], rows["c1"]["cen_end"]) == (150_000, 170_000)
    assert [rows["c1"][k] for k in over] == [0, 60_000, "A"]


def test_a_confident_call_beside_a_decisive_core_moves_only_if_the_clade_marks_the_core(tmp_path, monkeypatch):
    """A strong satellite call that agrees with a decisive (CRM) core without overlapping it moves to the core when
    the clade's elements sit there significantly more (satellite_beside_core; Ae. tauschii Chr2/Chr4: 332 vs 11 and
    292 vs 6 CRM elements, CENH3 inside the core); otherwise it stays, te_concordant (B. rapa A06: 21-23 vs 43-51)."""
    import numpy as np
    from cenfuse.sat import centromere, longunit
    from cenfuse.sat.seeds import COLS
    from cenfuse.sat.te import Mids
    g, arrays = _contigs(tmp_path)
    monkeypatch.setattr(longunit, "detect", lambda *a: pd.DataFrame(columns=LU_COLS))
    trf = pd.DataFrame(columns=COLS)
    in_call = list(np.linspace(5_000, 55_000, 10).astype(int))
    plain = dict(start=70_000, end=100_000, k=12,
                 mids=Mids(sorted(in_call + list(np.linspace(71_000, 99_000, 12).astype(int))), 22))
    rows, _ = centromere.call_regions(g, arrays, {"A"}, None, trf, tmp_path / "t1", 1, Params(),
                                      te=("CRM", {"c1": plain}, True))
    assert rows["c1"]["evidence"] == "satellite" and "te_concordant" in rows["c1"]["flags"]
    over = ("overruled_start", "overruled_end", "overruled_family")
    assert all(rows["c1"][k] == "." for k in over)                              # kept: nothing overruled
    rich = dict(start=70_000, end=100_000, k=60,
                mids=Mids(sorted(in_call[:2] + list(np.linspace(70_500, 99_500, 60).astype(int))), 62))
    rows, _ = centromere.call_regions(g, arrays, {"A"}, None, trf, tmp_path / "t2", 1, Params(),
                                      te=("CRM", {"c1": rich}, True))
    assert rows["c1"]["evidence"] == "retrotransposon" and "satellite_beside_core" in rows["c1"]["flags"]
    assert (rows["c1"]["cen_start"], rows["c1"]["cen_end"]) == (70_000, 100_000)
    assert [rows["c1"][k] for k in over] == [0, 60_000, "A"]                    # replaced: the satellite call beside it


def test_a_long_unit_call_replaced_by_a_core_is_overruled(tmp_path, monkeypatch):
    """A long-unit tandem call that a decisive (CRM) core replaces is recorded as overruled like a satellite call: one
    beside the core (weak_satellite_beside_core), and one far from it, which the core replaces without a flag. A long-unit call that overlaps the core is kept (te_concordant)."""
    from cenfuse.sat import centromere, longunit
    from cenfuse.sat.seeds import COLS
    g, _ = _contigs(tmp_path)
    lu = pd.DataFrame([("c1", 80_000, 140_000, 3000, 20.0, 0.95), ("c2", 20_000, 60_000, 3000, 13.0, 0.95),
                       ("c3", 80_000, 140_000, 3000, 20.0, 0.95)], columns=LU_COLS)
    monkeypatch.setattr(longunit, "detect", lambda *a: lu)
    cores = {"c1": dict(start=150_000, end=170_000), "c2": dict(start=150_000, end=170_000),
             "c3": dict(start=100_000, end=120_000)}
    rows, _ = centromere.call_regions(g, pd.DataFrame(columns=ARR_COLS), {"A"}, None, pd.DataFrame(columns=COLS),
                                      tmp_path / "t1", 1, Params(), te=("CRM", cores, True))
    over = ("overruled_start", "overruled_end", "overruled_family")
    assert rows["c1"]["evidence"] == "retrotransposon" and "weak_satellite_beside_core" in rows["c1"]["flags"]
    assert [rows["c1"][k] for k in over] == [80_000, 140_000, "long_unit"]
    assert rows["c2"]["evidence"] == "retrotransposon" and (rows["c2"]["cen_start"], rows["c2"]["cen_end"]) == \
        (150_000, 170_000)
    assert [rows["c2"][k] for k in over] == [20_000, 60_000, "long_unit"]
    assert rows["c3"]["evidence"] == "long_unit_tandem" and "te_concordant" in rows["c3"]["flags"]
    assert all(rows["c3"][k] == "." for k in over)
    assert all(rows[c]["alt_start"] == rows[c]["alt_end"] == "." for c in rows)
    rows, _ = centromere.call_regions(g, pd.DataFrame(columns=ARR_COLS), {"A"}, None, pd.DataFrame(columns=COLS),
                                      tmp_path / "t2", 1, Params(), te=("CRM", cores, True), borrowed=True)
    assert all(rows[c][k] == "." for c in rows for k in over)                   # borrowed: no long-unit call at all


def test_an_array_that_agrees_with_a_decisive_core_keeps_its_place_untested_or_not(tmp_path, monkeypatch):
    """An array that agrees with a decisive core (overlapping it, or beside it) stays the call, te_concordant, whether or not
    the satellites passed their test (not_one, capped): giving way to the core where the array's place was untested
    (satellite_in_core, tried in 0.16) took homoeologous calls of the polyploid panel apart (future.md #45)."""
    import numpy as np
    from cenfuse.sat import centromere, longunit
    from cenfuse.sat.seeds import COLS
    from cenfuse.sat.te import Mids
    g, arrays = _contigs(tmp_path)
    monkeypatch.setattr(longunit, "detect", lambda *a: pd.DataFrame(columns=LU_COLS))
    trf = pd.DataFrame(columns=COLS)
    core = dict(start=40_000, end=100_000, k=30, mids=Mids(sorted(np.linspace(41_000, 99_000, 30).astype(int)), 30))
    for i, kw in enumerate((dict(), dict(not_one=True), dict(capped=True))):
        rows, _ = centromere.call_regions(g, arrays, {"A"}, None, trf, tmp_path / f"k{i}", 1, Params(),
                                          te=("CRM", {"c1": core}, True), **kw)
        r = rows["c1"]
        assert r["evidence"] == "satellite" and "te_concordant" in r["flags"] and (r["cen_start"], r["cen_end"]) == (0, 60_000)


@pytest.fixture(scope="module")
def chrom20(tmp_path_factory):
    """One 20-Mb chromosome with one 60-kb array of the centromeric family at 10 Mb: a confident satellite call on its own."""
    from cenfuse.sat.genomes import Genome
    fa = tmp_path_factory.mktemp("chrom20") / "chr.fa"
    fa.write_text(f">c1\n{'A' * 20_000_000}\n")
    pysam.faidx(str(fa))
    arrays = pd.DataFrame([(0, "c1", 10_000_000, 10_060_000, "+", "A", 333, 0.9, 180)], columns=ARR_COLS)
    return Genome("chr", fa, {"c1": 20_000_000}), arrays


def _young_cores(young_at=(12_500_000, 13_500_000), usable=True, strong=True, n=40, in_array=1,
                 core_at=(8_000_000, 14_000_000)) -> dict:
    """{chrom: core} of a signature: a core at core_at (by default broad, over 8-14 Mb, holding the array at 10 Mb:
    te_concordant) of 300 elements, with its young core as signature.young_cores sets it: te.core of the young copies (n
    spread over young_at, in_array in the array, two far off) plus fold, cut, premise_p and usable."""
    import numpy as np
    from cenfuse.sat.te import Mids, core
    L = 20_000_000
    mids = sorted([2_000_000, 17_000_000] + list(np.linspace(10_001_000, 10_059_000, in_array).astype(int)) +
                  list(np.linspace(*young_at, n).astype(int)))
    young = core(Mids(mids, len(mids)), L)
    young.update(fold=young["share"] / ((young["end"] - young["start"]) / L), cut=0.0,
                 premise_p=1e-4 if usable else 0.5, usable=usable)
    return {"c1": dict(start=core_at[0], end=core_at[1], k=300, n=300, share=1.0, p=1e-30, significant=True, strong=strong,
                       mids=Mids(np.linspace(core_at[0] + 50_000, core_at[1] - 50_000, 300).astype(int), 300), young=young)}


def _young_rows(tmp_path, monkeypatch, chrom20, cores, te_clade="CRM", decisive=True, arrays=None, p=None, **kw) -> dict:
    from cenfuse.sat import centromere, longunit
    from cenfuse.sat.seeds import COLS
    g, own = chrom20
    arrays = own if arrays is None else arrays
    monkeypatch.setattr(longunit, "detect", lambda *a: pd.DataFrame(columns=LU_COLS))
    rows, _ = centromere.call_regions(g, arrays, {"A"}, None, pd.DataFrame(columns=COLS), tmp_path / "t", 1, p or Params(),
                                      te=(te_clade, cores, decisive), **kw)
    return rows["c1"]


OVER = ("overruled_start", "overruled_end", "overruled_family")


def test_a_usable_young_core_moves_a_satellite_call(tmp_path, monkeypatch, chrom20):
    """A broad decisive core holds the satellite array and, 2.5 Mb from it, the cluster of the signature's youngest copies.
    Copies insert into the active centromere (in an exploratory analysis of the 26 maize NAM genomes, future.md #85, the
    densest 1-Mb window of each chromosome's youngest 2-20% of CRM copies by K2P_T lay within 1 Mb of CENH3 on 229-231 of 242
    chromosomes, against 210 for the 0.19.2 call), so a usable young core that its young copies mark significantly more than
    the call (te.contradicts) moves the call there: young_core, the array kept in overruled_*, the confidence of a decisive
    core."""
    cores = _young_cores()
    y = cores["c1"]["young"]
    assert 12_400_000 <= y["start"] < y["end"] <= 13_600_000 and y["significant"]
    plain = {"c1": {k: v for k, v in cores["c1"].items() if k != "young"}}
    r = _young_rows(tmp_path, monkeypatch, chrom20, plain)                  # without a young core: the array, te_concordant
    assert r["evidence"] == "satellite" and "te_concordant" in r["flags"]
    assert r["te_young_start"] == r["te_young_end"] == r["te_young_elements"] == r["te_young_call_elements"] == \
        r["te_young_call"] == "."
    r = _young_rows(tmp_path, monkeypatch, chrom20, cores)
    flags = r["flags"].split(",")
    assert r["evidence"] == "retrotransposon" and (r["cen_start"], r["cen_end"]) == (y["start"], y["end"])
    assert "young_core" in flags and "young_core_elsewhere" not in flags and "te_concordant" not in flags
    assert r["confidence"] == "medium"
    assert [r[k] for k in OVER] == [10_000_000, 10_060_000, "A"]               # replaced: the satellite call
    assert (r["te_young_start"], r["te_young_end"]) == (y["start"], y["end"])
    assert (r["te_young_elements"], r["te_young_call_elements"]) == (y["k"], 1) == (40, 1)  # the young test: core, array
    assert r["te_young_call"] == "array"
    assert (r["te_core_start"], r["te_core_end"]) == (8_000_000, 14_000_000)   # the core is reported as before
    assert r["te_core_elements"] == 300 and r["te_call_elements"] == 3         # its own test, on the array it replaced


def test_report_only_keeps_the_call_and_flags_it(tmp_path, monkeypatch, chrom20):
    """young_move False (Params; default TE_YOUNG_MOVE): a young core that would move the call only reports it
    (young_core_elsewhere); the call, its flags and its confidence stay."""
    cores = _young_cores()
    y = cores["c1"]["young"]
    r = _young_rows(tmp_path, monkeypatch, chrom20, cores, p=Params(young_move=False))
    flags = r["flags"].split(",")
    assert r["evidence"] == "satellite" and (r["cen_start"], r["cen_end"]) == (10_000_000, 10_060_000)
    assert "young_core_elsewhere" in flags and "young_core" not in flags and "te_concordant" in flags
    assert r["confidence"] == "high" and all(r[k] == "." for k in OVER)
    assert (r["te_young_start"], r["te_young_end"]) == (y["start"], y["end"])
    assert (r["te_young_elements"], r["te_young_call_elements"], r["te_young_call"]) == (40, 1, "array")   # the call kept


def test_only_a_strong_cores_young_core_moves_the_call(tmp_path, monkeypatch, chrom20):
    """A decisive signature of a lineage other than CRM whose core here holds under half of its elements (strong False) may not
    replace a confident call (minority_core keeps off it), and neither may its young core: the high satellite call stays,
    te_concordant, and the young core, usable and contradicting it, is only reported (young_core_elsewhere). The same young
    core of a CRM core (strong) moves it."""
    cores = _young_cores(strong=False)
    y = cores["c1"]["young"]
    for clade in ("Tekay", "CRM"):                   # a CRM core is always strong in a signature; here forced weak too
        r = _young_rows(tmp_path, monkeypatch, chrom20, cores, te_clade=clade)
        flags = r["flags"].split(",")
        assert r["evidence"] == "satellite" and (r["cen_start"], r["cen_end"]) == (10_000_000, 10_060_000)
        assert r["confidence"] == "high" and "te_concordant" in flags and all(r[k] == "." for k in OVER)
        assert "young_core_elsewhere" in flags and "young_core" not in flags
        assert (r["te_young_start"], r["te_young_end"], r["te_young_call"]) == (y["start"], y["end"], "array")
    r = _young_rows(tmp_path, monkeypatch, chrom20, _young_cores(strong=True), te_clade="Tekay")
    assert r["evidence"] == "retrotransposon" and "young_core" in r["flags"].split(",") and r["confidence"] == "medium"


def test_the_young_move_mode_is_logged_once(tmp_path, monkeypatch, chrom20, caplog):
    """Which mode a run used is in its log: once per genome with a usable young core, at info."""
    import logging
    from cenfuse.sat.util import log
    monkeypatch.setattr(log, "propagate", True)
    for move, said in ((True, "may move calls"), (False, "reported only")):
        caplog.clear()
        with caplog.at_level(logging.INFO, logger="cenfuse-sat"):
            _young_rows(tmp_path, monkeypatch, chrom20, _young_cores(), p=Params(young_move=move))
        recs = [r for r in caplog.records if "young core" in r.getMessage()]
        assert len(recs) == 1 and said in recs[0].getMessage() and recs[0].levelno == logging.INFO


def test_a_young_core_overlapping_the_call_changes_nothing(tmp_path, monkeypatch, chrom20):
    """The young copies cluster on the array itself: the call stands, and neither flag is set."""
    cores = _young_cores(young_at=(9_950_000, 10_550_000))
    y = cores["c1"]["young"]
    assert y["start"] < 10_060_000 and y["end"] > 10_000_000                   # overlaps the array
    r = _young_rows(tmp_path, monkeypatch, chrom20, cores)
    flags = r["flags"].split(",")
    assert r["evidence"] == "satellite" and (r["cen_start"], r["cen_end"]) == (10_000_000, 10_060_000)
    assert "young_core" not in flags and "young_core_elsewhere" not in flags and "te_concordant" in flags
    assert (r["te_young_start"], r["te_young_end"]) == (y["start"], y["end"])


def test_an_unusable_young_core_does_not_move(tmp_path, monkeypatch, chrom20):
    """A significant young core whose premise fails (young copies do not mark this genome's cores: Athila, Retand, most
    Tekay) moves nothing and is not flagged; its place is still reported."""
    cores = _young_cores(usable=False)
    y = cores["c1"]["young"]
    r = _young_rows(tmp_path, monkeypatch, chrom20, cores)
    flags = r["flags"].split(",")
    assert r["evidence"] == "satellite" and (r["cen_start"], r["cen_end"]) == (10_000_000, 10_060_000)
    assert "young_core" not in flags and "young_core_elsewhere" not in flags
    assert (r["te_young_start"], r["te_young_end"]) == (y["start"], y["end"])


def test_a_flags_only_signature_does_not_move(tmp_path, monkeypatch, chrom20):
    """A signature that only flags (not decisive) moves nothing; a usable young core away from its call is flagged."""
    r = _young_rows(tmp_path, monkeypatch, chrom20, _young_cores(), te_clade="Athila", decisive=False)
    flags = r["flags"].split(",")
    assert r["evidence"] == "satellite" and (r["cen_start"], r["cen_end"]) == (10_000_000, 10_060_000)
    assert "young_core_elsewhere" in flags and "young_core" not in flags and all(r[k] == "." for k in OVER)


def test_borrowed_assemblies_are_never_moved(tmp_path, monkeypatch, chrom20):
    """Contig assemblies (--classify-from) keep their satellite calls, as under every core rule; the young core away from
    the call is reported, as on any assembly."""
    r = _young_rows(tmp_path, monkeypatch, chrom20, _young_cores(), borrowed=True)
    flags = r["flags"].split(",")
    assert r["evidence"] == "satellite" and (r["cen_start"], r["cen_end"]) == (10_000_000, 10_060_000)
    assert "young_core" not in flags and "young_core_elsewhere" in flags and all(r[k] == "." for k in OVER)


def test_a_young_core_that_does_not_mark_itself_more_than_the_call_does_not_move(tmp_path, monkeypatch, chrom20):
    """The young copies cluster 2.8 Mb from the array, but a third of them (10 of 32) sit in the array: the young core
    does not hold significantly more of them than the call (te.contradicts: 20 against 10, P 0.05), so the call stays and
    the young core is only reported."""
    cores = _young_cores(young_at=(12_900_000, 13_100_000), n=20, in_array=10)
    y = cores["c1"]["young"]
    assert y["usable"] and y["start"] > 10_060_000 and y["k"] == 20                 # usable, disjoint from the array
    r = _young_rows(tmp_path, monkeypatch, chrom20, cores)
    flags = r["flags"].split(",")
    assert r["evidence"] == "satellite" and (r["cen_start"], r["cen_end"]) == (10_000_000, 10_060_000)
    assert "young_core_elsewhere" in flags and "young_core" not in flags and all(r[k] == "." for k in OVER)
    assert (r["te_young_elements"], r["te_young_call_elements"]) == (20, 10)


def test_a_thin_core_does_not_bring_its_young_core(tmp_path, monkeypatch, chrom20):
    """A core too thin to be significant takes a chromosome without a call (weak_core) and stays low; its young core, usable
    and away from it, moves nothing, flags nothing and is not reported: only a significant core's young core acts."""
    thin = dict(_young_cores(young_at=(16_500_000, 17_500_000))["c1"], significant=False, p=0.5)
    assert thin["young"]["usable"] and thin["young"]["start"] > thin["end"]
    r = _young_rows(tmp_path, monkeypatch, chrom20, {}, arrays=pd.DataFrame(columns=ARR_COLS), weak_cores={"c1": thin})
    flags = r["flags"].split(",")
    assert r["evidence"] == "retrotransposon" and (r["cen_start"], r["cen_end"]) == (8_000_000, 14_000_000)
    assert "weak_core" in flags and "young_core" not in flags and "young_core_elsewhere" not in flags
    assert r["confidence"] == "low"
    assert r["te_young_start"] == r["te_young_end"] == r["te_young_elements"] == r["te_young_call_elements"] == \
        r["te_young_call"] == "."


def test_a_young_core_moving_a_core_call_counts_what_it_tested(tmp_path, monkeypatch, chrom20):
    """A distant decisive core first replaces the array (satellite_away_from_core); the young test then compares the young
    core with that core call, so its counts are the young copies in the young core and in the core call (0 here), and
    te_young_call says the core call was tested. The original array stays in overruled_* only where it lies apart from the
    young core: an array inside the new call was not overruled."""
    over_core = dict(core_at=(14_000_000, 15_000_000))
    plain = {"c1": {k: v for k, v in _young_cores(**over_core)["c1"].items() if k != "young"}}
    r = _young_rows(tmp_path, monkeypatch, chrom20, plain)
    assert r["evidence"] == "retrotransposon" and "satellite_away_from_core" in r["flags"]    # the core rule alone
    cores = _young_cores(**over_core)                                 # (a) young core 12.48-13.52 Mb, apart from the array
    y = cores["c1"]["young"]
    r = _young_rows(tmp_path, monkeypatch, chrom20, cores)
    assert r["evidence"] == "retrotransposon" and (r["cen_start"], r["cen_end"]) == (y["start"], y["end"])
    assert "young_core" in r["flags"].split(",")
    assert (r["te_young_elements"], r["te_young_call_elements"], r["te_young_call"]) == (40, 0, "core")
    assert [r[k] for k in OVER] == [10_000_000, 10_060_000, "A"]                # apart from the young core: overruled
    cores = _young_cores(young_at=(9_950_000, 10_550_000), **over_core)  # (b) young core over the array itself
    y = cores["c1"]["young"]
    assert y["start"] < 10_000_000 and 10_060_000 < y["end"]
    r = _young_rows(tmp_path, monkeypatch, chrom20, cores)
    assert r["evidence"] == "retrotransposon" and (r["cen_start"], r["cen_end"]) == (y["start"], y["end"])
    assert "young_core" in r["flags"].split(",")
    assert (r["te_young_elements"], r["te_young_call_elements"], r["te_young_call"]) == (y["k"], 0, "core")
    assert all(r[k] == "." for k in OVER)                                        # inside the new call: not overruled
