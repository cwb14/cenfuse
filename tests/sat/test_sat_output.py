import numpy as np
import pandas as pd
import pysam

from cenfuse.sat.annotate import ARR_COLS, MON_COLS
from cenfuse.sat.centromere import finalize
from cenfuse.sat.classify import CLS_COLS
from cenfuse.sat.genomes import Genome
from cenfuse.sat.hor import MONHOR_COLS, OCC_COLS, UNIT_COLS
from cenfuse.sat.longunit import LU_COLS
from cenfuse.sat.output import attrs, final_names, tandem_loci, write_genome
from cenfuse.sat.params import Params
from cenfuse.sat.seeds import COLS as SEED_COLS
from sat_gffcheck import check_gff


def test_attrs_escaping():
    assert attrs({"ID": "a", "flags": "gaps:1,x=y;z", "none": None}) == "ID=a;flags=gaps:1,x%3Dy%3Bz"


def test_a_comma_in_a_sequence_name_is_escaped_in_ids():
    """ID and Parent hold one value each: a comma from a sequence name is escaped there, where GFF3 parsers would split
    it into two values; other attributes keep commas as value separators."""
    assert attrs({"ID": "arr_c,1_1", "Parent": "cen_c,1", "flags": "a,b"}) == "ID=arr_c%2C1_1;Parent=cen_c%2C1;flags=a,b"


def test_tandem_loci_merge_and_top_row():
    rows = pd.DataFrame([("c", 0, 100, 2, 50.0, 2, 90, 0, 50, 1.0, "AT"),
                         ("c", 50, 300, 4, 60.0, 4, 90, 0, 80, 1.5, "ATGC"),
                         ("c", 400, 500, 10, 10.0, 10, 90, 0, 40, 1.9, "ACGTACGTAA")], columns=SEED_COLS)
    loci = tandem_loci(rows)
    assert [(x["start"], x["end"], x["period"]) for x in loci] == [(0, 300, 4), (400, 500, 10)]


def test_final_names_rank_by_bp():
    fam = pd.DataFrame({"fam_id": ["fam001", "fam002"], "consensus_len": [178, 90]})
    arrays = {"g": pd.DataFrame([(0, "c", 0, 1000, "+", "fam002", 11, .9, 90),
                                 (1, "c", 0, 500, "+", "fam001", 3, .9, 178)], columns=ARR_COLS)}
    assert final_names(fam, arrays, "Cx") == {"fam002": "Cx_sat01_90", "fam001": "Cx_sat02_178"}


def _fams(rows):
    base = dict(bp=1, n_arrays=1, prevalence=1.0, concentration=1.0, subtel_frac=0.0, gene_ratio=np.nan,
                median_main_bp=1.0, eligible=True, strength="strong", defines="Sp_A01", reason="r")
    return pd.DataFrame([dict(base, family=f, cls=c) for f, c in rows], columns=CLS_COLS)


def _data(tmp_path, with_region=True):
    fa = tmp_path / "Sp_A.fa"
    fa.write_text(">Sp_A01\n" + "A" * 20000 + "\n>Sp_A02\n" + "C" * 5000 + "\n")
    pysam.faidx(str(fa))
    g = Genome("Sp_A", fa, {"Sp_A01": 20000, "Sp_A02": 5000})
    arrays = pd.DataFrame([(0, "Sp_A01", 5000, 5600, "+", "fam001", 4, 0.9, 150),
                           (1, "Sp_A01", 5600, 6050, "-", "fam001", 3, 0.88, 150),
                           (3, "Sp_A01", 6100, 6400, "+", "fam002", 3, 0.9, 100),
                           (2, "Sp_A01", 15000, 15450, "+", "fam001", 3, 0.8, 150)], columns=ARR_COLS)
    mons = [("Sp_A01", 5000 + 150 * i, 5150 + 150 * i, "+", "fam001", 90.0, 1e-20, 1, 150, 150, 0.9, 0) for i in range(4)]
    mons += [("Sp_A01", 5600 + 150 * i, 5750 + 150 * i, "-", "fam001", 80.0, 1e-18, 1, 150, 150, 0.88, 1) for i in range(3)]
    mons += [("Sp_A01", 6100 + 100 * i, 6200 + 100 * i, "+", "fam002", 50.0, 1e-10, 1, 100, 100, 0.9, 3) for i in range(3)]
    mons += [("Sp_A01", 15000 + 150 * i, 15150 + 150 * i, "+", "fam001", 70.0, 1e-15, 1, 150, 150, 0.8, 2) for i in range(3)]
    mon = pd.DataFrame(mons, columns=MON_COLS + ["array_id"])
    mon.insert(0, "mon_idx", np.arange(len(mon)))
    rows = {"Sp_A02": finalize("Sp_A02", 5000, None, None, None, None, Params())}
    if with_region:
        rows["Sp_A01"] = dict(finalize("Sp_A01", 20000, None, None, None, None, Params()), cen_start=5000,
                              cen_end=7500, evidence="satellite", confidence="high", flags="gaps:1",
                              main_family="fam001", main_family_bp=1050, n_gaps=1, gap_bp=20)
    else:
        rows["Sp_A01"] = finalize("Sp_A01", 20000, None, None, None, None, Params())
    seeds = pd.DataFrame([("Sp_A01", 5000, 5600, 150, 4.0, 150, 90, 1, 500, 1.9, "A" * 150),
                          ("Sp_A01", 6500, 7100, 2, 300.0, 2, 95, 0, 900, 1.0, "AT")], columns=SEED_COLS)
    mh = pd.DataFrame([(i, i % 2, "HOR_Sp_A01_1" if i in (0, 1) else ".", "hor_Sp_A01_1" if i in (0, 1) else ".")
                       for i in range(7)], columns=MONHOR_COLS)
    occ = pd.DataFrame([("hor_Sp_A01_1", "HOR_Sp_A01_1", "Sp_A01", 5000, 5300, "+", 0, 2, "HOR_Sp_A01_1.r1", 1)],
                       columns=OCC_COLS)
    units = pd.DataFrame([("HOR_Sp_A01_1", "fam001", "Sp_A01", 2, 2, 1, "0-1")], columns=UNIT_COLS)
    return dict(genome=g, arrays=arrays, monomers=mon, fams=_fams([("fam001", "centromeric"), ("fam002", "cen_associated")]),
                regions=rows, longunit=pd.DataFrame(columns=LU_COLS), mon_hor=mh, hor_occ=occ, hor_units=units,
                seeds=seeds, genes=None)


def test_write_genome_produces_valid_gff(tmp_path):
    d = _data(tmp_path)
    names = {"fam001": "Sp_sat01_150", "fam002": "Sp_sat02_100"}
    write_genome(d, names, tmp_path, Params())
    feats = check_gff(tmp_path / "Sp_A_centromeric_repeat.gff", d["genome"].chroms)
    types = pd.Series([f[3] for f in feats]).value_counts().to_dict()
    assert types == {"satellite_monomer": 13, "satellite_DNA": 4, "centromere": 1, "tandem_repeat": 1,
                     "higher_order_repeat": 1}
    outside = [f for f in feats if f[3] == "satellite_DNA" and f[1] == 15001][0]
    assert outside[4]["in_centromere"] == "false" and "Parent" not in outside[4]
    tr = [f for f in feats if f[3] == "tandem_repeat"][0]
    assert tr[4]["period"] == "2" and tr[4]["Parent"] == "cen_Sp_A01" and tr[4]["unit_source"] == "fastan"
    s = pd.read_csv(tmp_path / "Sp_A_centromere_summary.tsv", sep="\t", dtype=str)
    assert s.set_index("chrom").loc["Sp_A02", "confidence"] == "none"
    assert s.set_index("chrom").loc["Sp_A01", "cen_start"] == "5001"


def test_write_genome_without_regions(tmp_path):
    d = _data(tmp_path, with_region=False)
    d["fams"] = _fams([("fam001", "other"), ("fam002", "other")])
    write_genome(d, {"fam001": "Sp_sat01_150", "fam002": "Sp_sat02_100"}, tmp_path, Params())
    assert check_gff(tmp_path / "Sp_A_centromeric_repeat.gff", d["genome"].chroms) == []


def test_summary_reports_the_overruled_array(tmp_path):
    """The array a CRM core replaced is in the summary like the other intervals: 1-based start, the family's final
    name, '.' where nothing was replaced; a regions table from an earlier version (no such columns) reads as absent."""
    d = _data(tmp_path)
    names = {"fam001": "Sp_sat01_150", "fam002": "Sp_sat02_100"}
    over = ["overruled_start", "overruled_end", "overruled_family"]
    kept = dict(d["regions"]["Sp_A01"])
    d["regions"]["Sp_A01"] = dict(kept, evidence="retrotransposon", main_family=".", overruled_start=5000,
                                  overruled_end=7500, overruled_family="fam001")
    write_genome(d, names, tmp_path, Params())
    s = pd.read_csv(tmp_path / "Sp_A_centromere_summary.tsv", sep="\t", dtype=str).set_index("chrom")
    assert list(s.columns[-3:]) == over
    assert s.loc["Sp_A01", over].tolist() == ["5001", "7500", "Sp_sat01_150"]
    assert s.loc["Sp_A02", over].tolist() == [".", ".", "."]                     # no call
    d["regions"]["Sp_A01"] = dict(kept, overruled_start=".", overruled_end=".", overruled_family=".")
    write_genome(d, names, tmp_path, Params())                                  # a call that was not replaced
    s = pd.read_csv(tmp_path / "Sp_A_centromere_summary.tsv", sep="\t", dtype=str).set_index("chrom")
    assert s.loc["Sp_A01", over].tolist() == [".", ".", "."]
    d["regions"]["Sp_A01"] = {k: v for k, v in kept.items() if k not in over}
    write_genome(d, names, tmp_path, Params())                              # regions made before the columns existed
    s = pd.read_csv(tmp_path / "Sp_A_centromere_summary.tsv", sep="\t", dtype=str).set_index("chrom")
    assert s.loc["Sp_A01", over].tolist() == [".", ".", "."] and s.loc["Sp_A01", "cen_start"] == "5001"


def test_summary_carries_the_young_core_as_the_core(tmp_path):
    """The young core of a region row (0-based half-open, as te_core_start/te_core_end) is in the summary beside the core,
    1-based like it, and reads back (seqcalls) with the same conversion as te_core_start -> te_start; the young counts and
    te_young_call are passed on as the core's counts are. A regions table from an earlier version (no such columns) reads
    as absent."""
    from cenfuse.seqcalls import read_calls
    d = _data(tmp_path)
    names = {"fam001": "Sp_sat01_150", "fam002": "Sp_sat02_100"}
    young = ["te_young_start", "te_young_end", "te_young_elements", "te_young_call_elements", "te_young_call"]
    kept = dict(d["regions"]["Sp_A01"])
    d["regions"]["Sp_A01"] = dict(kept, te_clade="CRM", te_core_start=4000, te_core_end=9000, te_core_elements=30,
                                  te_call_elements=12, te_young_start=5000, te_young_end=7500, te_young_elements=8,
                                  te_young_call_elements=0, te_young_call="core")
    write_genome(d, names, tmp_path, Params())
    path = tmp_path / "Sp_A_centromere_summary.tsv"
    s = pd.read_csv(path, sep="\t", dtype=str).set_index("chrom")
    cols = list(s.columns)
    assert cols[cols.index("te_core_start"):][:9] == ["te_core_start", "te_core_end", "te_core_elements",
                                                      "te_call_elements"] + young
    assert s.loc["Sp_A01", young].tolist() == ["5001", "7500", "8", "0", "core"]
    assert s.loc["Sp_A02", young].tolist() == [".", ".", ".", ".", "."]                    # no call
    c = read_calls(path, d["genome"].chroms).set_index("chrom").loc["Sp_A01"]
    assert (c.te_start, c.te_end) == (4000, 9000)                                          # the core's conversion
    assert (c.te_young_start, c.te_young_end, c.te_young_elements, c.te_young_call_elements, c.te_young_call) == \
        (5000, 7500, 8, 0, "core")
    d["regions"]["Sp_A01"] = {k: v for k, v in kept.items() if k not in young}
    write_genome(d, names, tmp_path, Params())                              # regions made before the columns existed
    s = pd.read_csv(path, sep="\t", dtype=str).set_index("chrom")
    assert s.loc["Sp_A01", young].tolist() == [".", ".", ".", ".", "."] and s.loc["Sp_A01", "cen_start"] == "5001"
