"""Systematic, gap-driven candidate expansion with exact-graph registration.

Analyzes a scored redox pool to quantify coverage and Pareto-front gaps (keeping
anolyte and catholyte pools strictly separate, with no weighted-sum score),
enumerates matched-comparison graft designs targeting those gaps, filters by
exact-graph validity, InChIKey deduplication, and analytical 2e capacity, and
appends validated proposals to a registered candidate config.

All proposed electrochemical behavior and exact graft routes remain hypotheses
until computed and reviewed through the QM/QC pipeline.
"""
from __future__ import annotations

import argparse
from collections import Counter
import csv
from datetime import date
import fcntl
import hashlib
import json
from pathlib import Path
import pprint
import runpy

from rdkit import Chem
from rdkit.Chem import Descriptors

from redox.core.common import ROOT, load_config, read_manifest
from redox.core.io import atomic_text_writer, atomic_write_json
from redox.screening.discovery import describe, precursor_from_frag
from redox.screening.expansion import OXIDATIONS, REDUCTIONS, SCAFFOLD, registry_definitions
from redox.screening.pareto import raw_pareto_front
from redox.structures.contracts import validate_group


DEFAULT_SCORED_CSV = ROOT / "data/manuscript/full_pool_scored_legacyG_MeCN_TBAPF6.csv"
REPEAT_UNIT_DELTA_MW = 12.011  # CH3-Ar -> -[CH2-CH(Ar)]- adds one backbone carbon

SOURCE_SCOPES = {
    "dmpz": dict(
        url="https://www.sciencedirect.com/science/article/pii/S2451929419303158",
        scope=(
            "BMEPZ (N,N'-bis(2-methoxyethyl)-5,10-dihydrophenazine) establishes 2e "
            "dihydrophenazine catholyte behavior in MeCN; ring-fluorinated and "
            "double-substituted grafts are matched computational hypotheses."
        ),
    ),
    "ptz": dict(
        url="https://pubs.rsc.org/en/content/articlelanding/2017/ta/c7ta05883g",
        scope=(
            "3,7-Dimethoxyphenothiazine stabilizes a 2e dication in MeCN; 3,7-dimethyl "
            "and 3,7-difluoro grafts test ring-electronic tuning and 2nd-wave stability."
        ),
    ),
    "poz": dict(
        url="https://doi.org/10.1021/acs.chemmater.8b04770",
        scope=(
            "Phenoxazine is the lighter O-for-S isoelectronic analog of phenothiazine "
            "with a direct N-H grafting handle; 2e reversibility and potentials of the "
            "4-methylbenzyl grafts remain to be established by DFT and experiment."
        ),
    ),
    "broad_catholyte": dict(
        url="https://doi.org/10.1039/C7CS00569E",
        scope=(
            "Systematic combinatorial catholyte enumeration (carbazoles, acridans, "
            "dialkoxybenzenes, PTZ, POZ, DMPZ) for Tier-1 UMA surrogate pre-screening; "
            "all exact grafts remain computational hypotheses until DFT+QC passes."
        ),
    ),
    "broad_anolyte": dict(
        url="https://doi.org/10.1039/C7CS00569E",
        scope=(
            "Systematic combinatorial anolyte enumeration (EDG-tuned AQ, NDI/PMDI, "
            "benzothiadiazoles, quinoxalines, fluorenones) targeting < -1.55 V vs Fc "
            "for Tier-1 UMA surrogate pre-screening; all exact grafts remain hypotheses."
        ),
    ),
}


def repeat_unit_capacity_mAh_g(mol, n_electrons: int, faraday: float | None = None) -> tuple[float, float]:
    """Return (repeat_unit_MW, theoretical_active_capacity_mAh_g) for a capped graft."""
    if faraday is None:
        faraday = load_config("electrolyte").FARADAY
    mw_repeat = float(Descriptors.MolWt(mol)) + REPEAT_UNIT_DELTA_MW
    cap = float(n_electrons) * float(faraday) / (3.6 * mw_repeat)
    return round(mw_repeat, 2), round(cap, 2)


def analyze_pool_gaps(scored_csv: Path = DEFAULT_SCORED_CSV) -> dict:
    """Quantify pool balance, family coverage, and Pareto-front gaps without scalarizing."""
    scored_csv = Path(scored_csv)
    with scored_csv.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    parsed = []
    for row in rows:
        cid = row.get("id", "").strip()
        if not cid or cid.endswith("_control"):
            continue
        try:
            e_mean = float(row["E_mean"])
            cap = float(row["cap_active_mAh_g"])
            n_e = int(float(row.get("n", 2)))
        except (KeyError, TypeError, ValueError):
            continue
        if n_e < 2:
            continue
        pool = (row.get("pool") or "").strip().lower()
        if pool not in ("anolyte", "catholyte"):
            pool = "anolyte" if e_mean < 0 else "catholyte"
        parsed.append(dict(id=cid, family=row.get("family", ""), pool=pool, E=e_mean, cap=cap, n=n_e))

    anolytes = [r for r in parsed if r["pool"] == "anolyte"]
    catholytes = [r for r in parsed if r["pool"] == "catholyte"]
    an_front = raw_pareto_front(anolytes, pool="anolyte")
    cat_front = raw_pareto_front(catholytes, pool="catholyte")
    fam_counts = Counter(r["family"] for r in parsed)

    gaps = []
    total = len(parsed)
    if total and len(catholytes) / total < 0.25:
        gaps.append(dict(
            gap_id="catholyte_sparsity",
            pool="catholyte",
            detail=f"Catholytes are only {len(catholytes)}/{total} ({100*len(catholytes)/total:.1f}%) of 2e pool",
            target="Expand 2e p-type catholyte families with active capacity >= 135 mAh/g",
        ))
    if fam_counts.get("phenothiazine (p-type)", 0) <= 2:
        gaps.append(dict(
            gap_id="phenothiazine_ring_series",
            pool="catholyte",
            detail=f"Only {fam_counts.get('phenothiazine (p-type)', 0)} phenothiazine scored; no 3,7-substituent trend",
            target="Add matched 3,7-dimethyl and 3,7-difluoro phenothiazine grafts",
        ))
    if fam_counts.get("phenoxazine (p-type)", 0) == 0:
        gaps.append(dict(
            gap_id="phenoxazine_heteroatom_swap",
            pool="catholyte",
            detail="Zero phenoxazine grafts scored (O-for-S swap lowers repeat-unit MW by 16 Da)",
            target="Add unsubstituted, 3,7-dimethyl, and 3,7-dimethoxy phenoxazine grafts",
        ))
    if fam_counts.get("phenazine (p-type)", 0) > 0:
        gaps.append(dict(
            gap_id="dmpz_ring_ewg_and_additivity",
            pool="catholyte",
            detail="DMPZ series has ring EDGs and N'-EWG separately, but no ring-EWG or combined-handle test",
            target="Add 2,7-difluoro N'-ethyl DMPZ (ring EWG) and 2,7-dimethyl N'-trifluoroethyl DMPZ (additivity)",
        ))

    return dict(
        scored_csv=str(scored_csv),
        total_2e_candidates=total,
        pool_counts={"anolyte": len(anolytes), "catholyte": len(catholytes)},
        family_counts=dict(sorted(fam_counts.items())),
        anolyte_front=[r["id"] for r in an_front],
        catholyte_front=[r["id"] for r in cat_front],
        catholyte_E_range=[min(r["E"] for r in catholytes), max(r["E"] for r in catholytes)] if catholytes else None,
        catholyte_cap_range=[min(r["cap"] for r in catholytes), max(r["cap"] for r in catholytes)] if catholytes else None,
        identified_gaps=gaps,
    )


def targeted_catholyte_designs() -> list[dict]:
    """Matched-comparison 2e catholyte grafts targeting the identified pool gaps."""
    today = date.today().isoformat()
    specs = [
        dict(
            id="hyp_poz_mb_unsub",
            name="N-(4-methylbenzyl)phenoxazine",
            family="phenoxazine (p-type)",
            frag="[*:1]N1c2ccccc2Oc2ccccc21",
            states=OXIDATIONS,
            comparison_baseline="exp_ptz_37dimethoxy",
            design_axis="heteroatom_swap_S_to_O",
            target_gap="phenoxazine_heteroatom_swap",
            source_key="poz",
            review_priority="catholyte 2e (capacity frontier)",
            hypothesis=(
                "Replacing S with O and removing ring methoxy groups yields the lightest "
                "phenoxazine 2e catholyte (~179 mAh/g), testing the upper capacity edge of "
                "the catholyte Pareto front and 2nd-wave stability."
            ),
        ),
        dict(
            id="hyp_poz_37dimethoxy",
            name="N-(4-methylbenzyl)-3,7-dimethoxyphenoxazine",
            family="phenoxazine (p-type)",
            frag="[*:1]N1c2ccc(OC)cc2Oc2cc(OC)ccc21",
            states=OXIDATIONS,
            comparison_baseline="exp_ptz_37dimethoxy",
            design_axis="heteroatom_swap_S_to_O",
            target_gap="phenoxazine_heteroatom_swap",
            source_key="poz",
            review_priority="catholyte 2e (matched S->O pair)",
            hypothesis=(
                "Exact O-for-S analog of exp_ptz_37dimethoxy (+0.78 V, 142.7 mAh/g). "
                "Tests whether phenoxazine raises active capacity (~149 mAh/g) while "
                "preserving stabilized 3,7-dimethoxy 2e oxidation."
            ),
        ),
        dict(
            id="hyp_poz_37dimethyl",
            name="N-(4-methylbenzyl)-3,7-dimethylphenoxazine",
            family="phenoxazine (p-type)",
            frag="[*:1]N1c2ccc(C)cc2Oc2cc(C)ccc21",
            states=OXIDATIONS,
            comparison_baseline="hyp_poz_mb_unsub",
            design_axis="phenoxazine_37_substitution",
            target_gap="phenoxazine_heteroatom_swap",
            source_key="poz",
            review_priority="catholyte 2e (POZ ring-donor series)",
            hypothesis=(
                "Moderate 3,7-dimethyl donors on phenoxazine (~164 mAh/g) bridge the "
                "unsubstituted and 3,7-dimethoxy extremes to test ring-donor tuning and "
                "dication stabilization."
            ),
        ),
        dict(
            id="hyp_ptz_37dimethyl",
            name="N-(4-methylbenzyl)-3,7-dimethylphenothiazine",
            family="phenothiazine (p-type)",
            frag="[*:1]N1c2ccc(C)cc2Sc2cc(C)ccc21",
            states=OXIDATIONS,
            comparison_baseline="exp_ptz_37dimethoxy",
            design_axis="phenothiazine_37_substitution",
            target_gap="phenothiazine_ring_series",
            source_key="ptz",
            review_priority="catholyte 2e (PTZ ring-donor series)",
            hypothesis=(
                "Replaces 3,7-dimethoxy with lighter 3,7-dimethyl donors on phenothiazine "
                "(~156 mAh/g) to map the PTZ potential-capacity trade-off and test 2nd-wave "
                "accessibility."
            ),
        ),
        dict(
            id="hyp_ptz_37difluoro",
            name="N-(4-methylbenzyl)-3,7-difluorophenothiazine",
            family="phenothiazine (p-type)",
            frag="[*:1]N1c2ccc(F)cc2Sc2cc(F)ccc21",
            states=OXIDATIONS,
            comparison_baseline="exp_ptz_37dimethoxy",
            design_axis="phenothiazine_37_substitution",
            target_gap="phenothiazine_ring_series",
            source_key="ptz",
            review_priority="catholyte 2e (PTZ high-voltage probe)",
            hypothesis=(
                "Electron-withdrawing 3,7-difluoro substituents on phenothiazine (~153 mAh/g) "
                "probe the high-potential edge (> +0.8 V vs Fc) and stress-test dication "
                "stability under ring withdrawal."
            ),
        ),
        dict(
            id="hyp_dmpz_27difluoro_ethyl",
            name="N-(4-methylbenzyl)-N'-ethyl-2,7-difluoro-5,10-dihydrophenazine",
            family="phenazine (p-type)",
            frag="[*:1]N1c2cc(F)ccc2N(CC)c2ccc(F)cc21",
            states=OXIDATIONS,
            comparison_baseline="exp_dmpz_mb_ethyl",
            design_axis="dmpz_ring_ewg",
            target_gap="dmpz_ring_ewg_and_additivity",
            source_key="dmpz",
            review_priority="catholyte 2e (DMPZ ring-EWG probe)",
            hypothesis=(
                "Tests ring electron-withdrawing 2,7-difluoro substitution on the N'-ethyl "
                "DMPZ baseline (+0.43 V) to determine whether ring EWGs raise E° above "
                "+0.6 V while retaining higher capacity (~148 mAh/g) than N'-trifluoroethyl."
            ),
        ),
    ]
    groups = []
    for item in specs:
        src = SOURCE_SCOPES[item.pop("source_key")]
        item["provenance"] = dict(
            type=f"targeted catholyte 2e expansion ({today})",
            source=src["url"],
            evidence_scope=src["scope"],
            measured_for_this_structure=False,
            production_qm=False,
            exact_grafted_experiment=False,
            direct_merrifield_route_verified=False,
            parent_metrics_inherited=False,
            registration_stage="exact structure/state definition; properties pending",
        )
        item["chemistry_notes"] = (
            item["hypothesis"]
            + " Direct N-H alkylation onto chloromethylated Merrifield resin is the proposed "
            "attachment class; exact precursor access, selectivity, and cycling stability require "
            "separate experimental review."
        )
        groups.append(item)
    return groups


def enumerate_broad_library() -> list[dict]:
    """Enumerate ~150-200 analysis-driven Merrifield-graftable 2e candidates for Tier-1 UMA screening.

    Covers catholyte gap families (DMPZ 2D grid, PTZ, POZ, carbazole, acridan, dialkoxybenzene)
    and low-potential anolyte frontier families (EDG-AQ, NDI/PMDI, benzothiadiazole, quinoxaline,
    fluorenone). Every entry carries exact states, design_axis, and provenance.
    """
    today = date.today().isoformat()
    raw_specs: list[dict] = []

    def add(cid, name, family, frag, states, axis, baseline, source_key, hyp):
        raw_specs.append(dict(
            id=cid, name=name, family=family, frag=frag, states=states,
            design_axis=axis, comparison_baseline=baseline, source_key=source_key,
            hypothesis=hyp, review_priority="tier1_uma_screen",
        ))

    # 1. DMPZ 2D grid: N'-cap x 2,7-ring substituent (tests additivity + EWG/EDG limits)
    dmpz_caps = [
        ("me", "methyl", "C"),
        ("et", "ethyl", "CC"),
        ("pr", "propyl", "CCC"),
        ("ipr", "isopropyl", "C(C)C"),
        ("meoet", "2-methoxyethyl", "CCOC"),
        ("fet", "2-fluoroethyl", "CCF"),
        ("tfet", "2,2,2-trifluoroethyl", "CC(F)(F)F"),
        ("cnet", "2-cyanoethyl", "CCC#N"),
    ]
    dmpz_rings = [
        ("h", "", ""),
        ("27me", "2,7-dimethyl-", "C"),
        ("27ome", "2,7-dimethoxy-", "OC"),
        ("27f", "2,7-difluoro-", "F"),
        ("27cl", "2,7-dichloro-", "Cl"),
        ("27cn", "2,7-dicyano-", "C#N"),
        ("27cf3", "2,7-bis(trifluoromethyl)-", "C(F)(F)F"),
    ]
    for ck, cn, csm in dmpz_caps:
        for rk, rn, rsm in dmpz_rings:
            frag = (
                f"[*:1]N1c2ccccc2N({csm})c2ccccc21" if not rsm
                else f"[*:1]N1c2cc({rsm})ccc2N({csm})c2ccc({rsm})cc21"
            )
            add(f"enum_dmpz_{rk}_{ck}", f"N-(4-methylbenzyl)-N'-{cn}-{rn}5,10-dihydrophenazine",
                "phenazine (p-type)", frag, OXIDATIONS, "dmpz_2d_additivity", "exp_dmpz_mb_ethyl",
                "dmpz", f"2D DMPZ grid probing N'-{cn} combined with {rn or 'unsubstituted'} ring.")

    # 2. Phenothiazines (PTZ) & Phenoxazines (POZ): 3,7-sym, 2,8-sym, 3-mono, and 3-OMe,7-X
    hetero_cores = [
        ("ptz", "phenothiazine", "phenothiazine (p-type)", "S", "exp_ptz_37dimethoxy", "ptz"),
        ("poz", "phenoxazine", "phenoxazine (p-type)", "O", "hyp_poz_37dimethoxy", "poz"),
    ]
    sym_subs = [
        ("h", "", ""),
        ("me", "methyl", "C"),
        ("et", "ethyl", "CC"),
        ("ome", "methoxy", "OC"),
        ("oet", "ethoxy", "OCC"),
        ("f", "fluoro", "F"),
        ("cl", "chloro", "Cl"),
        ("cn", "cyano", "C#N"),
        ("cf3", "trifluoromethyl", "C(F)(F)F"),
        ("nme2", "dimethylamino", "N(C)C"),
        ("sme", "methylthio", "SC"),
    ]
    for core_k, core_n, fam, het, base, sk in hetero_cores:
        for rk, rn, rsm in sym_subs:
            if not rsm:
                frag = f"[*:1]N1c2ccccc2{het}c2ccccc21"
                add(f"enum_{core_k}_unsub", f"N-(4-methylbenzyl){core_n}", fam, frag, OXIDATIONS,
                    f"{core_k}_37_series", base, sk, f"Unsubstituted {core_n} capacity baseline.")
                continue
            # 3,7-disubstituted
            frag37 = f"[*:1]N1c2ccc({rsm})cc2{het}c2cc({rsm})ccc21"
            add(f"enum_{core_k}_37{rk}", f"N-(4-methylbenzyl)-3,7-di{rn}{core_n}", fam, frag37,
                OXIDATIONS, f"{core_k}_37_series", base, sk, f"3,7-di{rn} {core_n} 2e catholyte probe.")
            # 2,8-disubstituted (meta to N, para to heteroatom)
            if rk in ("me", "ome", "f", "cn", "cf3"):
                frag28 = f"[*:1]N1c2cc({rsm})ccc2{het}c2ccc({rsm})cc21"
                add(f"enum_{core_k}_28{rk}", f"N-(4-methylbenzyl)-2,8-di{rn}{core_n}", fam, frag28,
                    OXIDATIONS, f"{core_k}_28_positional", base, sk, f"2,8-positional isomer of {rn} {core_n}.")
            # 3-monosubstituted (lighter, higher capacity)
            if rk in ("me", "ome", "f", "cn", "nme2"):
                frag3 = f"[*:1]N1c2ccc({rsm})cc2{het}c2ccccc21"
                add(f"enum_{core_k}_3{rk}", f"N-(4-methylbenzyl)-3-{rn}{core_n}", fam, frag3,
                    OXIDATIONS, f"{core_k}_mono_capacity", base, sk, f"Mono-3-{rn} {core_n} for higher capacity.")
        # Asymmetric push-pull 3-OMe, 7-X
        for rk, rn, rsm in (("me", "methyl", "C"), ("f", "fluoro", "F"), ("cl", "chloro", "Cl"),
                            ("cn", "cyano", "C#N"), ("cf3", "trifluoromethyl", "C(F)(F)F")):
            frag_asym = f"[*:1]N1c2ccc(OC)cc2{het}c2cc({rsm})ccc21"
            add(f"enum_{core_k}_3ome_7{rk}", f"N-(4-methylbenzyl)-3-methoxy-7-{rn}{core_n}", fam,
                frag_asym, OXIDATIONS, f"{core_k}_push_pull", base, sk,
                f"Asymmetric 3-methoxy-7-{rn} {core_n} balancing dication stability and high E°.")

    # 3. Carbazoles (3,6-substituted, direct N-H graft)
    for rk, rn, rsm in (("h", "", ""), ("me", "3,6-dimethyl", "C"), ("ome", "3,6-dimethoxy", "OC"),
                        ("oet", "3,6-diethoxy", "OCC"), ("f", "3,6-difluoro", "F"),
                        ("cl", "3,6-dichloro", "Cl"), ("nme2", "3,6-bis(dimethylamino)", "N(C)C"),
                        ("sme", "3,6-bis(methylthio)", "SC"), ("tbu", "3,6-di-tert-butyl", "C(C)(C)C")):
        frag = "[*:1]n1c2ccccc2c2ccccc21" if not rsm else f"[*:1]n1c2ccc({rsm})cc2c2cc({rsm})ccc21"
        add(f"enum_cbz_{rk}", f"N-(4-methylbenzyl)-{rn}carbazole" if rn else "N-(4-methylbenzyl)carbazole",
            "carbazole (p-type)", frag, OXIDATIONS, "carbazole_36_series", "exp_ptz_37dimethoxy",
            "broad_catholyte", f"Direct N-grafted {rn or 'unsubstituted'} carbazole catholyte probe.")

    # 4. 9,9-Dimethyl-9,10-dihydroacridines (acridans, 2,7-substituted, direct N-H graft)
    for rk, rn, rsm in (("h", "", ""), ("me", "2,7-dimethyl-", "C"), ("ome", "2,7-dimethoxy-", "OC"),
                        ("f", "2,7-difluoro-", "F"), ("nme2", "2,7-bis(dimethylamino)-", "N(C)C")):
        frag = ("[*:1]N1c2ccccc2C(C)(C)c2ccccc21" if not rsm
                else f"[*:1]N1c2ccc({rsm})cc2C(C)(C)c2cc({rsm})ccc21")
        add(f"enum_acr_{rk}", f"N-(4-methylbenzyl)-{rn}9,9-dimethyl-9,10-dihydroacridine",
            "acridan (p-type)", frag, OXIDATIONS, "acridan_27_series", "exp_ptz_37dimethoxy",
            "broad_catholyte", f"Direct N-grafted {rn or 'unsubstituted'} acridan catholyte probe.")

    # 5. 1,4-Dialkoxybenzenes (DBBB-type, phenolic-O Merrifield ether)
    for r4k, r4n, r4sm in (("ome", "4-methoxy", "OC"), ("oet", "4-ethoxy", "OCC"),
                           ("omeoet", "4-(2-methoxyethoxy)", "OCCOC")):
        for rk, rn, rsm in (("h", "", ""), ("25me", "2,5-dimethyl-", "C"),
                            ("25et", "2,5-diethyl-", "CC"), ("25ome", "2,5-dimethoxy-", "OC"),
                            ("25f", "2,5-difluoro-", "F")):
            frag = (f"[*:1]Oc1ccc({r4sm})cc1" if not rsm
                    else f"[*:1]Oc1c({rsm})cc({r4sm})c({rsm})c1")
            add(f"enum_dab_{r4k}_{rk}", f"1-(4-methylbenzyloxy)-{rn}{r4n}benzene",
                "dialkoxybenzene (p-type)", frag, OXIDATIONS, "dialkoxybenzene_series",
                "exp_ptz_37dimethoxy", "broad_catholyte",
                f"High-voltage dialkoxybenzene ({rn}{r4n}) catholyte probe.")

    # 6. Anolyte frontier: EDG-tuned 9,10-Anthraquinones (1-O and 2-O Merrifield ethers)
    for rk, rn, rsm in (("me", "methyl", "C"), ("ome", "methoxy", "OC"),
                        ("oet", "ethoxy", "OCC"), ("nme2", "dimethylamino", "N(C)C")):
        # 1-O-MB, 4-X and 1-O-MB, 5-X and 2-O-MB, 6-X and 2-O-MB, 6,7-diX
        add(f"enum_aq_1o_4{rk}", f"1-(4-methylbenzyloxy)-4-{rn}anthracene-9,10-dione",
            "quinone (n-type)", f"[*:1]Oc1ccc({rsm})c2C(=O)c3ccccc3C(=O)c12", REDUCTIONS,
            "aq_edg_anolyte", "exp_aq_1oxy", "broad_anolyte", f"4-{rn} EDG to push 1-O-AQ below -1.5 V.")
        add(f"enum_aq_2o_6{rk}", f"2-(4-methylbenzyloxy)-6-{rn}anthracene-9,10-dione",
            "quinone (n-type)", f"[*:1]Oc1ccc2C(=O)c3ccc({rsm})cc3C(=O)c2c1", REDUCTIONS,
            "aq_edg_anolyte", "exp_aq_2oxy_6methoxy", "broad_anolyte", f"6-{rn} EDG on 2-O-AQ.")
        add(f"enum_aq_2o_67{rk}", f"2-(4-methylbenzyloxy)-6,7-di{rn}anthracene-9,10-dione",
            "quinone (n-type)", f"[*:1]Oc1ccc2C(=O)c3cc({rsm})c({rsm})cc3C(=O)c2c1", REDUCTIONS,
            "aq_edg_anolyte", "exp_aq_2oxy_6methoxy", "broad_anolyte", f"6,7-di{rn} EDG on 2-O-AQ.")

    # 7. Anolyte frontier: Core-EDG NDI and light-cap PMDI
    for rk, rn, rsm in (("me", "methyl", "C"), ("ome", "methoxy", "OC"), ("nme2", "dimethylamino", "N(C)C")):
        frag_ndi = f"[*:1]N1C(=O)c2c({rsm})cc3c4c(c({rsm})cc(c24)C1=O)C(=O)N(C)C3=O"
        add(f"enum_ndi_26{rk}_me", f"N-(4-methylbenzyl)-N'-methyl-2,6-di{rn}naphthalene diimide",
            "imide (n-type)", frag_ndi, REDUCTIONS, "ndi_core_edg", "search_pmdi_87840c94153a",
            "broad_anolyte", f"Core 2,6-di{rn} EDGs on light N'-methyl NDI to shift E° negative.")
    for ck, cn, csm in (("me", "methyl", "C"), ("cpr", "cyclopropyl", "C5CC5"),
                        ("dmae", "2-(dimethylamino)ethyl", "CCN(C)C")):
        frag_pmdi = f"[*:1]n1c(=O)c2cc3c(=O)n({csm})c(=O)c3cc2c1=O"
        add(f"enum_pmdi_{ck}", f"N-(4-methylbenzyl)-N'-{cn} pyromellitic diimide",
            "imide (n-type)", frag_pmdi, REDUCTIONS, "pmdi_cap_frontier", "search_pmdi_87840c94153a",
            "broad_anolyte", f"Light/electron-rich N'-{cn} PMDI targeting < -1.55 V and high capacity.")

    # 8. New low-potential anolyte scaffolds: 2,1,3-Benzothiadiazoles, Quinoxalines, Fluorenones
    for rk, rn, rsm in (("h", "", ""), ("me", "7-methyl-", "C"), ("ome", "7-methoxy-", "OC"),
                        ("nme2", "7-(dimethylamino)-", "N(C)C"), ("f", "7-fluoro-", "F")):
        frag_btd = (f"[*:1]Oc1ccc({rsm})c2nsnc12" if rsm else "[*:1]Oc1cccc2nsnc12")
        add(f"enum_btd_4o_{rk}", f"4-(4-methylbenzyloxy)-{rn}2,1,3-benzothiadiazole",
            "benzothiadiazole (n-type)", frag_btd, REDUCTIONS, "btd_anolyte", "exp_aq_1oxy",
            "broad_anolyte", f"Low-potential 2,1,3-benzothiadiazole anolyte ({rn or 'unsubstituted'}).")
    for rk, rn, rsm in (("h", "", ""), ("23me", "2,3-dimethyl-", "C"),
                        ("23ome", "2,3-dimethoxy-", "OC"), ("23ph", "2,3-diphenyl-", "c3ccccc3")):
        frag_qx = (f"[*:1]Oc1ccc2nc({rsm})c({rsm})nc2c1" if rsm else "[*:1]Oc1ccc2nccnc2c1")
        add(f"enum_qx_6o_{rk}", f"6-(4-methylbenzyloxy)-{rn}quinoxaline",
            "quinoxaline (n-type)", frag_qx, REDUCTIONS, "quinoxaline_anolyte", "exp_aq_1oxy",
            "broad_anolyte", f"Low-potential quinoxaline anolyte ({rn or 'unsubstituted'}).")
    for rk, rn, rsm in (("h", "", ""), ("7me", "7-methyl-", "C"),
                        ("7ome", "7-methoxy-", "OC"), ("7nme2", "7-(dimethylamino)-", "N(C)C")):
        frag_fl = (f"[*:1]Oc1ccc2c(c1)C(=O)c1cc({rsm})ccc1-2" if rsm
                   else "[*:1]Oc1ccc2c(c1)C(=O)c1ccccc1-2")
        add(f"enum_fl_2o_{rk}", f"2-(4-methylbenzyloxy)-{rn}9H-fluoren-9-one",
            "fluorenone (n-type)", frag_fl, REDUCTIONS, "fluorenone_anolyte", "exp_aq_1oxy",
            "broad_anolyte", f"Low-potential fluorenone anolyte ({rn or 'unsubstituted'}).")

    groups = []
    for item in raw_specs:
        src = SOURCE_SCOPES[item.pop("source_key")]
        item["provenance"] = dict(
            type=f"broad analysis-driven 2e expansion ({today})",
            source=src["url"],
            evidence_scope=src["scope"],
            measured_for_this_structure=False,
            production_qm=False,
            exact_grafted_experiment=False,
            direct_merrifield_route_verified=False,
            parent_metrics_inherited=False,
            registration_stage="exact structure/state definition; Tier-1 UMA pending",
        )
        item["chemistry_notes"] = (
            item["hypothesis"]
            + " Proposed Merrifield benzyl-chloride graft; exact synthesis route and cycling "
            "stability require separate evaluation after Tier-1/2/3 screening."
        )
        groups.append(item)
    return groups


def prepare(
    output: Path,
    *,
    scored_csv: Path = DEFAULT_SCORED_CSV,
    min_cap_mAh_g: float = 130.0,
    designs: list[dict] | None = None,
) -> dict:
    """Run gap analysis, validate/deduplicate targeted designs, and write an immutable packet."""
    output = Path(output).resolve()
    output.mkdir(parents=True, exist_ok=False)

    gap_report = analyze_pool_gaps(scored_csv)
    known = {Chem.MolToInchiKey(validate_group(sc, g)) for sc, g in registry_definitions()}
    known.update(Chem.MolToInchiKey(Chem.MolFromSmiles(row["smiles"])) for row in read_manifest())
    faraday = load_config("electrolyte").FARADAY

    proposals, rows, skipped = [], [], []
    seen = set()
    for group in (targeted_catholyte_designs() if designs is None else designs):
        mol = validate_group(SCAFFOLD, group)
        ik = Chem.MolToInchiKey(mol)
        if ik in known:
            skipped.append(dict(id=group["id"], reason="already_in_registry_or_manifest", inchikey=ik))
            continue
        if ik in seen:
            raise RuntimeError(f"Duplicate proposed exact graft: {group['id']}")
        n_e = max(abs(int(s[3])) for s in group["states"])
        mw_ru, cap_ru = repeat_unit_capacity_mAh_g(mol, n_e, faraday=faraday)
        if cap_ru < min_cap_mAh_g:
            skipped.append(dict(id=group["id"], reason=f"capacity_below_{min_cap_mAh_g}", cap_active_mAh_g=cap_ru))
            continue
        seen.add(ik)
        proposals.append(group)
        smiles = Chem.MolToSmiles(mol)
        rows.append(dict(
            id=group["id"],
            name=group["name"],
            family=group["family"],
            design_axis=group.get("design_axis", ""),
            target_gap=group.get("target_gap", ""),
            baseline=group.get("comparison_baseline", ""),
            inchikey=ik,
            grafted_smiles=smiles,
            precursor_smiles=precursor_from_frag(group["frag"]),
            mw_repeat_unit=mw_ru,
            cap_active_mAh_g=cap_ru,
            states=json.dumps(group["states"]),
            hypothesis=group["hypothesis"],
            properties_status="not computed",
            **describe(smiles, n_e, faraday),
        ))

    atomic_write_json(output / "gap_analysis.json", gap_report)
    atomic_write_json(output / "proposals.json", proposals)
    with atomic_text_writer(output / "designs.csv", newline="") as stream:
        cols = list(rows[0]) if rows else ["id", "family", "properties_status"]
        writer = csv.DictWriter(stream, fieldnames=cols)
        writer.writeheader()
        writer.writerows(rows)
    summary = dict(
        proposals=len(proposals),
        ids=[g["id"] for g in proposals],
        states=sum(len(g["states"]) for g in proposals),
        skipped=skipped,
        min_cap_mAh_g=min_cap_mAh_g,
        proposals_sha256=hashlib.sha256((output / "proposals.json").read_bytes()).hexdigest(),
        gap_analysis_sha256=hashlib.sha256((output / "gap_analysis.json").read_bytes()).hexdigest(),
        quantum_jobs_submitted=0,
    )
    atomic_write_json(output / "preparation.json", summary)
    return summary


def register(output: Path, config: Path | None = None) -> dict:
    """Append validated targeted proposals to config/custom_candidates.py without editing existing entries."""
    output = Path(output).resolve()
    config = Path(config) if config is not None else ROOT / "config/custom_candidates.py"
    content = (output / "proposals.json").read_bytes()
    summary = json.loads((output / "preparation.json").read_text())
    if hashlib.sha256(content).hexdigest() != summary["proposals_sha256"]:
        raise RuntimeError("Prepared proposals changed before registration")
    proposals = json.loads(content)

    locks = ROOT / "logs/config_locks"
    locks.mkdir(parents=True, exist_ok=True)
    key = hashlib.sha256(str(config.resolve()).encode()).hexdigest()[:16]
    with (locks / f"{key}.lock").open("a+") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        original = config.read_bytes()
        current = runpy.run_path(str(config))
        existing_ids = {g["id"] for g in current["GROUPS"]}
        existing_iks = {Chem.MolToInchiKey(validate_group(current["SCAFFOLD"], g)) for g in current["GROUPS"]}
        to_add = []
        for g in proposals:
            ik = Chem.MolToInchiKey(validate_group(current["SCAFFOLD"], g))
            if g["id"] in existing_ids or ik in existing_iks:
                continue
            to_add.append(g)
        if to_add:
            before_dir = output / "config_before"
            before_dir.mkdir(exist_ok=True)
            before_hash = hashlib.sha256(original).hexdigest()
            (before_dir / f"{before_hash}.py").write_bytes(original)
            block = (
                f"\n# Targeted expansion registered {date.today().isoformat()} from {output.name}\n"
                f"GROUPS += {pprint.pformat(to_add, width=100, sort_dicts=False)}\n"
            )
            with atomic_text_writer(config) as stream:
                stream.write(original.decode() + block)
    receipt = dict(
        config=str(config),
        registered=[g["id"] for g in to_add],
        already_present=[g["id"] for g in proposals if g["id"] not in {x["id"] for x in to_add}],
    )
    atomic_write_json(output / "registration.json", receipt)
    return receipt


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p_ana = sub.add_parser("analyze", help="Print quantitative pool gap analysis as JSON")
    p_ana.add_argument("--scored-csv", type=Path, default=DEFAULT_SCORED_CSV)

    p_prep = sub.add_parser("prepare", help="Prepare validated targeted proposals in a new directory")
    p_prep.add_argument("--out", type=Path, required=True)
    p_prep.add_argument("--scored-csv", type=Path, default=DEFAULT_SCORED_CSV)
    p_prep.add_argument("--min-cap", type=float, default=130.0)
    p_prep.add_argument("--library", choices=["catholyte", "broad"], default="catholyte")

    p_reg = sub.add_parser("register", help="Append prepared proposals into config/custom_candidates.py")
    p_reg.add_argument("--out", type=Path, required=True)
    p_reg.add_argument("--config", type=Path, default=None)

    args = ap.parse_args(argv)
    if args.cmd == "analyze":
        print(json.dumps(analyze_pool_gaps(args.scored_csv), indent=2))
    elif args.cmd == "prepare":
        designs = enumerate_broad_library() if args.library == "broad" else None
        print(json.dumps(prepare(args.out, scored_csv=args.scored_csv, min_cap_mAh_g=args.min_cap, designs=designs), indent=2))
    elif args.cmd == "register":
        print(json.dumps(register(args.out, config=args.config), indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
