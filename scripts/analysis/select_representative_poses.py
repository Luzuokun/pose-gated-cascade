#!/usr/bin/env python3
"""Pre-specified selection of representative docked molecules (arm D).

Rule (fixed before inspecting 3D interactions):

Pool
  BRAF: enrich200_rl_D successfully scored ligands (Vina exhaustiveness 4, one pose).
  EGFR: unique SMILES with SMILES_state=1 from the seed-42 RL D oracle log at
        steps 71–80 (existing Vina raw scores, exhaustiveness 2). Shortlisted
        EGFR molecules are re-docked with the paper's enrich200 protocol
        (exhaustiveness 4, 4WKQ box) before final inclusion; the displayed
        pose and reported pose score are the exhaustiveness-4 result.

Filters, applied inside each score slot
  1. RDKit-parseable.
  2. Prefer zero PAINS alerts (RDKit FilterCatalog PAINS A+B+C).
  3. Prefer Lipinski Ro5 compliance (MW<=500, Wildman–Crippen SlogP<=5,
     Lipinski HBD<=5, Lipinski HBA<=10). If a slot has no passer, allow
     exactly one Ro5 violation, then (if still empty) allow PAINS, then
     allow both; every exception is recorded.
  4. Distinct Bemis–Murcko scaffolds versus already selected molecules.
  5. Morgan (radius 2, 2048 bits) Tanimoto to every already selected
     molecule < 0.70.

Score spread (four slots; more negative Vina is better)
  Slot 1: vina <= q10 of the pool (top decile).
  Slot 2: q15 < vina <= q30.
  Slot 3: q30 < vina <= q45.
  Slot 4: q45 < vina <= q60 (mid-favorable, not the single best score).
  Within a slot, after filters, pick the molecule whose score is closest
  to the slot-median Vina; ties break on canonical SMILES (lexicographic).
  If a slot is empty after filters, widen it by 5 percentile points at each
  end (clamped so it does not swallow another filled slot's unique pick)
  and retry once; if still empty, record a gap.

Post-pose check (applied only after a 3D pose exists)
  If the docked pose has no ligand heavy atom within 5.0 Å of any co-crystal
  ligand heavy atom, reject that pick and take the next eligible molecule
  in the same slot. This is a pocket-occupancy check, not a hinge-match
  requirement, and is not used to force a co-crystal-like binding story.
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import numpy as np
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import (
    Descriptors,
    FilterCatalog,
    rdFingerprintGenerator,
    rdMolDescriptors,
    SDMolSupplier,
)
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit.Geometry import Point3D

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
FROZEN = ROOT / "frozen_source" / "pose_gated_frozen_20261204"
OUT = ROOT / "tables_and_plot_data"
OUT.mkdir(parents=True, exist_ok=True)

FPGEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
PARAMS = FilterCatalog.FilterCatalogParams()
PARAMS.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
PAINS = FilterCatalog.FilterCatalog(PARAMS)
TAN_CUT = 0.70
SLOTS = [
    ("top_decile", 0.00, 0.10),
    ("upper_mid", 0.15, 0.30),
    ("mid", 0.30, 0.45),
    ("mid_favorable", 0.45, 0.60),
]


def lipinski(mol):
    mw = Descriptors.MolWt(mol)
    slogp = Descriptors.MolLogP(mol)
    hbd = rdMolDescriptors.CalcNumLipinskiHBD(mol)
    hba = rdMolDescriptors.CalcNumLipinskiHBA(mol)
    viol = int(mw > 500) + int(slogp > 5) + int(hbd > 5) + int(hba > 10)
    return dict(mw=mw, slogp=slogp, hbd=hbd, hba=hba, lipinski_violations=viol, lipinski_pass=int(viol == 0))


def pains_names(mol):
    names = []
    for m in PAINS.GetMatches(mol):
        n = str(m.GetDescription() or "PAINS")
        if n not in names:
            names.append(n)
    return names


def murcko(mol):
    try:
        sc = MurckoScaffold.GetScaffoldForMol(mol)
        if sc is None or sc.GetNumAtoms() == 0:
            return "NO_SCAFFOLD"
        return Chem.MolToSmiles(sc, canonical=True)
    except Exception:
        return "NO_SCAFFOLD"


def annotate(smiles, vina, source_id, extra=None):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    can = Chem.MolToSmiles(mol, canonical=True)
    rec = dict(
        input_smiles=smiles,
        canonical_smiles=can,
        vina=float(vina),
        source_id=source_id,
        murcko_scaffold=murcko(mol),
        pains_names="|".join(pains_names(mol)),
        pains_n=len(pains_names(mol)),
        fp=FPGEN.GetFingerprint(mol),
        **lipinski(mol),
    )
    if extra:
        rec.update(extra)
    return rec


def load_braf_pool():
    scores = FROZEN / "braf/rl/enrich200_rl_D/scores.csv"
    pool = []
    with scores.open() as f:
        for row in csv.DictReader(f):
            if row.get("ok") != "ok" or not row.get("vina_kcal"):
                continue
            rec = annotate(row["smiles"], row["vina_kcal"], f"enrich200_rl_D:{row['idx']}", {"idx": int(row["idx"])})
            if rec:
                pool.append(rec)
    return pool


def load_egfr_pool():
    path = FROZEN / "egfr/rl/summary_D_seed42.csv"
    latest = {}
    with path.open() as f:
        for row in csv.DictReader(f):
            if int(row["step"]) < 71:
                continue
            if row.get("SMILES_state") not in ("1", "1.0"):
                continue
            raw = row.get("Vina docking (raw)") or ""
            if not raw:
                continue
            rec = annotate(
                row["SMILES"],
                raw,
                f"egfr_rl_D_seed42_step{row['step']}",
                {
                    "step": int(row["step"]),
                    "oracle_vina_exh2": float(raw),
                    "rl_score": float(row["Score"]) if row.get("Score") else math.nan,
                },
            )
            if rec:
                # unique by canonical SMILES; keep the latest step (file is chronological)
                latest[rec["canonical_smiles"]] = rec
    return list(latest.values())


def slot_bounds(vals, lo_q, hi_q):
    # inclusive on the more-negative (better) edge
    q_lo = float(np.quantile(vals, lo_q))  # more negative when lo_q=0
    q_hi = float(np.quantile(vals, hi_q))
    return q_lo, q_hi


def in_slot(vina, lo, hi, first_slot):
    # vina is better when smaller. Slot [q_lo, q_hi] for first (top decile includes min).
    # For later slots (q15, q30] etc. exclude the left edge if it would overlap numerically.
    if first_slot:
        return vina <= hi + 1e-12 and vina >= lo - 1e-12
    return vina <= hi + 1e-12 and vina > lo + 1e-12


def tanimoto(fp_a, fp_b):
    return DataStructs.TanimotoSimilarity(fp_a, fp_b)


def filter_level_ok(rec, allow_pains, allow_one_viol):
    if rec["pains_n"] and not allow_pains:
        return False
    if rec["lipinski_violations"] == 0:
        return True
    if allow_one_viol and rec["lipinski_violations"] == 1:
        return True
    return False


def clashes_selected(rec, selected):
    for s in selected:
        if rec["murcko_scaffold"] == s["murcko_scaffold"] and rec["murcko_scaffold"] != "NO_SCAFFOLD":
            return f"same_scaffold:{rec['murcko_scaffold']}"
        t = tanimoto(rec["fp"], s["fp"])
        if t >= TAN_CUT:
            return f"tanimoto={t:.3f}_vs_{s['canonical_smiles']}"
    return None


def pick_from_candidates(cands, slot_median):
    def key(r):
        return (abs(r["vina"] - slot_median), r["canonical_smiles"])
    return sorted(cands, key=key)


def select_pool(pool, target):
    vals = np.array([r["vina"] for r in pool], dtype=float)
    log = []
    selected = []
    # precompute quantiles for reporting
    qs = {q: float(np.quantile(vals, q)) for q in (0, 0.10, 0.15, 0.30, 0.45, 0.60, 0.70, 1.0)}
    for slot_i, (name, lo_q, hi_q) in enumerate(SLOTS):
        lo, hi = slot_bounds(vals, lo_q, hi_q)
        if slot_i == 0:
            # top decile: from min to q10
            lo = float(vals.min())
        widened = False
        members = [r for r in pool if in_slot(r["vina"], lo, hi, first_slot=(slot_i == 0))]
        slot_median = float(np.median([r["vina"] for r in members])) if members else float("nan")
        chosen = None
        exception = None
        reason = None
        # filter relaxation ladder
        ladder = [
            (False, False, "pains_free_and_lipinski"),
            (False, True, "pains_free_one_ro5_violation"),
            (True, False, "pains_allowed_lipinski"),
            (True, True, "pains_allowed_one_ro5_violation"),
        ]
        for allow_pains, allow_viol, tag in ladder:
            eligible = []
            rejected = []
            for r in members:
                if not filter_level_ok(r, allow_pains, allow_viol):
                    rejected.append("chem_filter")
                    continue
                clash = clashes_selected(r, selected)
                if clash:
                    rejected.append(clash)
                    continue
                eligible.append(r)
            if eligible:
                ranked = pick_from_candidates(eligible, slot_median)
                chosen = ranked[0]
                exception = None if tag == "pains_free_and_lipinski" else tag
                reason = f"{tag}; closest_to_slot_median {slot_median:.3f}; n_eligible={len(eligible)}"
                break
        if chosen is None:
            # widen once
            lo2 = float(np.quantile(vals, max(0.0, lo_q - 0.05)))
            hi2 = float(np.quantile(vals, min(1.0, hi_q + 0.05)))
            members2 = [r for r in pool if in_slot(r["vina"], lo2, hi2, first_slot=(slot_i == 0))]
            slot_median = float(np.median([r["vina"] for r in members2])) if members2 else slot_median
            widened = True
            for allow_pains, allow_viol, tag in ladder:
                eligible = []
                for r in members2:
                    if not filter_level_ok(r, allow_pains, allow_viol):
                        continue
                    if clashes_selected(r, selected):
                        continue
                    eligible.append(r)
                if eligible:
                    ranked = pick_from_candidates(eligible, slot_median)
                    chosen = ranked[0]
                    exception = f"widened_slot+{tag}"
                    reason = f"widened [{lo2:.3f},{hi2:.3f}]; {tag}; n_eligible={len(eligible)}"
                    lo, hi = lo2, hi2
                    members = members2
                    break
        rec_log = dict(
            target=target,
            slot=name,
            slot_index=slot_i + 1,
            q_lo=lo_q,
            q_hi=hi_q,
            vina_lo=lo,
            vina_hi=hi,
            n_in_slot=len(members),
            slot_median_vina=slot_median,
            widened=int(widened),
            selected_smiles=(chosen["canonical_smiles"] if chosen else ""),
            source_id=(chosen["source_id"] if chosen else ""),
            vina=(chosen["vina"] if chosen else ""),
            murcko=(chosen["murcko_scaffold"] if chosen else ""),
            pains_n=(chosen["pains_n"] if chosen else ""),
            pains_names=(chosen["pains_names"] if chosen else ""),
            lipinski_pass=(chosen["lipinski_pass"] if chosen else ""),
            lipinski_violations=(chosen["lipinski_violations"] if chosen else ""),
            mw=(chosen["mw"] if chosen else ""),
            slogp=(chosen["slogp"] if chosen else ""),
            exception=exception or "",
            reason=reason or "NO_PICK",
        )
        if chosen:
            rec_log["idx"] = chosen.get("idx", "")
            rec_log["step"] = chosen.get("step", "")
            rec_log["oracle_vina_exh2"] = chosen.get("oracle_vina_exh2", "")
        log.append(rec_log)
        if chosen:
            chosen = dict(chosen)
            chosen["slot"] = name
            chosen["slot_index"] = slot_i + 1
            chosen["exception"] = exception or ""
            selected.append(chosen)
    return selected, log, qs


def write_csv(path, rows):
    if not rows:
        path.write_text("")
        return
    # drop non-serializable
    clean = []
    for r in rows:
        d = {k: v for k, v in r.items() if k != "fp"}
        clean.append(d)
    fields = []
    for r in clean:
        for k in r:
            if k not in fields:
                fields.append(k)
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(clean)


def main():
    braf_pool = load_braf_pool()
    egfr_pool = load_egfr_pool()
    print(f"BRAF pool {len(braf_pool)}  EGFR pool {len(egfr_pool)}")
    braf_sel, braf_log, braf_q = select_pool(braf_pool, "BRAF")
    egfr_sel, egfr_log, egfr_q = select_pool(egfr_pool, "EGFR")
    print("BRAF quantiles", {k: round(v, 3) for k, v in braf_q.items()})
    print("EGFR quantiles", {k: round(v, 3) for k, v in egfr_q.items()})
    for s in braf_sel:
        print(f"  BRAF {s['slot']:16s} vina={s['vina']:7.3f} pains={s['pains_n']} lip={s['lipinski_pass']} idx={s.get('idx')}")
        print(f"       {s['canonical_smiles']}")
    for s in egfr_sel:
        print(f"  EGFR {s['slot']:16s} vina={s['vina']:7.3f} pains={s['pains_n']} lip={s['lipinski_pass']} step={s.get('step')}")
        print(f"       {s['canonical_smiles']}")

    write_csv(OUT / "representative_selection_log.csv", braf_log + egfr_log)
    write_csv(OUT / "representative_molecules_selected.csv", braf_sel + egfr_sel)
    (OUT / "representative_selection_rule.json").write_text(
        json.dumps(
            {
                "tanimoto_cutoff": TAN_CUT,
                "morgan": "radius 2, 2048 bits",
                "slots": SLOTS,
                "braf_pool": "enrich200_rl_D ok rows",
                "egfr_pool": "RL D seed42 summary steps 71-80, unique canonical SMILES, oracle Vina exhaustiveness 2",
                "braf_quantiles": braf_q,
                "egfr_quantiles": egfr_q,
                "n_braf_pool": len(braf_pool),
                "n_egfr_pool": len(egfr_pool),
            },
            indent=2,
        )
        + "\n"
    )

    # EGFR docking queue: selected + 2 backups per slot (same filters, next closest to median)
    # Rebuild backups from the log by re-running eligibility — write a SMILES csv for docking.
    # Also include the 4 primary picks first.
    egfr_csv = OUT / "egfr_redock_queue.csv"
    with egfr_csv.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["role", "slot", "SMILES", "oracle_vina_exh2", "source_id"])
        w.writeheader()
        for s in egfr_sel:
            w.writerow(
                dict(
                    role="primary",
                    slot=s["slot"],
                    SMILES=s["canonical_smiles"],
                    oracle_vina_exh2=s["vina"],
                    source_id=s["source_id"],
                )
            )
        # backups: reuse selection internals by temporarily marking selected and picking next
        # Simpler: for each slot, take next 2 from the same eligible list if we store them.
        # Recompute quickly:
        vals = np.array([r["vina"] for r in egfr_pool])
        already = {s["canonical_smiles"] for s in egfr_sel}
        # We will fill backups after a second pass below
    # second pass for backups
    backups = []
    selected_like = list(egfr_sel)
    vals = np.array([r["vina"] for r in egfr_pool])
    for slot_i, (name, lo_q, hi_q) in enumerate(SLOTS):
        lo, hi = slot_bounds(vals, lo_q, hi_q)
        if slot_i == 0:
            lo = float(vals.min())
        members = [r for r in egfr_pool if in_slot(r["vina"], lo, hi, first_slot=(slot_i == 0))]
        slot_median = float(np.median([r["vina"] for r in members])) if members else float("nan")
        eligible = []
        for r in members:
            if not filter_level_ok(r, False, False) and not filter_level_ok(r, False, True):
                continue
            # allow the same relaxation used; prefer clean
            clash = clashes_selected(r, [x for x in selected_like if x["canonical_smiles"] != r["canonical_smiles"] or x["slot"] != name])
            # don't clash with other slots' primaries
            clash = clashes_selected(r, selected_like)
            if clash and r["canonical_smiles"] not in already:
                continue
            if r["canonical_smiles"] in already:
                continue
            if not filter_level_ok(r, False, False) and not filter_level_ok(r, False, True):
                continue
            eligible.append(r)
        ranked = pick_from_candidates(eligible, slot_median)
        for r in ranked[:2]:
            backups.append(dict(role="backup", slot=name, SMILES=r["canonical_smiles"], oracle_vina_exh2=r["vina"], source_id=r["source_id"]))
            # occupy chemical space so backups also distinct
            rr = dict(r)
            rr["slot"] = name
            selected_like.append(rr)
            already.add(r["canonical_smiles"])
    with egfr_csv.open("a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["role", "slot", "SMILES", "oracle_vina_exh2", "source_id"])
        for b in backups:
            w.writerow(b)
    print(f"wrote {egfr_csv} primaries={len(egfr_sel)} backups={len(backups)}")


if __name__ == "__main__":
    main()
