#!/usr/bin/env python3
"""Build PeerJ markdown sources from the 17 Nov rewrite, without changing science."""
from __future__ import annotations

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = Path("/workspace/cascade-phaseA-manuscript/rewrite_20261111")

TITLE = (
    "Pose-quality gating improves chemical language model transfer learning "
    "from structure-based generated ligand libraries"
)

ABSTRACT = """\
**Background.** Structure-based generative models can propose ligands in a protein pocket, but many sampled poses are physically implausible and may degrade downstream chemical-language-model (CLM) priors.

**Methods.** We test a pose-gated cascade that couples DiffSBDD sampling with a PoseBusters (PB) physical-validity gate before REINVENT4 transfer learning and AutoDock Vina–scored reinforcement learning. Gated (arm D) versus ungated (arm C) transfer-learning comparisons used four sampling seeds from one selected checkpoint per arm. The cascade was evaluated on BRAF (PDB 3OG7) and repeated under matched hyperparameters on EGFR (PDB 4WKQ).

**Results.** On BRAF (PDB 3OG7), just over half of the sanitized DiffSBDD poses passed all PoseBusters checks. Despite a smaller training corpus, the gated cascade (arm D) outperformed the ungated DiffSBDD→CLM cascade (arm C) on transfer-learning validity, drug-likeness (QED), and synthetic accessibility, and this D ≻ C pattern held on every sampling seed. Vina multi-objective reinforcement learning, run with three seeds, improved composite Score@80 for both cascade arms and kept the gated arm ahead; post-reinforcement-learning docking enrichment was essentially tied and is not a gated win. The same cascade on EGFR (PDB 4WKQ) produced a nearly identical PoseBusters pass rate and the same directional transfer-learning advantage (D ≻ C on all four sampling seeds). A single-seed (n = 1) EGFR Score@80 also favored the gated arm and is reported only as a directional observation, not as a three-seed counterpart to the BRAF result.

**Conclusions.** Absolute RL scores differ by pocket, and the EGFR Score@80 value is a directional single-seed observation rather than a three-seed counterpart to the BRAF mean. A CLM-only EGFR/kinase ChEMBL arm on BRAF remains a strong chemical baseline with an explicit EGFR→BRAF cross-kinase caveat. These results support pose gating as a practical protocol prior for CLM remodeling of 3D libraries across two kinase pockets rather than as a single-pocket fluke.
"""

CITE_MAP = [
    # Longer numeric cites first so they are not partially replaced.
    ("[1–3]", "[@olivecrona2017; @loeffler2024; @schneuing2024]"),
    ("[1,11]", "[@francoeur2020; @schneuing2024]"),
    ("[1,4]", "[@schneuing2024; @cremer2026]"),
    ("[2,3]", "[@olivecrona2017; @loeffler2024]"),
    ("[3,6]", "[@trott2010; @loeffler2024]"),
    ("[7,8]", "[@ertl2009; @bickerton2012]"),
    ("[9,13]", "[@berman2000; @bollag2010]"),
    ("[10,13]", "[@berman2000; @yosaatmadja2014]"),
    ("[1]", "[@schneuing2024]"),
    ("[3]", "[@loeffler2024]"),
    ("[5]", "[@buttenschoen2024]"),
    ("[6]", "[@trott2010]"),
    ("[7]", "[@bickerton2012]"),
    ("[8]", "[@ertl2009]"),
    ("[12]", "[@landrum_rdkit]"),
]


def extract_block(text: str, start: str, end: str) -> str:
    i = text.index(start)
    j = text.index(end, i)
    return text[i:j].strip()


def strip_embedded_displays(body: str) -> tuple[str, dict[str, str], dict[str, tuple[str, str]]]:
    """Remove figure images and in-body tables; return captions and table grids."""
    captions: dict[str, str] = {}
    tables: dict[str, tuple[str, str]] = {}

    def fig_repl(m: re.Match) -> str:
        cap = m.group(2).strip()
        key = cap.split(".", 1)[0].replace("Figure ", "").strip()
        captions[key] = cap
        return ""

    body = re.sub(
        r"!\[Figure [^\]]+\]\([^)]+\)\n\n(Figure (\d+)\..+?)(?=\n\n)",
        fig_repl,
        body,
        flags=re.S,
    )

    def table_repl(m: re.Match) -> str:
        cap = m.group(1).strip()
        grid = m.group(2).strip()
        key = cap.split(".", 1)[0].replace("Table ", "").strip()
        tables[key] = (cap, grid)
        return ""

    body = re.sub(
        r"(Table (\d+)\..+?)\n\n(\|.+?)(?=\n\n)",
        table_repl,
        body,
        flags=re.S,
    )
    # collapse excess blank lines
    body = re.sub(r"\n{3,}", "\n\n", body)
    return body, captions, tables


def abbreviate_figures(text: str) -> str:
    """Use Fig./Figs. except at the start of a sentence or in caption titles."""

    def repl(m: re.Match) -> str:
        prefix, word, rest = m.group(1), m.group(2), m.group(3)
        # Keep "Figure N." caption titles untouched (handled because we already moved captions).
        if prefix == "" or prefix.endswith("\n") or prefix.endswith(". ") or prefix.endswith("? ") or prefix.endswith("! "):
            return m.group(0)
        if word == "Figures":
            return f"{prefix}Figs.{rest}"
        return f"{prefix}Fig.{rest}"

    return re.sub(r"(^|.)(Figures?)( S?\d|\s+\d)", repl, text, flags=re.M)


def transform_body(src_text: str) -> tuple[str, dict, dict]:
    # Cut from Introduction through Data Availability, excluding References and ACS front/back extras later.
    intro_i = src_text.index("## Introduction")
    ref_i = src_text.index("## References")
    mid = src_text[intro_i:ref_i]

    mid = mid.replace("## Methods\n", "## Materials & Methods\n")

    # Arm B source-draft label (numbers unchanged).
    old_armb = (
        "Among the 266 unique full-pass molecules, mean MW was 344.80 ± 75.08, "
        "QED 0.57 ± 0.20, and SA 4.17 ± 0.98."
    )
    new_armb = (
        old_armb
        + " These arm B means ± standard deviations were reported in the source "
        "manuscript draft and are not present as rows in Tables S1–S8."
    )
    if old_armb not in mid:
        raise SystemExit("Arm B sentence not found")
    mid = mid.replace(old_armb, new_armb)

    mid, captions, tables = strip_embedded_displays(mid)

    for num, key in CITE_MAP:
        mid = mid.replace(num, key)

    leftover = re.findall(r"\[[0-9]+(?:[–—,]\s*[0-9]+)*\]", mid)
    if leftover:
        raise SystemExit(f"Unconverted numeric citations: {leftover}")

    mid = abbreviate_figures(mid)

    # Drop ACS-style Supporting Information / Author Information / Notes blocks;
    # rebuild PeerJ back matter below.
    for heading in (
        "## Supporting Information",
        "## Author Information",
        "## Notes",
        "## Acknowledgments",
        "## Data Availability Statement",
    ):
        if heading in mid:
            mid = mid[: mid.index(heading)].rstrip() + "\n\n"

    # Limitations remains its own section (calibrated caveats), immediately before Conclusions.
    return mid.strip() + "\n", captions, tables


def write_tables_md(tables: dict[str, tuple[str, str]]) -> None:
    tdir = ROOT / "tables"
    tdir.mkdir(exist_ok=True)
    for key, (cap, grid) in tables.items():
        (tdir / f"Table{key}.md").write_text(f"{cap}\n\n{grid}\n")


def build_manuscript_md(src_text: str, captions: dict, tables: dict, body: str) -> str:
    cover = f"""# {TITLE}

Zuokun Lu

AUTHOR PLACEHOLDER: Coauthor names have not been added. Treat this package as a sole-author manuscript unless additional coauthors are confirmed before upload.

Department of Food and Pharmacy, Xuchang University, Xuchang 461000, Henan, China

Corresponding Author:
Zuokun Lu
Department of Food and Pharmacy, Xuchang University, Xuchang 461000, Henan, China
Email address: luzuokun@xcu.edu.cn
ORCID: 0000-0002-4340-0376

"""
    keywords = (
        "pose gating; PoseBusters; DiffSBDD; chemical language models; "
        "REINVENT; structure-based generative design; transfer learning; BRAF; EGFR"
    )

    back = f"""## Supporting Information

Supporting Information: per-seed transfer-learning metrics for BRAF 3OG7 and EGFR 4WKQ, reinforcement-learning Score@80 values, BRAF docking-enrichment statistics, PoseBusters pass-rate and failure-mode counts, and headline aggregates, together with supporting figures for BRAF docking enrichment and PoseBusters failure modes (PDF). Individual PeerJ-named files are provided as Supplemental Tables S1–S8 and Supplemental Figures S1–S2.

## Acknowledgments

Computational experiments were performed on local hardware as described in the Materials & Methods.

## Competing Interests

The author declares no competing financial interest.

## Funding Statement

Funding: [TO BE COMPLETED]

## Data Availability

The input protein–ligand crystal structures are publicly available from the Protein Data Bank as entries 3OG7 and 4WKQ. Processed numerical tables underlying the main-text and Supporting Information results are provided in the Supporting Information (Tables S1–S8). Additional processed data, configuration files, and analysis notebooks are available from the corresponding author upon reasonable request and will be deposited in a public repository upon acceptance (DOI to be added at that time). Raw third-party model checkpoints and pretrained weights remain subject to their original licenses (DiffSBDD / CrossDocked Zenodo checkpoint; REINVENT4 prior).

## References

::: {{#refs}}
:::

## Figure legends

{captions['1']}

{captions['2']}

{captions['3']}

## Table captions

{tables['1'][0]}

{tables['2'][0]}

{tables['3'][0]}

{tables['4'][0]}
"""
    yaml = """---
title: "%s"
bibliography: references/references.bib
csl: references/peerj.csl
link-citations: false
reference-section-title: References
suppress-bibliography: false
---

""" % TITLE.replace('"', '\\"')

    # Keywords after abstract; body already starts at Introduction.
    md = (
        yaml
        + cover
        + "## Abstract\n\n"
        + ABSTRACT
        + "\n## Keywords\n\n"
        + keywords
        + "\n\n"
        + body
        + "\n"
        + back
    )
    # The body still contains a trailing incomplete back; we already trimmed it.
    # Remove the YAML-duplicated References heading conflict: body should not include References.
    return md


def build_si_md() -> str:
    text = (SRC / "SI.md").read_text()
    # Point compiled-SI figure paths at local copies.
    text = text.replace("figures/FigS1_braf_enrich200_slopes.png", "si_figures/FigS1_braf_enrich200_slopes.png")
    text = text.replace("figures/FigS2_pb_failure_modes.png", "si_figures/FigS2_pb_failure_modes.png")
    bullet = (
        "- Arm B 3D-only snapshot on BRAF (no REINVENT remodeling): among RDKit-readable "
        "ungated outputs (468 unique SMILES), mean MW 376.05 ± 95.20, QED 0.50 ± 0.22, "
        "and SA 4.49 ± 1.06; among the 266 unique full-pass molecules, mean MW 344.80 ± 75.08, "
        "QED 0.57 ± 0.20, and SA 4.17 ± 0.98."
    )
    anchor = (
        "- BRAF seed-42 Score at the start of reinforcement learning: 0.39 (arm D) and 0.38 (arm C)."
    )
    if bullet.split(":")[0] not in text:
        if anchor not in text:
            raise SystemExit("SI source-draft anchor not found")
        text = text.replace(anchor, bullet + "\n" + anchor, 1)
    # Venue-neutral note for DAS; do not invent a DOI.
    text = text.replace(
        "Processed tables are provided above and as CSV files accompanying this Supporting Information (`TableS1`–`TableS8`).",
        "Processed tables are provided above and as separately named Supplemental Tables S1–S8 (DOCX/XLSX and CSV) accompanying this Supporting Information.",
    )
    return text


def main() -> None:
    src_text = (SRC / "manuscript.md").read_text()
    body, captions, tables = transform_body(src_text)
    expected_caps = {"1", "2", "3"}
    expected_tabs = {"1", "2", "3", "4"}
    if set(captions) != expected_caps:
        raise SystemExit(f"Unexpected captions: {captions.keys()}")
    if set(tables) != expected_tabs:
        raise SystemExit(f"Unexpected tables: {tables.keys()}")
    write_tables_md(tables)
    ms = build_manuscript_md(src_text, captions, tables, body)
    (ROOT / "manuscript.md").write_text(ms)
    (ROOT / "SI.md").write_text(build_si_md())
    # save extracted tables for the builder
    import json
    payload = {
        "captions": captions,
        "tables": {k: {"caption": v[0], "grid": v[1]} for k, v in tables.items()},
    }
    (ROOT / "docx_build" / "extracted_displays.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2)
    )
    print("wrote manuscript.md, SI.md, tables/Table*.md")
    # quick leftover checks
    leftover = re.findall(r"\[[0-9]+(?:[–—,]\s*[0-9]+)*\]", ms)
    print("numeric cites remaining (may include n=1 etc if pattern loose):", leftover)


if __name__ == "__main__":
    main()
