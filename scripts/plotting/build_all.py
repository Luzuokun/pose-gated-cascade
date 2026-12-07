"""Regenerate all rewrite figures from tables_and_plot_data/."""

from __future__ import annotations

import fig1_cascade
import fig2_tl_chemistry
import fig3_rl_enrichment
import figS1_enrich200
import figS2_failure_modes
import fig4_chemspace
import fig5_binding_poses
import figS3_descriptors
import figS4_selected_structures


def main():
    fig1_cascade.main()
    fig2_tl_chemistry.main()
    fig3_rl_enrichment.main()
    figS1_enrich200.main()
    figS2_failure_modes.main()
    fig4_chemspace.main()
    fig5_binding_poses.main()
    figS3_descriptors.main()
    figS4_selected_structures.main()
    print("all figures written")


if __name__ == "__main__":
    main()
