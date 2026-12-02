#!/bin/sh
# Runs the preprint's whole analysis, in order: every derived table, number and figure.
# Inputs: results/bundles, results/copies, tables/ (from clinical commit 89cf028); data/derived/copy_seqs (the clinical
# study's copy sequences, not in git: step 00b checks them, but 26 haplotypes have no window to rebuild them from); the
# rest of data/ (outgroup regions, references); papers/supp/chen2023/mmc2.xlsx; $STRATA_DATA_HPRC/hprc_r2_full.agcrs
# (step 00 cuts the 440 windows from it); and the programs pangea, agc-rs, mafft, iqtree2.
# The order is explicit (not the file names' order) because two steps read what a later-numbered step writes:
#   28j_a_unit_length reads results/sv/locus_diagram_examples.tsv from 31_locus_diagram;
#   40_numbers reads results/sv/family_shimmer.json from 43_family_shimmer.
# 40_numbers writes note/numbers.tex and checks every stated number with asserts; 41 writes the provenance,
# 42 the revision stamp. The PDF itself (note/note.tex -> note/note.pdf) is built afterwards with tectonic.
# Run from the project root:  sh scripts/run_all.sh   (or --list to print the order). ~50 min (48.3 min wall from clean outputs, 2026-11-24), most of it mafft (02: 29 min, 03: 4 min)
# and iqtree2 (04a: 7.5 min).
set -e
STEPS="
00_windows_decomp.py 00a_contig_index.py 00b_copy_seqs.py
01_struct_dist.sh 01b_struct_dist_fine.sh 02_copy_alignment.sh 03_outgroup_alignment.sh
04_copy_labels.py 04a_ml_tree.sh 05_lineages.py 06_lineage_detail.py 07_compare.py
08_marker_group_distances.py 09_ancestry_structure.py 10_group_distances.py 11_chen_haplogroups.py
12_outgroup_polarize.py 13_palindrome.py 13b_evolution_sites.py 13c_ape_site_reads.py
14_ape_copies.py 15_ape_copies_hap2.py 16_evolution_order.py 17_distance_context.py
19_cluster_correspondence.py 19b_ml_bands.py 19c_lineage_in_both_trees.py 19d_smn2_clade.py
20_s13_units.py 21_five_group_shuffles.py 22_palindrome_diagram.py 23_ab_sites.py 23b_luo_variants.py 23c_b1b2_sites.py
24_scatter_by_type.py 25_scatter_by_lineage.py 26_scatter_lineage_haplogroup.py 27_arm_contents.py
28_windows_tandem.py 28b_arm_elements.py 28c_spacer_sequence.py 28d_fig4.py 28e_families_bands.py
28f_naip_exons.py 28g_copy_position.py 28h_g_unpaired.py 28i_two_scales.py
31_locus_diagram.py 28j_a_unit_length.py 28j_fig5.py
29_ml_tree_clades.py 30_all_haplotypes_figure.py 32_ml_tree_figure.py 33_unit_families.py
34_dotplots_graph.py 34b_unit_call_race.py 34c_graph_export.py 34d_bundle_graph.py
35_ape_structure.py 36_window_flanks.py 36b_window_gaps.py 37_fine_scale_archive.py
38_x_cross.py 39_repeat_units_diagram.py 43_family_shimmer.py
40_numbers.py 41_provenance.py 42_revision.py
"
# every numbered script must be listed exactly once
listed=$(for s in $STEPS; do echo "$s"; done | sort | tr '\n' ' ')
present=$(cd scripts && ls [0-9][0-9]*_* | sort | tr '\n' ' ')
if [ "$listed" != "$present" ]; then
  echo "run_all.sh: the step list and the numbered scripts in scripts/ differ" >&2; exit 1
fi
if [ "$1" = "--list" ]; then for s in $STEPS; do echo "$s"; done; exit 0; fi
for s in $STEPS; do
  echo "== scripts/$s"
  case $s in
    *.sh) sh "scripts/$s" ;;
    *.py) python3 scripts/trace_io.py "scripts/$s" ;;   # records the files each step opens (results/sv/provenance_io.tsv, read by step 41)
  esac
done
