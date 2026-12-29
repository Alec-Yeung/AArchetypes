This repository contains most of the data and code used in the study “Cost-saving, trading, and internalization of externality: three economic strategies underlying amino acid archetypes of human metabolic enzymes”, including scripts for data analysis and mathematical modeling. All scripts have been implemented and tested under `R 4.4.2`, `Python 3.12.7`, and `MATLAB R2023b`. Solving the linear programming problems requires `Mosek Optimization Tools Version 10.1.12`.

## 1-Definition_of_AArchetype

**1-Calculate_AA_composition.py**: calculates amino acid fractions for human metabolic enzymes.

**2-Calculate_AA_enrichment_scores.py**: computes amino acid enrichment scores for metabolic pathways.

**3-Enrichment_analysis_functional_category.R**: tests for enrichment of functional categories within each AArchetype.

**4-Classify_proteins.R**: classifies proteins into predefined categories.

**5-PDB_to_3Di_sequence.R**: converts protein structures in PDB format into 3Di sequences.

**6-Corr_AADistanceMatrix~3DiDistanceMatrix.R**: calculates the correlation between the amino acid composition and 3Di sequence distance matrices.

## 2-AArchetype_in_other_organisms

**Download_uniprot_proteomes.R**: downloads proteomes from UniProt for the organisms included in the analysis.

**KEGG_aaseq.R**: retrieves amino acid sequences from KEGG.

**AA_composition.R**: calculates amino acid composition profiles for proteins across organisms.

**AA_enrichment_score.R**: calculates amino acid enrichment scores for metabolic pathways in each organism.

**MDS_organisms_pathways.R**: performs multidimensional scaling (MDS) on pathway amino acid composition profiles across organisms.

**Organisms_SP_SC_MMP.R**: calculates the proportion of significantly enriched amino acids, silhouette coefficients, and max–min enrichment P values across organisms.

**plot_SP_SC_MMP.R**: plots these three statistics across organisms.

**Hyper_test.R**: performs hypergeometric tests for enrichment.

**aarchetype_idr.R**: analyzes intrinsically disordered regions (IDRs) across AArchetypes.

**AArchetype_idr1.R**: compares IDR patterns among AArchetypes.

**idr_sp_p_pfam.R**: examines associations among IDR content, amino acid enrichment statistics, and Pfam family counts.

**Organisms_SP_MMP_Pfam.R**: compares amino acid enrichment statistics with Pfam family counts across organisms.

**plot_cluster_idr.R**: plots clustering results and IDR patterns in R.

**plot_cluster_idr.m**: plots clustering results and IDR patterns in MATLAB.

**plot_cluster_idr_separate.m**: generates separate plots of clustering results and IDR patterns.

**plot_idr_pfam.m**: plots the relationship between IDR content and Pfam family counts.

## 3-Calculation_of_proteinCost_and_energyCost

**1-Protein_cost/**: contains scripts that calculate the protein cost of amino acid biosynthesis.

**2-Energy_cost/**: contains scripts that calculate the energy cost of amino acid biosynthesis.

## 4-Analysis_about_dietary_patterns

**1-Human_AArchetypes_and_dietary_patterns.R**: compares the amino acid composition of human AArchetypes with that of human dietary patterns.

**2-Diet_and_food_distances_to_AArchetype_A_enzymes.R**: calculates distances in amino acid composition between diets or individual foods and AArchetype A enzymes.

**3-Cross_species_comparisons_of_AArchetypes_and_human_diets.R**: compares AArchetypes across species with human diets.

**4-Animal_AArchetypes_and_experimental_diets.R**: compares the amino acid composition of animal AArchetypes with that of experimental diets.

## 5-Analysis_about_IDR

**GSEA_metabolic_enzymes.R**: performs gene set enrichment analysis (GSEA) on human metabolic enzymes ranked by protein or energy cost.

**GSEA_proteome.R**: performs GSEA on human proteins ranked by protein or energy cost across the proteome.

## 6-IDR_externality_mathematical_model

**IDR_externality_mathematical_model.m**: models how the benefits and external costs of IDRs affect optimal amino acid composition and protein production under a fixed biosynthetic budget.
