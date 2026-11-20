C-5 HMG-CoA reductase cofactor decision for Caecom1 gene_1025 (JGI protein 445132; KOfam K00054 class II HMGR,
score/threshold 2.094; Pfam HMG-CoA_red; Caecom1 has no class I K00021 gene: best hit gene_9121 at 0.129, a
sterol-sensing-domain protein). Files:
  Caecom1_445132_gene_1025.fa              from C_churrovis/C_churrovis_genome/Caecom1_GeneCatalog_proteins_20171213.aa.fasta.gz
  class2_hmgr_references_uniprot.fa        rest.uniprot.org, fetched 2026-11-20: P13702 Pseudomonas mevalonii (NAD(H)-specific,
                                           Friesen 1996), B4EKH5 Burkholderia cenocepacia and A9BQX8 Delftia acidovorans
                                           (NADH-dependent class II), Q8DNS5 Streptococcus pneumoniae (NADPH-preferring, Miller &
                                           Kung 2018), Q9FD70 Enterococcus faecalis MvaE (NADPH), O28538 Archaeoglobus fulgidus
                                           (dual NADH/NADPH), Q59468 Haloferax volcanii (NADPH; too divergent here: misaligned)
  hmgr_positions.py -> hmgr_cofactor_positions.tsv  residues at the P. mevalonii specificity positions (pairwise global
                                           alignment to P13702, BLOSUM62, gap -11/-1; Biopython)
  pubmed_abstracts_hmgr.txt                PMID 8810898 (Friesen et al. 1996 Biochemistry 35:11945: Asp146 contacts the NAD
                                           2'-OH; D146A/G and Q147/L148/L149/T192 -> K/R switch the enzyme to NADP) and PMID
                                           29224355 (Miller & Kung 2018 Biochemistry 57:654: SpHMGR NADPH-bound structure)
Result: at Pm Asp146 gene_1025 has Cys (NAD(H)-specific and dual enzymes: Asp; NADPH enzymes: Tyr); at Pm Leu152, the
residue before the GGG loop, gene_1025 has Arg, as the NADPH enzymes (K151-R152-GGG; NADH enzymes: G/N-L-GGG); at Pm
T192 it has Thr (uninformative). Decision: NADPH form rxn01501 (EC 1.1.1.34), reductive direction only. This is a
sequence inference; no activity of the Caecom1 enzyme has been measured. Sensitivity: the NADH form rxn01500 gives the
same growth and ATP numbers (cc_full s10, CCF_s10_tetrahymanol_sensitivity.tsv).
Literature for the reference labels (pubmed_abstracts_hmgr_more.txt): A. fulgidus dual specificity, Kim et al. 2000 Protein
Sci 9:1226 (PMID 10892815); D. acidovorans NADH-specific, Biochemistry 2018 57:5715 (PMID 30199631); D. acidovorans
NADH-dependent HMGR used in a heterologous pathway, Metab Eng 2011 13:588 (PMID 21810477); B. cenocepacia prefers NAD(H),
Biochim Biophys Acta 2014 1844:457 (PMID 24316250).
